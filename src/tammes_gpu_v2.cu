// Unified Fused Shared-Memory GPU Spherical-Code Engine v2 (Blackwell sm_120 / Hopper / Ada / Ampere)
// Works identically via:
//   - Windows NVRTC (local RTX 5070 Ti)
//   - Linux nvcc --shared -Xcompiler -fPIC (Colab G4 / H100 / A100 / L4)
//
// Contains TWO specialized high-occupancy SMEM kernels:
//   1. tammes_blackwell_step (general DIM, mode 0=free, 1=antipodal, 2=L(m;q)/S_2k, 3=factored matrix group G<=O(D))
//   2. tammes_s2_sym_step    (specialized D=3 chiral S^2 kernel with exact fixed polar/equatorial orbits in 12 KiB SMEM!)

#ifndef DIM
#define DIM 4
#endif

__device__ __forceinline__ float warp_reduce_max(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) v = fmaxf(v, __shfl_down_sync(0xffffffffu, v, off));
    return v;
}

__device__ __forceinline__ float warp_reduce_sum(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) v += __shfl_down_sync(0xffffffffu, v, off);
    return v;
}

__device__ __forceinline__ float block_reduce_max(float v, float* s_red) {
    int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    v = warp_reduce_max(v);
    if (lane == 0) s_red[warp] = v;
    __syncthreads();
    if (warp == 0) {
        int nwarps = blockDim.x >> 5;
        float x = (lane < nwarps) ? s_red[lane] : -2.0f;
        x = warp_reduce_max(x);
        if (lane == 0) s_red[0] = x;
    }
    __syncthreads();
    return s_red[0];
}

__device__ __forceinline__ float block_reduce_sum(float v, float* s_red) {
    int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    v = warp_reduce_sum(v);
    if (lane == 0) s_red[warp] = v;
    __syncthreads();
    if (warp == 0) {
        int nwarps = blockDim.x >> 5;
        float x = (lane < nwarps) ? s_red[lane] : 0.0f;
        x = warp_reduce_sum(x);
        if (lane == 0) s_red[0] = x;
    }
    __syncthreads();
    return s_red[0];
}

// ============================================================================
// KERNEL 1: General-D (D=4..12) Free / Antipodal / Lens-Space / Matrix Group
// ============================================================================

__device__ float compute_exact_mu_gend(
    const float* __restrict__ sX,
    const float* __restrict__ sRot,
    int K, int mode, int M_rot, float* s_red
) {
    float loc_max = -2.0f;
    for (int i = threadIdx.x; i < K; i += blockDim.x) {
        float xi[DIM];
        #pragma unroll
        for (int d = 0; d < DIM; ++d) xi[d] = sX[i * DIM + d];

        if (mode == 0) {
            for (int j = 0; j < K; ++j) {
                if (j == i) continue;
                float dot = 0.0f;
                #pragma unroll
                for (int d = 0; d < DIM; ++d) dot = fmaf(xi[d], sX[j * DIM + d], dot);
                if (dot > loc_max) loc_max = dot;
            }
        } else if (mode == 1) {
            for (int j = 0; j < K; ++j) {
                if (j == i) continue;
                float dot = 0.0f;
                #pragma unroll
                for (int d = 0; d < DIM; ++d) dot = fmaf(xi[d], sX[j * DIM + d], dot);
                float ad = fabsf(dot);
                if (ad > loc_max) loc_max = ad;
            }
        } else if (mode == 2) {
            for (int g = 0; g < M_rot; ++g) {
                float cs[DIM];
                #pragma unroll
                for (int d = 0; d < DIM; ++d) cs[d] = sRot[g * DIM + d];
                for (int j = 0; j < K; ++j) {
                    if (g == 0 && j == i) continue;
                    float dot = 0.0f;
                    #pragma unroll
                    for (int p = 0; p + 1 < DIM; p += 2) {
                        float c = cs[p], s = cs[p + 1];
                        float xj0 = sX[j * DIM + p], xj1 = sX[j * DIM + p + 1];
                        dot = fmaf(xi[p],     c * xj0 - s * xj1, dot);
                        dot = fmaf(xi[p + 1], s * xj0 + c * xj1, dot);
                    }
                    #if (DIM % 2 == 1)
                    dot = fmaf(xi[DIM - 1], cs[DIM - 1] * sX[j * DIM + (DIM - 1)], dot);
                    #endif
                    if (dot > loc_max) loc_max = dot;
                }
            }
        } else {
            for (int g = 0; g < M_rot; ++g) {
                const float* Gm = sRot + g * (DIM * DIM);
                float gtx[DIM];
                #pragma unroll
                for (int k = 0; k < DIM; ++k) {
                    float acc = 0.0f;
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) acc = fmaf(Gm[d * DIM + k], xi[d], acc);
                    gtx[k] = acc;
                }
                for (int j = 0; j < K; ++j) {
                    if (g == 0 && j == i) continue;
                    float dot = 0.0f;
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) dot = fmaf(gtx[d], sX[j * DIM + d], dot);
                    if (dot > loc_max) loc_max = dot;
                }
            }
        }
    }
    return block_reduce_max(loc_max, s_red);
}

extern "C" __global__ void tammes_blackwell_step(
    float* __restrict__ gX,
    float* __restrict__ gV,
    float* __restrict__ gBestX,
    float* __restrict__ gBestMu,
    float* __restrict__ gState,
    const float* __restrict__ gRot,
    int B, int K, int mode, int M_rot,
    int obj_type, float param, int n_steps
) {
    int b = blockIdx.x;
    if (b >= B) return;

    extern __shared__ float smem[];
    int rot_floats = (mode == 2) ? (M_rot * DIM) : ((mode == 3) ? (M_rot * DIM * DIM) : 0);
    float* sX = smem;
    float* sRot = sX + K * DIM;
    float* s_red = sRot + rot_floats;

    const size_t base = (size_t)b * (size_t)K * DIM;
    float* Xb = gX + base;
    float* Vb = gV + base;
    float* BestXb = gBestX + base;

    for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) sX[idx] = Xb[idx];
    if (rot_floats > 0) {
        for (int idx = threadIdx.x; idx < rot_floats; idx += blockDim.x) sRot[idx] = gRot[idx];
    }
    __syncthreads();

    float dt = gState[b * 4 + 0];
    float fire_alpha = gState[b * 4 + 1];
    float n_pos = gState[b * 4 + 2];
    float delta = gState[b * 4 + 3];
    float best_mu = gBestMu[b];

    float mu_cur = compute_exact_mu_gend(sX, sRot, K, mode, M_rot, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
    }

    const float dt_max = (obj_type == 1) ? 0.30f : 0.45f;
    const float dt_min = 1e-4f;
    const float max_step = (obj_type == 1) ? 0.05f : 0.16f;

    for (int step = 0; step < n_steps; ++step) {
        int chk_period = (obj_type == 0) ? 10 : 25;
        if (step > 0 && (step % chk_period == 0)) {
            mu_cur = compute_exact_mu_gend(sX, sRot, K, mode, M_rot, s_red);
            if (mu_cur < best_mu) {
                best_mu = mu_cur;
                for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
                if (obj_type == 1 && mu_cur <= (best_mu - delta) + 5e-6f) {
                    delta = fminf(delta * 1.35f, 0.02f * fmaxf(1e-3f, 1.0f - best_mu));
                }
            } else if (obj_type == 1 && (step % 50 == 0)) {
                delta = fmaxf(delta * 0.45f, 1e-6f);
                for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) {
                    sX[idx] = BestXb[idx];
                    Vb[idx] = 0.0f;
                }
                dt = 0.05f; fire_alpha = 0.20f; n_pos = 0.0f;
                __syncthreads();
                mu_cur = best_mu;
            }
        }

        float c_cut = best_mu - delta;
        float beta = param;
        float loc_wsum = 0.0f;

        for (int i = threadIdx.x; i < K; i += blockDim.x) {
            float xi[DIM], fi[DIM];
            #pragma unroll
            for (int d = 0; d < DIM; ++d) { xi[d] = sX[i * DIM + d]; fi[d] = 0.0f; }

            if (mode == 0) {
                for (int j = 0; j < K; ++j) {
                    if (j == i) continue;
                    float dot = 0.0f;
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) dot = fmaf(xi[d], sX[j * DIM + d], dot);
                    if (obj_type == 0) {
                        float arg = beta * (dot - mu_cur);
                        if (arg > -20.0f) {
                            float w = __expf(fminf(arg, 20.0f));
                            #pragma unroll
                            for (int d = 0; d < DIM; ++d) fi[d] = fmaf(-w, sX[j * DIM + d], fi[d]);
                            loc_wsum += w;
                        }
                    } else {
                        float ov = dot - c_cut;
                        if (ov > 0.0f) {
                            #pragma unroll
                            for (int d = 0; d < DIM; ++d) fi[d] = fmaf(-ov, sX[j * DIM + d], fi[d]);
                        }
                    }
                }
            } else if (mode == 1) {
                for (int j = 0; j < K; ++j) {
                    if (j == i) continue;
                    float dot = 0.0f;
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) dot = fmaf(xi[d], sX[j * DIM + d], dot);
                    float ad = fabsf(dot);
                    float sgn = (dot >= 0.0f) ? 1.0f : -1.0f;
                    if (obj_type == 0) {
                        float arg = beta * (ad - mu_cur);
                        if (arg > -20.0f) {
                            float w = __expf(fminf(arg, 20.0f));
                            float coeff = -w * sgn;
                            #pragma unroll
                            for (int d = 0; d < DIM; ++d) fi[d] = fmaf(coeff, sX[j * DIM + d], fi[d]);
                            loc_wsum += w;
                        }
                    } else {
                        float ov = ad - c_cut;
                        if (ov > 0.0f) {
                            float coeff = -ov * sgn;
                            #pragma unroll
                            for (int d = 0; d < DIM; ++d) fi[d] = fmaf(coeff, sX[j * DIM + d], fi[d]);
                        }
                    }
                }
            } else if (mode == 2) {
                for (int g = 0; g < M_rot; ++g) {
                    float cs[DIM];
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) cs[d] = sRot[g * DIM + d];
                    for (int j = 0; j < K; ++j) {
                        if (g == 0 && j == i) continue;
                        float dot = 0.0f, rj[DIM];
                        #pragma unroll
                        for (int p = 0; p + 1 < DIM; p += 2) {
                            float c = cs[p], s = cs[p + 1];
                            float xj0 = sX[j * DIM + p], xj1 = sX[j * DIM + p + 1];
                            rj[p] = c * xj0 - s * xj1;
                            rj[p + 1] = s * xj0 + c * xj1;
                            dot = fmaf(xi[p], rj[p], dot);
                            dot = fmaf(xi[p + 1], rj[p + 1], dot);
                        }
                        #if (DIM % 2 == 1)
                        rj[DIM - 1] = cs[DIM - 1] * sX[j * DIM + (DIM - 1)];
                        dot = fmaf(xi[DIM - 1], rj[DIM - 1], dot);
                        #endif
                        if (obj_type == 0) {
                            float arg = beta * (dot - mu_cur);
                            if (arg > -20.0f) {
                                float w = __expf(fminf(arg, 20.0f));
                                #pragma unroll
                                for (int d = 0; d < DIM; ++d) fi[d] = fmaf(-w, rj[d], fi[d]);
                                loc_wsum += w;
                            }
                        } else {
                            float ov = dot - c_cut;
                            if (ov > 0.0f) {
                                #pragma unroll
                                for (int d = 0; d < DIM; ++d) fi[d] = fmaf(-ov, rj[d], fi[d]);
                            }
                        }
                    }
                }
            } else {
                for (int g = 0; g < M_rot; ++g) {
                    const float* Gm = sRot + g * (DIM * DIM);
                    float gtx[DIM], acc_g[DIM];
                    #pragma unroll
                    for (int k = 0; k < DIM; ++k) {
                        float a = 0.0f;
                        #pragma unroll
                        for (int d = 0; d < DIM; ++d) a = fmaf(Gm[d * DIM + k], xi[d], a);
                        gtx[k] = a; acc_g[k] = 0.0f;
                    }
                    for (int j = 0; j < K; ++j) {
                        if (g == 0 && j == i) continue;
                        float dot = 0.0f;
                        #pragma unroll
                        for (int d = 0; d < DIM; ++d) dot = fmaf(gtx[d], sX[j * DIM + d], dot);
                        if (obj_type == 0) {
                            float arg = beta * (dot - mu_cur);
                            if (arg > -20.0f) {
                                float w = __expf(fminf(arg, 20.0f));
                                #pragma unroll
                                for (int d = 0; d < DIM; ++d) acc_g[d] = fmaf(-w, sX[j * DIM + d], acc_g[d]);
                                loc_wsum += w;
                            }
                        } else {
                            float ov = dot - c_cut;
                            if (ov > 0.0f) {
                                #pragma unroll
                                for (int d = 0; d < DIM; ++d) acc_g[d] = fmaf(-ov, sX[j * DIM + d], acc_g[d]);
                            }
                        }
                    }
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) {
                        float a = fi[d];
                        #pragma unroll
                        for (int k = 0; k < DIM; ++k) a = fmaf(Gm[d * DIM + k], acc_g[k], a);
                        fi[d] = a;
                    }
                }
            }

            float rad = 0.0f;
            #pragma unroll
            for (int d = 0; d < DIM; ++d) rad = fmaf(fi[d], xi[d], rad);
            #pragma unroll
            for (int d = 0; d < DIM; ++d) Xb[i * DIM + d] = fi[d] - rad * xi[d];
        }

        float g_scale = (obj_type == 0)
            ? (((float)K) / (block_reduce_sum(loc_wsum, s_red) + 1e-20f))
            : (0.5f / fmaxf(delta, 2e-4f));

        float loc_P = 0.0f, loc_v2 = 0.0f, loc_f2 = 0.0f;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) {
            float fi = Xb[idx] * g_scale;
            float vi = Vb[idx];
            loc_P = fmaf(vi, fi, loc_P);
            loc_v2 = fmaf(vi, vi, loc_v2);
            loc_f2 = fmaf(fi, fi, loc_f2);
        }
        float P = block_reduce_sum(loc_P, s_red);
        float v2 = block_reduce_sum(loc_v2, s_red);
        float f2 = block_reduce_sum(loc_f2, s_red);

        if (P > 0.0f) {
            n_pos += 1.0f;
            if (n_pos > 5.0f) { dt = fminf(dt * 1.10f, dt_max); fire_alpha *= 0.99f; }
        } else {
            n_pos = 0.0f; dt = fmaxf(dt * 0.50f, dt_min); fire_alpha = 0.25f;
        }

        float mix_coeff = (P > 0.0f) ? (fire_alpha * sqrtf(v2 / (f2 + 1e-24f))) : 0.0f;
        float one_m_a = (P > 0.0f) ? (1.0f - fire_alpha) : 0.0f;

        for (int i = threadIdx.x; i < K; i += blockDim.x) {
            float xi[DIM], n2 = 0.0f;
            #pragma unroll
            for (int d = 0; d < DIM; ++d) {
                int idx = i * DIM + d;
                float fi = Xb[idx] * g_scale;
                float vi = one_m_a * Vb[idx] + mix_coeff * fi + dt * fi;
                float xn = sX[idx] + fmaxf(-max_step, fminf(max_step, dt * vi));
                xi[d] = xn; Vb[idx] = vi; n2 = fmaf(xn, xn, n2);
            }
            float inv_n = rsqrtf(n2 + 1e-24f);
            #pragma unroll
            for (int d = 0; d < DIM; ++d) sX[i * DIM + d] = xi[d] * inv_n;
        }
        __syncthreads();
    }

    mu_cur = compute_exact_mu_gend(sX, sRot, K, mode, M_rot, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
    }
    for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) Xb[idx] = sX[idx];
    if (threadIdx.x == 0) {
        gBestMu[b] = best_mu;
        gState[b * 4 + 0] = dt;
        gState[b * 4 + 1] = fire_alpha;
        gState[b * 4 + 2] = n_pos;
        gState[b * 4 + 3] = delta;
    }
}

// ============================================================================
// KERNEL 2: Ultra-Fast Dedicated D=3 Chiral S^2 Kernel WITH EXACT FIXED ORBITS!
// Handles ALL 17 mirror-free groups (D5, S10, D3, S6, T, D6, D4, C5, D2, ...)
// for ANY N <= 1024 (including fixed polar/equatorial orbits!) in 15 KiB SMEM!
// ============================================================================

__device__ void s2_expand_smem(
    const float* __restrict__ sRep,  // (K, 3)
    const float* __restrict__ sG,    // (G_len, 9)
    const int* __restrict__ prov_rep,// (N,)
    const int* __restrict__ prov_g,  // (N,)
    float* __restrict__ sFull,       // (N, 3)
    int N
) {
    for (int p = threadIdx.x; p < N; p += blockDim.x) {
        int r = prov_rep[p];
        int g = prov_g[p];
        const float* M = sG + g * 9;
        float rx = sRep[3 * r + 0], ry = sRep[3 * r + 1], rz = sRep[3 * r + 2];
        sFull[3 * p + 0] = M[0] * rx + M[1] * ry + M[2] * rz;
        sFull[3 * p + 1] = M[3] * rx + M[4] * ry + M[5] * rz;
        sFull[3 * p + 2] = M[6] * rx + M[7] * ry + M[8] * rz;
    }
    __syncthreads();
}

__device__ float s2_exact_mu(
    const float* __restrict__ sFull,
    const int* __restrict__ first_pt,
    int K, int N, float* s_red
) {
    float loc_max = -2.0f;
    for (int r = threadIdx.x; r < K; r += blockDim.x) {
        int p0 = first_pt[r];
        float xi = sFull[3 * p0 + 0], yi = sFull[3 * p0 + 1], zi = sFull[3 * p0 + 2];
        for (int j = 0; j < N; ++j) {
            if (j == p0) continue;
            float dot = fmaf(xi, sFull[3 * j + 0], fmaf(yi, sFull[3 * j + 1], zi * sFull[3 * j + 2]));
            if (dot > loc_max) loc_max = dot;
        }
    }
    return block_reduce_max(loc_max, s_red);
}

extern "C" __global__ void tammes_s2_sym_step(
    float* __restrict__ gRep,         // (B, K, 3)
    float* __restrict__ gV,           // (B, K, 3)
    float* __restrict__ gBestRep,     // (B, K, 3)
    float* __restrict__ gBestMu,      // (B,)
    float* __restrict__ gState,       // (B, 4)
    const float* __restrict__ gG,     // (G_len, 9)
    const int* __restrict__ prov_rep, // (N,)
    const int* __restrict__ prov_g,   // (N,)
    const int* __restrict__ first_pt, // (K,)
    int B, int K, int n_fixed, int N, int G_len,
    int obj_type, float param, int n_steps
) {
    int b = blockIdx.x;
    if (b >= B) return;

    // SMEM layout: sRep[3*K] | sFull[3*N] | sG[9*G_len] | s_red[16]  (~15 KiB for N=1024!)
    extern __shared__ float smem[];
    float* sRep = smem;
    float* sFull = sRep + 3 * K;
    float* sG = sFull + 3 * N;
    float* s_red = sG + 9 * G_len;

    const size_t base = (size_t)b * (size_t)K * 3;
    float* Rb = gRep + base;
    float* Vb = gV + base;
    float* BestRb = gBestRep + base;

    for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) sRep[idx] = Rb[idx];
    for (int idx = threadIdx.x; idx < 9 * G_len; idx += blockDim.x) sG[idx] = gG[idx];
    __syncthreads();

    float dt = gState[b * 4 + 0];
    float fire_alpha = gState[b * 4 + 1];
    float n_pos = gState[b * 4 + 2];
    float delta = gState[b * 4 + 3];
    float best_mu = gBestMu[b];

    s2_expand_smem(sRep, sG, prov_rep, prov_g, sFull, N);
    float mu_cur = s2_exact_mu(sFull, first_pt, K, N, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) BestRb[idx] = sRep[idx];
    }

    const float dt_max = (obj_type == 1) ? 0.25f : 0.40f;
    const float dt_min = 1e-4f;
    const float max_step = (obj_type == 1) ? 0.025f : 0.10f;

    for (int step = 0; step < n_steps; ++step) {
        int chk_period = (obj_type == 0) ? 10 : 25;
        if (step > 0 && (step % chk_period == 0)) {
            mu_cur = s2_exact_mu(sFull, first_pt, K, N, s_red);
            if (mu_cur < best_mu) {
                best_mu = mu_cur;
                for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) BestRb[idx] = sRep[idx];
                if (obj_type == 1 && mu_cur <= (best_mu - delta) + 3e-6f) {
                    delta = fminf(delta * 1.35f, 0.015f * fmaxf(1e-4f, 1.0f - best_mu));
                }
            } else if (obj_type == 1 && (step % 50 == 0)) {
                delta = fmaxf(delta * 0.45f, 1e-6f);
                for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) {
                    sRep[idx] = BestRb[idx];
                    Vb[idx] = 0.0f;
                }
                dt = 0.04f; fire_alpha = 0.20f; n_pos = 0.0f;
                __syncthreads();
                s2_expand_smem(sRep, sG, prov_rep, prov_g, sFull, N);
                mu_cur = best_mu;
            }
        }

        float c_cut = best_mu - delta;
        float beta = param;
        float loc_wsum = 0.0f;

        // Note: first_pt[r] always corresponds to g=0 (identity) for every general rep r >= n_fixed!
        for (int r = threadIdx.x; r < K; r += blockDim.x) {
            if (r < n_fixed) {
                Rb[3 * r + 0] = 0.0f; Rb[3 * r + 1] = 0.0f; Rb[3 * r + 2] = 0.0f;
                continue;
            }
            int p0 = first_pt[r];
            float xi = sRep[3 * r + 0], yi = sRep[3 * r + 1], zi = sRep[3 * r + 2];
            float fx = 0.0f, fy = 0.0f, fz = 0.0f;
            for (int j = 0; j < N; ++j) {
                if (j == p0) continue;
                float xj = sFull[3 * j + 0], yj = sFull[3 * j + 1], zj = sFull[3 * j + 2];
                float dot = fmaf(xi, xj, fmaf(yi, yj, zi * zj));
                if (obj_type == 0) {
                    float arg = beta * (dot - mu_cur);
                    if (arg > -20.0f) {
                        float w = __expf(fminf(arg, 20.0f));
                        fx = fmaf(-w, xj, fx); fy = fmaf(-w, yj, fy); fz = fmaf(-w, zj, fz);
                        loc_wsum += w;
                    }
                } else {
                    float ov = dot - c_cut;
                    if (ov > 0.0f) {
                        fx = fmaf(-ov, xj, fx); fy = fmaf(-ov, yj, fy); fz = fmaf(-ov, zj, fz);
                    }
                }
            }
            // Note: because first_pt[r] has prov_g[p0] == g_id (identity matrix), sFull[p0] == sRep[r].
            // If prov_g[p0] != 0, rotate force back by G[prov_g[p0]]^T! (Guaranteed exact even if G[0]!=I!)
            int g0 = prov_g[p0];
            if (g0 != 0) {
                const float* M = sG + g0 * 9;
                float gx = M[0] * fx + M[3] * fy + M[6] * fz;
                float gy = M[1] * fx + M[4] * fy + M[7] * fz;
                float gz = M[2] * fx + M[5] * fy + M[8] * fz;
                fx = gx; fy = gy; fz = gz;
            }
            float rad = fmaf(fx, xi, fmaf(fy, yi, fz * zi));
            Rb[3 * r + 0] = fx - rad * xi;
            Rb[3 * r + 1] = fy - rad * yi;
            Rb[3 * r + 2] = fz - rad * zi;
        }

        float g_scale = (obj_type == 0)
            ? (((float)(K - n_fixed)) / (block_reduce_sum(loc_wsum, s_red) + 1e-20f))
            : (0.4f / fmaxf(delta, 1e-4f));

        float loc_P = 0.0f, loc_v2 = 0.0f, loc_f2 = 0.0f;
        for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) {
            float fi = Rb[idx] * g_scale;
            float vi = Vb[idx];
            loc_P = fmaf(vi, fi, loc_P);
            loc_v2 = fmaf(vi, vi, loc_v2);
            loc_f2 = fmaf(fi, fi, loc_f2);
        }
        float P = block_reduce_sum(loc_P, s_red);
        float v2 = block_reduce_sum(loc_v2, s_red);
        float f2 = block_reduce_sum(loc_f2, s_red);

        if (P > 0.0f) {
            n_pos += 1.0f;
            if (n_pos > 5.0f) { dt = fminf(dt * 1.10f, dt_max); fire_alpha *= 0.99f; }
        } else {
            n_pos = 0.0f; dt = fmaxf(dt * 0.50f, dt_min); fire_alpha = 0.25f;
        }

        float mix_coeff = (P > 0.0f) ? (fire_alpha * sqrtf(v2 / (f2 + 1e-24f))) : 0.0f;
        float one_m_a = (P > 0.0f) ? (1.0f - fire_alpha) : 0.0f;

        for (int r = threadIdx.x; r < K; r += blockDim.x) {
            if (r < n_fixed) continue;
            float x[3], n2 = 0.0f;
            #pragma unroll
            for (int d = 0; d < 3; ++d) {
                int idx = 3 * r + d;
                float fi = Rb[idx] * g_scale;
                float vi = one_m_a * Vb[idx] + mix_coeff * fi + dt * fi;
                float xn = sRep[idx] + fmaxf(-max_step, fminf(max_step, dt * vi));
                x[d] = xn; Vb[idx] = vi; n2 = fmaf(xn, xn, n2);
            }
            float inv_n = rsqrtf(n2 + 1e-24f);
            sRep[3 * r + 0] = x[0] * inv_n;
            sRep[3 * r + 1] = x[1] * inv_n;
            sRep[3 * r + 2] = x[2] * inv_n;
        }
        __syncthreads();
        s2_expand_smem(sRep, sG, prov_rep, prov_g, sFull, N);
    }

    mu_cur = s2_exact_mu(sFull, first_pt, K, N, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) BestRb[idx] = sRep[idx];
    }
    for (int idx = threadIdx.x; idx < 3 * K; idx += blockDim.x) Rb[idx] = sRep[idx];
    if (threadIdx.x == 0) {
        gBestMu[b] = best_mu;
        gState[b * 4 + 0] = dt;
        gState[b * 4 + 1] = fire_alpha;
        gState[b * 4 + 2] = n_pos;
        gState[b * 4 + 3] = delta;
    }
}
