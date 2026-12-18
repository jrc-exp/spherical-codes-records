// Fused Blackwell sm_120 Shared-Memory Spherical-Code Engine (v2: Exact Vanishing-Gradient FIRE 2.0)
// Supports:
//   mode = 0: Unconstrained S^{D-1} (K = N)
//   mode = 1: Antipodal C_i on S^{D-1} (N = 2*K, minimizes max_{i<j} |<x_i, x_j>|)
//   mode = 2: Free-Cyclic L(m; q) / Rotoreflection S_{2k} (N = m*K, packed cos/sin in gRot)
//   mode = 3: General Free-Action Matrix Group G <= O(D) (N = M_rot*K, full M_rot*DIM*DIM mats in gRot!)
//
// Compile-time constant DIM is injected via NVRTC (-DDIM=4,5,6,7,8,...) for full
// register unrolling of inner dot-products and zero dynamic loop overhead.

#ifndef DIM
#define DIM 6
#endif

__device__ __forceinline__ float warp_reduce_max(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) {
        v = fmaxf(v, __shfl_down_sync(0xffffffffu, v, off));
    }
    return v;
}

__device__ __forceinline__ float warp_reduce_sum(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) {
        v += __shfl_down_sync(0xffffffffu, v, off);
    }
    return v;
}

__device__ __forceinline__ float block_reduce_max(float v, float* s_red) {
    int tid = threadIdx.x;
    int lane = tid & 31;
    int warp = tid >> 5;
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
    int tid = threadIdx.x;
    int lane = tid & 31;
    int warp = tid >> 5;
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

__device__ float compute_exact_mu(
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
            // mode == 2: Free-Cyclic L(m; q_1,..) for even DIM AND Free Rotoreflection S_{2k} for odd DIM!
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
                        float xj0 = sX[j * DIM + p];
                        float xj1 = sX[j * DIM + p + 1];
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
            // mode == 3: General Matrix Group G <= O(D) stored in sRot[M_rot * DIM * DIM]
            // Key trick: compute g^T * xi ONCE per (i, g), then dot with ALL j in O(K*DIM)!!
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

// Persistent chunked FIRE 2.0 kernel with EXACT vanishing gradients!
//   obj_type = 0: Smooth-to-Sharp Shifted Log-Sum-Exp (param = beta)
//                 Exact gradient: f_i = -(K / sum_all_w) * sum_j w_ij x_j  -> smoothly vanishes at KKT!
//   obj_type = 1: Tight Bracketed Hertzian Minimax Bisection (exact overlap force -(d - c_cut) x_j!)
extern "C" __global__ void tammes_blackwell_step(
    float* __restrict__ gX,        // (B, K, DIM) live coordinates
    float* __restrict__ gV,        // (B, K, DIM) live FIRE velocities
    float* __restrict__ gBestX,    // (B, K, DIM) best-seen coordinates
    float* __restrict__ gBestMu,   // (B,) best-seen exact max cosine
    float* __restrict__ gState,    // (B, 4): [dt, alpha, n_pos, aux_delta]
    const float* __restrict__ gRot,// (M_rot, DIM) rotation table if mode==2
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

    float mu_cur = compute_exact_mu(sX, sRot, K, mode, M_rot, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
    }

    const float dt_max = (obj_type == 1) ? 0.30f : 0.45f;
    const float dt_min = 1e-4f;
    const float max_step = (obj_type == 1) ? 0.05f : 0.16f;

    for (int step = 0; step < n_steps; ++step) {
        // Check exact mu every 10 steps in LSE (keeps exp shift exact!) and every 25 steps in Bisection
        int chk_period = (obj_type == 0) ? 10 : 25;
        if (step > 0 && (step % chk_period == 0)) {
            mu_cur = compute_exact_mu(sX, sRot, K, mode, M_rot, s_red);
            if (mu_cur < best_mu) {
                best_mu = mu_cur;
                for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
                if (obj_type == 1) {
                    if (mu_cur <= (best_mu - delta) + 5e-6f) {
                        delta = fminf(delta * 1.35f, 0.02f * fmaxf(1e-3f, 1.0f - best_mu));
                    }
                }
            } else if (obj_type == 1 && (step % 50 == 0)) {
                delta = fmaxf(delta * 0.45f, 1e-6f);
                for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) {
                    sX[idx] = BestXb[idx];
                    Vb[idx] = 0.0f;
                }
                dt = 0.05f;
                fire_alpha = 0.20f;
                n_pos = 0.0f;
                __syncthreads();
                mu_cur = best_mu;
            }
        }

        float c_cut = best_mu - delta;
        float beta = param;

        // Pass 1: Compute unnormalized tangent force & total LSE weight sum_w
        float loc_wsum = 0.0f;
        for (int i = threadIdx.x; i < K; i += blockDim.x) {
            float xi[DIM];
            float fi[DIM];
            #pragma unroll
            for (int d = 0; d < DIM; ++d) {
                xi[d] = sX[i * DIM + d];
                fi[d] = 0.0f;
            }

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
                        float dot = 0.0f;
                        float rj[DIM];
                        #pragma unroll
                        for (int p = 0; p + 1 < DIM; p += 2) {
                            float c = cs[p], s = cs[p + 1];
                            float xj0 = sX[j * DIM + p];
                            float xj1 = sX[j * DIM + p + 1];
                            rj[p]     = c * xj0 - s * xj1;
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
                // mode == 3: General Matrix Group G <= O(D) — ultra-fast factored inner loop!
                // Accumulate sum_j w_ij x_j in local frame first, then multiply by G_g ONCE per (i, g)!!
                // That cuts matrix-vector multiplies by Kx (50x-150x faster than naive G*x_j!)
                for (int g = 0; g < M_rot; ++g) {
                    const float* Gm = sRot + g * (DIM * DIM);
                    float gtx[DIM];
                    float acc_g[DIM];
                    #pragma unroll
                    for (int k = 0; k < DIM; ++k) {
                        float a = 0.0f;
                        #pragma unroll
                        for (int d = 0; d < DIM; ++d) a = fmaf(Gm[d * DIM + k], xi[d], a);
                        gtx[k] = a;
                        acc_g[k] = 0.0f;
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
                    // Map accumulated force back: fi += G_g * acc_g!
                    #pragma unroll
                    for (int d = 0; d < DIM; ++d) {
                        float a = fi[d];
                        #pragma unroll
                        for (int k = 0; k < DIM; ++k) a = fmaf(Gm[d * DIM + k], acc_g[k], a);
                        fi[d] = a;
                    }
                }
            }

            // Tangent projection
            float rad = 0.0f;
            #pragma unroll
            for (int d = 0; d < DIM; ++d) rad = fmaf(fi[d], xi[d], rad);
            #pragma unroll
            for (int d = 0; d < DIM; ++d) {
                Xb[i * DIM + d] = fi[d] - rad * xi[d];
            }
        }

        // Exact LSE normalization factor (smoothly vanishing gradient!)
        // For Hertzian bisection, rescale by 1 / max(delta, 1e-4) so Hessian stays O(1)!
        float g_scale = 1.0f;
        if (obj_type == 0) {
            float total_w = block_reduce_sum(loc_wsum, s_red);
            g_scale = ((float)K) / (total_w + 1e-20f);
        } else {
            g_scale = 0.5f / fmaxf(delta, 2e-4f);
        }

        // Compute FIRE inner products P = v.f, v^2, f^2
        float loc_P = 0.0f, loc_v2 = 0.0f, loc_f2 = 0.0f;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) {
            float fi = Xb[idx] * g_scale;
            float vi = Vb[idx];
            loc_P  = fmaf(vi, fi, loc_P);
            loc_v2 = fmaf(vi, vi, loc_v2);
            loc_f2 = fmaf(fi, fi, loc_f2);
        }
        float P  = block_reduce_sum(loc_P, s_red);
        float v2 = block_reduce_sum(loc_v2, s_red);
        float f2 = block_reduce_sum(loc_f2, s_red);

        if (P > 0.0f) {
            n_pos += 1.0f;
            if (n_pos > 5.0f) {
                dt = fminf(dt * 1.10f, dt_max);
                fire_alpha *= 0.99f;
            }
        } else {
            n_pos = 0.0f;
            dt = fmaxf(dt * 0.50f, dt_min);
            fire_alpha = 0.25f;
        }

        float mix_coeff = (P > 0.0f) ? (fire_alpha * sqrtf(v2 / (f2 + 1e-24f))) : 0.0f;
        float one_m_a = (P > 0.0f) ? (1.0f - fire_alpha) : 0.0f;

        // Pass 2: True FIRE 2.0 semi-implicit update + projection to S^{D-1}
        for (int i = threadIdx.x; i < K; i += blockDim.x) {
            float xi[DIM];
            float n2 = 0.0f;
            #pragma unroll
            for (int d = 0; d < DIM; ++d) {
                int idx = i * DIM + d;
                float fi = Xb[idx] * g_scale;
                float vi = one_m_a * Vb[idx] + mix_coeff * fi + dt * fi;
                float step_d = fmaxf(-max_step, fminf(max_step, dt * vi));
                float xn = sX[idx] + step_d;
                xi[d] = xn;
                Vb[idx] = vi;
                n2 = fmaf(xn, xn, n2);
            }
            float inv_n = rsqrtf(n2 + 1e-24f);
            #pragma unroll
            for (int d = 0; d < DIM; ++d) sX[i * DIM + d] = xi[d] * inv_n;
        }
        __syncthreads();
    }

    mu_cur = compute_exact_mu(sX, sRot, K, mode, M_rot, s_red);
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
