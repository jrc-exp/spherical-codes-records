// Multi-Dimension Complex & Suspended Hopf Fibration GPU Engine for Colab Linux (nvcc --shared)
// Instantiates temmes_hopf_kernel<DIM> for DIM = 5, 6, 7, 8, 9, 10, 12 in ONE shared library!
// Compile: nvcc -O3 -arch=sm_89 --use_fast_math --shared -Xcompiler -fPIC tammes_hopf_colab.cu -o libtammes_hopf.so
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>

__device__ __forceinline__ float w_rmax(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) v = fmaxf(v, __shfl_down_sync(0xffffffffu, v, off));
    return v;
}
__device__ __forceinline__ float w_rsum(float v) {
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) v += __shfl_down_sync(0xffffffffu, v, off);
    return v;
}
__device__ __forceinline__ float b_rmax(float v, float* s_red) {
    int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    v = w_rmax(v);
    if (lane == 0) s_red[warp] = v;
    __syncthreads();
    if (warp == 0) {
        float x = (lane < (blockDim.x >> 5)) ? s_red[lane] : -2.0f;
        x = w_rmax(x);
        if (lane == 0) s_red[0] = x;
    }
    __syncthreads();
    return s_red[0];
}
__device__ __forceinline__ float b_rsum(float v, float* s_red) {
    int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    v = w_rsum(v);
    if (lane == 0) s_red[warp] = v;
    __syncthreads();
    if (warp == 0) {
        float x = (lane < (blockDim.x >> 5)) ? s_red[lane] : 0.0f;
        x = w_rsum(x);
        if (lane == 0) s_red[0] = x;
    }
    __syncthreads();
    return s_red[0];
}

template <int DIM>
__device__ float hopf_exact_mu(const float* __restrict__ sX, const float* __restrict__ sRot, int K, int M_rot, float* s_red) {
    float loc_max = -2.0f;
    for (int i = threadIdx.x; i < K; i += blockDim.x) {
        float xi[DIM];
        #pragma unroll
        for (int d = 0; d < DIM; ++d) xi[d] = sX[i * DIM + d];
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
                    float x0 = sX[j * DIM + p], x1 = sX[j * DIM + p + 1];
                    dot = fmaf(xi[p],     c * x0 - s * x1, dot);
                    dot = fmaf(xi[p + 1], s * x0 + c * x1, dot);
                }
                if constexpr (DIM % 2 == 1) {
                    dot = fmaf(xi[DIM - 1], cs[DIM - 1] * sX[j * DIM + (DIM - 1)], dot);
                }
                if (dot > loc_max) loc_max = dot;
            }
        }
    }
    return b_rmax(loc_max, s_red);
}

template <int DIM>
__global__ void hopf_step_kernel(
    float* __restrict__ gX, float* __restrict__ gV,
    float* __restrict__ gBestX, float* __restrict__ gBestMu,
    float* __restrict__ gState, const float* __restrict__ gRot,
    int B, int K, int M_rot, int obj_type, float param, int n_steps
) {
    int b = blockIdx.x;
    if (b >= B) return;
    extern __shared__ float smem[];
    float* sX = smem;
    float* sRot = sX + K * DIM;
    float* s_red = sRot + M_rot * DIM;

    const size_t base = (size_t)b * (size_t)K * DIM;
    float *Xb = gX + base, *Vb = gV + base, *BestXb = gBestX + base;

    for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) sX[idx] = Xb[idx];
    for (int idx = threadIdx.x; idx < M_rot * DIM; idx += blockDim.x) sRot[idx] = gRot[idx];
    __syncthreads();

    float dt = gState[b * 4 + 0], fire_alpha = gState[b * 4 + 1], n_pos = gState[b * 4 + 2], delta = gState[b * 4 + 3];
    float best_mu = gBestMu[b];
    float mu_cur = hopf_exact_mu<DIM>(sX, sRot, K, M_rot, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
    }

    const float dt_max = (obj_type == 1) ? 0.30f : 0.45f;
    const float max_step = (obj_type == 1) ? 0.05f : 0.16f;

    for (int step = 0; step < n_steps; ++step) {
        int chk = (obj_type == 0) ? 10 : 25;
        if (step > 0 && (step % chk == 0)) {
            mu_cur = hopf_exact_mu<DIM>(sX, sRot, K, M_rot, s_red);
            if (mu_cur < best_mu) {
                best_mu = mu_cur;
                for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
                if (obj_type == 1 && mu_cur <= (best_mu - delta) + 5e-6f)
                    delta = fminf(delta * 1.35f, 0.02f * fmaxf(1e-3f, 1.0f - best_mu));
            } else if (obj_type == 1 && (step % 50 == 0)) {
                delta = fmaxf(delta * 0.45f, 1e-6f);
                for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) { sX[idx] = BestXb[idx]; Vb[idx] = 0.0f; }
                dt = 0.05f; fire_alpha = 0.20f; n_pos = 0.0f;
                __syncthreads();
                mu_cur = best_mu;
            }
        }

        float c_cut = best_mu - delta, beta = param, loc_wsum = 0.0f;
        for (int i = threadIdx.x; i < K; i += blockDim.x) {
            float xi[DIM], fi[DIM];
            #pragma unroll
            for (int d = 0; d < DIM; ++d) { xi[d] = sX[i * DIM + d]; fi[d] = 0.0f; }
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
                        float x0 = sX[j * DIM + p], x1 = sX[j * DIM + p + 1];
                        rj[p] = c * x0 - s * x1; rj[p + 1] = s * x0 + c * x1;
                        dot = fmaf(xi[p], rj[p], dot); dot = fmaf(xi[p + 1], rj[p + 1], dot);
                    }
                    if constexpr (DIM % 2 == 1) {
                        rj[DIM - 1] = cs[DIM - 1] * sX[j * DIM + (DIM - 1)];
                        dot = fmaf(xi[DIM - 1], rj[DIM - 1], dot);
                    }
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
            float rad = 0.0f;
            #pragma unroll
            for (int d = 0; d < DIM; ++d) rad = fmaf(fi[d], xi[d], rad);
            #pragma unroll
            for (int d = 0; d < DIM; ++d) Xb[i * DIM + d] = fi[d] - rad * xi[d];
        }

        float g_scale = (obj_type == 0)
            ? (((float)K) / (b_rsum(loc_wsum, s_red) + 1e-20f))
            : (0.5f / fmaxf(delta, 2e-4f));
        float loc_P = 0.0f, loc_v2 = 0.0f, loc_f2 = 0.0f;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) {
            float fi = Xb[idx] * g_scale, vi = Vb[idx];
            loc_P = fmaf(vi, fi, loc_P); loc_v2 = fmaf(vi, vi, loc_v2); loc_f2 = fmaf(fi, fi, loc_f2);
        }
        float P = b_rsum(loc_P, s_red), v2 = b_rsum(loc_v2, s_red), f2 = b_rsum(loc_f2, s_red);
        if (P > 0.0f) { n_pos += 1.0f; if (n_pos > 5.0f) { dt = fminf(dt * 1.10f, dt_max); fire_alpha *= 0.99f; } }
        else { n_pos = 0.0f; dt = fmaxf(dt * 0.50f, 1e-4f); fire_alpha = 0.25f; }
        float mix_c = (P > 0.0f) ? (fire_alpha * sqrtf(v2 / (f2 + 1e-24f))) : 0.0f;
        float oma = (P > 0.0f) ? (1.0f - fire_alpha) : 0.0f;

        for (int i = threadIdx.x; i < K; i += blockDim.x) {
            float xi[DIM], n2 = 0.0f;
            #pragma unroll
            for (int d = 0; d < DIM; ++d) {
                int idx = i * DIM + d;
                float fi = Xb[idx] * g_scale;
                float vi = oma * Vb[idx] + mix_c * fi + dt * fi;
                float xn = sX[idx] + fmaxf(-max_step, fminf(max_step, dt * vi));
                xi[d] = xn; Vb[idx] = vi; n2 = fmaf(xn, xn, n2);
            }
            float inv_n = rsqrtf(n2 + 1e-24f);
            #pragma unroll
            for (int d = 0; d < DIM; ++d) sX[i * DIM + d] = xi[d] * inv_n;
        }
        __syncthreads();
    }
    mu_cur = hopf_exact_mu<DIM>(sX, sRot, K, M_rot, s_red);
    if (mu_cur < best_mu) {
        best_mu = mu_cur;
        for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) BestXb[idx] = sX[idx];
    }
    for (int idx = threadIdx.x; idx < K * DIM; idx += blockDim.x) Xb[idx] = sX[idx];
    if (threadIdx.x == 0) {
        gBestMu[b] = best_mu; gState[b*4+0] = dt; gState[b*4+1] = fire_alpha; gState[b*4+2] = n_pos; gState[b*4+3] = delta;
    }
}

template <int DIM>
static void run_hopf_dim_impl(float* h_X, float* h_BestMu, const float* h_Rot, int B, int K, int M_rot, int chunk_steps) {
    size_t xbytes = (size_t)B * K * DIM * sizeof(float);
    int smem = (K * DIM + M_rot * DIM + 16) * (int)sizeof(float);
    if (smem > 48 * 1024) cudaFuncSetAttribute(hopf_step_kernel<DIM>, cudaFuncAttributeMaxDynamicSharedMemorySize, smem);
    float *d_X, *d_V, *d_BX, *d_BM, *d_St, *d_Rot;
    cudaMalloc(&d_X, xbytes); cudaMalloc(&d_V, xbytes); cudaMalloc(&d_BX, xbytes);
    cudaMalloc(&d_BM, B * sizeof(float)); cudaMalloc(&d_St, B * 4 * sizeof(float)); cudaMalloc(&d_Rot, M_rot * DIM * sizeof(float));

    float* h_St = (float*)malloc(B * 4 * sizeof(float));
    for (int b = 0; b < B; ++b) { h_St[4*b]=0.06f; h_St[4*b+1]=0.25f; h_St[4*b+2]=0.0f; h_St[4*b+3]=0.01f; h_BestMu[b]=2.0f; }
    cudaMemcpy(d_X, h_X, xbytes, cudaMemcpyHostToDevice); cudaMemset(d_V, 0, xbytes);
    cudaMemcpy(d_BX, h_X, xbytes, cudaMemcpyHostToDevice); cudaMemcpy(d_BM, h_BestMu, B * sizeof(float), cudaMemcpyHostToDevice);
    cudaMemcpy(d_St, h_St, B * 4 * sizeof(float), cudaMemcpyHostToDevice); cudaMemcpy(d_Rot, h_Rot, M_rot * DIM * sizeof(float), cudaMemcpyHostToDevice);

    int threads = (K >= 128) ? 256 : ((K >= 64) ? 128 : 64);
    hopf_step_kernel<DIM><<<B, threads, smem>>>(d_X, d_V, d_BX, d_BM, d_St, d_Rot, B, K, M_rot, 0, 6.0f, chunk_steps);
    hopf_step_kernel<DIM><<<B, threads, smem>>>(d_X, d_V, d_BX, d_BM, d_St, d_Rot, B, K, M_rot, 0, 14.0f, chunk_steps);
    cudaDeviceSynchronize();
    cudaMemcpy(h_BestMu, d_BM, B * sizeof(float), cudaMemcpyDeviceToHost);
    float mu_min = 1.0f;
    for (int b = 0; b < B; ++b) if (h_BestMu[b] < mu_min) mu_min = h_BestMu[b];
    float gap = fmaxf(1e-3f, 1.0f - fminf(0.999f, mu_min));

    const float mults[5] = {8.0f, 22.0f, 65.0f, 190.0f, 520.0f};
    for (int m = 0; m < 5; ++m) {
        float beta = fminf(4500.0f, mults[m] / gap);
        hopf_step_kernel<DIM><<<B, threads, smem>>>(d_X, d_V, d_BX, d_BM, d_St, d_Rot, B, K, M_rot, 0, beta, chunk_steps);
        hopf_step_kernel<DIM><<<B, threads, smem>>>(d_X, d_V, d_BX, d_BM, d_St, d_Rot, B, K, M_rot, 0, beta, chunk_steps);
    }
    cudaMemcpy(d_X, d_BX, xbytes, cudaMemcpyDeviceToDevice); cudaMemset(d_V, 0, xbytes);
    for (int b = 0; b < B; ++b) { h_St[4*b]=0.06f; h_St[4*b+1]=0.22f; h_St[4*b+2]=0.0f; h_St[4*b+3]=0.012f*gap; }
    cudaMemcpy(d_St, h_St, B * 4 * sizeof(float), cudaMemcpyHostToDevice);
    for (int c = 0; c < 3; ++c) hopf_step_kernel<DIM><<<B, threads, smem>>>(d_X, d_V, d_BX, d_BM, d_St, d_Rot, B, K, M_rot, 1, 0.0f, chunk_steps);
    cudaDeviceSynchronize();
    cudaMemcpy(h_X, d_BX, xbytes, cudaMemcpyDeviceToHost); cudaMemcpy(h_BestMu, d_BM, B * sizeof(float), cudaMemcpyDeviceToHost);
    free(h_St); cudaFree(d_X); cudaFree(d_V); cudaFree(d_BX); cudaFree(d_BM); cudaFree(d_St); cudaFree(d_Rot);
}

extern "C" void colab_run_hopf_gpu(int dim, float* h_X, float* h_BestMu, const float* h_Rot, int B, int K, int M_rot, int chunk_steps) {
    switch (dim) {
        case 5:  run_hopf_dim_impl<5>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
        case 6:  run_hopf_dim_impl<6>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
        case 7:  run_hopf_dim_impl<7>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
        case 8:  run_hopf_dim_impl<8>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
        case 9:  run_hopf_dim_impl<9>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
        case 10: run_hopf_dim_impl<10>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
        case 12: run_hopf_dim_impl<12>(h_X, h_BestMu, h_Rot, B, K, M_rot, chunk_steps); break;
    }
}
