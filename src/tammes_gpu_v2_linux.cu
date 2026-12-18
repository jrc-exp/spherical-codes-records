// Linux nvcc shared-library wrapper around tammes_gpu_v2.cu for Colab (G4 / H100 / A100 / L4)
// Compile: nvcc -O3 -arch=sm_XX --use_fast_math --shared -Xcompiler -fPIC tammes_gpu_v2_linux.cu -o libtammes_gpu.so
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>

// Instantiate D=4 (for S^3 chiral Q8/Q12/Q16/2T/L(m,q)) AND specialized D=3 S^2 fixed-orbit kernel!
#define DIM 4
#include "tammes_gpu_v2.cu"

static void chk(cudaError_t err, const char* msg) {
    if (err != cudaSuccess) {
        fprintf(stderr, "CUDA error at %s: %s\n", msg, cudaGetErrorString(err));
        fflush(stderr);
    }
}

extern "C" {

// Full multi-wave D=4 GPU run inside one C call (zero Python chunk overhead!)
void colab_run_d4_gpu(
    float* h_X,       // (B, K, 4) in/out -> best_X on output
    float* h_BestMu,  // (B,) out
    const float* h_Rot, // (M_rot, 4) if mode==2, (M_rot, 16) if mode==3
    int B, int K, int mode, int M_rot,
    int n_waves, int chunk_steps
) {
    size_t xbytes = (size_t)B * K * 4 * sizeof(float);
    size_t rot_floats = (mode == 2) ? ((size_t)M_rot * 4) : ((mode == 3) ? ((size_t)M_rot * 16) : 4);
    int smem_bytes = (K * 4 + (int)rot_floats + 16) * (int)sizeof(float);
    if (smem_bytes > 48 * 1024) {
        cudaFuncSetAttribute(tammes_blackwell_step, cudaFuncAttributeMaxDynamicSharedMemorySize, smem_bytes);
    }

    float *d_X=nullptr, *d_V=nullptr, *d_BestX=nullptr, *d_BestMu=nullptr, *d_State=nullptr, *d_Rot=nullptr;
    chk(cudaMalloc(&d_X, xbytes), "malloc X");
    chk(cudaMalloc(&d_V, xbytes), "malloc V");
    chk(cudaMalloc(&d_BestX, xbytes), "malloc BestX");
    chk(cudaMalloc(&d_BestMu, B * sizeof(float)), "malloc BestMu");
    chk(cudaMalloc(&d_State, B * 4 * sizeof(float)), "malloc State");
    chk(cudaMalloc(&d_Rot, rot_floats * sizeof(float)), "malloc Rot");

    float* h_State = (float*)malloc(B * 4 * sizeof(float));
    for (int b = 0; b < B; ++b) {
        h_State[4*b+0] = 0.06f; h_State[4*b+1] = 0.25f; h_State[4*b+2] = 0.0f; h_State[4*b+3] = 0.01f;
        h_BestMu[b] = 2.0f;
    }

    chk(cudaMemcpy(d_X, h_X, xbytes, cudaMemcpyHostToDevice), "htod X");
    chk(cudaMemset(d_V, 0, xbytes), "zero V");
    chk(cudaMemcpy(d_BestX, h_X, xbytes, cudaMemcpyHostToDevice), "htod BestX");
    chk(cudaMemcpy(d_BestMu, h_BestMu, B * sizeof(float), cudaMemcpyHostToDevice), "htod BestMu");
    chk(cudaMemcpy(d_State, h_State, B * 4 * sizeof(float), cudaMemcpyHostToDevice), "htod State");
    if (mode == 2 || mode == 3) {
        chk(cudaMemcpy(d_Rot, h_Rot, rot_floats * sizeof(float), cudaMemcpyHostToDevice), "htod Rot");
    }

    int threads = (K >= 128) ? 256 : ((K >= 64) ? 128 : 64);

    // Phase A: Initial smooth LSE
    tammes_blackwell_step<<<B, threads, smem_bytes>>>(d_X, d_V, d_BestX, d_BestMu, d_State, d_Rot, B, K, mode, M_rot, 0, 6.0f, chunk_steps);
    tammes_blackwell_step<<<B, threads, smem_bytes>>>(d_X, d_V, d_BestX, d_BestMu, d_State, d_Rot, B, K, mode, M_rot, 0, 14.0f, chunk_steps);
    cudaDeviceSynchronize();
    cudaMemcpy(h_BestMu, d_BestMu, B * sizeof(float), cudaMemcpyDeviceToHost);

    // Estimate 15th percentile gap
    float mu_min = 1.0f;
    for (int b = 0; b < B; ++b) if (h_BestMu[b] < mu_min) mu_min = h_BestMu[b];
    float gap = fmaxf(1e-3f, 1.0f - fminf(0.999f, mu_min));

    const float mults[5] = {8.0f, 22.0f, 65.0f, 190.0f, 520.0f};
    for (int m = 0; m < 5; ++m) {
        float beta = fminf(4500.0f, mults[m] / gap);
        tammes_blackwell_step<<<B, threads, smem_bytes>>>(d_X, d_V, d_BestX, d_BestMu, d_State, d_Rot, B, K, mode, M_rot, 0, beta, chunk_steps);
        tammes_blackwell_step<<<B, threads, smem_bytes>>>(d_X, d_V, d_BestX, d_BestMu, d_State, d_Rot, B, K, mode, M_rot, 0, beta, chunk_steps);
    }

    // Phase B: Tight Hertzian minimax bisection from BestX
    cudaMemcpy(d_X, d_BestX, xbytes, cudaMemcpyDeviceToDevice);
    cudaMemset(d_V, 0, xbytes);
    for (int b = 0; b < B; ++b) {
        h_State[4*b+0] = 0.06f; h_State[4*b+1] = 0.22f; h_State[4*b+2] = 0.0f; h_State[4*b+3] = 0.012f * gap;
    }
    cudaMemcpy(d_State, h_State, B * 4 * sizeof(float), cudaMemcpyHostToDevice);
    for (int c = 0; c < 3; ++c) {
        tammes_blackwell_step<<<B, threads, smem_bytes>>>(d_X, d_V, d_BestX, d_BestMu, d_State, d_Rot, B, K, mode, M_rot, 1, 0.0f, chunk_steps);
    }

    cudaDeviceSynchronize();
    chk(cudaMemcpy(h_X, d_BestX, xbytes, cudaMemcpyDeviceToHost), "dtoh BestX");
    chk(cudaMemcpy(h_BestMu, d_BestMu, B * sizeof(float), cudaMemcpyDeviceToHost), "dtoh BestMu");

    free(h_State);
    cudaFree(d_X); cudaFree(d_V); cudaFree(d_BestX); cudaFree(d_BestMu); cudaFree(d_State); cudaFree(d_Rot);
}

// Full single-wave D=3 chiral S^2 GPU run WITH EXACT FIXED ORBITS!
void colab_run_s2_sym_gpu(
    float* h_Rep,           // (B, K, 3) in/out -> best_Rep on output
    float* h_BestMu,        // (B,) out
    const float* h_G,       // (G_len, 9)
    const int* h_prov_rep,  // (N,)
    const int* h_prov_g,    // (N,)
    const int* h_first_pt,  // (K,)
    int B, int K, int n_fixed, int N, int G_len,
    int is_seeded, int chunk_steps
) {
    size_t rbytes = (size_t)B * K * 3 * sizeof(float);
    int smem_bytes = (3 * K + 3 * N + 9 * G_len + 16) * (int)sizeof(float);
    if (smem_bytes > 48 * 1024) {
        cudaFuncSetAttribute(tammes_s2_sym_step, cudaFuncAttributeMaxDynamicSharedMemorySize, smem_bytes);
    }

    float *d_Rep=nullptr, *d_V=nullptr, *d_BestRep=nullptr, *d_BestMu=nullptr, *d_State=nullptr, *d_G=nullptr;
    int *d_pr=nullptr, *d_pg=nullptr, *d_fp=nullptr;
    chk(cudaMalloc(&d_Rep, rbytes), "malloc Rep");
    chk(cudaMalloc(&d_V, rbytes), "malloc V");
    chk(cudaMalloc(&d_BestRep, rbytes), "malloc BestRep");
    chk(cudaMalloc(&d_BestMu, B * sizeof(float)), "malloc BestMu");
    chk(cudaMalloc(&d_State, B * 4 * sizeof(float)), "malloc State");
    chk(cudaMalloc(&d_G, G_len * 9 * sizeof(float)), "malloc G");
    chk(cudaMalloc(&d_pr, N * sizeof(int)), "malloc pr");
    chk(cudaMalloc(&d_pg, N * sizeof(int)), "malloc pg");
    chk(cudaMalloc(&d_fp, K * sizeof(int)), "malloc fp");

    float* h_State = (float*)malloc(B * 4 * sizeof(float));
    for (int b = 0; b < B; ++b) {
        h_State[4*b+0] = 0.05f; h_State[4*b+1] = 0.25f; h_State[4*b+2] = 0.0f; h_State[4*b+3] = 0.002f;
        h_BestMu[b] = 2.0f;
    }

    chk(cudaMemcpy(d_Rep, h_Rep, rbytes, cudaMemcpyHostToDevice), "htod Rep");
    chk(cudaMemset(d_V, 0, rbytes), "zero V");
    chk(cudaMemcpy(d_BestRep, h_Rep, rbytes, cudaMemcpyHostToDevice), "htod BestRep");
    chk(cudaMemcpy(d_BestMu, h_BestMu, B * sizeof(float), cudaMemcpyHostToDevice), "htod BestMu");
    chk(cudaMemcpy(d_State, h_State, B * 4 * sizeof(float), cudaMemcpyHostToDevice), "htod State");
    chk(cudaMemcpy(d_G, h_G, G_len * 9 * sizeof(float), cudaMemcpyHostToDevice), "htod G");
    chk(cudaMemcpy(d_pr, h_prov_rep, N * sizeof(int), cudaMemcpyHostToDevice), "htod pr");
    chk(cudaMemcpy(d_pg, h_prov_g, N * sizeof(int), cudaMemcpyHostToDevice), "htod pg");
    chk(cudaMemcpy(d_fp, h_first_pt, K * sizeof(int), cudaMemcpyHostToDevice), "htod fp");

    int threads = (K >= 128) ? 256 : ((K >= 64) ? 128 : 64);
    float gap_est = 6.95f / (float)N;

    if (!is_seeded) {
        tammes_s2_sym_step<<<B, threads, smem_bytes>>>(d_Rep, d_V, d_BestRep, d_BestMu, d_State, d_G, d_pr, d_pg, d_fp, B, K, n_fixed, N, G_len, 0, 2.0f / gap_est, chunk_steps);
        tammes_s2_sym_step<<<B, threads, smem_bytes>>>(d_Rep, d_V, d_BestRep, d_BestMu, d_State, d_G, d_pr, d_pg, d_fp, B, K, n_fixed, N, G_len, 0, 6.0f / gap_est, chunk_steps);
    }
    const float mults[4] = {16.0f, 50.0f, 160.0f, 500.0f};
    for (int m = 0; m < 4; ++m) {
        float beta = fminf(120000.0f, mults[m] / gap_est);
        tammes_s2_sym_step<<<B, threads, smem_bytes>>>(d_Rep, d_V, d_BestRep, d_BestMu, d_State, d_G, d_pr, d_pg, d_fp, B, K, n_fixed, N, G_len, 0, beta, chunk_steps);
        tammes_s2_sym_step<<<B, threads, smem_bytes>>>(d_Rep, d_V, d_BestRep, d_BestMu, d_State, d_G, d_pr, d_pg, d_fp, B, K, n_fixed, N, G_len, 0, beta, chunk_steps);
    }

    // Tight Hertzian Minimax Bisection from BestRep
    cudaMemcpy(d_Rep, d_BestRep, rbytes, cudaMemcpyDeviceToDevice);
    cudaMemset(d_V, 0, rbytes);
    for (int b = 0; b < B; ++b) {
        h_State[4*b+0] = 0.04f; h_State[4*b+1] = 0.22f; h_State[4*b+2] = 0.0f; h_State[4*b+3] = 0.008f * gap_est;
    }
    cudaMemcpy(d_State, h_State, B * 4 * sizeof(float), cudaMemcpyHostToDevice);
    for (int c = 0; c < 3; ++c) {
        tammes_s2_sym_step<<<B, threads, smem_bytes>>>(d_Rep, d_V, d_BestRep, d_BestMu, d_State, d_G, d_pr, d_pg, d_fp, B, K, n_fixed, N, G_len, 1, 0.0f, chunk_steps);
    }

    cudaDeviceSynchronize();
    chk(cudaMemcpy(h_Rep, d_BestRep, rbytes, cudaMemcpyDeviceToHost), "dtoh BestRep");
    chk(cudaMemcpy(h_BestMu, d_BestMu, B * sizeof(float), cudaMemcpyDeviceToHost), "dtoh BestMu");

    free(h_State);
    cudaFree(d_Rep); cudaFree(d_V); cudaFree(d_BestRep); cudaFree(d_BestMu); cudaFree(d_State);
    cudaFree(d_G); cudaFree(d_pr); cudaFree(d_pg); cudaFree(d_fp);
}

} // extern "C"
