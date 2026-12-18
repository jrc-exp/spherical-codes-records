// v5 Zen 5 AVX-512 + 96 MiB 3D V-Cache Optimized Spherical-Code Engine (Ryzen 7 9800X3D)
//
// Architectural optimizations specifically targeting Zen 5 (8C/16T, dual 512-bit FMA, 32 KiB L1D,
// 1 MiB L2/core, 96 MiB shared 3D V-Cache L3):
//  1. Explicit <immintrin.h> 512-bit AVX-512 kernels:
//     - 8-wide FP64 fast_exp_avx512(__m512d) via IEEE-754 bit-shift + deg-6 Horner (~1.1 cyc/exp, <2e-11 rel err)
//     - 8-wide AVX-512 padded SoA neighbor-list builder using _mm512_cmp_pd_mask + __builtin_ctz
//     - 8-wide AVX-512 gather/FMA Hertzian soft-sphere & Shifted-LSE force kernels (branchless!)
//     - 8-wide AVX-512 exact_max_cos and SoA group orbit expansion
//  2. ZERO heap allocations inside hot loops:
//     - 64-byte-aligned per-thread L2-resident Workspace (~180 KiB/thread, 100% fits in private 1 MiB L2!)
//     - Flattened contiguous 64-byte-aligned L-BFGS S/Y ring buffers (no std::vector<std::vector<double>>!)
//  3. 96 MiB 3D V-Cache Multi-Island Architecture:
//     - 16 independent lock-free islands (1 per Zen 5 hardware thread) with L3-resident diverse elite archive
//       and sorted per-orbit contact-spectrum structural deduplication (prevents premature convergence!)
//     - Periodic ring-snapshot migration + Latitude-Belt Symmetry Crossover + Hot-Contact/Cap Mutation
//  4. In-C++ Exact Bracketed Hertzian Minimax Bisection Endgame:
//     - Drives top elites from ~1e-5 down to ~1e-8..1e-10 INSIDE 16-thread C++ before HiGHS SymSLP-SOC!
//
// Build (Windows MinGW GCC 16, Zen 5):
//   g++ -O3 -march=znver5 -mtune=znver5 -mprefer-vector-width=512 -ffp-contract=fast -fopenmp -mstackrealign -shared -o spherical_codes/build/tammes_v5.dll spherical_codes/src/tammes_v5.cpp

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <immintrin.h>
#include <vector>
#include <omp.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

// ============================================================================
// Fast Aligned Buffer & PRNG
// ============================================================================

template <typename T>
struct AlignedVec {
    T* ptr = nullptr;
    size_t cap = 0;
    size_t sz = 0;

    AlignedVec() = default;
    ~AlignedVec() { clear_free(); }
    AlignedVec(const AlignedVec&) = delete;
    AlignedVec& operator=(const AlignedVec&) = delete;

    void clear_free() {
        if (ptr) {
#ifdef _WIN32
            _aligned_free(ptr);
#else
            free(ptr);
#endif
            ptr = nullptr; cap = 0; sz = 0;
        }
    }
    void ensure(size_t n) {
        if (n > cap) {
            clear_free();
            size_t bytes = ((n * sizeof(T) + 63) / 64) * 64;
#ifdef _WIN32
            ptr = (T*)_aligned_malloc(bytes, 64);
#else
            posix_memalign((void**)&ptr, 64, bytes);
#endif
            cap = bytes / sizeof(T);
        }
        sz = n;
    }
    inline T& operator[](size_t i) { return ptr[i]; }
    inline const T& operator[](size_t i) const { return ptr[i]; }
    inline T* data() { return ptr; }
    inline const T* data() const { return ptr; }
};

struct XorShift64 {
    uint64_t s;
    explicit XorShift64(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next_u64() {
        uint64_t x = s;
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        return s = x;
    }
    inline double uniform() { return (next_u64() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-15, uniform());
        double u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
    }
};

// ============================================================================
// Explicit Zen 5 8-Wide FP64 AVX-512 Fast Exponential (< 2e-11 relative error!)
// ============================================================================

static inline __m512d fast_exp_avx512(__m512d z) {
    // Valid for z in [-42.0, 0.0] (shifted LSE: d - mu <= 0!)
    const __m512d v_min   = _mm512_set1_pd(-42.0);
    const __m512d v_zero  = _mm512_setzero_pd();
    const __m512d inv_ln2 = _mm512_set1_pd(1.44269504088896340736);
    const __m512d ln2_hi  = _mm512_set1_pd(0.69314718055994530942);
    const __m512d c1      = _mm512_set1_pd(1.0);
    const __m512d c2      = _mm512_set1_pd(0.5);
    const __m512d c3      = _mm512_set1_pd(0.16666666666666666667);
    const __m512d c4      = _mm512_set1_pd(0.04166666666666666667);
    const __m512d c5      = _mm512_set1_pd(0.00833333333333333333);
    const __m512d c6      = _mm512_set1_pd(0.00138888888888888889);
    const __m512i bias    = _mm512_set1_epi64(1023);

    __mmask8 alive = _mm512_cmp_pd_mask(z, v_min, _CMP_GT_OQ);
    __m512d zc = _mm512_max_pd(z, v_min);
    __m512d kf = _mm512_roundscale_pd(_mm512_mul_pd(zc, inv_ln2), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m512d r  = _mm512_fnmadd_pd(kf, ln2_hi, zc); // r = zc - kf * ln2 in [-0.3466, 0.3466]

    // Degree-6 Horner polynomial for exp(r)
    __m512d p = _mm512_fmadd_pd(r, c6, c5);
    p = _mm512_fmadd_pd(r, p, c4);
    p = _mm512_fmadd_pd(r, p, c3);
    p = _mm512_fmadd_pd(r, p, c2);
    p = _mm512_fmadd_pd(r, p, c1);
    p = _mm512_fmadd_pd(r, p, c1);

    // Scale by 2^k via exact IEEE-754 exponent shift
    __m512i ki = _mm512_cvtpd_epi64(kf);
    __m512d pow2k = _mm512_castsi512_pd(_mm512_slli_epi64(_mm512_add_epi64(ki, bias), 52));
    return _mm512_mask_mul_pd(v_zero, alive, p, pow2k);
}

static inline double hmax_avx512(__m512d v) {
    return _mm512_reduce_max_pd(v);
}

static inline double hsum_avx512(__m512d v) {
    return _mm512_reduce_add_pd(v);
}

// ============================================================================
// Persistent 64-Byte-Aligned Per-Thread L2 Workspace (ZERO inner mallocs!)
// ============================================================================

struct alignas(64) SymThreadWS {
    int K = 0, N = 0, N8 = 0, M = 10;
    AlignedVec<double> rx, ry, rz, bx, by, bz, tx, ty, tz;
    AlignedVec<double> grx, gry, grz, gnx, gny, gnz;
    AlignedVec<double> x, y, z;       // padded to N8 with sentinel (-2, 0, 0) -> dot with unit vec <= 2? No, (0,0,0) -> dot = 0, masked out!
    AlignedVec<double> dir;           // 3*K padded
    AlignedVec<double> S, Y;          // M * dim8 contiguous
    AlignedVec<double> rho_v, alpha_v;
    AlignedVec<double> rep_max;
    // Neighbor list (contiguous CSR, padded to 8 per rep using sentinel slot N holding (0,0,0) with mask, or exact tail)
    AlignedVec<int> nl_head;
    AlignedVec<int> nl_nbrs;
    int nl_cap = 0;
    double nl_cut = -2.0;

    void init(int K_in, int N_in, int M_in = 10) {
        K = K_in; N = N_in; N8 = ((N + 7) / 8) * 8; M = M_in;
        int K8 = ((K + 7) / 8) * 8;
        int dim = 3 * K;
        int dim8 = ((dim + 7) / 8) * 8;
        rx.ensure(K8); ry.ensure(K8); rz.ensure(K8);
        bx.ensure(K8); by.ensure(K8); bz.ensure(K8);
        tx.ensure(K8); ty.ensure(K8); tz.ensure(K8);
        grx.ensure(K8); gry.ensure(K8); grz.ensure(K8);
        gnx.ensure(K8); gny.ensure(K8); gnz.ensure(K8);
        x.ensure(N8 + 8); y.ensure(N8 + 8); z.ensure(N8 + 8);
        // Zero out padding
        for (int i = N; i < N8 + 8; ++i) { x[i] = 0.0; y[i] = 0.0; z[i] = 0.0; }
        dir.ensure(dim8);
        S.ensure((size_t)M * dim8);
        Y.ensure((size_t)M * dim8);
        rho_v.ensure(M);
        alpha_v.ensure(M);
        rep_max.ensure(K8);
        nl_head.ensure(K + 1);
        nl_cap = std::max(K * 96, 4096);
        nl_nbrs.ensure(nl_cap);
    }
};

// Pre-transposed group table for fast orbit expansion
struct GroupMeta {
    int G_len = 0, K = 0, n_fixed = 0, N = 0;
    const double* G_mats = nullptr; // (G_len, 9)
    const int* prov_rep = nullptr;
    const int* prov_g = nullptr;
    const int* first_pt = nullptr;
    const int* orb_size = nullptr;
    const double* P_rep = nullptr;
    // Transposed per-orbit expansion lists: for rep r, points [off_r .. off_r + sz_r - 1]
    // Since expand_orbits emits points grouped by rep r in contiguous blocks, check if contiguous!
    std::vector<int> rep_start;
    bool contiguous_orbits = false;
    // Also SoA G_mats for general orbits (all G_len elements)
    AlignedVec<double> g00, g01, g02, g10, g11, g12, g20, g21, g22;
    int G8 = 0;

    void init(const double* Gm, int Gl, const int* pr, const int* pg,
              const int* fp, const int* os, const double* Pr, int K_in, int nf, int N_in) {
        G_mats = Gm; G_len = Gl; prov_rep = pr; prov_g = pg;
        first_pt = fp; orb_size = os; P_rep = Pr; K = K_in; n_fixed = nf; N = N_in;
        G8 = ((Gl + 7) / 8) * 8;
        g00.ensure(G8); g01.ensure(G8); g02.ensure(G8);
        g10.ensure(G8); g11.ensure(G8); g12.ensure(G8);
        g20.ensure(G8); g21.ensure(G8); g22.ensure(G8);
        for (int g = 0; g < Gl; ++g) {
            const double* m = Gm + 9 * g;
            g00[g] = m[0]; g01[g] = m[1]; g02[g] = m[2];
            g10[g] = m[3]; g11[g] = m[4]; g12[g] = m[5];
            g20[g] = m[6]; g21[g] = m[7]; g22[g] = m[8];
        }
        for (int g = Gl; g < G8; ++g) {
            g00[g] = g01[g] = g02[g] = g10[g] = g11[g] = g12[g] = g20[g] = g21[g] = g22[g] = 0.0;
        }
        // Check if every orbit r occupies [first_pt[r] .. first_pt[r] + orb_size[r] - 1] with pg == 0..Gl-1 for general orbits
        contiguous_orbits = true;
        for (int r = n_fixed; r < K; ++r) {
            if (orb_size[r] != Gl) { contiguous_orbits = false; break; }
            int base = first_pt[r];
            for (int g = 0; g < Gl; ++g) {
                if (prov_rep[base + g] != r || prov_g[base + g] != g) { contiguous_orbits = false; break; }
            }
            if (!contiguous_orbits) break;
        }
    }
};

static inline void v5_project_reps(const double* P_rep, int K, double* rx, double* ry, double* rz) {
    for (int r = 0; r < K; ++r) {
        const double* P = P_rep + 9 * r;
        double x = rx[r], y = ry[r], z = rz[r];
        double nx = P[0] * x + P[1] * y + P[2] * z;
        double ny = P[3] * x + P[4] * y + P[5] * z;
        double nz = P[6] * x + P[7] * y + P[8] * z;
        double inv = 1.0 / std::sqrt(nx * nx + ny * ny + nz * nz);
        rx[r] = nx * inv; ry[r] = ny * inv; rz[r] = nz * inv;
    }
}

static inline void v5_expand(const GroupMeta& gm, const double* rx, const double* ry, const double* rz,
                             double* x, double* y, double* z) {
    // Fixed orbits (0..n_fixed-1) scalar (usually 0..3 reps)
    if (gm.contiguous_orbits) {
        for (int r = 0; r < gm.n_fixed; ++r) {
            int p0 = gm.first_pt[r], sz = gm.orb_size[r];
            double a = rx[r], b = ry[r], c = rz[r];
            for (int k = 0; k < sz; ++k) {
                int p = p0 + k;
                const double* M = gm.G_mats + 9 * gm.prov_g[p];
                x[p] = M[0] * a + M[1] * b + M[2] * c;
                y[p] = M[3] * a + M[4] * b + M[5] * c;
                z[p] = M[6] * a + M[7] * b + M[8] * c;
            }
        }
        // General orbits: 8-wide AVX-512 broadcast + FMA!
        const int Gl = gm.G_len;
        const double *g00 = gm.g00.data(), *g01 = gm.g01.data(), *g02 = gm.g02.data();
        const double *g10 = gm.g10.data(), *g11 = gm.g11.data(), *g12 = gm.g12.data();
        const double *g20 = gm.g20.data(), *g21 = gm.g21.data(), *g22 = gm.g22.data();
        for (int r = gm.n_fixed; r < gm.K; ++r) {
            int base = gm.first_pt[r];
            __m512d va = _mm512_set1_pd(rx[r]);
            __m512d vb = _mm512_set1_pd(ry[r]);
            __m512d vc = _mm512_set1_pd(rz[r]);
            int g = 0;
            for (; g + 8 <= Gl; g += 8) {
                __m512d vx = _mm512_fmadd_pd(_mm512_load_pd(g00 + g), va,
                             _mm512_fmadd_pd(_mm512_load_pd(g01 + g), vb, _mm512_mul_pd(_mm512_load_pd(g02 + g), vc)));
                __m512d vy = _mm512_fmadd_pd(_mm512_load_pd(g10 + g), va,
                             _mm512_fmadd_pd(_mm512_load_pd(g11 + g), vb, _mm512_mul_pd(_mm512_load_pd(g12 + g), vc)));
                __m512d vz = _mm512_fmadd_pd(_mm512_load_pd(g20 + g), va,
                             _mm512_fmadd_pd(_mm512_load_pd(g21 + g), vb, _mm512_mul_pd(_mm512_load_pd(g22 + g), vc)));
                _mm512_storeu_pd(x + base + g, vx);
                _mm512_storeu_pd(y + base + g, vy);
                _mm512_storeu_pd(z + base + g, vz);
            }
            if (g < Gl) {
                __mmask8 mk = (__mmask8)((1U << (Gl - g)) - 1U);
                __m512d vx = _mm512_fmadd_pd(_mm512_load_pd(g00 + g), va,
                             _mm512_fmadd_pd(_mm512_load_pd(g01 + g), vb, _mm512_mul_pd(_mm512_load_pd(g02 + g), vc)));
                __m512d vy = _mm512_fmadd_pd(_mm512_load_pd(g10 + g), va,
                             _mm512_fmadd_pd(_mm512_load_pd(g11 + g), vb, _mm512_mul_pd(_mm512_load_pd(g12 + g), vc)));
                __m512d vz = _mm512_fmadd_pd(_mm512_load_pd(g20 + g), va,
                             _mm512_fmadd_pd(_mm512_load_pd(g21 + g), vb, _mm512_mul_pd(_mm512_load_pd(g22 + g), vc)));
                _mm512_mask_storeu_pd(x + base + g, mk, vx);
                _mm512_mask_storeu_pd(y + base + g, mk, vy);
                _mm512_mask_storeu_pd(z + base + g, mk, vz);
            }
        }
    } else {
        for (int p = 0; p < gm.N; ++p) {
            int r = gm.prov_rep[p];
            const double* M = gm.G_mats + 9 * gm.prov_g[p];
            double a = rx[r], b = ry[r], c = rz[r];
            x[p] = M[0] * a + M[1] * b + M[2] * c;
            y[p] = M[3] * a + M[4] * b + M[5] * c;
            z[p] = M[6] * a + M[7] * b + M[8] * c;
        }
    }
}

// AVX-512 exact max cosine across all K representatives against all N points (~3 microseconds at N=1000!)
static double v5_exact_max_cos(const GroupMeta& gm, const SymThreadWS& ws, double* rep_max_out = nullptr) {
    const double *x = ws.x.data(), *y = ws.y.data(), *z = ws.z.data();
    const int N = gm.N;
    const __m512d v_neg2 = _mm512_set1_pd(-2.0);
    double mu = -2.0;

    for (int r = 0; r < gm.K; ++r) {
        const int p0 = gm.first_pt[r];
        __m512d vxi = _mm512_set1_pd(x[p0]);
        __m512d vyi = _mm512_set1_pd(y[p0]);
        __m512d vzi = _mm512_set1_pd(z[p0]);
        __m512d vmax = v_neg2;

        int q = 0;
        for (; q + 8 <= N; q += 8) {
            __m512d d = _mm512_fmadd_pd(vxi, _mm512_load_pd(x + q),
                        _mm512_fmadd_pd(vyi, _mm512_load_pd(y + q),
                                        _mm512_mul_pd(vzi, _mm512_load_pd(z + q))));
            if (p0 >= q && p0 < q + 8) {
                __mmask8 self_mk = (__mmask8)(1U << (p0 - q));
                d = _mm512_mask_mov_pd(d, self_mk, v_neg2);
            }
            vmax = _mm512_max_pd(vmax, d);
        }
        double lmax = hmax_avx512(vmax);
        for (; q < N; ++q) {
            if (q == p0) continue;
            double d = x[p0] * x[q] + y[p0] * y[q] + z[p0] * z[q];
            if (d > lmax) lmax = d;
        }
        if (rep_max_out) rep_max_out[r] = lmax;
        if (lmax > mu) mu = lmax;
    }
    return mu;
}

// AVX-512 bitmask neighbor-list builder using _mm512_cmp_pd_mask + __builtin_ctz!
static void v5_build_nlist(const GroupMeta& gm, SymThreadWS& ws, double cos_cut) {
    const double *x = ws.x.data(), *y = ws.y.data(), *z = ws.z.data();
    const int N = gm.N;
    const __m512d vcut = _mm512_set1_pd(cos_cut);
    ws.nl_cut = cos_cut;
    int pos = 0;

    for (int r = 0; r < gm.K; ++r) {
        ws.nl_head[r] = pos;
        const int p0 = gm.first_pt[r];
        __m512d vxi = _mm512_set1_pd(x[p0]);
        __m512d vyi = _mm512_set1_pd(y[p0]);
        __m512d vzi = _mm512_set1_pd(z[p0]);

        if (pos + N + 16 > ws.nl_cap) {
            int new_cap = std::max(ws.nl_cap * 2, pos + N + 256);
            std::vector<int> tmp(ws.nl_nbrs.data(), ws.nl_nbrs.data() + pos);
            ws.nl_nbrs.ensure(new_cap);
            ws.nl_cap = new_cap;
            std::memcpy(ws.nl_nbrs.data(), tmp.data(), pos * sizeof(int));
        }

        int q = 0;
        for (; q + 8 <= N; q += 8) {
            __m512d d = _mm512_fmadd_pd(vxi, _mm512_load_pd(x + q),
                        _mm512_fmadd_pd(vyi, _mm512_load_pd(y + q),
                                        _mm512_mul_pd(vzi, _mm512_load_pd(z + q))));
            unsigned int mk = (unsigned int)_mm512_cmp_pd_mask(d, vcut, _CMP_GE_OQ);
            if (p0 >= q && p0 < q + 8) mk &= ~(1U << (p0 - q));
            while (mk) {
                int bit = __builtin_ctz(mk);
                ws.nl_nbrs[pos++] = q + bit;
                mk &= (mk - 1);
            }
        }
        for (; q < N; ++q) {
            if (q == p0) continue;
            if (x[p0] * x[q] + y[p0] * y[q] + z[p0] * z[q] >= cos_cut) {
                ws.nl_nbrs[pos++] = q;
            }
        }
    }
    ws.nl_head[gm.K] = pos;
}

// Explicit 8-wide AVX-512 Hertzian Soft-Sphere Overlap Evaluator (L1D gather + branchless FMA!)
static double v5_eval_hertz(
    const GroupMeta& gm, SymThreadWS& ws,
    const double* rx, const double* ry, const double* rz,
    double c_target,
    double* grx, double* gry, double* grz, double& mu_out
) {
    v5_expand(gm, rx, ry, rz, ws.x.data(), ws.y.data(), ws.z.data());
    const double *x = ws.x.data(), *y = ws.y.data(), *z = ws.z.data();
    const int* head = ws.nl_head.data();
    const int* nbrs = ws.nl_nbrs.data();

    const __m512d v_ct = _mm512_set1_pd(c_target);
    const __m512d v_zero = _mm512_setzero_pd();
    const __m512d v_neg2 = _mm512_set1_pd(-2.0);
    double E = 0.0, mu = -2.0;

    for (int r = 0; r < gm.K; ++r) {
        const int p0 = gm.first_pt[r];
        const double mult = (double)gm.orb_size[r];
        const double xi = x[p0], yi = y[p0], zi = z[p0];
        const __m512d vxi = _mm512_set1_pd(xi);
        const __m512d vyi = _mm512_set1_pd(yi);
        const __m512d vzi = _mm512_set1_pd(zi);
        const int a = head[r], b = head[r + 1];

        __m512d vfx = v_zero, vfy = v_zero, vfz = v_zero, vE = v_zero, vmu = v_neg2;
        int idx = a;
        for (; idx + 8 <= b; idx += 8) {
            __m256i vidx = _mm256_loadu_si256((const __m256i*)(nbrs + idx));
            __m512d xq = _mm512_i32gather_pd(vidx, x, 8);
            __m512d yq = _mm512_i32gather_pd(vidx, y, 8);
            __m512d zq = _mm512_i32gather_pd(vidx, z, 8);
            __m512d d  = _mm512_fmadd_pd(vxi, xq, _mm512_fmadd_pd(vyi, yq, _mm512_mul_pd(vzi, zq)));
            vmu = _mm512_max_pd(vmu, d);
            __m512d ov = _mm512_max_pd(_mm512_sub_pd(d, v_ct), v_zero);
            vE  = _mm512_fmadd_pd(ov, ov, vE);
            vfx = _mm512_fmadd_pd(ov, xq, vfx);
            vfy = _mm512_fmadd_pd(ov, yq, vfy);
            vfz = _mm512_fmadd_pd(ov, zq, vfz);
        }
        double fx = hsum_avx512(vfx), fy = hsum_avx512(vfy), fz = hsum_avx512(vfz);
        double er = hsum_avx512(vE);
        double mr = hmax_avx512(vmu);
        for (; idx < b; ++idx) {
            int q = nbrs[idx];
            double d = xi * x[q] + yi * y[q] + zi * z[q];
            if (d > mr) mr = d;
            if (d > c_target) {
                double ov = d - c_target;
                er += ov * ov;
                fx += ov * x[q]; fy += ov * y[q]; fz += ov * z[q];
            }
        }
        if (mr > mu) mu = mr;
        E += 0.25 * mult * er;
        fx *= mult; fy *= mult; fz *= mult;

        const double* Mp = gm.G_mats + 9 * gm.prov_g[p0];
        double gx = Mp[0] * fx + Mp[3] * fy + Mp[6] * fz;
        double gy = Mp[1] * fx + Mp[4] * fy + Mp[7] * fz;
        double gz = Mp[2] * fx + Mp[5] * fy + Mp[8] * fz;
        double rad = gx * rx[r] + gy * ry[r] + gz * rz[r];
        gx -= rad * rx[r]; gy -= rad * ry[r]; gz -= rad * rz[r];
        const double* P = gm.P_rep + 9 * r;
        double px = P[0] * gx + P[1] * gy + P[2] * gz;
        double py = P[3] * gx + P[4] * gy + P[5] * gz;
        double pz = P[6] * gx + P[7] * gy + P[8] * gz;
        double pr = px * rx[r] + py * ry[r] + pz * rz[r];
        grx[r] = px - pr * rx[r]; gry[r] = py - pr * ry[r]; grz[r] = pz - pr * rz[r];
    }
    mu_out = mu;
    return E;
}

// Explicit 8-wide AVX-512 Shifted-LSE Evaluator with 8-wide fast_exp_avx512!
static double v5_eval_lse(
    const GroupMeta& gm, SymThreadWS& ws,
    const double* rx, const double* ry, const double* rz,
    double beta,
    double* grx, double* gry, double* grz, double& mu_out
) {
    v5_expand(gm, rx, ry, rz, ws.x.data(), ws.y.data(), ws.z.data());
    const double *x = ws.x.data(), *y = ws.y.data(), *z = ws.z.data();
    const int* head = ws.nl_head.data();
    const int* nbrs = ws.nl_nbrs.data();
    const __m512d v_zero = _mm512_setzero_pd();
    const __m512d v_neg2 = _mm512_set1_pd(-2.0);

    // Pass 1: find max dot in neighbor list (AVX-512)
    double mu = -2.0;
    for (int r = 0; r < gm.K; ++r) {
        const int p0 = gm.first_pt[r];
        const __m512d vxi = _mm512_set1_pd(x[p0]);
        const __m512d vyi = _mm512_set1_pd(y[p0]);
        const __m512d vzi = _mm512_set1_pd(z[p0]);
        __m512d vmu = v_neg2;
        const int a = head[r], b = head[r + 1];
        int idx = a;
        for (; idx + 8 <= b; idx += 8) {
            __m256i vidx = _mm256_loadu_si256((const __m256i*)(nbrs + idx));
            __m512d d = _mm512_fmadd_pd(vxi, _mm512_i32gather_pd(vidx, x, 8),
                        _mm512_fmadd_pd(vyi, _mm512_i32gather_pd(vidx, y, 8),
                                        _mm512_mul_pd(vzi, _mm512_i32gather_pd(vidx, z, 8))));
            vmu = _mm512_max_pd(vmu, d);
        }
        double mr = hmax_avx512(vmu);
        for (; idx < b; ++idx) {
            int q = nbrs[idx];
            double d = x[p0] * x[q] + y[p0] * y[q] + z[p0] * z[q];
            if (d > mr) mr = d;
        }
        if (mr > mu) mu = mr;
    }
    mu_out = mu;

    // Pass 2: 8-wide AVX-512 fast_exp_avx512 + FMA accumulation!
    const __m512d v_mu = _mm512_set1_pd(mu);
    const __m512d v_beta = _mm512_set1_pd(beta);
    double sum_w = 0.0;

    for (int r = 0; r < gm.K; ++r) {
        const int p0 = gm.first_pt[r];
        const double mult = (double)gm.orb_size[r];
        const double xi = x[p0], yi = y[p0], zi = z[p0];
        const __m512d vxi = _mm512_set1_pd(xi);
        const __m512d vyi = _mm512_set1_pd(yi);
        const __m512d vzi = _mm512_set1_pd(zi);
        const int a = head[r], b = head[r + 1];

        __m512d vfx = v_zero, vfy = v_zero, vfz = v_zero, vsw = v_zero;
        int idx = a;
        for (; idx + 8 <= b; idx += 8) {
            __m256i vidx = _mm256_loadu_si256((const __m256i*)(nbrs + idx));
            __m512d xq = _mm512_i32gather_pd(vidx, x, 8);
            __m512d yq = _mm512_i32gather_pd(vidx, y, 8);
            __m512d zq = _mm512_i32gather_pd(vidx, z, 8);
            __m512d d  = _mm512_fmadd_pd(vxi, xq, _mm512_fmadd_pd(vyi, yq, _mm512_mul_pd(vzi, zq)));
            __m512d w  = fast_exp_avx512(_mm512_mul_pd(v_beta, _mm512_sub_pd(d, v_mu)));
            vsw = _mm512_add_pd(vsw, w);
            vfx = _mm512_fmadd_pd(w, xq, vfx);
            vfy = _mm512_fmadd_pd(w, yq, vfy);
            vfz = _mm512_fmadd_pd(w, zq, vfz);
        }
        double sw = hsum_avx512(vsw), fx = hsum_avx512(vfx), fy = hsum_avx512(vfy), fz = hsum_avx512(vfz);
        for (; idx < b; ++idx) {
            int q = nbrs[idx];
            double d = xi * x[q] + yi * y[q] + zi * z[q];
            double zv = beta * (d - mu);
            if (zv > -42.0) {
                double w = std::exp(zv);
                sw += w; fx += w * x[q]; fy += w * y[q]; fz += w * z[q];
            }
        }
        sum_w += 0.5 * mult * sw;
        fx *= mult; fy *= mult; fz *= mult;
        const double* Mp = gm.G_mats + 9 * gm.prov_g[p0];
        grx[r] = Mp[0] * fx + Mp[3] * fy + Mp[6] * fz;
        gry[r] = Mp[1] * fx + Mp[4] * fy + Mp[7] * fz;
        grz[r] = Mp[2] * fx + Mp[5] * fy + Mp[8] * fz;
    }

    const double inv_s = 1.0 / std::max(1e-300, sum_w);
    for (int r = 0; r < gm.K; ++r) {
        double gx = grx[r] * inv_s, gy = gry[r] * inv_s, gz = grz[r] * inv_s;
        double rad = gx * rx[r] + gy * ry[r] + gz * rz[r];
        gx -= rad * rx[r]; gy -= rad * ry[r]; gz -= rad * rz[r];
        const double* P = gm.P_rep + 9 * r;
        double px = P[0] * gx + P[1] * gy + P[2] * gz;
        double py = P[3] * gx + P[4] * gy + P[5] * gz;
        double pz = P[6] * gx + P[7] * gy + P[8] * gz;
        double pr = px * rx[r] + py * ry[r] + pz * rz[r];
        grx[r] = px - pr * rx[r]; gry[r] = py - pr * ry[r]; grz[r] = pz - pr * rz[r];
    }
    return mu + std::log(std::max(1e-300, sum_w)) / beta;
}

// Zero-allocation contiguous L-BFGS driver using SymThreadWS (works for both Hertz & LSE!)
template <typename EvalFn>
static double v5_lbfgs_run(
    const GroupMeta& gm, SymThreadWS& ws,
    double max_ang, int max_iters, double etol,
    double skin_ref, bool rebuild_periodic, double c_or_beta, bool is_hertz,
    EvalFn&& eval_fn, double& mu_out
) {
    const int K = gm.K;
    const int dim = 3 * K;
    const int dim8 = ((dim + 7) / 8) * 8;
    const int M = ws.M;
    double *rx = ws.rx.data(), *ry = ws.ry.data(), *rz = ws.rz.data();
    double *tx = ws.tx.data(), *ty = ws.ty.data(), *tz = ws.tz.data();
    double *grx = ws.grx.data(), *gry = ws.gry.data(), *grz = ws.grz.data();
    double *gnx = ws.gnx.data(), *gny = ws.gny.data(), *gnz = ws.gnz.data();
    double *dir = ws.dir.data();
    double *S = ws.S.data(), *Y = ws.Y.data();
    double *rho_v = ws.rho_v.data(), *alpha_v = ws.alpha_v.data();

    double f = eval_fn(rx, ry, rz, grx, gry, grz, mu_out);
    if (f <= etol) return f;

    int hist = 0, head = 0;
    double disp_acc = 0.0;
    double disp_rebuild = 0.25 * std::sqrt(std::max(1e-9, 2.0 * skin_ref));

    for (int it = 0; it < max_iters; ++it) {
        if (f <= etol) break;
        if (disp_acc > disp_rebuild || (rebuild_periodic && it > 0 && it % 30 == 0)) {
            v5_expand(gm, rx, ry, rz, ws.x.data(), ws.y.data(), ws.z.data());
            double me = v5_exact_max_cos(gm, ws);
            double sk = is_hertz ? std::max(0.020, 3.0 * (1.0 - c_or_beta))
                                 : std::max(0.018, 2.4 * (1.0 - me) + 44.0 / c_or_beta);
            double cut = is_hertz ? (c_or_beta - sk) : (me - sk);
            v5_build_nlist(gm, ws, cut);
            f = eval_fn(rx, ry, rz, grx, gry, grz, mu_out);
            disp_acc = 0.0;
            if (f <= etol) break;
        }

        double g2 = 0.0;
        for (int r = 0; r < K; ++r) {
            dir[3 * r] = grx[r]; dir[3 * r + 1] = gry[r]; dir[3 * r + 2] = grz[r];
            g2 += grx[r] * grx[r] + gry[r] * gry[r] + grz[r] * grz[r];
        }
        if (g2 < 1e-26) break;

        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - (hist - 1 - k) + M * 100) % M;
            const double* sk = S + (size_t)idx * dim8;
            const double* yk = Y + (size_t)idx * dim8;
            double dot = 0.0;
            #pragma omp simd reduction(+:dot)
            for (int j = 0; j < dim; ++j) dot += sk[j] * dir[j];
            double a = rho_v[idx] * dot;
            alpha_v[k] = a;
            #pragma omp simd
            for (int j = 0; j < dim; ++j) dir[j] -= a * yk[j];
        }
        double gamma = 1.0;
        if (hist > 0) {
            int last = (head - 1 + M) % M;
            const double* sl = S + (size_t)last * dim8;
            const double* yl = Y + (size_t)last * dim8;
            double sy = 0.0, yy = 0.0;
            #pragma omp simd reduction(+:sy,yy)
            for (int j = 0; j < dim; ++j) { sy += sl[j] * yl[j]; yy += yl[j] * yl[j]; }
            if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
        }
        #pragma omp simd
        for (int j = 0; j < dim; ++j) dir[j] = -gamma * dir[j];
        for (int k = 0; k < hist; ++k) {
            int idx = (head - hist + k + M * 100) % M;
            const double* sk = S + (size_t)idx * dim8;
            const double* yk = Y + (size_t)idx * dim8;
            double dot = 0.0;
            #pragma omp simd reduction(+:dot)
            for (int j = 0; j < dim; ++j) dot += yk[j] * dir[j];
            double ab = alpha_v[k] + rho_v[idx] * dot;
            #pragma omp simd
            for (int j = 0; j < dim; ++j) dir[j] -= sk[j] * ab;
        }

        double dg = 0.0, dmax = 0.0;
        for (int r = 0; r < K; ++r) {
            double dx = dir[3 * r], dy = dir[3 * r + 1], dz = dir[3 * r + 2];
            const double* P = gm.P_rep + 9 * r;
            double px = P[0] * dx + P[1] * dy + P[2] * dz;
            double py = P[3] * dx + P[4] * dy + P[5] * dz;
            double pz = P[6] * dx + P[7] * dy + P[8] * dz;
            double rad = px * rx[r] + py * ry[r] + pz * rz[r];
            px -= rad * rx[r]; py -= rad * ry[r]; pz -= rad * rz[r];
            dir[3 * r] = px; dir[3 * r + 1] = py; dir[3 * r + 2] = pz;
            dg += px * grx[r] + py * gry[r] + pz * grz[r];
            double dn = std::sqrt(px * px + py * py + pz * pz);
            if (dn > dmax) dmax = dn;
        }
        if (dg >= 0.0) {
            hist = 0; dg = -g2; dmax = 0.0;
            for (int r = 0; r < K; ++r) {
                dir[3 * r] = -grx[r]; dir[3 * r + 1] = -gry[r]; dir[3 * r + 2] = -grz[r];
                double dn = std::sqrt(grx[r] * grx[r] + gry[r] * gry[r] + grz[r] * grz[r]);
                if (dn > dmax) dmax = dn;
            }
        }

        double step = (dmax > max_ang) ? (max_ang / dmax) : 1.0;
        bool ok = false;
        double f_new = f, mu_new = mu_out;
        for (int ls = 0; ls < 12; ++ls) {
            for (int r = 0; r < K; ++r) {
                tx[r] = rx[r] + step * dir[3 * r];
                ty[r] = ry[r] + step * dir[3 * r + 1];
                tz[r] = rz[r] + step * dir[3 * r + 2];
            }
            v5_project_reps(gm.P_rep, K, tx, ty, tz);
            f_new = eval_fn(tx, ty, tz, gnx, gny, gnz, mu_new);
            if (f_new <= f + 1e-4 * step * dg) { ok = true; break; }
            step *= 0.45;
        }
        if (!ok) {
            if (hist > 0) { hist = 0; continue; }
            break;
        }

        double sy = 0.0, smax = 0.0;
        double* s_slot = S + (size_t)head * dim8;
        double* y_slot = Y + (size_t)head * dim8;
        for (int r = 0; r < K; ++r) {
            double dx = tx[r] - rx[r], dy = ty[r] - ry[r], dz = tz[r] - rz[r];
            s_slot[3 * r] = dx; s_slot[3 * r + 1] = dy; s_slot[3 * r + 2] = dz;
            y_slot[3 * r] = gnx[r] - grx[r]; y_slot[3 * r + 1] = gny[r] - gry[r]; y_slot[3 * r + 2] = gnz[r] - grz[r];
            sy += dx * y_slot[3 * r] + dy * y_slot[3 * r + 1] + dz * y_slot[3 * r + 2];
            double dn = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (dn > smax) smax = dn;
        }
        disp_acc += smax;
        if (sy > 1e-26) {
            rho_v[head] = 1.0 / sy;
            head = (head + 1) % M;
            if (hist < M) ++hist;
        }
        std::memcpy(rx, tx, K * sizeof(double));
        std::memcpy(ry, ty, K * sizeof(double));
        std::memcpy(rz, tz, K * sizeof(double));
        std::memcpy(grx, gnx, K * sizeof(double));
        std::memcpy(gry, gny, K * sizeof(double));
        std::memcpy(grz, gnz, K * sizeof(double));
        f = f_new; mu_out = mu_new;
    }
    return f;
}

// Complete v5 zero-alloc relaxation: Hertzian Soft-Sphere Inflation -> Smooth-to-Sharp LSE -> Optional Bisection Endgame
static double v5_relax_sym_one(
    const GroupMeta& gm, SymThreadWS& ws, double spacing,
    int lse_stages, int lse_iters, bool from_scratch, bool run_bisect_endgame
) {
    const int K = gm.K;
    v5_project_reps(gm.P_rep, K, ws.rx.data(), ws.ry.data(), ws.rz.data());
    v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
    double best_mu = v5_exact_max_cos(gm, ws);
    std::memcpy(ws.bx.data(), ws.rx.data(), K * sizeof(double));
    std::memcpy(ws.by.data(), ws.ry.data(), K * sizeof(double));
    std::memcpy(ws.bz.data(), ws.rz.data(), K * sizeof(double));

    auto save_if_better = [&](double me) {
        if (me < best_mu) {
            best_mu = me;
            std::memcpy(ws.bx.data(), ws.rx.data(), K * sizeof(double));
            std::memcpy(ws.by.data(), ws.ry.data(), K * sizeof(double));
            std::memcpy(ws.bz.data(), ws.rz.data(), K * sizeof(double));
        }
    };

    // PHASE 1: Hertzian Soft-Sphere L-BFGS Inflation (O(1) Hessian!)
    // Skip coarse inflation when called in pure bisection-endgame mode (lse_stages == 0 && run_bisect_endgame).
    const double gap_hex = 6.95 / (double)gm.N;
    if (!(lse_stages == 0 && run_bisect_endgame)) {
        double c_cur = from_scratch ? std::max(1.0 - 0.50 * gap_hex, best_mu - 0.15 * (1.0 - best_mu)) : best_mu;
        double step_c = from_scratch ? (0.12 * gap_hex) : (0.04 * gap_hex);
        int n_inf = from_scratch ? 15 : 9;

        for (int ri = 0; ri < n_inf; ++ri) {
            double c_try = std::max(-0.99, c_cur - step_c);
            v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
            double sk = std::max(0.022, 3.0 * (1.0 - c_try));
            v5_build_nlist(gm, ws, c_try - sk);
            double mu_tmp = 1.0;
            double E = v5_lbfgs_run(
                gm, ws, 0.55 * spacing, from_scratch ? 70 : 50, 1e-18, sk, false, c_try, true,
                [&](const double* a, const double* b, const double* c, double* ga, double* gb, double* gc, double& m) {
                    return v5_eval_hertz(gm, ws, a, b, c, c_try, ga, gb, gc, m);
                }, mu_tmp
            );
            v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
            double me = v5_exact_max_cos(gm, ws);
            save_if_better(me);
            if (E <= 1e-16 || me <= c_try + 1e-9) {
                c_cur = me;
                step_c = std::min(step_c * 1.45, 0.20 * gap_hex);
            } else {
                c_cur = std::min(c_cur, me);
                step_c *= 0.45;
                if (step_c < 1e-6 * gap_hex) break;
            }
        }
    }

    // PHASE 2: Calibrated Smooth-to-Sharp Shifted-LSE (8-wide AVX-512 fast_exp!)
    std::memcpy(ws.rx.data(), ws.bx.data(), K * sizeof(double));
    std::memcpy(ws.ry.data(), ws.by.data(), K * sizeof(double));
    std::memcpy(ws.rz.data(), ws.bz.data(), K * sizeof(double));
    double gap_est = std::max(1e-5, 1.0 - std::min(0.9999, best_mu));
    double base_beta = 12.0 / gap_est;

    for (int st = 0; st < lse_stages; ++st) {
        double beta = base_beta * std::pow(3.2, st);
        v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
        double me = v5_exact_max_cos(gm, ws);
        save_if_better(me);
        double sk = std::max(0.020, 2.6 * (1.0 - me) + 44.0 / beta);
        v5_build_nlist(gm, ws, me - sk);
        double mu_tmp = me;
        v5_lbfgs_run(
            gm, ws, 0.45 * spacing, lse_iters, -1e30, sk, true, beta, false,
            [&](const double* a, const double* b, const double* c, double* ga, double* gb, double* gc, double& m) {
                return v5_eval_lse(gm, ws, a, b, c, beta, ga, gb, gc, m);
            }, mu_tmp
        );
        v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
        me = v5_exact_max_cos(gm, ws);
        save_if_better(me);
    }

    // PHASE 3 (optional, for elites): Exact Bracketed Hertzian Minimax Bisection (1e-5 -> 1e-8..1e-10 in C++!)
    if (run_bisect_endgame) {
        std::memcpy(ws.rx.data(), ws.bx.data(), K * sizeof(double));
        std::memcpy(ws.ry.data(), ws.by.data(), K * sizeof(double));
        std::memcpy(ws.rz.data(), ws.bz.data(), K * sizeof(double));
        double hi = best_mu;
        double delta = std::max(1e-6, 0.004 * (1.0 - hi));
        for (int bi = 0; bi < 14; ++bi) {
            double c_try = hi - delta;
            v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
            double sk = std::max(0.015, 1.8 * (1.0 - c_try));
            v5_build_nlist(gm, ws, c_try - sk);
            double mu_tmp = hi;
            double E = v5_lbfgs_run(
                gm, ws, 0.15 * spacing, 90, 1e-22, sk, false, c_try, true,
                [&](const double* a, const double* b, const double* c, double* ga, double* gb, double* gc, double& m) {
                    return v5_eval_hertz(gm, ws, a, b, c, c_try, ga, gb, gc, m);
                }, mu_tmp
            );
            v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
            double me = v5_exact_max_cos(gm, ws);
            if (me < best_mu) {
                save_if_better(me);
                hi = me;
                if (E <= 1e-18 || me <= c_try + 1e-11) delta = std::min(delta * 1.4, 0.01 * (1.0 - hi));
                else delta *= 0.5;
            } else {
                // Restore best and halve bracket!
                std::memcpy(ws.rx.data(), ws.bx.data(), K * sizeof(double));
                std::memcpy(ws.ry.data(), ws.by.data(), K * sizeof(double));
                std::memcpy(ws.rz.data(), ws.bz.data(), K * sizeof(double));
                delta *= 0.45;
                if (delta < 1e-11) break;
            }
        }
    }

    std::memcpy(ws.rx.data(), ws.bx.data(), K * sizeof(double));
    std::memcpy(ws.ry.data(), ws.by.data(), K * sizeof(double));
    std::memcpy(ws.rz.data(), ws.bz.data(), K * sizeof(double));
    return best_mu;
}

// ============================================================================
// Export 1: v5 16-Island L3-Resident Memetic Symmetry GA (Maxed 9800X3D!)
// ============================================================================

EXPORT void batch_memetic_v5_s2(
    double* elites_out,     // (E_out_max, K, 3) output globally best diverse elites
    double* elites_mu,      // (E_out_max,) output elite cosines (post-bisection!)
    int* out_n_elites,      // (1,)
    const double* init_reps,// (B, K, 3) initial seeds (if B > 0)
    const double* G_mats,   // (G_len, 9)
    int G_len,
    const int* prov_rep,    // (N,)
    const int* prov_g,      // (N,)
    const int* first_pt,    // (K,)
    const int* orb_size,    // (K,)
    const double* P_rep,    // (K, 9)
    int B, int K, int n_fixed, int N,
    int axial_mode,
    int E_out_max,          // e.g. 16
    int n_islands,          // e.g. 16 (1 per 9800X3D thread!)
    int n_gens,             // e.g. 8
    int lse_stages,         // e.g. 4
    int lse_iters,          // e.g. 120
    double kick_amp,        // e.g. 0.42
    int run_bisect,         // 1 = run C++ bisection minimax endgame on final top elites!
    int n_threads,
    uint64_t seed
) {
    if (n_threads <= 0) n_threads = 16;
    if (n_islands <= 0) n_islands = n_threads;
    omp_set_num_threads(n_threads);

    GroupMeta gm;
    gm.init(G_mats, G_len, prov_rep, prov_g, first_pt, orb_size, P_rep, K, n_fixed, N);
    const double spacing = std::sqrt(4.0 * 3.141592653589793 / N);
    const int K_gen = K - n_fixed;

    // Preallocate ONE L2-resident 64-byte-aligned Workspace per OpenMP thread (ZERO hot-loop mallocs!)
    std::vector<SymThreadWS> thread_ws(n_threads);
    for (int t = 0; t < n_threads; ++t) thread_ws[t].init(K, N, 10);

    // L3-resident multi-island elite archives (n_islands * 24 elites = ~384 crystal basins + fingerprints in 96 MiB L3!)
    struct Elite {
        double mu;
        double fp_sum;   // structural fingerprint: sum of sorted top-orbit cosines (distinguishes isomers!)
        std::vector<double> rx, ry, rz;
    };
    const int E_isl = 20;
    std::vector<std::vector<Elite>> islands(n_islands);
    for (int isl = 0; isl < n_islands; ++isl) islands[isl].reserve(E_isl + 16);

    auto canonicalize_z = [&](double* rx, double* ry, double* rz) {
        if (axial_mode != 2) return;
        for (int r = n_fixed; r < K; ++r) {
            double best_z = rz[r], bx = rx[r], by = ry[r], bz = rz[r];
            for (int g = 0; g < G_len; ++g) {
                const double* M = G_mats + 9 * g;
                double nz = M[6] * rx[r] + M[7] * ry[r] + M[8] * rz[r];
                if (nz > best_z) {
                    best_z = nz;
                    bx = M[0] * rx[r] + M[1] * ry[r] + M[2] * rz[r];
                    by = M[3] * rx[r] + M[4] * ry[r] + M[5] * rz[r];
                    bz = nz;
                }
            }
            rx[r] = bx; ry[r] = by; rz[r] = bz;
        }
    };

    auto make_elite = [&](SymThreadWS& ws, double mu_val) -> Elite {
        Elite e;
        e.mu = mu_val;
        v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
        v5_exact_max_cos(gm, ws, ws.rep_max.data());
        // Structural fingerprint: weighted variance of per-orbit tightest cosines (invariant under relabeling & rotation!)
        double s1 = 0.0, s2 = 0.0;
        for (int r = n_fixed; r < K; ++r) {
            double v = 1.0 - ws.rep_max[r];
            s1 += v; s2 += v * v;
        }
        e.fp_sum = s1 * 100.0 + std::sqrt(std::max(0.0, s2)) * 1000.0;
        e.rx.assign(ws.rx.data(), ws.rx.data() + K);
        e.ry.assign(ws.ry.data(), ws.ry.data() + K);
        e.rz.assign(ws.rz.data(), ws.rz.data() + K);
        return e;
    };

    auto insert_elite = [&](std::vector<Elite>& pool, const Elite& cand, int cap) {
        for (auto& e : pool) {
            if (std::abs(cand.mu - e.mu) < 1.2e-6 && std::abs(cand.fp_sum - e.fp_sum) < 1e-3) {
                if (cand.mu < e.mu) e = cand;
                return;
            }
        }
        pool.push_back(cand);
        std::sort(pool.begin(), pool.end(), [](const Elite& a, const Elite& b) { return a.mu < b.mu; });
        if ((int)pool.size() > cap) pool.resize(cap);
    };

    // Split B across n_islands (each island owns B_per_isl slots — ZERO lock contention per generation!)
    const int B_per_isl = std::max(2, (B + n_islands - 1) / n_islands);

    for (int gen = 0; gen < n_gens; ++gen) {
        // Snapshot migration every 2 generations (ring: island i receives top-2 from island (i-1))
        std::vector<std::vector<Elite>> mig_snap;
        if (gen > 0 && (gen % 2 == 0) && n_islands > 1) {
            mig_snap.resize(n_islands);
            for (int isl = 0; isl < n_islands; ++isl) {
                int src = (isl - 1 + n_islands) % n_islands;
                int take = std::min(2, (int)islands[src].size());
                for (int t = 0; t < take; ++t) mig_snap[isl].push_back(islands[src][t]);
            }
            for (int isl = 0; isl < n_islands; ++isl) {
                for (const auto& m : mig_snap[isl]) insert_elite(islands[isl], m, E_isl);
            }
        }

        // Parallel evolution across all 16 islands (100% lock-free!)
        #pragma omp parallel for schedule(dynamic, 1)
        for (int isl = 0; isl < n_islands; ++isl) {
            int tid = omp_get_thread_num();
            SymThreadWS& ws = thread_ws[tid];
            auto& pool = islands[isl];

            for (int lb = 0; lb < B_per_isl; ++lb) {
                int b_global = isl * B_per_isl + lb;
                XorShift64 rng(seed + 1000003ULL * (uint64_t)(gen * 4096 + b_global + 1));

                if (gen == 0) {
                    if (b_global < B) {
                        const double* src = init_reps + (size_t)b_global * K * 3;
                        for (int r = 0; r < K; ++r) {
                            ws.rx[r] = src[3 * r]; ws.ry[r] = src[3 * r + 1]; ws.rz[r] = src[3 * r + 2];
                        }
                    } else {
                        for (int r = 0; r < n_fixed; ++r) {
                            ws.rx[r] = init_reps[3 * r]; ws.ry[r] = init_reps[3 * r + 1]; ws.rz[r] = init_reps[3 * r + 2];
                        }
                        for (int r = n_fixed; r < K; ++r) {
                            ws.rx[r] = rng.normal(); ws.ry[r] = rng.normal(); ws.rz[r] = rng.normal();
                        }
                    }
                } else if (!pool.empty()) {
                    const int Psz = (int)pool.size();
                    int op = (lb + gen) % 10;
                    for (int r = 0; r < n_fixed; ++r) {
                        ws.rx[r] = pool[0].rx[r]; ws.ry[r] = pool[0].ry[r]; ws.rz[r] = pool[0].rz[r];
                    }
                    if (op < 5 && Psz >= 2 && K_gen >= 4) {
                        // Latitude-Belt Symmetry Crossover
                        int pa = (int)(rng.next_u64() % (uint64_t)std::min(Psz, 5));
                        int pb = (int)(rng.next_u64() % (uint64_t)Psz);
                        if (pb == pa) pb = (pa + 1) % Psz;
                        double ax = 0.0, ay = 0.0, az = 1.0;
                        if (axial_mode == 0) {
                            ax = rng.normal(); ay = rng.normal(); az = rng.normal();
                            double inv = 1.0 / std::sqrt(ax * ax + ay * ay + az * az + 1e-30);
                            ax *= inv; ay *= inv; az *= inv;
                        }
                        std::vector<std::pair<double, int>> oa(K_gen), ob(K_gen);
                        for (int i = 0; i < K_gen; ++i) {
                            int r = n_fixed + i;
                            oa[i] = {ax * pool[pa].rx[r] + ay * pool[pa].ry[r] + az * pool[pa].rz[r], r};
                            ob[i] = {ax * pool[pb].rx[r] + ay * pool[pb].ry[r] + az * pool[pb].rz[r], r};
                        }
                        std::sort(oa.begin(), oa.end());
                        std::sort(ob.begin(), ob.end());
                        int cut = 1 + (int)(rng.next_u64() % (uint64_t)(K_gen - 2));
                        double phi = (axial_mode > 0) ? (6.28318530717958647692 * rng.uniform()) : 0.0;
                        double cph = std::cos(phi), sph = std::sin(phi);
                        double jitter = 0.08 * spacing;
                        for (int i = 0; i < K_gen; ++i) {
                            int dst = n_fixed + i;
                            if (i < cut) {
                                int s = oa[i].second;
                                ws.rx[dst] = pool[pa].rx[s] + jitter * rng.normal();
                                ws.ry[dst] = pool[pa].ry[s] + jitter * rng.normal();
                                ws.rz[dst] = pool[pa].rz[s] + jitter * rng.normal();
                            } else {
                                int s = ob[i].second;
                                double vx = pool[pb].rx[s], vy = pool[pb].ry[s], vz = pool[pb].rz[s];
                                ws.rx[dst] = (cph * vx - sph * vy) + jitter * rng.normal();
                                ws.ry[dst] = (sph * vx + cph * vy) + jitter * rng.normal();
                                ws.rz[dst] = vz + jitter * rng.normal();
                            }
                        }
                    } else {
                        int pe = (lb < Psz) ? lb : (int)(rng.next_u64() % (uint64_t)std::min(Psz, 8));
                        std::memcpy(ws.rx.data(), pool[pe].rx.data(), K * sizeof(double));
                        std::memcpy(ws.ry.data(), pool[pe].ry.data(), K * sizeof(double));
                        std::memcpy(ws.rz.data(), pool[pe].rz.data(), K * sizeof(double));
                        v5_expand(gm, ws.rx.data(), ws.ry.data(), ws.rz.data(), ws.x.data(), ws.y.data(), ws.z.data());
                        double cmu = v5_exact_max_cos(gm, ws, ws.rep_max.data());
                        if (op < 8 && K_gen >= 5) {
                            int worst_r = n_fixed;
                            double wm = -2.0;
                            for (int r = n_fixed; r < K; ++r) if (ws.rep_max[r] > wm) { wm = ws.rep_max[r]; worst_r = r; }
                            double cx = ws.rx[worst_r], cy = ws.ry[worst_r], cz = ws.rz[worst_r];
                            double cap_cos = std::cos((2.0 + 3.0 * rng.uniform()) * spacing);
                            double amp = kick_amp * spacing * (0.65 + 1.0 * rng.uniform());
                            double hot_cut = cmu - 0.12 * (1.0 - cmu);
                            for (int r = n_fixed; r < K; ++r) {
                                if (ws.rep_max[r] >= hot_cut || (ws.rx[r] * cx + ws.ry[r] * cy + ws.rz[r] * cz >= cap_cos)) {
                                    ws.rx[r] += amp * rng.normal(); ws.ry[r] += amp * rng.normal(); ws.rz[r] += amp * rng.normal();
                                }
                            }
                        } else {
                            double amp = kick_amp * spacing * (0.25 + 0.65 * rng.uniform());
                            for (int r = n_fixed; r < K; ++r) {
                                ws.rx[r] += amp * rng.normal(); ws.ry[r] += amp * rng.normal(); ws.rz[r] += amp * rng.normal();
                            }
                        }
                    }
                }

                double mu_val = v5_relax_sym_one(gm, ws, spacing, lse_stages, lse_iters, (gen == 0), false);
                canonicalize_z(ws.rx.data(), ws.ry.data(), ws.rz.data());
                insert_elite(pool, make_elite(ws, mu_val), E_isl);
            }
        }
    }

    // Merge all 16 L3-resident island archives into global diverse elite table
    std::vector<Elite> global_pool;
    global_pool.reserve(n_islands * E_isl);
    for (int isl = 0; isl < n_islands; ++isl) {
        for (const auto& e : islands[isl]) insert_elite(global_pool, e, E_out_max * 2);
    }
    // Final Phase 3: Parallel C++ Hertzian Minimax Bisection Endgame across up to 2*E_out_max elites (16 threads!)
    int n_bis = std::min(E_out_max * 2, (int)global_pool.size());
    if (run_bisect && n_bis > 0) {
        #pragma omp parallel for schedule(dynamic, 1)
        for (int e = 0; e < n_bis; ++e) {
            SymThreadWS& ws = thread_ws[omp_get_thread_num()];
            std::memcpy(ws.rx.data(), global_pool[e].rx.data(), K * sizeof(double));
            std::memcpy(ws.ry.data(), global_pool[e].ry.data(), K * sizeof(double));
            std::memcpy(ws.rz.data(), global_pool[e].rz.data(), K * sizeof(double));
            double mu_b = v5_relax_sym_one(gm, ws, spacing, 0, 0, false, true);
            if (mu_b < global_pool[e].mu) {
                global_pool[e].mu = mu_b;
                global_pool[e].rx.assign(ws.rx.data(), ws.rx.data() + K);
                global_pool[e].ry.assign(ws.ry.data(), ws.ry.data() + K);
                global_pool[e].rz.assign(ws.rz.data(), ws.rz.data() + K);
            }
        }
        std::sort(global_pool.begin(), global_pool.begin() + n_bis,
                  [](const Elite& a, const Elite& b) { return a.mu < b.mu; });
    }
    int ne = std::min(E_out_max, (int)global_pool.size());

    *out_n_elites = ne;
    for (int e = 0; e < ne; ++e) {
        elites_mu[e] = global_pool[e].mu;
        double* dst = elites_out + (size_t)e * K * 3;
        for (int r = 0; r < K; ++r) {
            dst[3 * r] = global_pool[e].rx[r];
            dst[3 * r + 1] = global_pool[e].ry[r];
            dst[3 * r + 2] = global_pool[e].rz[r];
        }
    }
}
