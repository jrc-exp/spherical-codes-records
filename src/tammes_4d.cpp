// Fast Zen 5 AVX-512 + OpenMP C++ engine for 4D (S^3) Free-Action Symmetry Spherical Codes!
// Supports ANY finite subgroup G <= SO(4) acting freely on S^3 (every orbit has exact size |G|):
//   - Binary polyhedral groups: 2I (120), 2O (48), 2T (24)
//   - Generalized quaternion groups: Q_{4k} (8, 12, 16, 20, 24, 32, ...)
//   - Lens-space chiral actions L(m, q): (z1, z2) -> (e^{2pi i/m} z1, e^{2pi i q/m} z2), gcd(m, q)=1
//   - Antipodal / diagonal cyclic groups of ANY order dividing N!
//
// Pipeline per individual:
//   Phase 1: Symmetry-constrained Hertzian Soft-Sphere L-BFGS Inflation (O(1) Hessian!)
//   Phase 2: Smooth-to-Sharp Shifted-LSE L-BFGS with O(K * deg) Verlet neighbor list
//   Memetic GA: Hopf-latitude (|z1|^2) symmetry-preserving crossover + targeted active-contact mutations!
//
// Build:
//   g++ -O3 -march=znver5 -fopenmp -shared -o spherical_codes/build/tammes_4d.dll spherical_codes/src/tammes_4d.cpp

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <omp.h>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

static inline void set_polite_priority() {
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
#endif
}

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

struct NList4D {
    int K = 0;
    std::vector<int> head;
    std::vector<int> nbrs;
    double cut = -2.0;

    void build(const double* x0, const double* x1, const double* x2, const double* x3,
               int K_in, int G_len, int N, double cos_cut) {
        K = K_in;
        cut = cos_cut;
        head.assign(K + 1, 0);
        nbrs.clear();
        nbrs.reserve(K * 64);
        for (int r = 0; r < K; ++r) {
            head[r] = (int)nbrs.size();
            const int p0 = r * G_len; // element 0 of G is always Identity!
            const double a0 = x0[p0], a1 = x1[p0], a2 = x2[p0], a3 = x3[p0];
            for (int q = 0; q < N; ++q) {
                if (q == p0) continue;
                double d = a0 * x0[q] + a1 * x1[q] + a2 * x2[q] + a3 * x3[q];
                if (d >= cos_cut) nbrs.push_back(q);
            }
        }
        head[K] = (int)nbrs.size();
    }
};

static inline void norm4(std::vector<double>& r0, std::vector<double>& r1,
                         std::vector<double>& r2, std::vector<double>& r3, int K) {
    #pragma omp simd
    for (int r = 0; r < K; ++r) {
        double inv = 1.0 / std::sqrt(r0[r]*r0[r] + r1[r]*r1[r] + r2[r]*r2[r] + r3[r]*r3[r]);
        r0[r] *= inv; r1[r] *= inv; r2[r] *= inv; r3[r] *= inv;
    }
}

static inline void expand4(
    const double* G_mats, int G_len, int K,
    const double* r0, const double* r1, const double* r2, const double* r3,
    double* x0, double* x1, double* x2, double* x3
) {
    for (int r = 0; r < K; ++r) {
        const double a0 = r0[r], a1 = r1[r], a2 = r2[r], a3 = r3[r];
        const int base = r * G_len;
        for (int g = 0; g < G_len; ++g) {
            const double* M = G_mats + 16 * g;
            int p = base + g;
            x0[p] = M[0]*a0 + M[1]*a1 + M[2]*a2 + M[3]*a3;
            x1[p] = M[4]*a0 + M[5]*a1 + M[6]*a2 + M[7]*a3;
            x2[p] = M[8]*a0 + M[9]*a1 + M[10]*a2 + M[11]*a3;
            x3[p] = M[12]*a0 + M[13]*a1 + M[14]*a2 + M[15]*a3;
        }
    }
}

static inline double exact_max_cos_4d(
    const double* x0, const double* x1, const double* x2, const double* x3,
    int K, int G_len, int N, double* rep_max_out = nullptr
) {
    double mu = -2.0;
    for (int r = 0; r < K; ++r) {
        const int p0 = r * G_len;
        const double a0 = x0[p0], a1 = x1[p0], a2 = x2[p0], a3 = x3[p0];
        double lmax = -2.0;
        #pragma omp simd reduction(max:lmax)
        for (int q = 0; q < N; ++q) {
            if (q == p0) continue;
            double d = a0*x0[q] + a1*x1[q] + a2*x2[q] + a3*x3[q];
            if (d > lmax) lmax = d;
        }
        if (rep_max_out) rep_max_out[r] = lmax;
        if (lmax > mu) mu = lmax;
    }
    return mu;
}

static double eval_hertz_4d(
    const double* G_mats, int G_len, int K, int N, const NList4D& nl,
    const double* r0, const double* r1, const double* r2, const double* r3,
    double* x0, double* x1, double* x2, double* x3,
    double c_target,
    double* g0, double* g1, double* g2, double* g3, double& mu_out
) {
    expand4(G_mats, G_len, K, r0, r1, r2, r3, x0, x1, x2, x3);
    double E = 0.0, mu = -2.0;
    for (int r = 0; r < K; ++r) {
        const int p0 = r * G_len;
        const double a0 = x0[p0], a1 = x1[p0], a2 = x2[p0], a3 = x3[p0];
        const int a = nl.head[r], b = nl.head[r + 1];
        double f0 = 0.0, f1 = 0.0, f2 = 0.0, f3 = 0.0;
        for (int idx = a; idx < b; ++idx) {
            const int q = nl.nbrs[idx];
            double d = a0*x0[q] + a1*x1[q] + a2*x2[q] + a3*x3[q];
            if (d > mu) mu = d;
            if (d > c_target) {
                double ov = d - c_target;
                E += 0.25 * ov * ov;
                f0 += ov * x0[q]; f1 += ov * x1[q]; f2 += ov * x2[q]; f3 += ov * x3[q];
            }
        }
        double rad = f0*a0 + f1*a1 + f2*a2 + f3*a3;
        g0[r] = f0 - rad*a0; g1[r] = f1 - rad*a1; g2[r] = f2 - rad*a2; g3[r] = f3 - rad*a3;
    }
    mu_out = mu;
    return E;
}

static double eval_lse_4d(
    const double* G_mats, int G_len, int K, int N, const NList4D& nl,
    const double* r0, const double* r1, const double* r2, const double* r3,
    double* x0, double* x1, double* x2, double* x3,
    double beta,
    double* g0, double* g1, double* g2, double* g3, double& mu_out
) {
    expand4(G_mats, G_len, K, r0, r1, r2, r3, x0, x1, x2, x3);
    double mu = -2.0;
    for (int r = 0; r < K; ++r) {
        const int p0 = r * G_len;
        const double a0 = x0[p0], a1 = x1[p0], a2 = x2[p0], a3 = x3[p0];
        const int a = nl.head[r], b = nl.head[r + 1];
        for (int idx = a; idx < b; ++idx) {
            const int q = nl.nbrs[idx];
            double d = a0*x0[q] + a1*x1[q] + a2*x2[q] + a3*x3[q];
            if (d > mu) mu = d;
        }
    }
    mu_out = mu;
    double sum_w = 0.0;
    for (int r = 0; r < K; ++r) {
        const int p0 = r * G_len;
        const double a0 = x0[p0], a1 = x1[p0], a2 = x2[p0], a3 = x3[p0];
        const int a = nl.head[r], b = nl.head[r + 1];
        double f0 = 0.0, f1 = 0.0, f2 = 0.0, f3 = 0.0;
        for (int idx = a; idx < b; ++idx) {
            const int q = nl.nbrs[idx];
            double d = a0*x0[q] + a1*x1[q] + a2*x2[q] + a3*x3[q];
            double zv = beta * (d - mu);
            if (zv > -42.0) {
                double w = std::exp(zv);
                sum_w += 0.5 * w;
                f0 += w * x0[q]; f1 += w * x1[q]; f2 += w * x2[q]; f3 += w * x3[q];
            }
        }
        g0[r] = f0; g1[r] = f1; g2[r] = f2; g3[r] = f3;
    }
    const double inv_s = 1.0 / std::max(1e-300, sum_w);
    for (int r = 0; r < K; ++r) {
        double f0 = g0[r]*inv_s, f1 = g1[r]*inv_s, f2 = g2[r]*inv_s, f3 = g3[r]*inv_s;
        double rad = f0*r0[r] + f1*r1[r] + f2*r2[r] + f3*r3[r];
        g0[r] = f0 - rad*r0[r]; g1[r] = f1 - rad*r1[r]; g2[r] = f2 - rad*r2[r]; g3[r] = f3 - rad*r3[r];
    }
    return mu + std::log(std::max(1e-300, sum_w)) / beta;
}

template <typename EvalFn>
static double lbfgs_4d(
    std::vector<double>& r0, std::vector<double>& r1, std::vector<double>& r2, std::vector<double>& r3,
    int K, double max_ang, int max_iters, double etol, EvalFn&& eval_fn, double& mu_out
) {
    const int M = 10;
    const int dim = 4 * K;
    std::vector<double> t0(K), t1(K), t2(K), t3(K);
    std::vector<double> g0(K), g1(K), g2(K), g3(K), gn0(K), gn1(K), gn2(K), gn3(K);
    std::vector<double> dir(dim);
    std::vector<std::vector<double>> S(M, std::vector<double>(dim, 0.0));
    std::vector<std::vector<double>> Y(M, std::vector<double>(dim, 0.0));
    std::vector<double> rho_v(M, 0.0), alpha_v(M, 0.0);

    double f = eval_fn(r0.data(), r1.data(), r2.data(), r3.data(), g0.data(), g1.data(), g2.data(), g3.data(), mu_out);
    if (f <= etol) return f;
    int hist = 0, head = 0;

    for (int it = 0; it < max_iters; ++it) {
        if (f <= etol) break;
        double g2s = 0.0;
        for (int r = 0; r < K; ++r) {
            dir[4*r] = g0[r]; dir[4*r+1] = g1[r]; dir[4*r+2] = g2[r]; dir[4*r+3] = g3[r];
            g2s += g0[r]*g0[r] + g1[r]*g1[r] + g2[r]*g2[r] + g3[r]*g3[r];
        }
        if (g2s < 1e-26) break;

        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - (hist - 1 - k) + M * 100) % M;
            double dot = 0.0;
            for (int j = 0; j < dim; ++j) dot += S[idx][j] * dir[j];
            alpha_v[k] = rho_v[idx] * dot;
            for (int j = 0; j < dim; ++j) dir[j] -= alpha_v[k] * Y[idx][j];
        }
        double gamma = 1.0;
        if (hist > 0) {
            int last = (head - 1 + M) % M;
            double sy = 0.0, yy = 0.0;
            for (int j = 0; j < dim; ++j) { sy += S[last][j] * Y[last][j]; yy += Y[last][j] * Y[last][j]; }
            if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
        }
        for (int j = 0; j < dim; ++j) dir[j] = -gamma * dir[j];
        for (int k = 0; k < hist; ++k) {
            int idx = (head - hist + k + M * 100) % M;
            double dot = 0.0;
            for (int j = 0; j < dim; ++j) dot += Y[idx][j] * dir[j];
            double bval = rho_v[idx] * dot;
            for (int j = 0; j < dim; ++j) dir[j] -= S[idx][j] * (alpha_v[k] + bval);
        }

        double dg = 0.0, dmax = 0.0;
        for (int r = 0; r < K; ++r) {
            double d0 = dir[4*r], d1 = dir[4*r+1], d2 = dir[4*r+2], d3 = dir[4*r+3];
            double rad = d0*r0[r] + d1*r1[r] + d2*r2[r] + d3*r3[r];
            d0 -= rad*r0[r]; d1 -= rad*r1[r]; d2 -= rad*r2[r]; d3 -= rad*r3[r];
            dir[4*r] = d0; dir[4*r+1] = d1; dir[4*r+2] = d2; dir[4*r+3] = d3;
            dg += d0*g0[r] + d1*g1[r] + d2*g2[r] + d3*g3[r];
            double dn = std::sqrt(d0*d0 + d1*d1 + d2*d2 + d3*d3);
            if (dn > dmax) dmax = dn;
        }
        if (dg >= 0.0) {
            hist = 0; dg = -g2s; dmax = 0.0;
            for (int r = 0; r < K; ++r) {
                dir[4*r] = -g0[r]; dir[4*r+1] = -g1[r]; dir[4*r+2] = -g2[r]; dir[4*r+3] = -g3[r];
                double dn = std::sqrt(g0[r]*g0[r] + g1[r]*g1[r] + g2[r]*g2[r] + g3[r]*g3[r]);
                if (dn > dmax) dmax = dn;
            }
        }
        double step = (dmax > max_ang) ? (max_ang / dmax) : 1.0;
        bool ok = false;
        double f_new = f, mu_new = mu_out;
        for (int ls = 0; ls < 12; ++ls) {
            for (int r = 0; r < K; ++r) {
                t0[r] = r0[r] + step * dir[4*r];
                t1[r] = r1[r] + step * dir[4*r+1];
                t2[r] = r2[r] + step * dir[4*r+2];
                t3[r] = r3[r] + step * dir[4*r+3];
            }
            norm4(t0, t1, t2, t3, K);
            f_new = eval_fn(t0.data(), t1.data(), t2.data(), t3.data(),
                            gn0.data(), gn1.data(), gn2.data(), gn3.data(), mu_new);
            if (f_new <= f + 1e-4 * step * dg) { ok = true; break; }
            step *= 0.45;
        }
        if (!ok) { if (hist > 0) { hist = 0; continue; } break; }

        double sy = 0.0;
        auto& s_slot = S[head];
        auto& y_slot = Y[head];
        for (int r = 0; r < K; ++r) {
            s_slot[4*r] = t0[r]-r0[r]; s_slot[4*r+1] = t1[r]-r1[r]; s_slot[4*r+2] = t2[r]-r2[r]; s_slot[4*r+3] = t3[r]-r3[r];
            y_slot[4*r] = gn0[r]-g0[r]; y_slot[4*r+1] = gn1[r]-g1[r]; y_slot[4*r+2] = gn2[r]-g2[r]; y_slot[4*r+3] = gn3[r]-g3[r];
            for (int c = 0; c < 4; ++c) sy += s_slot[4*r+c] * y_slot[4*r+c];
        }
        if (sy > 1e-26) { rho_v[head] = 1.0 / sy; head = (head + 1) % M; if (hist < M) ++hist; }
        r0.swap(t0); r1.swap(t1); r2.swap(t2); r3.swap(t3);
        g0.swap(gn0); g1.swap(gn1); g2.swap(gn2); g3.swap(gn3);
        f = f_new; mu_out = mu_new;
    }
    return f;
}

static double relax_4d_one(
    std::vector<double>& r0, std::vector<double>& r1, std::vector<double>& r2, std::vector<double>& r3,
    const double* G_mats, int G_len, int K, int N, double spacing,
    int lse_stages, int lse_iters, bool from_scratch,
    std::vector<double>& x0, std::vector<double>& x1, std::vector<double>& x2, std::vector<double>& x3
) {
    norm4(r0, r1, r2, r3, K);
    expand4(G_mats, G_len, K, r0.data(), r1.data(), r2.data(), r3.data(), x0.data(), x1.data(), x2.data(), x3.data());
    double best_mu = exact_max_cos_4d(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N);
    auto b0 = r0, b1 = r1, b2 = r2, b3 = r3;
    NList4D nl;

    // Phase 1: Hertzian Soft-Sphere Inflation on S^3!
    // S^3 volume = 2*pi^2, cap of radius theta has vol ~ (4/3)*pi*(theta/2)^3 -> theta ~ (12*pi*eta/N)^(1/3)
    double gap_est0 = 0.5 * spacing * spacing;
    double c_cur = from_scratch ? std::max(1.0 - 0.55 * gap_est0, best_mu - 0.15 * (1.0 - best_mu)) : best_mu;
    double step_c = from_scratch ? (0.12 * gap_est0) : (0.04 * gap_est0);
    int n_inf = from_scratch ? 14 : 9;

    for (int ri = 0; ri < n_inf; ++ri) {
        double c_try = std::max(-0.99, c_cur - step_c);
        expand4(G_mats, G_len, K, r0.data(), r1.data(), r2.data(), r3.data(), x0.data(), x1.data(), x2.data(), x3.data());
        double sk = std::max(0.04, 2.8 * (1.0 - c_try));
        nl.build(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N, c_try - sk);
        double mu_tmp = 1.0;
        double E = lbfgs_4d(r0, r1, r2, r3, K, 0.5 * spacing, from_scratch ? 65 : 45, 1e-18,
                            [&](const double* a0, const double* a1, const double* a2, const double* a3,
                                double* g0, double* g1, double* g2, double* g3, double& m) {
                                return eval_hertz_4d(G_mats, G_len, K, N, nl, a0, a1, a2, a3,
                                                     x0.data(), x1.data(), x2.data(), x3.data(),
                                                     c_try, g0, g1, g2, g3, m);
                            }, mu_tmp);
        expand4(G_mats, G_len, K, r0.data(), r1.data(), r2.data(), r3.data(), x0.data(), x1.data(), x2.data(), x3.data());
        double me = exact_max_cos_4d(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N);
        if (me < best_mu) { best_mu = me; b0 = r0; b1 = r1; b2 = r2; b3 = r3; }
        if (E <= 1e-16 || me <= c_try + 1e-9) {
            c_cur = me;
            step_c = std::min(step_c * 1.45, 0.22 * gap_est0);
        } else {
            c_cur = std::min(c_cur, me);
            step_c *= 0.45;
            if (step_c < 1e-6 * gap_est0) break;
        }
    }

    r0 = b0; r1 = b1; r2 = b2; r3 = b3;
    double gap_est = std::max(1e-5, 1.0 - std::min(0.9999, best_mu));
    double base_beta = 10.0 / gap_est;

    for (int st = 0; st < lse_stages; ++st) {
        double beta = base_beta * std::pow(3.2, st);
        expand4(G_mats, G_len, K, r0.data(), r1.data(), r2.data(), r3.data(), x0.data(), x1.data(), x2.data(), x3.data());
        double me = exact_max_cos_4d(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N);
        if (me < best_mu) { best_mu = me; b0 = r0; b1 = r1; b2 = r2; b3 = r3; }
        double sk = std::max(0.035, 2.4 * (1.0 - me) + 44.0 / beta);
        nl.build(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N, me - sk);
        double mu_tmp = me;
        lbfgs_4d(r0, r1, r2, r3, K, 0.4 * spacing, lse_iters, -1e30,
                 [&](const double* a0, const double* a1, const double* a2, const double* a3,
                     double* g0, double* g1, double* g2, double* g3, double& m) {
                     return eval_lse_4d(G_mats, G_len, K, N, nl, a0, a1, a2, a3,
                                        x0.data(), x1.data(), x2.data(), x3.data(),
                                        beta, g0, g1, g2, g3, m);
                 }, mu_tmp);
        expand4(G_mats, G_len, K, r0.data(), r1.data(), r2.data(), r3.data(), x0.data(), x1.data(), x2.data(), x3.data());
        me = exact_max_cos_4d(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N);
        if (me < best_mu) { best_mu = me; b0 = r0; b1 = r1; b2 = r2; b3 = r3; }
    }
    r0 = b0; r1 = b1; r2 = b2; r3 = b3;
    return best_mu;
}

EXPORT void batch_memetic_free_4d(
    double* elites_out,     // (E_max, K, 4)
    double* elites_mu,      // (E_max,)
    int* out_n_elites,      // (1,)
    const double* init_reps,// (B, K, 4)
    const double* G_mats,   // (G_len, 16) -- G_mats[0] MUST be I_4!
    int G_len, int B, int K,
    int E_max, int n_gens, int lse_stages, int lse_iters,
    double kick_amp, int n_threads, uint64_t seed
) {
    set_polite_priority();
    if (n_threads <= 0) n_threads = 6;
    omp_set_num_threads(n_threads);

    const int N = K * G_len;
    const double spacing = std::cbrt(12.0 * 3.141592653589793 * 0.65 / (double)N);

    struct Elite { double mu; std::vector<double> r0, r1, r2, r3; };
    std::vector<Elite> pool;

    std::vector<std::vector<double>> c0(B, std::vector<double>(K)), c1(B, std::vector<double>(K)),
                                     c2(B, std::vector<double>(K)), c3(B, std::vector<double>(K));
    std::vector<double> cmu(B, 2.0);
    for (int b = 0; b < B; ++b) {
        const double* src = init_reps + (size_t)b * K * 4;
        for (int r = 0; r < K; ++r) {
            c0[b][r] = src[4*r]; c1[b][r] = src[4*r+1]; c2[b][r] = src[4*r+2]; c3[b][r] = src[4*r+3];
        }
    }

    for (int gen = 0; gen < n_gens; ++gen) {
        if (gen > 0 && !pool.empty()) {
            const int Psz = (int)pool.size();
            #pragma omp parallel for schedule(static)
            for (int b = 0; b < B; ++b) {
                XorShift64 rng(seed + 1000033ULL * (uint64_t)(gen * 1000 + b + 1));
                int op = b % 10;
                if (op < 5 && Psz >= 2 && K >= 4) {
                    // Hopf-latitude |z1|^2 = r0^2 + r1^2 crossover (invariant under all L(m,q) & U(1)!)
                    int pa = (int)(rng.next_u64() % (uint64_t)std::min(Psz, 6));
                    int pb = (int)(rng.next_u64() % (uint64_t)Psz);
                    if (pb == pa) pb = (pa + 1) % Psz;
                    std::vector<std::pair<double, int>> oa(K), ob(K);
                    for (int r = 0; r < K; ++r) {
                        oa[r] = {pool[pa].r0[r]*pool[pa].r0[r] + pool[pa].r1[r]*pool[pa].r1[r], r};
                        ob[r] = {pool[pb].r0[r]*pool[pb].r0[r] + pool[pb].r1[r]*pool[pb].r1[r], r};
                    }
                    std::sort(oa.begin(), oa.end());
                    std::sort(ob.begin(), ob.end());
                    int cut = 1 + (int)(rng.next_u64() % (uint64_t)(K - 2));
                    double jitter = 0.08 * spacing;
                    for (int i = 0; i < K; ++i) {
                        const auto& Psrc = (i < cut) ? pool[pa] : pool[pb];
                        int s = (i < cut) ? oa[i].second : ob[i].second;
                        c0[b][i] = Psrc.r0[s] + jitter * rng.normal();
                        c1[b][i] = Psrc.r1[s] + jitter * rng.normal();
                        c2[b][i] = Psrc.r2[s] + jitter * rng.normal();
                        c3[b][i] = Psrc.r3[s] + jitter * rng.normal();
                    }
                } else {
                    int pe = (b < Psz) ? b : (int)(rng.next_u64() % (uint64_t)std::min(Psz, 8));
                    c0[b] = pool[pe].r0; c1[b] = pool[pe].r1; c2[b] = pool[pe].r2; c3[b] = pool[pe].r3;
                    std::vector<double> x0(N), x1(N), x2(N), x3(N), rmax(K, -2.0);
                    expand4(G_mats, G_len, K, c0[b].data(), c1[b].data(), c2[b].data(), c3[b].data(),
                            x0.data(), x1.data(), x2.data(), x3.data());
                    double mcur = exact_max_cos_4d(x0.data(), x1.data(), x2.data(), x3.data(), K, G_len, N, rmax.data());
                    if (op < 8 && K >= 5) {
                        double amp = kick_amp * spacing * (0.6 + 0.9 * rng.uniform());
                        double hcut = mcur - 0.12 * (1.0 - mcur);
                        for (int r = 0; r < K; ++r) {
                            if (rmax[r] >= hcut || rng.uniform() < 0.15) {
                                c0[b][r] += amp * rng.normal(); c1[b][r] += amp * rng.normal();
                                c2[b][r] += amp * rng.normal(); c3[b][r] += amp * rng.normal();
                            }
                        }
                    } else {
                        double amp = kick_amp * spacing * (0.25 + 0.65 * rng.uniform());
                        for (int r = 0; r < K; ++r) {
                            c0[b][r] += amp * rng.normal(); c1[b][r] += amp * rng.normal();
                            c2[b][r] += amp * rng.normal(); c3[b][r] += amp * rng.normal();
                        }
                    }
                }
            }
        }

        #pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < B; ++b) {
            std::vector<double> x0(N), x1(N), x2(N), x3(N);
            cmu[b] = relax_4d_one(c0[b], c1[b], c2[b], c3[b], G_mats, G_len, K, N, spacing,
                                  lse_stages, lse_iters, (gen == 0), x0, x1, x2, x3);
        }

        std::vector<Elite> merged = pool;
        for (int b = 0; b < B; ++b) merged.push_back({cmu[b], c0[b], c1[b], c2[b], c3[b]});
        std::sort(merged.begin(), merged.end(), [](const Elite& a, const Elite& b) { return a.mu < b.mu; });
        pool.clear();
        for (const auto& cand : merged) {
            bool dup = false;
            for (const auto& e : pool) if (std::abs(cand.mu - e.mu) < 2e-6) { dup = true; break; }
            if (!dup) { pool.push_back(cand); if ((int)pool.size() >= E_max) break; }
        }
    }

    int ne = (int)pool.size();
    *out_n_elites = ne;
    for (int e = 0; e < ne; ++e) {
        elites_mu[e] = pool[e].mu;
        double* dst = elites_out + (size_t)e * K * 4;
        for (int r = 0; r < K; ++r) {
            dst[4*r] = pool[e].r0[r]; dst[4*r+1] = pool[e].r1[r];
            dst[4*r+2] = pool[e].r2[r]; dst[4*r+3] = pool[e].r3[r];
        }
    }
}
