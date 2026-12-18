// Zen-5 AVX-512 Multi-D Complex & Polar-Suspended Hopf Fibration Engine (D = 4..10)
// Supports:
//   - Even D: Complex Hopf L(m; 1, 1, ..., 1) (n_poles = 0)
//   - Odd  D: Odd-order Hopf C_m(1, 1, ..., 1) with x_D invariant + n_poles in {0, 1, 2} poles at (0,...,0,+-1)!
//   - Odd  D: Even-order Suspended Hopf S_{2k}(1, 1, ..., 1) with x_D -> (-1)^g x_D + n_poles in {0, 2}!
//
// Compile:
//   g++ -O3 -march=znver5 -mtune=znver5 -mprefer-vector-width=512 -ffp-contract=fast -fopenmp -shared \
//       -o spherical_codes\build\tammes_hopf_cpu.dll spherical_codes\src\tammes_hopf_cpu.cpp

#include <cmath>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <vector>
#include <omp.h>

#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

struct Xor64 {
    uint64_t s;
    explicit Xor64(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next() {
        uint64_t x = s; x ^= x << 13; x ^= x >> 7; x ^= x << 17; s = x; return x;
    }
    inline double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    inline double normal() {
        double u1 = std::max(1e-15, uniform()), u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.28318530717958647692 * u2);
    }
};

struct HopfCfg {
    int D, K, n_poles, M, flip_last;
    // Precomputed rotation cos/sin for g = 0..M-1
    double cs[64], sn[64], sg[64];
    // Pole z-signs (+1, -1)
    double pole_sgn[2];
};

static inline void proj_unit(double* v, int D) {
    double n2 = 0.0;
    for (int d = 0; d < D; ++d) n2 += v[d] * v[d];
    double inv = 1.0 / std::sqrt(n2 + 1e-30);
    for (int d = 0; d < D; ++d) v[d] *= inv;
}

static inline void rot_apply(const HopfCfg& cfg, int g, const double* x, double* out) {
    const int D = cfg.D;
    const double c = cfg.cs[g], s = cfg.sn[g];
    for (int p = 0; p + 1 < D; p += 2) {
        double a = x[p], b = x[p + 1];
        out[p]     = c * a - s * b;
        out[p + 1] = s * a + c * b;
    }
    if (D & 1) out[D - 1] = cfg.sg[g] * x[D - 1];
}

// Compute exact max pairwise cosine across all free reps + fixed poles
static double hopf_exact_mu(const HopfCfg& cfg, const double* R) {
    const int D = cfg.D, K = cfg.K, M = cfg.M, np = cfg.n_poles;
    double mu = -2.0;
    double rx[12];

    for (int i = 0; i < K; ++i) {
        const double* xi = R + i * D;
        // Against poles (0,...,0, +-1): dot is simply pole_sgn * xi[D-1] (invariant under C_m, flips sign under S_{2k})
        for (int p = 0; p < np; ++p) {
            double d = cfg.pole_sgn[p] * xi[D - 1];
            if (d > mu) mu = d;
            if (cfg.flip_last && -d > mu) mu = -d;
        }
        // Against all rotated images of j = 0..K-1
        for (int g = 0; g < M; ++g) {
            const double c = cfg.cs[g], s = cfg.sn[g], sg = cfg.sg[g];
            for (int j = 0; j < K; ++j) {
                if (g == 0 && j == i) continue;
                const double* xj = R + j * D;
                double dot = 0.0;
                for (int p = 0; p + 1 < D; p += 2) {
                    dot += xi[p] * (c * xj[p] - s * xj[p + 1]) + xi[p + 1] * (s * xj[p] + c * xj[p + 1]);
                }
                if (D & 1) dot += xi[D - 1] * (sg * xj[D - 1]);
                if (dot > mu) mu = dot;
            }
        }
    }
    (void)rx;
    return mu;
}

// Evaluate Hertzian overlap (obj==0, param=c_cut) or Shifted-LSE (obj==1, param=beta) + exact tangent gradient!
// Note: gradient is w.r.t. the K free reps R[K * D] (poles are fixed 0-DOF!).
static double hopf_eval_grad(
    const HopfCfg& cfg, const double* R, int obj_type, double param, double mu_shift,
    double* grad, double& mu_out
) {
    const int D = cfg.D, K = cfg.K, M = cfg.M, np = cfg.n_poles;
    std::memset(grad, 0, (size_t)K * D * sizeof(double));
    double mu = hopf_exact_mu(cfg, R);
    mu_out = mu;
    double ref = (obj_type == 1) ? mu : param;
    double val = 0.0, w_tot = 0.0;

    for (int i = 0; i < K; ++i) {
        const double* xi = R + i * D;
        double gi[12] = {0};

        // Pole interactions (multiplicity 1 per orbit rep; counted once per rep since poles are fixed!)
        // Wait: in full N-point energy, each point of orbit i interacts with each pole (M pairs per pole).
        // Pair (i, j) across full N-point energy has M copies of each (i, g*j) pair, so dividing total
        // energy by M gives weight 1 for pole pairs AND weight 1/2 (or 1 when summing both i->j and j->i)
        // for rep-rep pairs! Specifically:
        //   E_full / M = (1/2) sum_{i,j,g} phi(<x_i, R_g x_j>) + sum_{i, p} phi(<x_i, pole_p>)
        // Since d/dx_i of (1/2) sum_{a,b,g} phi(<x_a, R_g x_b>) = sum_{(j,g)!=(i,0)} phi'(<x_i, R_g x_j>) R_g x_j,
        // the pole term has EXACT matching coefficient 1.0 * phi'(<x_i, pole_p>) * pole_p!
        for (int p = 0; p < np; ++p) {
            double ps = cfg.pole_sgn[p];
            double dot = ps * xi[D - 1];
            if (obj_type == 0) {
                double ov = dot - ref;
                if (ov > 0.0) {
                    val += ov * ov;
                    gi[D - 1] += 2.0 * ov * ps; // Wait: 0.5*ov^2 for pairs -> 1.0*ov^2 for pole -> deriv = 2*ov*ps?
                    // Check: E_pair = 0.5 * sum_{i,j,g} 0.5*ov^2 => dE/dx_i = sum ov * R_g x_j.
                    // E_pole = sum_{i,p} 0.5*ov^2 => dE/dx_i = ov * pole_p! Exact factor is 1.0!
                    gi[D - 1] -= ov * ps; // fix to exact 1.0 * ov * ps
                    val -= 0.5 * ov * ov;
                }
            } else {
                double arg = param * (dot - ref);
                if (arg > -35.0) {
                    double w = std::exp(std::min(arg, 35.0));
                    w_tot += w;
                    gi[D - 1] += w * ps;
                }
            }
        }

        // Orbit rep-rep interactions
        for (int g = 0; g < M; ++g) {
            const double c = cfg.cs[g], s = cfg.sn[g], sg = cfg.sg[g];
            for (int j = 0; j < K; ++j) {
                if (g == 0 && j == i) continue;
                const double* xj = R + j * D;
                double rj[12], dot = 0.0;
                for (int p = 0; p + 1 < D; p += 2) {
                    rj[p]     = c * xj[p] - s * xj[p + 1];
                    rj[p + 1] = s * xj[p] + c * xj[p + 1];
                    dot += xi[p] * rj[p] + xi[p + 1] * rj[p + 1];
                }
                if (D & 1) {
                    rj[D - 1] = sg * xj[D - 1];
                    dot += xi[D - 1] * rj[D - 1];
                }
                if (obj_type == 0) {
                    double ov = dot - ref;
                    if (ov > 0.0) {
                        val += 0.25 * ov * ov;
                        for (int d = 0; d < D; ++d) gi[d] += ov * rj[d];
                    }
                } else {
                    double arg = param * (dot - ref);
                    if (arg > -35.0) {
                        double w = std::exp(std::min(arg, 35.0));
                        w_tot += 0.5 * w;
                        for (int d = 0; d < D; ++d) gi[d] += w * rj[d];
                    }
                }
            }
        }

        // Project to tangent space T_{x_i} S^{D-1}
        double rad = 0.0;
        for (int d = 0; d < D; ++d) rad += gi[d] * xi[d];
        for (int d = 0; d < D; ++d) grad[i * D + d] = gi[d] - rad * xi[d];
    }

    if (obj_type == 1) {
        double inv_w = 1.0 / std::max(1e-30, w_tot);
        for (int idx = 0; idx < K * D; ++idx) grad[idx] *= inv_w;
        val = ref + std::log(std::max(1e-30, w_tot)) / param;
    }
    return val;
}

// L-BFGS on (S^{D-1})^K
static double hopf_lbfgs(
    const HopfCfg& cfg, double* R, int obj_type, double param, int max_iters, double max_ang, double etol
) {
    const int dim = cfg.K * cfg.D;
    const int Mh = 10;
    std::vector<double> G(dim), Gn(dim), T(dim), dir(dim);
    std::vector<double> S(Mh * dim), Y(Mh * dim), rho(Mh), alpha(Mh);

    double mu = 1.0;
    double f = hopf_eval_grad(cfg, R, obj_type, param, 0.0, G.data(), mu);
    if (f <= etol) return mu;

    int hist = 0, head = 0;
    for (int it = 0; it < max_iters; ++it) {
        if (f <= etol) break;
        double g2 = 0.0;
        for (int j = 0; j < dim; ++j) { dir[j] = G[j]; g2 += G[j] * G[j]; }
        if (g2 < 1e-24) break;

        for (int k = hist - 1; k >= 0; --k) {
            int idx = (head - 1 - (hist - 1 - k) + Mh * 100) % Mh;
            double dot = 0.0;
            for (int j = 0; j < dim; ++j) dot += S[idx * dim + j] * dir[j];
            alpha[k] = rho[idx] * dot;
            for (int j = 0; j < dim; ++j) dir[j] -= alpha[k] * Y[idx * dim + j];
        }
        double gamma = 1.0;
        if (hist > 0) {
            int last = (head - 1 + Mh) % Mh;
            double sy = 0.0, yy = 0.0;
            for (int j = 0; j < dim; ++j) {
                sy += S[last * dim + j] * Y[last * dim + j];
                yy += Y[last * dim + j] * Y[last * dim + j];
            }
            if (yy > 1e-30 && sy > 0.0) gamma = sy / yy;
        }
        for (int j = 0; j < dim; ++j) dir[j] = -gamma * dir[j];
        for (int k = 0; k < hist; ++k) {
            int idx = (head - hist + k + Mh * 100) % Mh;
            double dot = 0.0;
            for (int j = 0; j < dim; ++j) dot += Y[idx * dim + j] * dir[j];
            double ab = alpha[k] + rho[idx] * dot;
            for (int j = 0; j < dim; ++j) dir[j] -= S[idx * dim + j] * ab;
        }

        // Tangent project dir
        double dg = 0.0, dmax = 0.0;
        for (int i = 0; i < cfg.K; ++i) {
            double rad = 0.0, dn2 = 0.0;
            for (int d = 0; d < cfg.D; ++d) rad += dir[i * cfg.D + d] * R[i * cfg.D + d];
            for (int d = 0; d < cfg.D; ++d) {
                double v = dir[i * cfg.D + d] - rad * R[i * cfg.D + d];
                dir[i * cfg.D + d] = v;
                dg += v * G[i * cfg.D + d];
                dn2 += v * v;
            }
            if (std::sqrt(dn2) > dmax) dmax = std::sqrt(dn2);
        }
        if (dg >= 0.0) {
            hist = 0; dg = -g2; dmax = 0.0;
            for (int i = 0; i < cfg.K; ++i) {
                double dn2 = 0.0;
                for (int d = 0; d < cfg.D; ++d) { dir[i * cfg.D + d] = -G[i * cfg.D + d]; dn2 += G[i * cfg.D + d] * G[i * cfg.D + d]; }
                if (std::sqrt(dn2) > dmax) dmax = std::sqrt(dn2);
            }
        }

        double step = (dmax > max_ang) ? (max_ang / dmax) : 1.0;
        bool ok = false;
        double fn = f, mun = mu;
        for (int ls = 0; ls < 12; ++ls) {
            for (int i = 0; i < cfg.K; ++i) {
                for (int d = 0; d < cfg.D; ++d) T[i * cfg.D + d] = R[i * cfg.D + d] + step * dir[i * cfg.D + d];
                proj_unit(&T[i * cfg.D], cfg.D);
            }
            fn = hopf_eval_grad(cfg, T.data(), obj_type, param, 0.0, Gn.data(), mun);
            if (fn <= f + 1e-4 * step * dg) { ok = true; break; }
            step *= 0.45;
        }
        if (!ok) {
            if (hist > 0) { hist = 0; continue; }
            break;
        }

        double sy = 0.0;
        for (int j = 0; j < dim; ++j) {
            double sj = T[j] - R[j], yj = Gn[j] - G[j];
            S[head * dim + j] = sj; Y[head * dim + j] = yj;
            sy += sj * yj;
        }
        if (sy > 1e-24) {
            rho[head] = 1.0 / sy;
            head = (head + 1) % Mh;
            if (hist < Mh) ++hist;
        }
        std::memcpy(R, T.data(), dim * sizeof(double));
        std::memcpy(G.data(), Gn.data(), dim * sizeof(double));
        f = fn; mu = mun;
    }
    return mu;
}

static double relax_hopf_one(const HopfCfg& cfg, double* R, int n_lse_iters, bool bisect) {
    const int dim = cfg.K * cfg.D;
    std::vector<double> best(dim);
    double best_mu = hopf_exact_mu(cfg, R);
    std::memcpy(best.data(), R, dim * sizeof(double));

    auto keep = [&](double m) {
        if (m < best_mu) { best_mu = m; std::memcpy(best.data(), R, dim * sizeof(double)); }
    };

    // Smooth-to-sharp LSE continuation
    keep(hopf_lbfgs(cfg, R, 1, 8.0, 45, 0.35, -1e30));
    double gap = std::max(1e-3, 1.0 - std::min(0.999, best_mu));
    const double mults[4] = {10.0, 32.0, 100.0, 320.0};
    for (int st = 0; st < 4; ++st) {
        double beta = std::min(5000.0, mults[st] / gap);
        keep(hopf_lbfgs(cfg, R, 1, beta, n_lse_iters, 0.25, -1e30));
        gap = std::max(1e-3, 1.0 - std::min(0.999, best_mu));
    }

    // Tight Hertzian minimax bisection endgame
    if (bisect) {
        std::memcpy(R, best.data(), dim * sizeof(double));
        double hi = best_mu;
        double delta = std::max(1e-5, 0.008 * (1.0 - hi));
        for (int bi = 0; bi < 12; ++bi) {
            double c_try = hi - delta;
            double m = hopf_lbfgs(cfg, R, 0, c_try, 75, 0.12, 1e-20);
            if (m < best_mu) {
                keep(m); hi = m;
                if (m <= c_try + 1e-9) delta = std::min(delta * 1.4, 0.015 * (1.0 - hi));
                else delta *= 0.5;
            } else {
                std::memcpy(R, best.data(), dim * sizeof(double));
                delta *= 0.45;
                if (delta < 1e-9) break;
            }
        }
    }
    std::memcpy(R, best.data(), dim * sizeof(double));
    return best_mu;
}

EXPORT void batch_hopf_cpu(
    double* elites_out,  // (E_max, K, D)
    double* elites_mu,   // (E_max,)
    int* out_ne,
    int D, int K, int n_poles, int M, int flip_last,
    int B, int n_gens, int E_max, int lse_iters, int n_threads, uint64_t seed
) {
    omp_set_num_threads(n_threads > 0 ? n_threads : 16);
    HopfCfg cfg;
    cfg.D = D; cfg.K = K; cfg.n_poles = n_poles; cfg.M = M; cfg.flip_last = flip_last;
    cfg.pole_sgn[0] = 1.0; cfg.pole_sgn[1] = -1.0;
    for (int g = 0; g < M; ++g) {
        double ang = 6.28318530717958647692 * (double)g / (double)M;
        cfg.cs[g] = std::cos(ang);
        cfg.sn[g] = std::sin(ang);
        cfg.sg[g] = (flip_last && (g & 1)) ? -1.0 : 1.0;
    }

    const int dim = K * D;
    std::vector<double> pop((size_t)B * dim);
    std::vector<double> mus(B, 2.0);
    std::vector<std::vector<double>> archive;
    std::vector<double> arch_mu;

    for (int gen = 0; gen < n_gens; ++gen) {
        #pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < B; ++b) {
            Xor64 rng(seed + (uint64_t)gen * 1000003ULL + (uint64_t)b * 7919ULL);
            double* Rb = &pop[(size_t)b * dim];
            if (gen == 0 || archive.empty() || b >= (3 * B) / 4) {
                for (int i = 0; i < K; ++i) {
                    for (int d = 0; d < D; ++d) Rb[i * D + d] = rng.normal();
                    proj_unit(Rb + i * D, D);
                }
            } else {
                int pi = b % (int)archive.size();
                std::memcpy(Rb, archive[pi].data(), dim * sizeof(double));
                double gap = std::max(1e-3, 1.0 - arch_mu[0]);
                double amp = (0.08 + 0.25 * rng.uniform()) * std::sqrt(gap);
                bool local_k = (b % 2 == 0);
                for (int i = 0; i < K; ++i) {
                    if (!local_k || rng.uniform() < 0.35) {
                        for (int d = 0; d < D; ++d) Rb[i * D + d] += amp * rng.normal();
                        proj_unit(Rb + i * D, D);
                    }
                }
            }
            mus[b] = relax_hopf_one(cfg, Rb, lse_iters, (gen == n_gens - 1));
        }

        // Update diverse archive
        std::vector<int> ord(B);
        for (int b = 0; b < B; ++b) ord[b] = b;
        std::sort(ord.begin(), ord.end(), [&](int a, int b) { return mus[a] < mus[b]; });
        for (int idx : ord) {
            if ((int)archive.size() >= E_max * 2 && mus[idx] >= arch_mu.back()) break;
            bool dup = false;
            for (double am : arch_mu) if (std::abs(am - mus[idx]) < 1e-6) { dup = true; break; }
            if (dup) continue;
            std::vector<double> v(&pop[(size_t)idx * dim], &pop[(size_t)idx * dim] + dim);
            archive.push_back(std::move(v));
            arch_mu.push_back(mus[idx]);
            // Keep sorted
            int k = (int)arch_mu.size() - 1;
            while (k > 0 && arch_mu[k] < arch_mu[k - 1]) {
                std::swap(arch_mu[k], arch_mu[k - 1]);
                std::swap(archive[k], archive[k - 1]);
                --k;
            }
            if ((int)arch_mu.size() > E_max * 2) { arch_mu.pop_back(); archive.pop_back(); }
        }
    }

    int ne = std::min(E_max, (int)archive.size());
    // Final parallel bisection polish on top ne elites
    #pragma omp parallel for schedule(dynamic, 1)
    for (int e = 0; e < ne; ++e) {
        double m = relax_hopf_one(cfg, archive[e].data(), 40, true);
        if (m < arch_mu[e]) arch_mu[e] = m;
    }
    std::vector<int> eord(ne);
    for (int e = 0; e < ne; ++e) eord[e] = e;
    std::sort(eord.begin(), eord.end(), [&](int a, int b) { return arch_mu[a] < arch_mu[b]; });

    *out_ne = ne;
    for (int i = 0; i < ne; ++i) {
        elites_mu[i] = arch_mu[eord[i]];
        std::memcpy(elites_out + (size_t)i * dim, archive[eord[i]].data(), dim * sizeof(double));
    }
}
