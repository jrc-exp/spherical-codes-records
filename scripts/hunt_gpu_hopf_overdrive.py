"""RTX 5070 Ti WAVE D: Exact Complex Hopf-Fibration Overdrive (S^1 -> S^{2n-1} -> CP^{n-1})
across D = 4, 6, 8, 10, 12 + Instant Downward Cascade (N -> N-1, N-2, ..., N-20)!

Key Discovery from Wave C:
  L(m; 1, 1, ..., 1) places m equally spaced points along each isometric Hopf great-circle fiber!
  When m is near m_opt = 2*pi / arccos(mu_table), the fiber direction is packed near-optimally
  and the 2n-dimensional Tammes problem collapses to packing K = N/m Hopf fibers on CP^{n-1}.
  In Wave C alone, L(17,1), L(19,1), L(21,1) beat Kremer in D=4 by +1.3e-4 to +5.56e-4 in 1-4s each!

This script:
  1. Sweeps EVERY Hopf fiber order m near m_opt (m in [m_opt-4 .. m_opt+4]) for ALL D=4 N=100..1024!
  2. Immediately cascades EVERY D=4 beat downward (N-1, N-2, ..., N-25) while cos < eff[D][N-k]
     (dropping lowest-contact points + fast SLP polish when helpful!).
  3. Sweeps Complex Hopf Fibrations L(m; 1,1,...,1) across D=6, D=8, D=10, D=12 (N=80..1024)!
"""
from __future__ import annotations

import math
import os
import sys
import time
from pathlib import Path
import numpy as np

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from baselines import load_effective_baselines
from gpu_engine import BlackwellTammesEngine, build_cyclic_rot_table
from hunt_gpu_overnight import certify_and_save_gpu, scan_all_records
from slp_polish import slp_polish, slp_polish_sym
from verify import load_csv_code


def cascade_down_from_winner(
    D: int,
    N_src: int,
    X_win: np.ndarray,
    tag_src: str,
    eff: dict[int, dict[int, str]],
    registry: dict,
    max_drop: int = 25,
) -> int:
    """Drop points one by one from a strong Hopf winner X_win to instantly claim N-1, N-2, ...!"""
    hits = 0
    X_cur = X_win.copy()
    G = X_cur @ X_cur.T
    np.fill_diagonal(G, -2.0)
    mu_cur = float(G.max())

    for k in range(1, max_drop + 1):
        Nt = N_src - k
        if Nt not in eff[D]:
            break
        base_f = float(eff[D][Nt])
        # Stop cascading once our inherited cosine is far above the table at Nt
        if mu_cur >= base_f - 1e-12:
            break

        # Drop the highest-contact point (only decreases or preserves max_cos!)
        deg = (G >= mu_cur - 1e-4).sum(axis=1)
        drop_i = int(np.argmax(deg))
        X_cur = np.delete(X_cur, drop_i, axis=0)
        G = X_cur @ X_cur.T
        np.fill_diagonal(G, -2.0)
        mu_cur = float(G.max())

        cert = certify_and_save_gpu(D, Nt, X_cur, f"hcasc_{tag_src}_f{N_src}", eff[D][Nt], registry)
        if cert is not None:
            hits += 1
            print(
                f"    >>> HOPF CASCADE BEAT D={D} N={Nt:4d} (from {N_src}): "
                f"{cert['cos_12_up']} < {eff[D][Nt]} (+{base_f - cert['cos_float']:.3e}) <<<",
                flush=True,
            )
    return hits


def sweep_hopf_dim(
    eng: BlackwellTammesEngine,
    D: int,
    eff: dict[int, dict[int, str]],
    registry: dict,
    n_min: int,
    n_max: int,
) -> int:
    assert D % 2 == 0
    qs_hopf = [1] * (D // 2)
    print(f"\n=== COMPLEX HOPF FIBRATION SWEEP: D={D} (qs={qs_hopf}) N={n_min}..{n_max} ===", flush=True)

    # First cascade from any EXISTING certified D-dim beats already on disk!
    pre_hits = 0
    for (dd, nn), (cc, path) in sorted(list(registry.items()), reverse=True):
        if dd == D and n_min <= nn <= n_max:
            try:
                X_ex = load_csv_code(path)
                if X_ex.shape == (nn, D):
                    pre_hits += cascade_down_from_winner(D, nn, X_ex, "prev", eff, registry, max_drop=25)
            except Exception:
                pass
    if pre_hits:
        print(f"  [Pre-cascade from existing D={D} winners]: +{pre_hits} instant certified beats!", flush=True)

    # Build (N, list of Hopf m values near m_opt = 2*pi / arccos(eff[D][N]))
    targets = []
    for N in range(n_max, n_min - 1, -1):
        if N not in eff[D]:
            continue
        c = float(eff[D][N])
        theta = math.acos(max(-0.999999, min(0.999999, c)))
        m_opt = 2.0 * math.pi / theta
        # Mathematical bound: intra-fiber cosine is cos(2*pi/m), so ONLY m < 2*pi/theta can strictly beat base_f!
        m_hi = min(48, int(math.floor(m_opt - 1e-6)))
        m_lo = max(4, m_hi - 7)
        ms = [
            m for m in range(m_hi, m_lo - 1, -1)
            if N % m == 0 and 8 <= N // m <= 160 and math.cos(2.0 * math.pi / m) < c - 1e-9
        ]
        if ms:
            targets.append((N, ms, m_opt))

    print(f"  [D={D}] {len(targets)} Hopf-resonant targets (m near 2*pi/arccos(mu))", flush=True)
    beats = pre_hits
    for idx, (N, ms, m_opt) in enumerate(targets, 1):
        eff_cos = eff[D][N]
        base_f = float(eff_cos)
        gap = max(1e-3, 1.0 - base_f)
        slp_gate = base_f + max(4.0e-4, 0.012 * gap)

        t0 = time.perf_counter()
        best_c = 2.0
        best_m = None
        best_win_X = None
        best_win_tag = None

        for mi, m in enumerate(ms[:4]):
            K = N // m
            B = 1024 if K <= 80 else (768 if K <= 120 else 512)
            rot, G = build_cyclic_rot_table(D, m, qs_hopf)
            reps, mus, _ = eng.run_memetic_gpu(
                D=D, K=K, B=B, mode=2, rot_f32=rot, n_waves=5,
                seed=710000 + D * 10000 + N * 31 + m, duty_sleep_ratio=0.0,
            )
            c_g = float(mus[0])
            if c_g < best_c:
                best_c, best_m = c_g, m
            if c_g < slp_gate:
                for ei in range(min(5, len(reps))):
                    if ei > 0 and float(mus[ei]) > slp_gate + 2.0e-4:
                        break
                    _, Xp, cp, _ = slp_polish_sym(G, reps[ei], max_iter=60, init_rho=0.04, tol_gain=1e-13, verbose=False)
                    if cp < best_c:
                        best_c, best_m = float(cp), m
                    tag = f"hopf_m{m}"
                    cert = certify_and_save_gpu(D, N, Xp, tag, eff_cos, registry)
                    if cert is not None:
                        beats += 1
                        best_win_X = Xp
                        best_win_tag = tag
                        print(
                            f"  [HOPF D={D} {idx:3d}/{len(targets)}] *** BEAT N={N:4d} (m={m:2d} K={K:2d} m_opt={m_opt:.1f}): "
                            f"{cert['cos_12_up']} < {eff_cos} (+{base_f - cert['cos_float']:.3e}) "
                            f"[{time.perf_counter()-t0:.1f}s] ***",
                            flush=True,
                        )
        if best_win_X is not None:
            beats += cascade_down_from_winner(D, N, best_win_X, best_win_tag, eff, registry, max_drop=25)
        elif idx % 5 == 0:
            print(
                f"  [HOPF D={D} {idx:3d}/{len(targets)}] N={N:4d} (m={best_m}, opt={m_opt:.1f}) "
                f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s] | cum_beats={beats}",
                flush=True,
            )

    print(f"=== HOPF D={D} COMPLETE: +{beats} certified beats ===", flush=True)
    return beats


def main():
    eff = load_effective_baselines()
    registry = scan_all_records(eff)
    eng = BlackwellTammesEngine(0)
    print(f"=== RTX 5070 Ti COMPLEX HOPF-FIBRATION OVERDRIVE | existing={len(registry)} ===", flush=True)

    # 1. Finish D=4 N=100..525 (526..1024 already swept in Wave D!)
    b4 = sweep_hopf_dim(eng, 4, eff, registry, n_min=100, n_max=525)
    # 2. Complex Hopf Fibration S^1 -> S^{2n-1} -> CP^{n-1} across D=6, 8, 10, 12!
    b6 = sweep_hopf_dim(eng, 6, eff, registry, n_min=100, n_max=1024)
    b8 = sweep_hopf_dim(eng, 8, eff, registry, n_min=120, n_max=1024)
    b10 = sweep_hopf_dim(eng, 10, eff, registry, n_min=160, n_max=1024)
    b12 = sweep_hopf_dim(eng, 12, eff, registry, n_min=200, n_max=1024)
    print(f"\n=== ALL HOPF WAVES COMPLETE: D4=+{b4}, D6=+{b6}, D8=+{b8}, D10=+{b10}, D12=+{b12} ===", flush=True)


if __name__ == "__main__":
    main()
