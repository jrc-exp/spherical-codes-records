"""Round-3 Local 9800X3D CPU Overdrive (16T AVX-512 + 16-proc HiGHS-DS):
  - Part 1: Brand-new untouched band D=3 N=250..499 (250 targets! ~5-8s/target on 9800X3D)
            using v5 B=384, 9 gens, multi-subgroup escalation (D5/S10->C5, D3/S6->C3, T->D2&C3, D6->D3&C6)
            + parallel N+1 -> N deletion cascades!
  - Part 2: Parallel N+1 -> N cascade across ALL 153+ D=3 N=500..1024 winners (including all 40 new R2 wins!)
  - Part 3: Multi-seed Ultra-Deep Strike (B=640, 11 gens, 24 HiGHS polishes) on the 180 closest remaining
            D=3 N=500..1024 near-misses!
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from baselines import load_effective_baselines
from engine import SUBGROUP_MAP_S2, enumerate_orbit_decompositions
from hunt_v5_overnight import (
    REC_V5,
    WAVE1_GROUPS_S2,
    _cascade_drop_worker,
    _release_slp_worker,
    _worker_init,
    certify_and_save,
    compute_d3_priority_order,
    run_v5_group,
    scan_existing_records,
)
from hunt_v5_round2 import deep_subgroup_escalation, load_closest_nearmisses
from verify import load_csv_code


def scan_all_d3(eff: dict[int, dict[int, str]]) -> dict[tuple[int, int], tuple[float, Path]]:
    registry = scan_existing_records(eff)
    for extra in (ROOT / "records_gpu", ROOT / "records_colab"):
        if not extra.exists():
            continue
        for p in extra.glob("*.csv"):
            parts = p.stem.split("_")
            if len(parts) >= 2 and parts[0].startswith("d") and parts[1].startswith("n"):
                try:
                    D, N = int(parts[0][1:]), int(parts[1][1:])
                    if D in eff and N in eff[D]:
                        X = load_csv_code(p)
                        if X.shape == (N, D):
                            G = X @ X.T; np.fill_diagonal(G, -2.0)
                            c = float(G.max())
                            if c < float(eff[D][N]) - 1e-12:
                                if (D, N) not in registry or c < registry[(D, N)][0]:
                                    registry[(D, N)] = (c, p)
                except Exception:
                    pass
    return registry


def run_cascade_pass(eff, pool, registry, n_min: int, n_max: int, tag_prefix: str) -> int:
    hits = 0
    for rnd in range(2):
        tasks = []
        for Nt in range(n_max - 1, n_min - 1, -1):
            if (3, Nt) not in registry and (3, Nt + 1) in registry:
                _, p_par = registry[(3, Nt + 1)]
                tasks.append((Nt, load_csv_code(p_par), f"{tag_prefix}_from{Nt+1}", 50))
        if not tasks:
            break
        print(f"  [Cascade {tag_prefix} rnd {rnd+1}] {len(tasks)} targets across 16 parallel HiGHS workers...", flush=True)
        rnd_hits = 0
        for Nt, tag, cp, Xp in pool.map(_cascade_drop_worker, tasks):
            if Xp is None:
                continue
            cert = certify_and_save(3, Nt, Xp, tag, eff[3][Nt], registry)
            if cert is not None:
                hits += 1
                rnd_hits += 1
                print(
                    f"  *** CASCADE BEAT D=3 N={Nt:4d} ({tag}): {cert['cos_12_up']} < {eff[3][Nt]} "
                    f"(+{float(eff[3][Nt]) - cert['cos_float']:.3e}) ***",
                    flush=True,
                )
        if rnd_hits == 0:
            break
    return hits


def main():
    eff = load_effective_baselines()
    registry = scan_all_d3(eff)
    n_d3 = sum(1 for (d, _) in registry if d == 3)
    print(f"=== ROUND-3 9800X3D CPU OVERDRIVE | existing D=3 beats: {n_d3} ===", flush=True)

    tot_beats = 0
    with ProcessPoolExecutor(max_workers=16, initializer=_worker_init) as pool:
        list(pool.map(abs, range(16)))

        # ---------------- PART 1: Cascade ALL new Round-2 D=3 N=500..1024 winners! ----------------
        c0 = run_cascade_pass(eff, pool, registry, 500, 1024, "r3c")
        tot_beats += c0
        print(f"[Part 1 Cascade N=500..1024]: +{c0} new beats", flush=True)

        # ---------------- PART 2: Brand-New Untouched Band D=3 N=250..499! ----------------
        order_low = compute_d3_priority_order(eff, 250, 499)
        todo_low = [N for N in order_low if (3, N) not in registry]
        print(f"\n=== PART 2: Brand-New D=3 N=250..499 Chiral+Subgroup Sweep ({len(todo_low)} targets) ===", flush=True)
        p2_beats = 0
        t_p2 = time.perf_counter()

        for idx, N in enumerate(todo_low, 1):
            eff_cos = eff[3][N]
            base_f = float(eff_cos)
            gap = max(1e-4, 1.0 - base_f)
            slp_gate = base_f + max(3.5e-5, 0.006 * gap)

            cands = []
            for gname in WAVE1_GROUPS_S2:
                for di, d in enumerate(enumerate_orbit_decompositions(gname, N, max_decomps=3)):
                    K = len(d["fixed"]) + d["n_gen"]
                    if K <= 200 and d["n_gen"] >= 3:
                        cands.append((gname, di, d, K))
                if len(cands) >= 6:
                    break
            cands = cands[:6]

            t0 = time.perf_counter()
            best_c = 2.0
            best_X = None
            best_g = None
            best_cert = None

            for ci, (gname, di, d, K) in enumerate(cands):
                B = 384 if K <= 110 else 256
                gens = 9 if K <= 110 else 8
                pol_res, _, _, _, _ = run_v5_group(
                    N=N, decomp=d, eff_cos=eff_cos, pool=pool,
                    B=B, n_gens=gens, lse_iters=120, n_pol=16,
                    slp_gate=slp_gate, slp_max_iter=55,
                    n_threads=16, seed=3300000 + N * 137 + ci * 23,
                    force_polish=(ci < 2),
                )
                if pol_res is not None:
                    c_p, _, X_p, _ = pol_res
                    if c_p < best_c:
                        best_c, best_X, best_g = c_p, X_p, gname
                    cert = certify_and_save(3, N, X_p, f"r3_{gname}_{di}", eff_cos, registry)
                    if cert is not None:
                        best_cert = cert
                        if (base_f - best_c) > 3.0e-6:
                            break

            if best_X is not None and best_g in SUBGROUP_MAP_S2 and best_c < base_f + 2.0e-5:
                c_s, X_s, cert_s = deep_subgroup_escalation(
                    N, best_g, best_X, best_c, eff_cos, pool, registry, seed=3900000 + N * 29,
                )
                if c_s < best_c and X_s is not None:
                    best_c, best_X = c_s, X_s
                if cert_s is not None:
                    best_cert = cert_s

            if best_cert is None and best_X is not None and best_c < base_f + 5.0e-6:
                _, _, c_rel, X_rel, _ = _release_slp_worker((N, best_X, f"r3rel_{best_g}", 60, 0.015))
                if c_rel < best_c:
                    best_c, best_X = c_rel, X_rel
                cert_r = certify_and_save(3, N, X_rel, f"r3rel_{best_g}", eff_cos, registry)
                if cert_r is not None:
                    best_cert = cert_r

            if best_cert is not None:
                p2_beats += 1
                tot_beats += 1
            dt = time.perf_counter() - t0
            mark = "*** BEAT ***" if best_cert else "miss"
            print(
                f"  [R3-LOW {idx:3d}/{len(todo_low)}] N={N:4d} {mark:12s} grp={str(best_g):4s} "
                f"margin={base_f-best_c:+.3e} [{dt:4.1f}s] | low_beats={p2_beats}",
                flush=True,
            )

        c1 = run_cascade_pass(eff, pool, registry, 250, 500, "r3low")
        tot_beats += c1
        print(f"=== PART 2 COMPLETE: +{p2_beats + c1} new D=3 N=250..499 beats in {(time.perf_counter()-t_p2)/60.0:.1f} min ===", flush=True)

        # ---------------- PART 3: Ultra-Deep Fresh-Seed Re-Strike on Closest 180 Unbeaten N=500..1024 ----------------
        registry = scan_all_d3(eff)
        ranked = load_closest_nearmisses(eff, registry)
        # Skip exact ties (margin > -1e-11) and focus on real close near-misses (-1e-11 down to -1.5e-5)!
        targets_p3 = [(m, N, g) for (m, N, g) in ranked if m < -1e-10][:180]
        print(f"\n=== PART 3: Ultra-Deep B=640 Fresh-Seed Re-Strike ({len(targets_p3)} closest D=3 N=500..1024) ===", flush=True)
        p3_beats = 0
        for idx, (prev_m, N, prev_g) in enumerate(targets_p3, 1):
            if (3, N) in registry:
                continue
            eff_cos = eff[3][N]
            base_f = float(eff_cos)
            gap = max(1e-4, 1.0 - base_f)
            slp_gate = base_f + max(2.5e-5, 0.006 * gap)

            # Emphasize chiral D5/S10/D3/S6/C5/T/D6 with brand-new random seeds!
            g_order = [g for g in ("D5", "S10", "D3", "S6", "C5", "T", "D6", "D4", "D2") if g != prev_g]
            if prev_g in WAVE1_GROUPS_S2:
                g_order = [prev_g] + g_order
            cands = []
            for gname in g_order:
                for di, d in enumerate(enumerate_orbit_decompositions(gname, N, max_decomps=3)):
                    K = len(d["fixed"]) + d["n_gen"]
                    if K <= 280 and d["n_gen"] >= 3:
                        cands.append((gname, di, d, K))
                if len(cands) >= 5:
                    break
            cands = cands[:5]

            t0 = time.perf_counter()
            best_c = 2.0
            best_X = None
            best_g = None
            best_cert = None
            for ci, (gname, di, d, K) in enumerate(cands):
                B = 640 if K <= 130 else (448 if K <= 210 else 320)
                gens = 11 if K <= 130 else 9
                pol_res, _, _, _, _ = run_v5_group(
                    N=N, decomp=d, eff_cos=eff_cos, pool=pool,
                    B=B, n_gens=gens, lse_iters=135, n_pol=24,
                    slp_gate=slp_gate, slp_max_iter=70,
                    n_threads=16, seed=9900000 + N * 251 + ci * 71,
                    force_polish=(ci < 2),
                )
                if pol_res is not None:
                    c_p, _, X_p, _ = pol_res
                    if c_p < best_c:
                        best_c, best_X, best_g = c_p, X_p, gname
                    cert = certify_and_save(3, N, X_p, f"r3u_{gname}_{di}", eff_cos, registry)
                    if cert is not None:
                        best_cert = cert
                        if (base_f - best_c) > 2.0e-6:
                            break
            if best_X is not None and best_g in SUBGROUP_MAP_S2 and best_c < base_f + 1.5e-5:
                c_s, X_s, cert_s = deep_subgroup_escalation(
                    N, best_g, best_X, best_c, eff_cos, pool, registry, seed=9950000 + N * 43,
                )
                if c_s < best_c and X_s is not None:
                    best_c, best_X = c_s, X_s
                if cert_s is not None:
                    best_cert = cert_s
            if best_cert is not None:
                p3_beats += 1
                tot_beats += 1
            dt = time.perf_counter() - t0
            mark = "*** BEAT ***" if best_cert else "miss"
            print(
                f"  [R3-DEEP {idx:3d}/{len(targets_p3)}] N={N:4d} {mark:12s} grp={str(best_g):4s} "
                f"margin={base_f-best_c:+.3e} (prev {prev_m:+.2e}) [{dt:4.1f}s] | deep_beats={p3_beats}",
                flush=True,
            )

        tot_beats += run_cascade_pass(eff, pool, registry, 500, 1024, "r3end")

    print(f"=== ROUND-3 CPU OVERDRIVE COMPLETE: +{tot_beats} total new D=3 beats ===", flush=True)


if __name__ == "__main__":
    main()
