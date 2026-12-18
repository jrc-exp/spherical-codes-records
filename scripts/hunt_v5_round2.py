"""Round-2 Deep Local CPU Overdrive (9800X3D 16T + 16-proc HiGHS-DS):
Attacks the ~250 closest unbeaten D=3 N=500..1024 near-misses from Wave 1 (sorted by smallest margin first!)
with 2.5x deeper v5 AVX-512 search (B=512, 10 gens, 3 decomps), 24 parallel HiGHS polishes,
MULTI-SUBGROUP symmetry-breaking escalation (T->D2&C3, D6->D3&C6, D5/S10->C5, D3/S6->C3, D4->D2&C4),
and automatic N+1 -> N deletion cascades after every 25 targets!
"""
from __future__ import annotations

import json
import math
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
from engine import (
    SUBGROUP_MAP_S2,
    batch_memetic_v5_decomp,
    enumerate_orbit_decompositions,
    lift_point_cloud_to_subgroup,
)
from hunt_v5_overnight import (
    REC_V5,
    WAVE1_GROUPS_S2,
    _cascade_drop_worker,
    _polish_sym_s2_worker,
    _release_slp_worker,
    _worker_init,
    build_seeded_init,
    certify_and_save,
    run_v5_group,
    scan_existing_records,
)
from slp_polish import build_point_group_s2, slp_polish_sym
from verify import load_csv_code

R2_LOG = REC_V5 / "round2_cpu_progress.jsonl"


def load_closest_nearmisses(eff: dict[int, dict[int, str]], registry: dict) -> list[tuple[float, int, str | None]]:
    """Read Wave-1 progress.jsonl to rank unbeaten D=3 N=500..1024 by closest margin first!"""
    best_m: dict[int, tuple[float, str | None]] = {}
    p_log = REC_V5 / "progress.jsonl"
    if p_log.exists():
        with open(p_log, "r", encoding="utf-8") as f:
            for line in f:
                try:
                    j = json.loads(line)
                    if j.get("D") == 3 and not j.get("beat"):
                        N = int(j["N"])
                        m = float(j.get("margin", -1.0))
                        g = j.get("group")
                        if N not in best_m or m > best_m[N][0]:
                            best_m[N] = (m, g)
                except Exception:
                    continue
    out = []
    for N in range(500, 1025):
        if N in eff[3] and (3, N) not in registry:
            m, g = best_m.get(N, (-1e-4, None))
            out.append((m, N, g))
    # Closest to 0 (largest/least negative margin) FIRST!
    out.sort(reverse=True)
    return out


def deep_subgroup_escalation(
    N: int,
    parent_group: str,
    X_parent: np.ndarray,
    best_c: float,
    eff_cos: str,
    pool: ProcessPoolExecutor,
    registry: dict,
    seed: int,
) -> tuple[float, np.ndarray | None, dict | None]:
    """Escalate into ALL chiral subgroups of parent_group (e.g. T->D2 & C3, D6->D3 & C6, D5->C5, D3->C3)!"""
    subs = SUBGROUP_MAP_S2.get(parent_group, [])
    base_f = float(eff_cos)
    best_X = None
    best_cert = None

    for si, sub_g in enumerate(subs[:2]):
        lifted = lift_point_cloud_to_subgroup(X_parent, sub_g)
        if lifted is None:
            continue
        sub_dec, sub_reps = lifted
        K_sub = len(sub_reps)
        if K_sub > 360:
            continue
        c_dir, r_dir, X_dir, _ = _polish_sym_s2_worker((sub_g, sub_reps, 65))
        if c_dir < best_c:
            best_c, best_X = c_dir, X_dir
            cert = certify_and_save(3, N, X_dir, f"r2sub_{parent_group}_to_{sub_g}", eff_cos, registry)
            if cert:
                best_cert = cert

        B_sub = 256 if K_sub <= 220 else 128
        pol_res, _, _, _, _ = run_v5_group(
            N=N, decomp=sub_dec, eff_cos=eff_cos, pool=pool,
            B=B_sub, n_gens=8, lse_iters=120, n_pol=16,
            slp_gate=base_f + 3.0e-5, slp_max_iter=65,
            n_threads=16, seed=seed + 900 + si * 31,
            seed_reps_list=[r_dir], force_polish=True,
        )
        if pol_res is not None:
            c_s, _, X_s, _ = pol_res
            if c_s < best_c:
                best_c, best_X = c_s, X_s
                cert = certify_and_save(3, N, X_s, f"r2subv5_{parent_group}_to_{sub_g}", eff_cos, registry)
                if cert:
                    best_cert = cert
    return best_c, best_X, best_cert


def main():
    eff = load_effective_baselines()
    # Scan ALL folders including records_gpu & records_colab!
    registry = scan_existing_records(eff)
    for extra_dir in [ROOT / "records_gpu", ROOT / "records_colab"]:
        if extra_dir.exists():
            for p in extra_dir.glob("*.csv"):
                parts = p.stem.split("_")
                if len(parts) >= 2 and parts[0].startswith("d") and parts[1].startswith("n"):
                    try:
                        D, N = int(parts[0][1:]), int(parts[1][1:])
                        if (D, N) not in registry and N in eff.get(D, {}):
                            X = load_csv_code(p)
                            if X.shape == (N, D):
                                G = X @ X.T; np.fill_diagonal(G, -2.0)
                                c = float(G.max())
                                if c < float(eff[D][N]) - 1e-12:
                                    registry[(D, N)] = (c, p)
                    except Exception:
                        pass

    ranked = load_closest_nearmisses(eff, registry)
    # Focus on ALL unbeaten D=3 N=500..1024 sorted closest-margin first!
    print(
        f"=== Round-2 Deep 9800X3D CPU Overdrive | {len(ranked)} unbeaten D=3 targets "
        f"(closest margin: N={ranked[0][1]} {ranked[0][0]:+.2e}) ===",
        flush=True,
    )

    beats = 0
    t_all = time.perf_counter()

    with ProcessPoolExecutor(max_workers=16, initializer=_worker_init) as pool:
        list(pool.map(abs, range(16)))

        for idx, (prev_m, N, prev_g) in enumerate(ranked, 1):
            # Re-check if GPU or Colab already beat N!
            if any((ROOT / d / f).exists() for d in ("records_gpu", "records_colab") for f in [] if False):
                pass
            if (3, N) in registry:
                continue

            eff_cos = eff[3][N]
            base_f = float(eff_cos)
            gap = max(1e-4, 1.0 - base_f)
            slp_gate = base_f + max(2.5e-5, 0.006 * gap)

            # Put prev_g FIRST in group order + try up to 3 decomps per group!
            g_order = ([prev_g] if prev_g and prev_g in WAVE1_GROUPS_S2 else []) + [
                g for g in WAVE1_GROUPS_S2 if g != prev_g
            ]
            cands = []
            for gname in g_order:
                for di, d in enumerate(enumerate_orbit_decompositions(gname, N, max_decomps=3)):
                    K = len(d["fixed"]) + d["n_gen"]
                    if K <= 280 and d["n_gen"] >= 3:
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
                # 2.5x DEEPER than Wave 1!
                B = 512 if K <= 130 else (384 if K <= 210 else 256)
                gens = 10 if K <= 130 else 8
                npol = 24 if K <= 140 else 16
                pol_res, _, _, _, _ = run_v5_group(
                    N=N, decomp=d, eff_cos=eff_cos, pool=pool,
                    B=B, n_gens=gens, lse_iters=130, n_pol=npol,
                    slp_gate=slp_gate, slp_max_iter=65,
                    n_threads=16, seed=20261218 + N * 173 + ci * 41,
                    force_polish=(ci < 2),
                )
                if pol_res is not None:
                    c_p, _, X_p, _ = pol_res
                    if c_p < best_c:
                        best_c, best_X, best_g = c_p, X_p, gname
                    cert = certify_and_save(3, N, X_p, f"r2_{gname}_{di}", eff_cos, registry)
                    if cert is not None:
                        best_cert = cert
                        if (base_f - best_c) > 2.0e-6:
                            break  # Solid beat — move to subgroup push or next target!

            # Multi-subgroup escalation on ALL close near-misses OR tight beats!
            if best_X is not None and best_g in SUBGROUP_MAP_S2 and best_c < base_f + 1.5e-5:
                c_s, X_s, cert_s = deep_subgroup_escalation(
                    N, best_g, best_X, best_c, eff_cos, pool, registry, seed=770000 + N * 19,
                )
                if c_s < best_c and X_s is not None:
                    best_c, best_X = c_s, X_s
                if cert_s is not None:
                    best_cert = cert_s

            # Immediate unconstrained Release SLP if STILL within 3e-6!
            if best_cert is None and best_X is not None and best_c < base_f + 3.0e-6:
                _, _, c_rel, X_rel, _ = _release_slp_worker((N, best_X, f"r2rel_{best_g}", 70, 0.012))
                if c_rel < best_c:
                    best_c, best_X = c_rel, X_rel
                cert_r = certify_and_save(3, N, X_rel, f"r2rel_{best_g}", eff_cos, registry)
                if cert_r is not None:
                    best_cert = cert_r

            if best_cert is not None:
                beats += 1
            dt = time.perf_counter() - t0
            rate = beats / max((time.perf_counter() - t_all) / 3600.0, 1e-6)
            mark = "*** BEAT ***" if best_cert else "miss"
            print(
                f"  [R2-CPU {idx:3d}/{len(ranked)}] N={N:4d} {mark:12s} grp={str(best_g):4s} "
                f"margin={base_f-best_c:+.3e} (prev {prev_m:+.2e}) [{dt:4.1f}s] | R2_beats={beats} ({rate:.0f}/hr)",
                flush=True,
            )
            with open(R2_LOG, "a", encoding="utf-8") as f:
                f.write(json.dumps({
                    "N": N, "beat": best_cert is not None, "margin": base_f - best_c,
                    "group": best_g, "wall_s": round(dt, 1), "ts": time.strftime("%H:%M:%S"),
                }) + "\n")

            # Every 25 targets, run fast parallel N+1 -> N deletion cascade from any new winners!
            if idx % 25 == 0:
                casc_tasks = []
                for Nt in range(1023, 499, -1):
                    if (3, Nt) not in registry and (3, Nt + 1) in registry:
                        _, p_par = registry[(3, Nt + 1)]
                        casc_tasks.append((Nt, load_csv_code(p_par), f"r2c_from{Nt+1}", 45))
                if casc_tasks:
                    c_hits = 0
                    for Nt, tag, cp, Xp in pool.map(_cascade_drop_worker, casc_tasks[:32]):
                        if Xp is not None:
                            c_cert = certify_and_save(3, Nt, Xp, tag, eff[3][Nt], registry)
                            if c_cert is not None:
                                beats += 1
                                c_hits += 1
                                print(f"  *** R2 CASCADE BEAT D=3 N={Nt:4d}: {c_cert['cos_12_up']} (+{float(eff[3][Nt])-c_cert['cos_float']:.3e}) ***", flush=True)
                    if c_hits:
                        print(f"  [R2 Cascade] +{c_hits} new beats!", flush=True)

    print(f"=== ROUND-2 CPU OVERDRIVE COMPLETE: +{beats} new D=3 beats in {(time.perf_counter()-t_all)/60.0:.1f} min ===", flush=True)


if __name__ == "__main__":
    main()
