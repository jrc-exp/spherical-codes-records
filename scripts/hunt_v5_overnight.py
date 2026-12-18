"""v5 Maxed-Out 9800X3D Overnight Spherical-Code Record Hunter.

Architecture:
  - C++ v5 Zen-5 AVX-512 16-Island L3-Resident Memetic GA + C++ Hertzian Bisection Endgame (16 threads)
  - Persistent 16-Worker ProcessPoolExecutor running single-threaded HiGHS Dual-Simplex (`highs-ds`) SymSLP-SOC
  - Subgroup Symmetry-Breaking Escalation (D5/S10->C5, D3/S6->C3, D6->D3, D4->D2, T->D2/C3)
  - 3 Automatic Waves:
      Wave 1: D=3, N=500..1024 Chiral + Subgroup Escalation Sweep (sorted by density-dip priority)
      Wave 2: D=3 Post-Wave-1 Escalation:
              2A: Parallel N+1 -> N deletion cascade from all certified winners + unconstrained Release SLP on near-misses
              2B: Low-symmetry C3 / Ci / C2 v5 sweep on remaining unbeaten N=500..1024
      Wave 3: D=4, N=200..1024 Maxed 16-Thread Chiral Q8/Q12/Q16/Q20/2T/2O/2I/L(m,q) Sweep

Strict Private/Local Discipline:
  - Every claimed record is written to disk, re-read from disk bytes, and independently certified
    to 55-digit Decimal (ROUND_CEILING at 12 decimals) < live effective spherical-codes.org ceiling.
"""
from __future__ import annotations

import argparse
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

import ctypes
from baselines import load_effective_baselines
from engine import (
    SUBGROUP_MAP_S2,
    batch_memetic_v5_decomp,
    enumerate_orbit_decompositions,
    lift_point_cloud_to_subgroup,
)
from hunt_d4 import build_free_group_4d, candidate_free_groups_4d, get_lib4
from slp_polish import build_point_group_s2, expand_orbits, slp_polish, slp_polish_sym
from verify import check_against_baseline, load_csv_code, save_csv_code

REC_V5 = ROOT / "records_v5"
NM_DIR = REC_V5 / "nearmiss_d3"
REC_V5.mkdir(parents=True, exist_ok=True)
NM_DIR.mkdir(parents=True, exist_ok=True)

PROGRESS_LOG = REC_V5 / "progress.jsonl"
BEATS_LOG = REC_V5 / "beats.jsonl"

# Priority ordering of mirror-free chiral S^2 groups (highest empirical win-rate first!)
WAVE1_GROUPS_S2 = ["D5", "S10", "D3", "S6", "T", "D6", "D4", "C5", "D2", "S4", "C4", "C6", "O", "I"]
WAVE2_LOWSYM_S2 = ["C3", "Ci", "C2"]


# ============================================================================
# Persistent ProcessPool Worker Functions (top-level for Windows spawn pickle!)
# ============================================================================

def _worker_init():
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"


def _polish_sym_s2_worker(args):
    gname, reps, max_iter = args
    G = build_point_group_s2(gname)
    r_p, X_p, c_p, stats = slp_polish_sym(G, reps, max_iter=max_iter, tol_gain=1e-13, verbose=False)
    return float(c_p), r_p, X_p, int(stats["accepted"])


def _polish_sym_4d_worker(args):
    gname, reps, max_iter = args
    G = build_free_group_4d(gname)
    r_p, X_p, c_p, stats = slp_polish_sym(G, reps, max_iter=max_iter, tol_gain=1e-13, verbose=False)
    return float(c_p), r_p, X_p, int(stats["accepted"])


def _release_slp_worker(args):
    N, X_init, tag, max_iter, init_rho = args
    X_p, c_p, stats = slp_polish(X_init, max_iter=max_iter, init_rho=init_rho, tol_gain=1e-13, verbose=False)
    return int(N), str(tag), float(c_p), X_p, int(stats["accepted"])


def _cascade_drop_worker(args):
    """Try dropping the top-3 loosest/lowest-contact points from X_{N+1} and polishing at N."""
    N_target, X_parent, src_tag, max_iter = args
    G = X_parent @ X_parent.T
    np.fill_diagonal(G, -2.0)
    mu0 = float(G.max())
    deg = (G >= mu0 - 1.5e-4).sum(axis=1)
    max_per_pt = G.max(axis=1)
    # Score candidates: lowest contact degree first, then smallest max dot
    order = np.lexsort((max_per_pt, deg))
    best_c = 2.0
    best_X = None
    best_idx = -1
    for drop_idx in order[:3]:
        X_sub = np.delete(X_parent, int(drop_idx), axis=0)
        X_p, c_p, _ = slp_polish(X_sub, max_iter=max_iter, init_rho=0.015, tol_gain=1e-13, verbose=False)
        if c_p < best_c:
            best_c = float(c_p)
            best_X = X_p
            best_idx = int(drop_idx)
    return int(N_target), f"casc_{src_tag}_d{best_idx}", best_c, best_X


# ============================================================================
# Disk Record Registry & 55-Digit Certification
# ============================================================================

def scan_existing_records(eff: dict[int, dict[int, str]]) -> dict[tuple[int, int], tuple[float, Path]]:
    """Scan all local record directories so we never regress or duplicate already-beaten targets."""
    best: dict[tuple[int, int], tuple[float, Path]] = {}
    dirs = [ROOT / "records_d3", ROOT / "records_d3_v4", ROOT / "records_d4", REC_V5]
    for d in dirs:
        if not d.exists():
            continue
        for p in sorted(d.glob("*.csv")):
            name = p.stem
            try:
                if name.startswith("d3_n"):
                    D = 3
                    N = int(name.split("_")[1][1:])
                elif name.startswith("d4_n"):
                    D = 4
                    N = int(name.split("_")[1][1:])
                else:
                    continue
            except Exception:
                continue
            if D not in eff or N not in eff[D]:
                continue
            try:
                X = load_csv_code(p)
                if X.shape != (N, D):
                    continue
                G = X @ X.T
                np.fill_diagonal(G, -2.0)
                c = float(G.max())
                if c < float(eff[D][N]) - 1e-12:
                    key = (D, N)
                    if key not in best or c < best[key][0]:
                        best[key] = (c, p)
            except Exception:
                continue
    return best


def certify_and_save(
    D: int,
    N: int,
    X: np.ndarray,
    tag: str,
    eff_cos: str,
    registry: dict[tuple[int, int], tuple[float, Path]],
) -> dict | None:
    """Strictly certify X to 55-digit Decimal, write to disk, re-verify from disk bytes!"""
    r = check_against_baseline(X, eff_cos)
    if not r["strict_beat"]:
        return None
    key = (D, N)
    if key in registry and registry[key][0] <= r["cos_float"] + 1e-13:
        return None  # Existing certified record is already at least as good
    out_path = REC_V5 / f"d{D}_n{N}_{tag}.csv"
    save_csv_code(out_path, X)
    r_disk = check_against_baseline(load_csv_code(out_path), eff_cos)
    if not r_disk["strict_beat"]:
        out_path.unlink(missing_ok=True)
        return None
    registry[key] = (r_disk["cos_float"], out_path)
    r_disk["D"] = D
    r_disk["N"] = N
    r_disk["tag"] = tag
    r_disk["file"] = str(out_path)
    r_disk["ts"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(BEATS_LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps({k: v for k, v in r_disk.items() if k != "worst_pair"}) + "\n")
    return r_disk


def log_progress(entry: dict) -> None:
    entry["ts"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(PROGRESS_LOG, "a", encoding="utf-8") as f:
        f.write(json.dumps(entry) + "\n")


# ============================================================================
# Density-Dip Target Prioritization
# ============================================================================

def compute_d3_priority_order(eff: dict[int, dict[int, str]], n_min: int, n_max: int) -> list[int]:
    """Sort N in [n_min, n_max] so softest density dips + rich chiral-order targets come FIRST."""
    scores = []
    for N in range(n_min, n_max + 1):
        if N not in eff[3]:
            continue
        c = float(eff[3][N])
        c_prev = float(eff[3].get(N - 1, c))
        c_next = float(eff[3].get(N + 1, c))
        # Local excess cosine above neighbor chord (positive = local soft dip!)
        local_dip = c - 0.5 * (c_prev + c_next)
        # Global packing density deficit: rho_hex ~ N * (1 - c) / 2; lower = softer!
        density_proxy = N * (1.0 - c)
        # Chiral group bonus (sizes admitting D5/S10/D3/S6/T have ~50-65% hit rate!)
        has_high_chiral = any(
            len(enumerate_orbit_decompositions(g, N, max_decomps=1)) > 0
            for g in ("D5", "S10", "D3", "S6", "T")
        )
        # Composite priority (higher = attack sooner!)
        prio = (1.0 if has_high_chiral else 0.0) * 0.25 + (6.94 - density_proxy) + 2500.0 * local_dip
        scores.append((prio, N))
    scores.sort(reverse=True)
    return [n for _, n in scores]


# ============================================================================
# Core v5 Search + Parallel ProcessPool SymSLP + Subgroup Escalation
# ============================================================================

def build_seeded_init(
    decomp: dict,
    N: int,
    B: int,
    seed_reps_list: list[np.ndarray],
    rng: np.random.Generator,
    kick_scale: float = 0.28,
) -> np.ndarray:
    fixed = decomp["fixed"]
    n_fixed = len(fixed)
    K = n_fixed + decomp["n_gen"]
    init_reps = np.zeros((B, K, 3), dtype=np.float64)
    ns = min(len(seed_reps_list), B // 3)
    for i in range(ns):
        init_reps[i] = seed_reps_list[i]
    sp = math.sqrt(4.0 * math.pi / N)
    for b in range(ns, B):
        for i, (_, vec, _) in enumerate(fixed):
            init_reps[b, i] = vec
        if ns > 0 and b < (2 * B) // 3:
            src = seed_reps_list[b % ns].copy()
            amp = kick_scale * sp * (0.4 + 1.2 * rng.random())
            src[n_fixed:] += amp * rng.normal(size=(K - n_fixed, 3))
            src[n_fixed:] /= np.linalg.norm(src[n_fixed:], axis=1, keepdims=True)
            init_reps[b] = src
        else:
            v = rng.normal(size=(K - n_fixed, 3))
            v /= np.linalg.norm(v, axis=1, keepdims=True)
            init_reps[b, n_fixed:] = v
    return init_reps


def run_v5_group(
    N: int,
    decomp: dict,
    eff_cos: str,
    pool: ProcessPoolExecutor,
    B: int,
    n_gens: int,
    lse_iters: int,
    n_pol: int,
    slp_gate: float,
    slp_max_iter: int,
    n_threads: int,
    seed: int,
    seed_reps_list: list[np.ndarray] | None = None,
    force_polish: bool = False,
):
    rng = np.random.default_rng(seed)
    init_reps = None
    if seed_reps_list:
        init_reps = build_seeded_init(decomp, N, B, seed_reps_list, rng)

    t0 = time.perf_counter()
    elites, emus, G = batch_memetic_v5_decomp(
        decomp,
        B=B,
        E_max=max(16, n_pol),
        n_islands=min(16, max(4, B // 12)),
        n_gens=n_gens,
        lse_stages=4,
        lse_iters=lse_iters,
        kick_amp=0.42,
        run_bisect=1,
        n_threads=n_threads,
        seed=seed,
        init_reps=init_reps,
    )
    dt_cpp = time.perf_counter() - t0
    if emus.size == 0:
        return None, [], 2.0, dt_cpp, 0.0

    c_best_cpp = float(emus[0])
    if (not force_polish) and c_best_cpp > slp_gate:
        return None, [elites[i] for i in range(min(4, len(elites)))], c_best_cpp, dt_cpp, 0.0

    # Select up to n_pol promising elites and polish ALL IN PARALLEL across 16 persistent HiGHS-DS workers!
    tasks = []
    gname = decomp["group"]
    for ei in range(min(n_pol, elites.shape[0])):
        if ei >= 2 and float(emus[ei]) > min(slp_gate, c_best_cpp + 1.8e-5):
            break
        tasks.append((gname, elites[ei], slp_max_iter))

    t1 = time.perf_counter()
    pol_results = list(pool.map(_polish_sym_s2_worker, tasks))
    dt_slp = time.perf_counter() - t1

    pol_results.sort(key=lambda t: t[0])
    best_c, best_reps, best_X, best_its = pol_results[0]
    top_reps = [r[1] for r in pol_results[:6]]
    return (best_c, best_reps, best_X, best_its), top_reps, c_best_cpp, dt_cpp, dt_slp


def run_subgroup_escalation(
    N: int,
    parent_group: str,
    X_parent: np.ndarray,
    best_c_so_far: float,
    eff_cos: str,
    pool: ProcessPoolExecutor,
    n_threads: int,
    seed: int,
    registry: dict[tuple[int, int], tuple[float, Path]],
) -> tuple[float, np.ndarray | None, dict | None]:
    """Lift a symmetric winner or close near-miss into its mirror-free chiral subgroups and push deeper!"""
    subs = SUBGROUP_MAP_S2.get(parent_group, [])
    base_f = float(eff_cos)
    best_c = best_c_so_far
    best_X = None
    best_cert = None

    for si, sub_g in enumerate(subs[:1]):  # Top chiral subgroup (e.g. D5/S10->C5, D3/S6->C3, D6->D3)
        lifted = lift_point_cloud_to_subgroup(X_parent, sub_g)
        if lifted is None:
            continue
        sub_dec, sub_reps = lifted
        K_sub = len(sub_reps)
        if K_sub > 360:
            continue
        # 1. Immediate direct SymSLP-SOC on lifted crystal (often instantly breaks mirror/dihedral symmetry!)
        c_dir, r_dir, X_dir, _ = _polish_sym_s2_worker((sub_g, sub_reps, 50))
        seed_list = [r_dir]
        if c_dir < best_c:
            best_c = c_dir
            best_X = X_dir
            cert = certify_and_save(N, 3, X_dir, f"sub_{parent_group}_to_{sub_g}", eff_cos, registry) if False else certify_and_save(3, N, X_dir, f"sub_{parent_group}_to_{sub_g}", eff_cos, registry)
            if cert is not None:
                best_cert = cert

        # 2. Targeted v5 subgroup memetic burst seeded from lifted crystal!
        B_sub = 128 if K_sub <= 220 else 64
        pol_res, _, _, _, _ = run_v5_group(
            N=N, decomp=sub_dec, eff_cos=eff_cos, pool=pool,
            B=B_sub, n_gens=6, lse_iters=105, n_pol=8,
            slp_gate=base_f + 3.0e-5, slp_max_iter=50,
            n_threads=n_threads, seed=seed + 700 + si,
            seed_reps_list=seed_list, force_polish=True,
        )
        if pol_res is not None:
            c_s, _, X_s, _ = pol_res
            if c_s < best_c:
                best_c = c_s
                best_X = X_s
                cert = certify_and_save(3, N, X_s, f"subv5_{parent_group}_to_{sub_g}", eff_cos, registry)
                if cert is not None:
                    best_cert = cert
    return best_c, best_X, best_cert


def attack_d3_target(
    N: int,
    eff_cos: str,
    groups: list[str],
    pool: ProcessPoolExecutor,
    registry: dict[tuple[int, int], tuple[float, Path]],
    n_threads: int = 16,
    max_decomps_total: int = 6,
    k_max: int = 260,
    deep_stage2: bool = True,
    seed_offset: int = 0,
) -> dict:
    """Full v5 attack on a single D=3 target N."""
    t_start = time.perf_counter()
    base_f = float(eff_cos)
    gap = max(1e-4, 1.0 - base_f)
    # Sharp post-bisection gate: bisection brings true basins within ~2e-6..1.5e-5!
    slp_gate = base_f + max(2.0e-5, 0.005 * gap)

    # Enumerate candidate (group, decomp) pairs in priority order
    cands = []
    for gname in groups:
        decomps = enumerate_orbit_decompositions(gname, N, max_decomps=2)
        for di, d in enumerate(decomps):
            K = len(d["fixed"]) + d["n_gen"]
            if K <= k_max and d["n_gen"] >= 3:
                cands.append((gname, di, d, K))
        if len(cands) >= max_decomps_total:
            break
    cands = cands[:max_decomps_total]

    best_overall_c = 2.0
    best_overall_X = None
    best_overall_group = None
    best_cert = None
    stage1_rankings = []

    for ci, (gname, di, d, K) in enumerate(cands):
        # Scale batch size cleanly with K so every group finishes in ~1-3s on 16 threads!
        if K <= 120:
            B1, gens1, iters1, npol1 = 256, 8, 115, 16
        elif K <= 200:
            B1, gens1, iters1, npol1 = 192, 7, 110, 12
        elif K <= 300:
            B1, gens1, iters1, npol1 = 128, 6, 100, 8
        else:
            B1, gens1, iters1, npol1 = 64, 5, 90, 4

        pol_res, top_reps, c_cpp, dt_cpp, dt_slp = run_v5_group(
            N=N, decomp=d, eff_cos=eff_cos, pool=pool,
            B=B1, n_gens=gens1, lse_iters=iters1, n_pol=npol1,
            slp_gate=slp_gate, slp_max_iter=50,
            n_threads=n_threads, seed=500000 + N * 97 + ci * 13 + seed_offset,
            force_polish=(ci == 0),
        )
        c_score = pol_res[0] if pol_res is not None else c_cpp
        stage1_rankings.append((c_score, gname, di, d, K, top_reps, pol_res))

        if pol_res is not None:
            c_p, _, X_p, _ = pol_res
            if c_p < best_overall_c:
                best_overall_c = c_p
                best_overall_X = X_p
                best_overall_group = gname
            cert = certify_and_save(3, N, X_p, f"{gname}_{di}", eff_cos, registry)
            if cert is not None:
                best_cert = cert

    # Stage 2: Deep Focused Strike on Top-2 families seeded with POLISHED Stage-1 winners!
    if deep_stage2 and stage1_rankings and (best_cert is None or (base_f - best_overall_c) < 1.5e-6):
        stage1_rankings.sort(key=lambda t: t[0])
        for rank_i, (c_sc, gname, di, d, K, top_reps, _) in enumerate(stage1_rankings[:2]):
            if best_cert is not None and rank_i > 0:
                break
            if c_sc > base_f + max(4.5e-5, 0.010 * gap):
                continue
            B2 = 320 if K <= 130 else (224 if K <= 210 else 128)
            gens2 = 9 if K <= 130 else 7
            pol_res, _, _, _, _ = run_v5_group(
                N=N, decomp=d, eff_cos=eff_cos, pool=pool,
                B=B2, n_gens=gens2, lse_iters=125, n_pol=16,
                slp_gate=base_f + 4.0e-5, slp_max_iter=65,
                n_threads=n_threads, seed=800000 + N * 131 + rank_i * 29 + seed_offset,
                seed_reps_list=top_reps, force_polish=True,
            )
            if pol_res is not None:
                c_p, _, X_p, _ = pol_res
                if c_p < best_overall_c:
                    best_overall_c = c_p
                    best_overall_X = X_p
                    best_overall_group = gname
                cert = certify_and_save(3, N, X_p, f"{gname}_{di}_s2", eff_cos, registry)
                if cert is not None:
                    best_cert = cert

    # Stage 3: Subgroup Symmetry-Breaking Escalation on close near-misses OR fresh beats!
    if best_overall_X is not None and best_overall_group in SUBGROUP_MAP_S2:
        if best_overall_c < base_f + 1.2e-5:
            c_sub, X_sub, cert_sub = run_subgroup_escalation(
                N=N, parent_group=best_overall_group, X_parent=best_overall_X,
                best_c_so_far=best_overall_c, eff_cos=eff_cos, pool=pool,
                n_threads=n_threads, seed=950000 + N * 37 + seed_offset, registry=registry,
            )
            if c_sub < best_overall_c and X_sub is not None:
                best_overall_c = c_sub
                best_overall_X = X_sub
            if cert_sub is not None:
                best_cert = cert_sub

    # Save best near-miss coordinates for Wave 2 Release SLP if still unbeaten
    if best_cert is None and best_overall_X is not None and best_overall_c < base_f + 5.0e-5:
        np.save(NM_DIR / f"d3_n{N}_{best_overall_group}.npy", best_overall_X)

    dt_tot = time.perf_counter() - t_start
    margin = base_f - best_overall_c
    return {
        "D": 3,
        "N": N,
        "beat": best_cert is not None,
        "best_cos": best_overall_c,
        "baseline": base_f,
        "margin": margin,
        "group": best_overall_group,
        "n_cands": len(cands),
        "wall_s": round(dt_tot, 2),
        "cert_file": best_cert["file"] if best_cert else None,
    }


# ============================================================================
# Wave 2A: Parallel N+1 -> N Deletion Cascade & Near-Miss Release SLP
# ============================================================================

def run_wave2a_cascade_and_release(
    eff: dict[int, dict[int, str]],
    pool: ProcessPoolExecutor,
    registry: dict[tuple[int, int], tuple[float, Path]],
    n_min: int,
    n_max: int,
) -> int:
    """Use all 16 processes in parallel for N+1->N cascades and unconstrained Release SLP."""
    print(f"\n=== WAVE 2A: Parallel Cascade (N+1 -> N) + Near-Miss Release SLP [{n_min}..{n_max}] ===", flush=True)
    new_beats = 0

    # 1. Cascade from every certified (3, N+1) down to unbeaten (3, N)
    # Repeat 2 rounds so newly beaten N can cascade again to N-1!
    for rnd in range(2):
        casc_tasks = []
        for N in range(n_max - 1, n_min - 1, -1):
            if (3, N) in registry:
                continue
            if (3, N + 1) in registry:
                _, p_parent = registry[(3, N + 1)]
                X_par = load_csv_code(p_parent)
                casc_tasks.append((N, X_par, f"from{N+1}", 45))
        if not casc_tasks:
            break
        print(f"  [Cascade round {rnd+1}] {len(casc_tasks)} targets across 16 parallel HiGHS workers...", flush=True)
        t0 = time.perf_counter()
        for N_t, tag, c_p, X_p in pool.map(_cascade_drop_worker, casc_tasks):
            if X_p is None:
                continue
            cert = certify_and_save(3, N_t, X_p, tag, eff[3][N_t], registry)
            if cert is not None:
                new_beats += 1
                print(
                    f"  *** CASCADE BEAT D=3 N={N_t:4d} ({tag}): {cert['cos_12_up']} < {eff[3][N_t]} "
                    f"(+{float(eff[3][N_t]) - cert['cos_float']:.3e}) ***",
                    flush=True,
                )
        print(f"  [Cascade round {rnd+1}] finished in {time.perf_counter()-t0:.1f}s (cum new beats={new_beats})", flush=True)

    # 2. Unconstrained Release SLP on all saved near-misses for still-unbeaten N!
    rel_tasks = []
    for p_nm in sorted(NM_DIR.glob("d3_n*.npy")):
        parts = p_nm.stem.split("_")
        N = int(parts[1][1:])
        if not (n_min <= N <= n_max) or (3, N) in registry:
            continue
        X_nm = np.load(p_nm)
        rel_tasks.append((N, X_nm, f"rel_{parts[2]}", 55, 0.012))

    if rel_tasks:
        print(f"  [Release SLP] {len(rel_tasks)} near-misses across 16 parallel HiGHS workers...", flush=True)
        t0 = time.perf_counter()
        for N_t, tag, c_p, X_p, its in pool.map(_release_slp_worker, rel_tasks):
            cert = certify_and_save(3, N_t, X_p, tag, eff[3][N_t], registry)
            if cert is not None:
                new_beats += 1
                print(
                    f"  *** RELEASE BEAT D=3 N={N_t:4d} ({tag}, {its} its): {cert['cos_12_up']} < {eff[3][N_t]} "
                    f"(+{float(eff[3][N_t]) - cert['cos_float']:.3e}) ***",
                    flush=True,
                )
        print(f"  [Release SLP] finished in {time.perf_counter()-t0:.1f}s (cum new beats={new_beats})", flush=True)

    return new_beats


# ============================================================================
# Wave 3: D=4 Maxed-Out 16-Thread Chiral Sweep
# ============================================================================

def run_wave3_d4_sweep(
    eff: dict[int, dict[int, str]],
    pool: ProcessPoolExecutor,
    registry: dict[tuple[int, int], tuple[float, Path]],
    n_threads: int = 16,
    max_targets: int = 220,
) -> int:
    print(f"\n=== WAVE 3: D=4 (S^3) Maxed-Out 16-Thread Chiral Sweep (top {max_targets} targets) ===", flush=True)
    # Prioritize D=4 sizes divisible by 8, 12, 16, 20, 24 with biggest density dips
    cands_n = []
    for N in range(200, 1025):
        if N not in eff[4] or (4, N) in registry:
            continue
        if not (N % 8 == 0 or N % 12 == 0 or N % 20 == 0):
            continue
        c = float(eff[4][N])
        c_prev = float(eff[4].get(N - 1, c))
        c_next = float(eff[4].get(N + 1, c))
        dip = c - 0.5 * (c_prev + c_next)
        # Prefer larger N (where Kremer/Borisov are softer!) + local dips
        prio = 0.002 * N + 200.0 * dip
        cands_n.append((prio, N))
    cands_n.sort(reverse=True)
    targets = [n for _, n in cands_n[:max_targets]]

    beats_4d = 0
    for idx, N in enumerate(targets, 1):
        eff_cos = eff[4][N]
        base_f = float(eff_cos)
        gap = max(1e-3, 1.0 - base_f)
        gate = base_f + max(8e-4, 0.025 * gap)
        # Focus on sweet-spot free-action groups (Q8, Q12, Q16, Q20, 2T, Q24, 2O, 2I, L(m,q))
        g_list = candidate_free_groups_4d(N)
        # Filter to manageable K <= 140
        filtered = []
        for gname, order in g_list:
            K = N // order
            if 4 <= K <= 140:
                filtered.append((gname, order, K))
        filtered = filtered[:6]

        lib4 = get_lib4()
        t_n = time.perf_counter()
        best_c = 2.0
        best_g = None
        won = False
        for gi, (gname, order, K) in enumerate(filtered):
            G = build_free_group_4d(gname)
            G_flat = np.ascontiguousarray(np.asarray(G, dtype=np.float64).reshape(order, 16))
            B = 96 if K <= 80 else 64
            gens = 7 if K <= 80 else 5
            rng4 = np.random.default_rng(440000 + N * 53 + gi)
            init_reps = rng4.normal(size=(B, K, 4))
            init_reps /= np.linalg.norm(init_reps, axis=2, keepdims=True)
            init_reps = np.ascontiguousarray(init_reps, dtype=np.float64)
            E_max = 12
            elites_out = np.zeros((E_max, K, 4), dtype=np.float64)
            elites_mu = np.full(E_max, 2.0, dtype=np.float64)
            out_n = np.zeros(1, dtype=np.int32)
            lib4.batch_memetic_free_4d(
                elites_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                elites_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_n.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                init_reps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                G_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                order, B, K, E_max, gens, 4, 95,
                0.45, n_threads, ctypes.c_uint64(440000 + N * 53 + gi),
            )
            ne = int(out_n[0])
            if ne == 0:
                continue
            elites, emus = elites_out[:ne], elites_mu[:ne]
            if float(emus[0]) > gate and gi > 0:
                continue
            tasks = [(gname, elites[i], 45) for i in range(min(8, len(elites)))]
            res = list(pool.map(_polish_sym_4d_worker, tasks))
            res.sort(key=lambda t: t[0])
            c_p, _, X_p, _ = res[0]
            if c_p < best_c:
                best_c = c_p
                best_g = gname
            cert = certify_and_save(4, N, X_p, gname, eff_cos, registry)
            if cert is not None:
                won = True
                beats_4d += 1
                print(
                    f"  [{idx:3d}/{len(targets)}] *** D=4 BEAT N={N:4d} ({gname:6s}): {cert['cos_12_up']} < {eff_cos} "
                    f"(+{base_f - cert['cos_float']:.3e}) [{time.perf_counter()-t_n:.1f}s] ***",
                    flush=True,
                )
                break
        if not won:
            print(
                f"  [{idx:3d}/{len(targets)}] D=4 N={N:4d} best={best_c:.8f} ({best_g}) "
                f"margin={base_f-best_c:+.2e} [{time.perf_counter()-t_n:.1f}s]",
                flush=True,
            )
        log_progress({"wave": 3, "D": 4, "N": N, "beat": won, "best_cos": best_c, "baseline": base_f, "group": best_g})
    return beats_4d


# ============================================================================
# Main Campaign Driver
# ============================================================================

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-min", type=int, default=500)
    ap.add_argument("--n-max", type=int, default=1024)
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--smoke", type=str, default="", help="Comma-separated D=3 N list for quick smoke test")
    ap.add_argument("--skip-wave1", action="store_true")
    ap.add_argument("--skip-wave2", action="store_true")
    ap.add_argument("--skip-wave3", action="store_true")
    ap.add_argument("--sync", action="store_true", help="Force re-download of live spherical-codes.org/plain")
    args = ap.parse_args()

    eff = load_effective_baselines(force_sync=args.sync)
    registry = scan_existing_records(eff)
    init_d3 = sum(1 for (d, _) in registry if d == 3)
    init_d4 = sum(1 for (d, _) in registry if d == 4)
    print(
        f"=== v5 Maxed 9800X3D Campaign Start | threads={args.threads} procs={args.procs} "
        f"| existing beats: D3={init_d3}, D4={init_d4} ===",
        flush=True,
    )

    with ProcessPoolExecutor(max_workers=args.procs, initializer=_worker_init) as pool:
        # Warm up all 16 persistent worker processes once!
        list(pool.map(abs, range(args.procs)))

        if args.smoke:
            targets = [int(x.strip()) for x in args.smoke.split(",") if x.strip()]
            print(f"[SMOKE TEST] targets={targets}", flush=True)
            beats = 0
            for idx, N in enumerate(targets, 1):
                res = attack_d3_target(N, eff[3][N], WAVE1_GROUPS_S2, pool, registry, n_threads=args.threads)
                if res["beat"]:
                    beats += 1
                mark = "*** BEAT ***" if res["beat"] else "miss"
                print(
                    f"  [{idx}/{len(targets)}] N={N:4d} {mark:12s} grp={str(res['group']):4s} "
                    f"cos={res['best_cos']:.12f} margin={res['margin']:+.3e} ({res['wall_s']:.1f}s)",
                    flush=True,
                )
            print(f"[SMOKE DONE] beats={beats}/{len(targets)}", flush=True)
            return

        # ---------------- WAVE 1: D=3, N=500..1024 Chiral + Subgroup Escalation ----------------
        order = compute_d3_priority_order(eff, args.n_min, args.n_max)
        if not args.skip_wave1:
            todo = [N for N in order if (3, N) not in registry]
            print(f"\n=== WAVE 1: D=3 N={args.n_min}..{args.n_max} ({len(todo)} unbeaten targets, density-dip priority) ===", flush=True)

            w1_beats = 0
            t_w1 = time.perf_counter()
            for idx, N in enumerate(todo, 1):
                res = attack_d3_target(
                    N=N, eff_cos=eff[3][N], groups=WAVE1_GROUPS_S2,
                    pool=pool, registry=registry, n_threads=args.threads,
                    max_decomps_total=6, k_max=260, deep_stage2=True,
                )
                log_progress({"wave": 1, **res})
                if res["beat"]:
                    w1_beats += 1
                elapsed = time.perf_counter() - t_w1
                rate_hr = w1_beats / max(elapsed / 3600.0, 1e-6)
                mark = "*** BEAT ***" if res["beat"] else "miss"
                print(
                    f"  [W1 {idx:3d}/{len(todo)}] N={N:4d} {mark:12s} grp={str(res['group']):4s} "
                    f"margin={res['margin']:+.3e} ({res['wall_s']:4.1f}s) | W1_beats={w1_beats} ({rate_hr:.0f}/hr)",
                    flush=True,
                )

            print(f"\n=== WAVE 1 COMPLETE: {w1_beats}/{len(todo)} new D=3 beats in {(time.perf_counter()-t_w1)/60.0:.1f} min ===", flush=True)

        # ---------------- WAVE 2: Cascade + Release SLP + Low-Sym C3/Ci/C2 ----------------
        if not args.skip_wave2:
            w2a_beats = run_wave2a_cascade_and_release(eff, pool, registry, args.n_min, args.n_max)

            todo_w2b = [N for N in order if (3, N) not in registry]
            print(f"\n=== WAVE 2B: Low-Symmetry C3/Ci/C2 v5 Sweep ({len(todo_w2b)} remaining D=3 targets) ===", flush=True)
            w2b_beats = 0
            for idx, N in enumerate(todo_w2b, 1):
                res = attack_d3_target(
                    N=N, eff_cos=eff[3][N], groups=WAVE2_LOWSYM_S2,
                    pool=pool, registry=registry, n_threads=args.threads,
                    max_decomps_total=3, k_max=520, deep_stage2=False, seed_offset=3333,
                )
                log_progress({"wave": "2b", **res})
                if res["beat"]:
                    w2b_beats += 1
                mark = "*** BEAT ***" if res["beat"] else "miss"
                print(
                    f"  [W2B {idx:3d}/{len(todo_w2b)}] N={N:4d} {mark:12s} grp={str(res['group']):4s} "
                    f"margin={res['margin']:+.3e} ({res['wall_s']:4.1f}s) | W2B_beats={w2b_beats}",
                    flush=True,
                )
            # Final cascade pass after Wave 2B!
            run_wave2a_cascade_and_release(eff, pool, registry, args.n_min, args.n_max)

        # ---------------- WAVE 3: D=4 Maxed 16-Thread Chiral Sweep ----------------
        if not args.skip_wave3:
            w3_beats = run_wave3_d4_sweep(eff, pool, registry, n_threads=args.threads, max_targets=220)

    final_d3 = sum(1 for (d, _) in registry if d == 3)
    final_d4 = sum(1 for (d, _) in registry if d == 4)
    print(f"\n=== CAMPAIGN COMPLETE | Total Certified Beats: D3={final_d3}, D4={final_d4} ===", flush=True)


if __name__ == "__main__":
    main()
