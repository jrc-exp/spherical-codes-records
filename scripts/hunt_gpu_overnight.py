"""Adaptive Blackwell RTX 5070 Ti Overnight Spherical-Code Hunter (sm_120 NVRTC + FP64 SymSLP-SOC).

Runs safely alongside BOTH:
  - `blackwell_v19_lookahead_hunter.exe` (sidelobe_hunter on RTX 5070 Ti):
      * Uses < 80 MiB VRAM total (~0.5% of 16.3 GB VRAM)
      * Chunked <200ms kernel launches (zero WDDM TDR risk)
      * Auto-detects sidelobe_hunter every target:
          - Alive: polite 50% duty cycle (sleep = 0.8 * gpu_dt, B = 256..384)
          - Exited: FULL BLACKWELL OVERDRIVE (0 ms sleep, B = 512..768)!
  - `hunt_v5_overnight.py` (9800X3D 16-thread CPU campaign):
      * Uses only 1 polite CPU thread for FP64 SymSLP-SOC ONLY when GPU hits within polish gate!

3 Automatic Waves:
  - GPU Wave 1: D=4, N=160..1024 Full Free-Action Chiral Sweep (Q8, Q12, Q16, Q20, 2T, Q24, 2O, L(m,q), Ci)
  - GPU Wave 2: D=3, N=500..1024 Remaining Unbeaten Targets via Massive B=512..768 Low-Sym (Ci, C2, C3, C5, D3, D5, S6, S10)
  - GPU Wave 3: D=5,6,7,8 Non-Lattice Density-Dip Sweep (free, antipodal, L(m;q), S_{2k}, Q8xC2)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
import numpy as np

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from baselines import load_effective_baselines
from gpu_engine import (
    BlackwellTammesEngine,
    build_cyclic_rot_table,
    expand_gpu_reps,
    is_sidelobe_hunter_running,
)
from hunt_d4 import build_free_group_4d, candidate_free_groups_4d
from slp_polish import build_point_group_s2, slp_polish, slp_polish_sym
from verify import check_against_baseline, load_csv_code, save_csv_code

REC_GPU = ROOT / "records_gpu"
REC_GPU.mkdir(parents=True, exist_ok=True)
GPU_PROGRESS = REC_GPU / "gpu_progress.jsonl"
GPU_BEATS = REC_GPU / "gpu_beats.jsonl"


def scan_all_records(eff: dict[int, dict[int, str]]) -> dict[tuple[int, int], tuple[float, Path]]:
    """Load current best certified cosine across ALL local record folders."""
    best: dict[tuple[int, int], tuple[float, Path]] = {}
    for d in [ROOT / "records_d3", ROOT / "records_d3_v4", ROOT / "records_d4", ROOT / "records_v5", REC_GPU]:
        if not d.exists():
            continue
        for p in sorted(d.glob("*.csv")):
            parts = p.stem.split("_")
            if len(parts) < 2 or not parts[0].startswith("d") or not parts[1].startswith("n"):
                continue
            try:
                D = int(parts[0][1:])
                N = int(parts[1][1:])
            except ValueError:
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


def certify_and_save_gpu(
    D: int,
    N: int,
    X: np.ndarray,
    tag: str,
    eff_cos: str,
    registry: dict[tuple[int, int], tuple[float, Path]],
) -> dict | None:
    r = check_against_baseline(X, eff_cos)
    if not r["strict_beat"]:
        return None
    key = (D, N)
    if key in registry and registry[key][0] <= r["cos_float"] + 1e-13:
        return None
    out_path = REC_GPU / f"d{D}_n{N}_gpu_{tag}.csv"
    save_csv_code(out_path, X)
    r_disk = check_against_baseline(load_csv_code(out_path), eff_cos)
    if not r_disk["strict_beat"]:
        out_path.unlink(missing_ok=True)
        return None
    registry[key] = (r_disk["cos_float"], out_path)
    r_disk["D"] = D
    r_disk["N"] = N
    r_disk["tag"] = f"gpu_{tag}"
    r_disk["file"] = str(out_path)
    r_disk["ts"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(GPU_BEATS, "a", encoding="utf-8") as f:
        f.write(json.dumps({k: v for k, v in r_disk.items() if k != "worst_pair"}) + "\n")
    return r_disk


def load_done_targets() -> set[tuple[int, int, int]]:
    done: set[tuple[int, int, int]] = set()
    if GPU_PROGRESS.exists():
        with open(GPU_PROGRESS, "r", encoding="utf-8") as f:
            for line in f:
                try:
                    j = json.loads(line)
                    done.add((int(j["wave"]), int(j["D"]), int(j["N"])))
                except Exception:
                    continue
    return done


def log_gpu(entry: dict) -> None:
    entry["ts"] = time.strftime("%Y-%m-%d %H:%M:%S")
    with open(GPU_PROGRESS, "a", encoding="utf-8") as f:
        f.write(json.dumps(entry) + "\n")


def get_gpu_budget(K: int, base_B_polite: int = 256, base_B_overdrive: int = 640) -> tuple[int, float, bool]:
    """Return (batch_B, duty_sleep_ratio, sidelobe_alive) adapted live to GPU availability."""
    sl = is_sidelobe_hunter_running()
    if sl:
        B = base_B_polite if K <= 160 else (192 if K <= 280 else 128)
        return B, 0.80, True
    else:
        B = base_B_overdrive if K <= 160 else (448 if K <= 280 else 256)
        return B, 0.0, False


# ============================================================================
# GPU Wave 1: D=4 (S^3) Full Free-Action Chiral Sweep (N = 160..1024)
# ============================================================================

def run_gpu_wave1_d4(
    eng: BlackwellTammesEngine,
    eff: dict[int, dict[int, str]],
    registry: dict[tuple[int, int], tuple[float, Path]],
    n_min: int = 160,
    n_max: int = 1024,
    only_targets: list[int] | None = None,
) -> int:
    if only_targets is not None:
        targets = only_targets
    else:
        # Prioritize D=4 sizes divisible by 8, 12, 16, 20, 24, 6, 4 — higher N + density dips first!
        scored = []
        for N in range(n_min, n_max + 1):
            if N not in eff[4]:
                continue
            if not (N % 4 == 0 or N % 6 == 0 or N % 5 == 0):
                continue
            c = float(eff[4][N])
            c_prev = float(eff[4].get(N - 1, c))
            c_next = float(eff[4].get(N + 1, c))
            dip = c - 0.5 * (c_prev + c_next)
            has_q = 1.0 if (N % 8 == 0 or N % 12 == 0 or N % 16 == 0 or N % 20 == 0) else 0.0
            # Softest high-N Q8/Q12/Q16/L(m,q) targets first!
            prio = 0.8 * has_q + 0.0015 * N + 250.0 * dip
            scored.append((prio, N))
        scored.sort(reverse=True)
        targets = [n for _, n in scored]

    done_set = load_done_targets() if only_targets is None else set()
    targets = [n for n in targets if (1, 4, n) not in done_set]
    print(f"\n=== GPU WAVE 1: D=4 (S^3) Blackwell Chiral Sweep ({len(targets)} remaining targets) ===", flush=True)
    beats = 0
    t_w = time.perf_counter()

    for idx, N in enumerate(targets, 1):
        eff_cos = eff[4][N]
        base_f = float(eff_cos)
        gap = max(1e-3, 1.0 - base_f)
        # Tight GPU->SLP gate: GPU mode=3 already converges to ~2e-5 of continuous optimum!
        slp_gate = base_f + max(2.8e-4, 0.008 * gap)

        cands = candidate_free_groups_4d(N)
        # Keep K <= 160 in D=4 so single-threaded FP64 SymSLP-SOC stays < 5s (never stalls on huge Ci LPs!)
        cands = [(g, o) for (g, o) in cands if 8 <= N // o <= 160][:6]
        if not cands:
            log_gpu({"wave": 1, "D": 4, "N": N, "beat": False, "best_cos": 2.0, "baseline": base_f, "margin": -1.0, "group": None, "sl": True})
            continue

        t_n = time.perf_counter()
        best_c = 2.0
        best_g = None
        won = False
        sl_alive = True

        for gi, (gname, order) in enumerate(cands):
            K = N // order
            B, duty, sl_alive = get_gpu_budget(K, base_B_polite=256, base_B_overdrive=640)
            waves = 3 if sl_alive else 4

            if gname == "Ci":
                G = [np.eye(4), -np.eye(4)]
                reps, mus, gs = eng.run_memetic_gpu(
                    D=4, K=K, B=B, mode=1, n_waves=waves,
                    seed=140000 + N * 37 + gi, duty_sleep_ratio=duty,
                )
            elif gname.startswith("L_"):
                _, ms, qs = gname.split("_")
                rot, G = build_cyclic_rot_table(4, int(ms), [1, int(qs)])
                reps, mus, gs = eng.run_memetic_gpu(
                    D=4, K=K, B=B, mode=2, rot_f32=rot, n_waves=waves,
                    seed=140000 + N * 37 + gi, duty_sleep_ratio=duty,
                )
            else:
                G = build_free_group_4d(gname)
                G_f32 = np.ascontiguousarray(np.asarray(G, dtype=np.float32).reshape(order, 16))
                reps, mus, gs = eng.run_memetic_gpu(
                    D=4, K=K, B=B, mode=3, rot_f32=G_f32, n_waves=waves,
                    seed=140000 + N * 37 + gi, duty_sleep_ratio=duty,
                )

            c_gpu = float(mus[0])
            if c_gpu < best_c:
                best_c, best_g = c_gpu, gname

            # Only invoke polite single-threaded CPU SymSLP-SOC when GPU is genuinely close!
            if c_gpu < slp_gate:
                n_pol = 3 if (c_gpu < base_f + 1.2e-4 and K <= 110) else 2
                m_it = 50 if K <= 110 else 30
                for ei in range(min(n_pol, len(reps))):
                    if ei > 0 and float(mus[ei]) > slp_gate + 1.5e-4:
                        break
                    _, Xp, cp, _ = slp_polish_sym(G, reps[ei], max_iter=m_it, init_rho=0.04, tol_gain=1e-13, verbose=False)
                    if cp < best_c:
                        best_c, best_g = float(cp), gname
                    cert = certify_and_save_gpu(4, N, Xp, gname, eff_cos, registry)
                    if cert is not None:
                        won = True
                        beats += 1
                        print(
                            f"  [GPU-W1 {idx:3d}/{len(targets)}] *** D=4 BEAT N={N:4d} ({gname:6s} B={B}): "
                            f"{cert['cos_12_up']} < {eff_cos} (+{base_f - cert['cos_float']:.3e}) "
                            f"[{time.perf_counter()-t_n:.1f}s, sl={sl_alive}] ***",
                            flush=True,
                        )

        if not won:
            print(
                f"  [GPU-W1 {idx:3d}/{len(targets)}] D=4 N={N:4d} miss best={best_c:.8f} ({str(best_g):6s}) "
                f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t_n:.1f}s, sl={sl_alive}] | W1_beats={beats}",
                flush=True,
            )
        log_gpu({
            "wave": 1, "D": 4, "N": N, "beat": won, "best_cos": best_c,
            "baseline": base_f, "margin": base_f - best_c, "group": best_g, "sl": sl_alive,
        })

    print(f"=== GPU WAVE 1 DONE: {beats} new/improved D=4 beats in {(time.perf_counter()-t_w)/60.0:.1f} min ===", flush=True)
    return beats


# ============================================================================
# GPU Wave 2: D=3 Massive B=512..768 Low-Symmetry Strike on Remaining Unbeaten N=500..1024
# ============================================================================

def run_gpu_wave2_d3_lowsym(
    eng: BlackwellTammesEngine,
    eff: dict[int, dict[int, str]],
    registry: dict[tuple[int, int], tuple[float, Path]],
    n_min: int = 500,
    n_max: int = 1024,
) -> int:
    # Refresh registry from disk so we skip everything CPU task-336 ALREADY beat!
    registry.update(scan_all_records(eff))
    todo = [N for N in range(n_max, n_min - 1, -1) if N in eff[3] and (3, N) not in registry]
    print(f"\n=== GPU WAVE 2: D=3 Massive Blackwell Strike on {len(todo)} Remaining Unbeaten N={n_min}..{n_max} ===", flush=True)
    beats = 0

    for idx, N in enumerate(todo, 1):
        # Re-check disk in case CPU just beat this N!
        if (3, N) in registry:
            continue
        eff_cos = eff[3][N]
        base_f = float(eff_cos)
        gap = max(1e-4, 1.0 - base_f)
        slp_gate = base_f + max(4.0e-5, 0.008 * gap)

        # Free-action S^2 groups dividing N (no fixed-point overhead needed in GPU mode=1/3!)
        # Priority: D5(10), S10(10), D3(6), S6(6), T(12), C5(5), D2(4), C3(3), Ci(2), C2(2)
        g_cands = []
        for gname, order in [("D5", 10), ("S10", 10), ("D3", 6), ("S6", 6), ("T", 12), ("C5", 5), ("D2", 4), ("C3", 3), ("Ci", 2), ("C2", 2)]:
            if N % order == 0 and N // order <= 512:
                g_cands.append((gname, order))
        g_cands = g_cands[:4]
        if not g_cands:
            continue

        t_n = time.perf_counter()
        best_c = 2.0
        best_g = None
        won = False
        sl_alive = True

        for gi, (gname, order) in enumerate(g_cands):
            K = N // order
            B, duty, sl_alive = get_gpu_budget(K, base_B_polite=256, base_B_overdrive=512)
            waves = 3 if sl_alive else 4

            if gname == "Ci":
                G = [np.eye(3), -np.eye(3)]
                reps, mus, gs = eng.run_memetic_gpu(
                    D=3, K=K, B=B, mode=1, n_waves=waves,
                    seed=230000 + N * 41 + gi, duty_sleep_ratio=duty,
                )
            else:
                G = build_point_group_s2(gname)
                G_f32 = np.ascontiguousarray(np.asarray(G, dtype=np.float32).reshape(order, 9))
                reps, mus, gs = eng.run_memetic_gpu(
                    D=3, K=K, B=B, mode=3, rot_f32=G_f32, n_waves=waves,
                    seed=230000 + N * 41 + gi, duty_sleep_ratio=duty,
                )

            c_gpu = float(mus[0])
            if c_gpu < best_c:
                best_c, best_g = c_gpu, gname
            if c_gpu < slp_gate:
                for ei in range(min(4, len(reps))):
                    _, Xp, cp, _ = slp_polish_sym(G, reps[ei], max_iter=55, init_rho=0.03, tol_gain=1e-13, verbose=False)
                    if cp < best_c:
                        best_c, best_g = float(cp), gname
                    cert = certify_and_save_gpu(3, N, Xp, gname, eff_cos, registry)
                    if cert is not None:
                        won = True
                        beats += 1
                        print(
                            f"  [GPU-W2 {idx:3d}/{len(todo)}] *** D=3 BEAT N={N:4d} ({gname:4s} B={B}): "
                            f"{cert['cos_12_up']} < {eff_cos} (+{base_f - cert['cos_float']:.3e}) "
                            f"[{time.perf_counter()-t_n:.1f}s] ***",
                            flush=True,
                        )
                        break
            if won:
                break

        if not won:
            print(
                f"  [GPU-W2 {idx:3d}/{len(todo)}] D=3 N={N:4d} miss best={best_c:.8f} ({str(best_g):4s}) "
                f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t_n:.1f}s]",
                flush=True,
            )
        log_gpu({"wave": 2, "D": 3, "N": N, "beat": won, "best_cos": best_c, "baseline": base_f, "group": best_g})
    return beats


# ============================================================================
# GPU Wave 3: D=5,6,7,8 Non-Lattice Density-Dip Sweep
# ============================================================================

def is_algebraic_plateau(c: float) -> bool:
    """Skip exact simple rational lattice shells (1/2, 2/3, 3/4, 4/5, 5/6, 3/5, 7/10, ...)."""
    for q in range(1, 13):
        if abs(c * q - round(c * q)) < 1e-6:
            return True
    return False


def run_gpu_wave3_high_d(
    eng: BlackwellTammesEngine,
    eff: dict[int, dict[int, str]],
    registry: dict[tuple[int, int], tuple[float, Path]],
    dims: list[int] = [5, 6, 7, 8],
    max_per_dim: int = 80,
) -> int:
    print(f"\n=== GPU WAVE 3: High-D {dims} Non-Lattice Density-Dip Sweep ===", flush=True)
    beats = 0

    for D in dims:
        scored = []
        for N in range(120, 1025):
            if N not in eff[D] or (D, N) in registry:
                continue
            c = float(eff[D][N])
            if is_algebraic_plateau(c):
                continue
            c_prev = float(eff[D].get(N - 1, c))
            c_next = float(eff[D].get(N + 1, c))
            dip = c - 0.5 * (c_prev + c_next)
            if N % 2 != 0:
                continue  # Focus on even N (supports Ci, S_{2k}, L(m,q)!)
            prio = 0.001 * N + 300.0 * dip
            scored.append((prio, N))
        scored.sort(reverse=True)
        targets = [n for _, n in scored[:max_per_dim]]
        print(f"  [D={D}] {len(targets)} non-lattice targets selected", flush=True)

        for idx, N in enumerate(targets, 1):
            eff_cos = eff[D][N]
            base_f = float(eff_cos)
            gap = max(1e-3, 1.0 - base_f)
            slp_gate = base_f + max(6.0e-4, 0.012 * gap)

            # Test moderate-order chiral cyclic/rotoreflection + antipodal Ci
            cands = []
            for m in (8, 10, 12, 6, 4):
                if N % m == 0 and 12 <= N // m <= 180:
                    # Pick coprime twist vector qs of length D//2
                    coprimes = [q for q in range(1, m // 2 + 1) if math.gcd(m, q) == 1]
                    qs = [coprimes[p % len(coprimes)] for p in range(D // 2)]
                    cands.append((f"C{m}", 2, m, qs))
            if N % 2 == 0 and N // 2 <= 320:
                cands.append(("Ci", 1, 2, None))
            cands = cands[:4]

            t_n = time.perf_counter()
            best_c = 2.0
            best_tag = None
            won = False
            for gi, (gtag, mode, m, qs) in enumerate(cands):
                K = N // m
                B, duty, sl_alive = get_gpu_budget(K, base_B_polite=256, base_B_overdrive=512)
                if mode == 1:
                    G = [np.eye(D), -np.eye(D)]
                    rot = None
                else:
                    rot, G = build_cyclic_rot_table(D, m, qs)
                reps, mus, gs = eng.run_memetic_gpu(
                    D=D, K=K, B=B, mode=mode, rot_f32=rot, n_waves=3 if sl_alive else 4,
                    seed=350000 + D * 10000 + N * 17 + gi, duty_sleep_ratio=duty,
                )
                c_gpu = float(mus[0])
                if c_gpu < best_c:
                    best_c, best_tag = c_gpu, gtag
                if c_gpu < slp_gate:
                    for ei in range(min(3, len(reps))):
                        _, Xp, cp, _ = slp_polish_sym(G, reps[ei], max_iter=45, init_rho=0.04, tol_gain=1e-12, verbose=False)
                        if cp < best_c:
                            best_c, best_tag = float(cp), gtag
                        cert = certify_and_save_gpu(D, N, Xp, gtag, eff_cos, registry)
                        if cert is not None:
                            won = True
                            beats += 1
                            print(
                                f"  [GPU-W3 D={D} {idx:2d}/{len(targets)}] *** BEAT N={N:4d} ({gtag}): "
                                f"{cert['cos_12_up']} < {eff_cos} (+{base_f - cert['cos_float']:.3e}) ***",
                                flush=True,
                            )
                            break
                if won:
                    break
            if not won and idx % 10 == 0:
                print(
                    f"  [GPU-W3 D={D} {idx:2d}/{len(targets)}] N={N:4d} best={best_c:.7f} ({best_tag}) "
                    f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t_n:.1f}s]",
                    flush=True,
                )
            log_gpu({"wave": 3, "D": D, "N": N, "beat": won, "best_cos": best_c, "baseline": base_f, "group": best_tag})
    return beats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", type=str, default="", help="Comma-separated D=4 N list for smoke test")
    args = ap.parse_args()

    eff = load_effective_baselines()
    registry = scan_all_records(eff)
    eng = BlackwellTammesEngine(0)
    sl = is_sidelobe_hunter_running()
    print(
        f"=== Blackwell RTX 5070 Ti Overnight GPU Hunter | {eng.gpu.name} cc={eng.gpu.cc} SMs={eng.gpu.sm_count} "
        f"| sidelobe_hunter={sl} | existing beats: {len(registry)} ===",
        flush=True,
    )

    if args.smoke:
        targets = [int(x.strip()) for x in args.smoke.split(",") if x.strip()]
        run_gpu_wave1_d4(eng, eff, registry, only_targets=targets)
        return

    b1 = run_gpu_wave1_d4(eng, eff, registry, n_min=160, n_max=1024)
    b2 = run_gpu_wave2_d3_lowsym(eng, eff, registry, n_min=500, n_max=1024)
    b3 = run_gpu_wave3_high_d(eng, eff, registry, dims=[5, 6, 7, 8], max_per_dim=80)
    print(f"\n=== GPU CAMPAIGN COMPLETE | New/Improved Beats: W1(D4)={b1}, W2(D3)={b2}, W3(D5-8)={b3} ===", flush=True)


if __name__ == "__main__":
    main()
