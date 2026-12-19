"""Round-2 Local RTX 5070 Ti FULL OVERDRIVE (0ms sleep, B=768..1024, 5 memetic waves!).

Splits work cleanly with Colab Big GPU (ZERO overlap!):
  - Local RTX 5070 Ti owns:
      Wave A: D=4 N=240..699 ALL canonical Lens-Space L(m,q) twists + Q8, Q12, Q16, Q20, 2T, Q24
              (4x-5x deeper than last night's polite run + subgroup lifts L(2m,q)->L(m,q) & Q16/2T->Q8!)
      Wave B: D=3 N=500..749 remaining unbeaten targets via fixed-orbit SMEM GPU kernel (B=1024)
  - Colab Big GPU owns:
      D=4 N=700..1024 + D=3 N=750..1024 at B=1536..2048!
"""
from __future__ import annotations

import ctypes
import json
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
from engine import enumerate_orbit_decompositions
from gpu_engine import (
    BlackwellTammesEngine,
    build_cyclic_rot_table,
)
from hunt_d4 import build_free_group_4d
from hunt_gpu_overnight import REC_GPU, certify_and_save_gpu, scan_all_records
from slp_polish import build_point_group_s2, expand_orbits, slp_polish_sym

R2_GPU_LOG = REC_GPU / "round2_local_gpu.jsonl"
CU_V2_PATH = ROOT.parent / "src" / "tammes_gpu_v2.cu"


def all_d4_chiral_groups(N: int) -> list[tuple[str, int, str, int, list[int] | None]]:
    """Return rich list of (tag, order, kind, m, qs) for D=4, covering ALL canonical L(m,q) & Q/2T!"""
    out = []
    # 1. Binary polyhedral & generalized quaternion (non-abelian!)
    for name, order in [("Q8", 8), ("Q12", 12), ("Q16", 16), ("Q20", 20), ("2T", 24), ("Q24", 24), ("2O", 48)]:
        if N % order == 0 and 8 <= N // order <= 160:
            out.append((name, order, "mat", order, None))
    # 2. ALL canonical Lens-Space L(m, q) — remember L_6_1, L_8_1, L_9_1, L_10_1 crushed Kremer by +4e-4!
    for m in [6, 8, 9, 10, 12, 7, 14, 15, 16, 18, 20, 5, 24]:
        if N % m == 0 and 10 <= N // m <= 160:
            seen = set()
            for q in range(1, m):
                if math.gcd(m, q) != 1:
                    continue
                q_inv = pow(q, -1, m)
                canon = min(q, m - q, q_inv, m - q_inv)
                if canon not in seen:
                    seen.add(canon)
                    out.append((f"L_{m}_{canon}", m, "cyc", m, [1, canon]))
    return out[:14]


def run_s2_fixed_orbit_gpu(
    eng: BlackwellTammesEngine,
    decomp: dict,
    N: int,
    B: int = 1024,
    n_waves: int = 3,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Launch specialized D=3 fixed-orbit SMEM kernel tammes_s2_sym_step on local RTX 5070 Ti!"""
    if not hasattr(eng, "_s2_fn"):
        src = "#define DIM 3\n" + CU_V2_PATH.read_text(encoding="utf-8")
        mod, fn = eng.gpu.load_kernel(src, "tammes_s2_sym_step", max_dynamic_smem=65536)
        eng._s2_mod = mod
        eng._s2_fn = fn
    fn = eng._s2_fn

    gname = decomp["group"]
    G = build_point_group_s2(gname)
    G_f32 = np.ascontiguousarray(np.asarray(G, dtype=np.float32).reshape(len(G), 9))
    fixed = decomp["fixed"]
    n_fixed = len(fixed)
    n_gen = decomp["n_gen"]
    K = n_fixed + n_gen

    rng = np.random.default_rng(seed)
    tmpl = np.zeros((K, 3), dtype=np.float64)
    for i, (_, vec, _) in enumerate(fixed):
        tmpl[i] = vec
    for i in range(n_fixed, K):
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        tmpl[i] = v
    X_tmp, prov = expand_orbits(G, tmpl, tol=1e-5)
    assert X_tmp.shape[0] == N
    prov_rep = np.ascontiguousarray([p[0] for p in prov], dtype=np.int32)
    prov_g = np.ascontiguousarray([p[1] for p in prov], dtype=np.int32)
    first_pt = np.zeros(K, dtype=np.int32)
    for r in range(K):
        first_pt[r] = int(np.where(prov_rep == r)[0][0])

    R0 = np.zeros((B, K, 3), dtype=np.float32)
    for b in range(B):
        for i, (_, vec, _) in enumerate(fixed):
            R0[b, i] = vec.astype(np.float32)
    gen_rand = rng.normal(size=(B, n_gen, 3)).astype(np.float32)
    gen_rand /= np.linalg.norm(gen_rand, axis=2, keepdims=True)
    R0[:, n_fixed:, :] = gen_rand
    R0 = np.ascontiguousarray(R0)

    V0 = np.zeros_like(R0)
    BestR = R0.copy()
    BestMu = np.full(B, 2.0, dtype=np.float32)
    State = np.zeros((B, 4), dtype=np.float32)
    State[:, 0] = 0.05; State[:, 1] = 0.25; State[:, 3] = 0.002

    smem_bytes = (3 * K + 3 * N + 9 * len(G) + 16) * 4
    threads = 256 if K >= 128 else (128 if K >= 64 else 64)
    gap_est = 6.95 / float(N)

    d_R = eng.gpu.alloc(R0.nbytes)
    d_V = eng.gpu.alloc(V0.nbytes)
    d_BR = eng.gpu.alloc(BestR.nbytes)
    d_BM = eng.gpu.alloc(BestMu.nbytes)
    d_St = eng.gpu.alloc(State.nbytes)
    d_G = eng.gpu.alloc(G_f32.nbytes)
    d_pr = eng.gpu.alloc(prov_rep.nbytes)
    d_pg = eng.gpu.alloc(prov_g.nbytes)
    d_fp = eng.gpu.alloc(first_pt.nbytes)

    try:
        eng.gpu.htod(d_R, R0); eng.gpu.htod(d_V, V0); eng.gpu.htod(d_BR, BestR)
        eng.gpu.htod(d_BM, BestMu); eng.gpu.htod(d_St, State)
        eng.gpu.htod(d_G, G_f32); eng.gpu.htod(d_pr, prov_rep)
        eng.gpu.htod(d_pg, prov_g); eng.gpu.htod(d_fp, first_pt)

        def step_chunk(obj_type: int, param: float, steps: int):
            eng.gpu.launch(
                fn, (B, 1, 1), (threads, 1, 1),
                [
                    ctypes.c_uint64(d_R), ctypes.c_uint64(d_V), ctypes.c_uint64(d_BR),
                    ctypes.c_uint64(d_BM), ctypes.c_uint64(d_St), ctypes.c_uint64(d_G),
                    ctypes.c_uint64(d_pr), ctypes.c_uint64(d_pg), ctypes.c_uint64(d_fp),
                    ctypes.c_int(B), ctypes.c_int(K), ctypes.c_int(n_fixed),
                    ctypes.c_int(N), ctypes.c_int(len(G)),
                    ctypes.c_int(obj_type), ctypes.c_float(param), ctypes.c_int(steps),
                ],
                smem_bytes=smem_bytes,
            )
            eng.gpu.sync()

        csteps = 200
        for wave in range(n_waves):
            if wave == 0:
                step_chunk(0, 2.5 / gap_est, csteps)
                step_chunk(0, 7.0 / gap_est, csteps)
            for mult in (18.0, 55.0, 170.0, 520.0):
                beta = min(120000.0, mult / gap_est)
                step_chunk(0, beta, csteps)
                step_chunk(0, beta, csteps)
            # Tight Hertzian bisection
            eng.gpu.dtoh(BestR, d_BR)
            eng.gpu.htod(d_R, BestR); eng.gpu.htod(d_V, V0)
            State[:, 0] = 0.04; State[:, 1] = 0.22; State[:, 2] = 0.0; State[:, 3] = np.float32(0.008 * gap_est)
            eng.gpu.htod(d_St, State)
            for _ in range(3):
                step_chunk(1, 0.0, csteps)

            if wave + 1 < n_waves:
                eng.gpu.dtoh(BestMu, d_BM); eng.gpu.dtoh(BestR, d_BR)
                ord_i = np.argsort(BestMu)
                nk = max(16, B // 8)
                elites = BestR[ord_i[:nk]].copy()
                Rn = np.empty_like(BestR)
                Rn[:nk] = elites
                sp = math.sqrt(4.0 * math.pi / N)
                for b in range(nk, B):
                    src = elites[b % nk].copy()
                    if b < (3 * B) // 4:
                        amp = float(0.18 + 0.35 * rng.random()) * sp
                        mask = rng.random(n_gen) < 0.30
                        if mask.any():
                            src[n_fixed:][mask] += amp * rng.normal(size=(int(mask.sum()), 3)).astype(np.float32)
                            src[n_fixed:] /= np.linalg.norm(src[n_fixed:], axis=1, keepdims=True)
                    else:
                        g_r = rng.normal(size=(n_gen, 3)).astype(np.float32)
                        g_r /= np.linalg.norm(g_r, axis=1, keepdims=True)
                        src[n_fixed:] = g_r
                    Rn[b] = src
                BMn = np.full(B, 2.0, dtype=np.float32)
                BMn[:nk] = BestMu[ord_i[:nk]]
                State[:, 0] = 0.05; State[:, 1] = 0.25; State[:, 2] = 0.0
                eng.gpu.htod(d_R, np.ascontiguousarray(Rn)); eng.gpu.htod(d_V, V0)
                eng.gpu.htod(d_BR, np.ascontiguousarray(Rn)); eng.gpu.htod(d_BM, BMn); eng.gpu.htod(d_St, State)

        eng.gpu.dtoh(BestMu, d_BM); eng.gpu.dtoh(BestR, d_BR)
        ord_i = np.argsort(BestMu)
        return BestR[ord_i].astype(np.float64), BestMu[ord_i].astype(np.float64), G
    finally:
        for p in (d_R, d_V, d_BR, d_BM, d_St, d_G, d_pr, d_pg, d_fp):
            eng.gpu.free(p)


def main():
    eff = load_effective_baselines()
    registry = scan_all_records(eff)
    eng = BlackwellTammesEngine(0)
    print(
        f"=== LOCAL RTX 5070 Ti FULL OVERDRIVE (0ms sleep, B=768..1024) | "
        f"{eng.gpu.name} SMs={eng.gpu.sm_count} | existing beats={len(registry)} ===",
        flush=True,
    )

    # ---------------- WAVE A: D=4 N=240..699 ALL Lens-Space L(m,q) + Q8..2T ----------------
    d4_targets = []
    for N in range(699, 239, -1):
        if N not in eff[4]:
            continue
        cands = all_d4_chiral_groups(N)
        if not cands:
            continue
        c = float(eff[4][N])
        dip = c - 0.5 * (float(eff[4].get(N - 1, c)) + float(eff[4].get(N + 1, c)))
        prio = (0.002 * N) + (250.0 * dip) + (0.4 if (4, N) not in registry else -0.5)
        d4_targets.append((prio, N, cands))
    d4_targets.sort(reverse=True)

    print(f"\n=== LOCAL GPU WAVE A: D=4 N=240..699 ({len(d4_targets)} targets, FULL OVERDRIVE!) ===", flush=True)
    beats_a = 0
    for idx, (_, N, cands) in enumerate(d4_targets, 1):
        eff_cos = eff[4][N]
        base_f = float(eff_cos)
        gap = max(1e-3, 1.0 - base_f)
        slp_gate = base_f + max(3.5e-4, 0.010 * gap)

        t0 = time.perf_counter()
        best_c = 2.0
        best_tag = None
        won = False

        for gi, (gtag, order, kind, m, qs) in enumerate(cands):
            K = N // order
            B = 768 if K <= 100 else (512 if K <= 140 else 384)
            if kind == "cyc":
                rot, G = build_cyclic_rot_table(4, m, qs)
                reps, mus, _ = eng.run_memetic_gpu(
                    D=4, K=K, B=B, mode=2, rot_f32=rot, n_waves=5,
                    seed=910000 + N * 47 + gi, duty_sleep_ratio=0.0,
                )
            else:
                G = build_free_group_4d(gtag)
                G_f32 = np.ascontiguousarray(np.asarray(G, dtype=np.float32).reshape(order, 16))
                reps, mus, _ = eng.run_memetic_gpu(
                    D=4, K=K, B=B, mode=3, rot_f32=G_f32, n_waves=5,
                    seed=910000 + N * 47 + gi, duty_sleep_ratio=0.0,
                )
            c_g = float(mus[0])
            if c_g < best_c:
                best_c, best_tag = c_g, gtag
            if c_g < slp_gate:
                for ei in range(min(4, len(reps))):
                    if ei > 0 and float(mus[ei]) > slp_gate + 2.0e-4:
                        break
                    _, Xp, cp, _ = slp_polish_sym(G, reps[ei], max_iter=55, init_rho=0.04, tol_gain=1e-13, verbose=False)
                    if cp < best_c:
                        best_c, best_tag = float(cp), gtag
                    cert = certify_and_save_gpu(4, N, Xp, f"r2_{gtag}", eff_cos, registry)
                    if cert is not None:
                        won = True
                        beats_a += 1
                        print(
                            f"  [L-GPU-A {idx:3d}/{len(d4_targets)}] *** D=4 BEAT N={N:4d} ({gtag:7s} B={B}): "
                            f"{cert['cos_12_up']} < {eff_cos} (+{base_f - cert['cos_float']:.3e}) "
                            f"[{time.perf_counter()-t0:.1f}s] ***",
                            flush=True,
                        )
        if not won:
            print(
                f"  [L-GPU-A {idx:3d}/{len(d4_targets)}] D=4 N={N:4d} miss best={best_c:.8f} ({str(best_tag):7s}) "
                f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s] | beats={beats_a}",
                flush=True,
            )
        with open(R2_GPU_LOG, "a", encoding="utf-8") as f:
            f.write(json.dumps({"wave": "A", "D": 4, "N": N, "beat": won, "margin": base_f - best_c, "group": best_tag}) + "\n")

    # ---------------- WAVE B: D=3 N=500..749 Fixed-Orbit SMEM GPU B=1024 ----------------
    registry.update(scan_all_records(eff))
    d3_todo = [N for N in range(749, 499, -1) if N in eff[3] and (3, N) not in registry]
    print(f"\n=== LOCAL GPU WAVE B: D=3 N=500..749 Fixed-Orbit SMEM GPU B=1024 ({len(d3_todo)} targets) ===", flush=True)
    beats_b = 0
    for idx, N in enumerate(d3_todo, 1):
        registry.update(scan_all_records(eff))
        if (3, N) in registry:
            continue
        eff_cos = eff[3][N]
        base_f = float(eff_cos)
        slp_gate = base_f + max(3.5e-5, 0.008 * (1.0 - base_f))

        cands = []
        for gname in ("D5", "S10", "D3", "S6", "T", "D6", "C5", "D4", "D2"):
            for di, d in enumerate(enumerate_orbit_decompositions(gname, N, max_decomps=2)):
                K = len(d["fixed"]) + d["n_gen"]
                if K <= 220 and d["n_gen"] >= 3:
                    cands.append((gname, di, d, K))
            if len(cands) >= 5:
                break
        if not cands:
            continue

        t0 = time.perf_counter()
        best_c = 2.0
        best_g = None
        won = False
        for ci, (gname, di, d, K) in enumerate(cands):
            B = 1024 if K <= 120 else 640
            reps, mus, G = run_s2_fixed_orbit_gpu(eng, d, N, B=B, n_waves=3, seed=960000 + N * 53 + ci)
            c_g = float(mus[0])
            if c_g < best_c:
                best_c, best_g = c_g, gname
            if c_g < slp_gate:
                for ei in range(min(5, len(reps))):
                    _, Xp, cp, _ = slp_polish_sym(G, reps[ei], max_iter=55, init_rho=0.03, tol_gain=1e-13, verbose=False)
                    if cp < best_c:
                        best_c, best_g = float(cp), gname
                    cert = certify_and_save_gpu(3, N, Xp, f"s2gpu_{gname}_{di}", eff_cos, registry)
                    if cert is not None:
                        won = True
                        beats_b += 1
                        print(
                            f"  [L-GPU-B {idx:3d}/{len(d3_todo)}] *** D=3 BEAT N={N:4d} ({gname} B={B}): "
                            f"{cert['cos_12_up']} (+{base_f-cert['cos_float']:.3e}) [{time.perf_counter()-t0:.1f}s] ***",
                            flush=True,
                        )
                        break
            if won:
                break
        if not won:
            print(
                f"  [L-GPU-B {idx:3d}/{len(d3_todo)}] D=3 N={N:4d} miss best={best_c:.8f} ({best_g}) "
                f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s] | beats={beats_b}",
                flush=True,
            )

    print(f"=== LOCAL GPU OVERDRIVE COMPLETE: WaveA(D4)=+{beats_a}, WaveB(D3)=+{beats_b} ===", flush=True)


if __name__ == "__main__":
    main()
