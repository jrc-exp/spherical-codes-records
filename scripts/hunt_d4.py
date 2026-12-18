"""4D (S^3) Free-Action Chiral Symmetry Hunter:
  - Binary polyhedral groups: 2I (order 120), 2O (48), 2T (24)
  - Generalized quaternion groups: Q_{4k} (order 8, 12, 16, 20, 24, 32, ...)
  - Lens-space free cyclic actions L(m, q): (z1, z2) -> (e^{2pi i/m} z1, e^{2pi i q/m} z2), gcd(m,q)=1
  - C++ Zen 5 AVX-512 Hertzian Soft-Sphere Inflation + Hopf-latitude Memetic GA + Exact 4D SymSLP-SOC
"""
from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import time
from pathlib import Path
import numpy as np

from baselines import load_effective_baselines
from slp_polish import slp_polish_sym, slp_polish
from verify import check_against_baseline, save_csv_code, load_csv_code

ROOT = Path(__file__).resolve().parent
DLL_4D = ROOT / "build" / "tammes_4d.dll"
REC_4D = ROOT / "records_d4"
REC_4D.mkdir(parents=True, exist_ok=True)

for mingw_cand in [
    r"C:\Users\josep\AppData\Local\Microsoft\WinGet\Packages\BrechtSanders.WinLibs.POSIX.UCRT_Microsoft.Winget.Source_8wekyb3d8bbwe\mingw64\bin",
    r"C:\msys64\ucrt64\bin",
    r"C:\mingw64\bin",
]:
    if os.path.isdir(mingw_cand):
        try:
            os.add_dll_directory(mingw_cand)
        except OSError:
            pass

_LIB4 = None


def get_lib4():
    global _LIB4
    if _LIB4 is not None:
        return _LIB4
    lib = ctypes.CDLL(str(DLL_4D))
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.batch_memetic_free_4d.argtypes = [
        dptr, dptr, iptr,
        dptr, dptr,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.batch_memetic_free_4d.restype = None
    _LIB4 = lib
    return lib


def quat_left_matrix(q: np.ndarray) -> np.ndarray:
    """4x4 orthogonal matrix of left-multiplication by unit quaternion q=(w,x,y,z)."""
    w, x, y, z = q
    return np.array([
        [w, -x, -y, -z],
        [x,  w, -z,  y],
        [y,  z,  w, -x],
        [z, -y,  x,  w],
    ], dtype=np.float64)


def close_group_4d(gens: list[np.ndarray], tol: float = 1e-7) -> list[np.ndarray]:
    mats = [np.eye(4, dtype=np.float64)]
    queue = [np.eye(4, dtype=np.float64)]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = g @ cur
            if not any(np.max(np.abs(nxt - m)) < tol for m in mats):
                mats.append(nxt)
                queue.append(nxt)
    return mats


def build_free_group_4d(name: str) -> list[np.ndarray]:
    """Build exact 4x4 matrix group G <= SO(4) acting FREELY on S^3 (G[0] = I_4)."""
    if name == "2T":
        # 24-cell unit quaternions: +-1, +-i, +-j, +-k, (+-1 +-i +-j +-k)/2
        g1 = quat_left_matrix(np.array([0.5, 0.5, 0.5, 0.5]))
        g2 = quat_left_matrix(np.array([0.0, 1.0, 0.0, 0.0]))
        return close_group_4d([g1, g2])
    if name == "2O":
        s = math.sqrt(0.5)
        g1 = quat_left_matrix(np.array([0.5, 0.5, 0.5, 0.5]))
        g2 = quat_left_matrix(np.array([s, s, 0.0, 0.0]))
        return close_group_4d([g1, g2])
    if name == "2I":
        phi = (1.0 + math.sqrt(5.0)) / 2.0
        g1 = quat_left_matrix(np.array([0.5, 0.5, 0.5, 0.5]))
        g2 = quat_left_matrix(np.array([0.5 * phi, 0.5 / phi, 0.5, 0.0]))
        return close_group_4d([g1, g2])
    if name.startswith("Q") and name[1:].isdigit():
        # Generalized quaternion group Q_{4k} of order 4k: a = exp(i * pi / k) (order 2k), b = j
        order = int(name[1:])
        assert order % 4 == 0 and order >= 8
        k = order // 4
        a = quat_left_matrix(np.array([math.cos(math.pi / k), math.sin(math.pi / k), 0.0, 0.0]))
        b = quat_left_matrix(np.array([0.0, 0.0, 1.0, 0.0]))
        G = close_group_4d([a, b])
        assert len(G) == order, f"Q{order} gave order {len(G)}"
        return G
    if name.startswith("L_"):
        # Lens-space free action L(m, q): diag(R(2pi/m), R(2pi*q/m))
        _, m_s, q_s = name.split("_")
        m, q = int(m_s), int(q_s)
        assert math.gcd(m, q) == 1
        mats = []
        for k in range(m):
            a1 = 2.0 * math.pi * k / m
            a2 = 2.0 * math.pi * (k * q) / m
            c1, s1 = math.cos(a1), math.sin(a1)
            c2, s2 = math.cos(a2), math.sin(a2)
            mats.append(np.array([
                [c1, -s1, 0.0, 0.0],
                [s1,  c1, 0.0, 0.0],
                [0.0, 0.0, c2, -s2],
                [0.0, 0.0, s2,  c2],
            ], dtype=np.float64))
        return mats
    raise ValueError(f"Unknown 4D group: {name}")


def candidate_free_groups_4d(N: int) -> list[tuple[str, int]]:
    """Prioritize high-yield mirror-free free-action subgroups G <= SO(4) with |G| | N.

    Empirically Q8 (order 8), Q12, Q16, 2T (24), and lens spaces L(m, q) for m in 4..20
    hit the sweet spot of K = N/|G| in [20, 140] without over-constraining S^3!
    """
    cands = []
    # Sweet-spot quaternion & binary polyhedral groups first!
    for name, order in [("Q8", 8), ("Q12", 12), ("Q16", 16), ("Q20", 20), ("2T", 24), ("Q24", 24), ("2O", 48)]:
        if N % order == 0 and 4 <= N // order <= 160:
            cands.append((name, order))
    # Sweet-spot lens spaces L(m, q) (order 4..24, K in [20, 150])
    for m in [8, 10, 12, 6, 5, 16, 15, 20, 14, 9, 7, 4, 24, 18]:
        if N % m == 0 and 12 <= N // m <= 160:
            seen_q = set()
            qs = []
            for q in range(1, m):
                if math.gcd(m, q) != 1:
                    continue
                q_inv = pow(q, -1, m)
                canon = min(q, m - q, q_inv, m - q_inv)
                if canon not in seen_q:
                    seen_q.add(canon)
                    qs.append(canon)
            for q in qs[:3]:
                cands.append((f"L_{m}_{q}", m))
    return cands[:14]


def hunt_one_4d(N: int, eff_cos: str, intensity: float = 1.0, n_threads: int = 6) -> dict:
    lib = get_lib4()
    t0 = time.time()
    base_f = float(eff_cos)
    gap_scale = max(1e-3, 1.0 - base_f)
    cpp_gate = base_f + max(8.0e-4, 0.025 * gap_scale)

    cands = candidate_free_groups_4d(N)
    best_r = None
    best_X = None
    best_tag = None

    for gname, order in cands:
        K = N // order
        if K > 180:
            continue
        G = build_free_group_4d(gname)
        G_flat = np.ascontiguousarray(np.asarray(G, dtype=np.float64).reshape(order, 16))
        B = int(round((56 if order >= 12 else 32) * intensity))
        gens = 7 if order >= 12 else 5
        iters = 110 if order >= 12 else 95
        rng = np.random.default_rng(20261218 + 997 * N + 31 * order + hash(gname) % 1000)
        init_reps = rng.normal(size=(B, K, 4))
        init_reps /= np.linalg.norm(init_reps, axis=2, keepdims=True)
        init_reps = np.ascontiguousarray(init_reps, dtype=np.float64)

        E_max = 10
        elites_out = np.zeros((E_max, K, 4), dtype=np.float64)
        elites_mu = np.full(E_max, 2.0, dtype=np.float64)
        out_n = np.zeros(1, dtype=np.int32)

        tg = time.time()
        lib.batch_memetic_free_4d(
            elites_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            elites_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            out_n.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            init_reps.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            G_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            order, B, K, E_max, gens, 4, iters,
            0.42, n_threads, ctypes.c_uint64(20261218 + 1009 * N + order),
        )
        dt_c = time.time() - tg
        ne = int(out_n[0])
        if ne == 0:
            continue
        c_best = float(elites_mu[0])
        if c_best > cpp_gate and best_r is not None:
            continue

        tp = time.time()
        pol_X, pol_mu = None, 2.0
        for ei in range(min(2, ne)):
            if ei > 0 and float(elites_mu[ei]) > c_best + 5e-5:
                break
            _, X_p, mu_p, _ = slp_polish_sym(G, elites_out[ei], max_iter=55)
            if mu_p < pol_mu:
                pol_mu, pol_X = mu_p, X_p
        dt_s = time.time() - tp
        r = check_against_baseline(pol_X, eff_cos)
        if r["strict_beat"] or r["gain_exact"] > -5e-4:
            print(
                f"  [4D N={N:4d} {gname:7s} K={K:3d}] cpp={c_best:.8f} ({dt_c:.2f}s) slp={dt_s:.2f}s -> "
                f"{r['cos_12_up']} dCos={r['gain_exact']:+.3e} [{'BEAT!!' if r['strict_beat'] else 'close'}]",
                flush=True,
            )
        if best_r is None or r["cos_float"] < best_r["cos_float"]:
            best_r, best_X, best_tag = r, pol_X, gname
            if best_r["strict_beat"]:
                cpp_gate = min(cpp_gate, best_r["cos_float"] + 1.5e-4)

    elapsed = time.time() - t0
    if best_r is not None and best_r["strict_beat"]:
        out_p = REC_4D / f"d4_n{N}_{best_tag}.csv"
        save_csv_code(out_p, best_X)
        r_disk = check_against_baseline(load_csv_code(out_p), eff_cos)
        assert r_disk["strict_beat"]
        best_r = r_disk
        print(
            f">>> CERTIFIED 4D BEAT (4, {N:4d}) via {best_tag} in {elapsed:.1f}s: "
            f"{best_r['cos_12_up']} < {eff_cos} (gain={best_r['gain_exact']:+.3e}) <<<",
            flush=True,
        )
    else:
        print(
            f"--- (4, {N:4d}) in {elapsed:.1f}s | best={best_tag}: "
            f"{best_r['cos_12_up'] if best_r else 'none'} vs {eff_cos} "
            f"(dCos={best_r['gain_exact'] if best_r else -1:+.3e})",
            flush=True,
        )
    return {"N": N, "elapsed_s": round(elapsed, 2), "best_tag": best_tag, **(best_r or {})}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ns", type=str, default="240,360,480,500,600,720,840,960,1000")
    ap.add_argument("--intensity", type=float, default=1.0)
    ap.add_argument("--threads", type=int, default=6)
    args = ap.parse_args()

    eff = load_effective_baselines()
    ns = [int(x) for x in args.ns.split(",") if x.strip()]
    results = {}
    beats = 0
    t0 = time.time()
    for N in ns:
        res = hunt_one_4d(N, eff[4][N], intensity=args.intensity, n_threads=args.threads)
        results[str(N)] = res
        if res.get("strict_beat"):
            beats += 1
        with open(REC_4D / "d4_summary.json", "w", encoding="utf-8") as f:
            json.dump({"beats": beats, "total": len(results), "elapsed_s": round(time.time() - t0, 1), "results": results}, f, indent=2)
    print(f"\n4D PILOT DONE: {beats}/{len(ns)} certified beats in {time.time() - t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
