"""Colab L4 Multi-D Complex & Suspended Hopf Fibration Runner (D = 5, 7, 8, 9, 10, 12).

ZERO overlap with local RTX 5070 Ti (currently demolishing D=6 Complex Hopf!):
  - Even D = 8, 10, 12: Complex Hopf Fibration S^1 -> S^{2n-1} -> CP^{n-1} (L(m; 1, 1, ..., 1))
  - Odd  D = 5, 7, 9:   Suspended Hopf Rotoreflection S_{2k}(1, 1, ..., 1) (even m=2k, x_D -> (-1)^g x_D)
  - Exact mathematical bound: ONLY tests m < 2*pi / arccos(eff[D][N]) (cos(2*pi/m) < eff[D][N])!
  - Uses 12 parallel Linux HiGHS-DS workers (with 8s LP safety timeout!) + instant downward cascades!
"""
from __future__ import annotations

import ctypes
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

WORK = Path("/content/sphcodes")
RES = WORK / "results"
RES.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(WORK))

from baselines import load_effective_baselines
from slp_polish import slp_polish_sym
from verify import check_against_baseline, load_csv_code, save_csv_code

LOG_PATH = RES / "colab_hopf.log"
HB_PATH = RES / "colab_sph_heartbeat.json"
LIB_PATH = WORK / "libtammes_hopf.so"


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def write_hb(data: dict) -> None:
    data["ts"] = time.strftime("%Y-%m-%d %H:%M:%S")
    tmp = str(HB_PATH) + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    os.replace(tmp, HB_PATH)


def _worker_init():
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"


def build_hopf_group(D: int, m: int) -> tuple[np.ndarray, list[np.ndarray]]:
    """Build (m, D) float32 rotation table + exact float64 D x D matrices for Hopf L(m;1..1) or S_m(1..1)."""
    if D % 2 == 1 and m % 2 != 0:
        raise ValueError("odd D needs even m: the rotoreflection S_m(1,...,1) has order m only for even m")
    rot = np.zeros((m, D), dtype=np.float32)
    G = []
    n_planes = D // 2
    for g in range(m):
        M = np.zeros((D, D), dtype=np.float64)
        ang = 2.0 * math.pi * g / m
        c, s = math.cos(ang), math.sin(ang)
        for p in range(n_planes):
            rot[g, 2 * p] = np.float32(c)
            rot[g, 2 * p + 1] = np.float32(s)
            M[2 * p, 2 * p] = c; M[2 * p, 2 * p + 1] = -s
            M[2 * p + 1, 2 * p] = s; M[2 * p + 1, 2 * p + 1] = c
        if D % 2 == 1:
            sgn = 1.0 if (g % 2 == 0) else -1.0
            rot[g, D - 1] = np.float32(sgn)
            M[D - 1, D - 1] = sgn
        G.append(M)
    return np.ascontiguousarray(rot), G


def _polish_hopf_worker(args):
    D, m, reps, max_iter = args
    _, G = build_hopf_group(D, m)
    r_p, X_p, c_p, _ = slp_polish_sym(G, reps, max_iter=max_iter, init_rho=0.04, tol_gain=1e-13, verbose=False)
    return float(c_p), r_p, X_p


def load_hopf_lib():
    lib = ctypes.CDLL(str(LIB_PATH))
    fp = ctypes.POINTER(ctypes.c_float)
    lib.colab_run_hopf_gpu.argtypes = [
        ctypes.c_int, fp, fp, fp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int
    ]
    lib.colab_run_hopf_gpu.restype = None
    return lib


def run_hopf_memetic(lib, D: int, K: int, m: int, rot_f32: np.ndarray, B: int, n_waves: int, seed: int):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(B, K, D)).astype(np.float32)
    X /= np.linalg.norm(X, axis=2, keepdims=True)
    X = np.ascontiguousarray(X)
    BestMu = np.full(B, 2.0, dtype=np.float32)
    csteps = 240 if K * K * m <= 90000 else (160 if K * K * m <= 220000 else 100)

    for w in range(n_waves):
        lib.colab_run_hopf_gpu(
            D,
            X.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            BestMu.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            rot_f32.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            B, K, m, csteps,
        )
        ord_i = np.argsort(BestMu)
        if w + 1 < n_waves:
            nk = max(16, B // 8)
            elites = X[ord_i[:nk]].copy()
            gap = max(1e-3, 1.0 - float(BestMu[ord_i[0]]))
            Xn = np.empty_like(X)
            Xn[:nk] = elites
            n_mut = (3 * (B - nk)) // 4
            for b in range(nk, nk + n_mut):
                src = elites[b % nk].copy()
                amp = float(0.06 + 0.22 * rng.random()) * math.sqrt(gap)
                if b % 2 == 0:
                    mask = rng.random(K) < 0.30
                    if mask.any():
                        src[mask] += amp * rng.normal(size=(int(mask.sum()), D)).astype(np.float32)
                else:
                    src += (0.45 * amp) * rng.normal(size=(K, D)).astype(np.float32)
                src /= np.linalg.norm(src, axis=1, keepdims=True)
                Xn[b] = src
            nf = B - (nk + n_mut)
            if nf > 0:
                xf = rng.normal(size=(nf, K, D)).astype(np.float32)
                xf /= np.linalg.norm(xf, axis=2, keepdims=True)
                Xn[nk + n_mut:] = xf
            X = np.ascontiguousarray(Xn)
    ord_i = np.argsort(BestMu)
    return X[ord_i].astype(np.float64), BestMu[ord_i].astype(np.float64)


def certify_save(D: int, N: int, X: np.ndarray, tag: str, eff_cos: str, best_map: dict) -> dict | None:
    r = check_against_baseline(X, eff_cos)
    if not r["strict_beat"]:
        return None
    key = (D, N)
    if key in best_map and best_map[key] <= r["cos_float"] + 1e-13:
        return None
    out_p = RES / f"d{D}_n{N}_colab_{tag}.csv"
    save_csv_code(out_p, X)
    r_d = check_against_baseline(load_csv_code(out_p), eff_cos)
    if not r_d["strict_beat"]:
        out_p.unlink(missing_ok=True)
        return None
    best_map[key] = r_d["cos_float"]
    return r_d


def cascade_down(D: int, N_src: int, X_win: np.ndarray, tag_src: str, eff: dict, best_map: dict, max_drop: int = 30) -> int:
    hits = 0
    X_cur = X_win.copy()
    G = X_cur @ X_cur.T; np.fill_diagonal(G, -2.0)
    mu_cur = float(G.max())
    for k in range(1, max_drop + 1):
        Nt = N_src - k
        if Nt not in eff[D]:
            break
        base_f = float(eff[D][Nt])
        if mu_cur >= base_f - 1e-12:
            break
        deg = (G >= mu_cur - 1e-4).sum(axis=1)
        X_cur = np.delete(X_cur, int(np.argmax(deg)), axis=0)
        G = X_cur @ X_cur.T; np.fill_diagonal(G, -2.0); mu_cur = float(G.max())
        cert = certify_save(D, Nt, X_cur, f"hc_{tag_src}_f{N_src}", eff[D][Nt], best_map)
        if cert is not None:
            hits += 1
            log(f"  >>> COLAB CASCADE D={D} N={Nt:4d} (from {N_src}): {cert['cos_12_up']} (+{base_f - cert['cos_float']:.3e}) <<<")
    return hits


def main():
    gpu_info = subprocess.check_output(
        "nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader", shell=True, text=True
    ).strip()
    n_workers = min(12, max(2, os.cpu_count() or 8))
    log(f"=== COLAB MULTI-D HOPF FIBRATION ENGINE | {gpu_info} | workers={n_workers} ===")
    lib = load_hopf_lib()
    eff = load_effective_baselines(force_sync=False)

    best_map: dict[tuple[int, int], float] = {}
    skip_p = WORK / "already_beaten.json"
    if skip_p.exists():
        for it in json.loads(skip_p.read_text(encoding="utf-8")):
            best_map[(int(it["D"]), int(it["N"]))] = float(it["cos"])
    log(f"Loaded {len(best_map)} pre-existing certified beats.")

    # Sweep D=5 (Suspended Hopf S_{2k}), D=8 (Complex Hopf), D=7 (Suspended Hopf), D=10, D=9, D=12!
    # (Local RTX 5070 Ti already owns D=6!)
    plan = [
        (5, 160, 1024),
        (8, 160, 1024),
        (7, 160, 1024),
        (10, 200, 1024),
        (9, 200, 1024),
        (12, 240, 1024),
    ]

    total_new = 0
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_worker_init) as pool:
        list(pool.map(abs, range(n_workers)))

        for D, n_min, n_max in plan:
            targets = []
            for N in range(n_max, n_min - 1, -1):
                if N not in eff[D]:
                    continue
                c = float(eff[D][N])
                theta = math.acos(max(-0.999999, min(0.999999, c)))
                m_opt = 2.0 * math.pi / theta
                m_hi = min(40, int(math.floor(m_opt - 1e-6)))
                m_lo = max(4, m_hi - 7)
                ms = []
                for m in range(m_hi, m_lo - 1, -1):
                    if D % 2 == 1 and m % 2 != 0:
                        continue  # Odd-D Suspended Hopf S_{2k} requires even m!
                    if N % m == 0 and 8 <= N // m <= 140 and math.cos(2.0 * math.pi / m) < c - 1e-9:
                        ms.append(m)
                if ms:
                    targets.append((N, ms[:3], m_opt))

            log(f"--- COLAB HOPF D={D} ({'Suspended S_2k' if D%2 else 'Complex L(m;1..1)'}): {len(targets)} resonant targets ---")
            d_beats = 0
            for idx, (N, ms, m_opt) in enumerate(targets, 1):
                eff_cos = eff[D][N]
                base_f = float(eff_cos)
                gap = max(1e-3, 1.0 - base_f)
                slp_gate = base_f + max(8.0e-4, 0.015 * gap)

                t0 = time.perf_counter()
                best_c = 2.0
                best_m = None
                win_X = None
                win_tag = None

                for m in ms:
                    K = N // m
                    B = 1024 if K <= 80 else (768 if K <= 115 else 512)
                    rot_f32, _ = build_hopf_group(D, m)
                    reps, mus = run_hopf_memetic(lib, D, K, m, rot_f32, B=B, n_waves=5, seed=770000 + D * 10000 + N * 37 + m)
                    c_g = float(mus[0])
                    if c_g < best_c:
                        best_c, best_m = c_g, m
                    if c_g < slp_gate:
                        n_pol = min(6 if K <= 90 else 3, len(reps))
                        tasks = [
                            (D, m, reps[ei], 50 if K <= 90 else 30)
                            for ei in range(n_pol)
                            if ei < 2 or float(mus[ei]) < slp_gate + 3.0e-4
                        ]
                        for cp, _, Xp in pool.map(_polish_hopf_worker, tasks):
                            if cp < best_c:
                                best_c, best_m = cp, m
                            tag = f"hopf_m{m}"
                            cert = certify_save(D, N, Xp, tag, eff_cos, best_map)
                            if cert is not None:
                                d_beats += 1
                                total_new += 1
                                win_X, win_tag = Xp, tag
                                log(f"*** COLAB HOPF D={D} BEAT N={N:4d} (m={m:2d} K={K:2d} opt={m_opt:.1f}): {cert['cos_12_up']} (+{base_f-cert['cos_float']:.3e}) [{time.perf_counter()-t0:.1f}s] ***")
                if win_X is not None:
                    cb = cascade_down(D, N, win_X, win_tag, eff, best_map, max_drop=30)
                    d_beats += cb
                    total_new += cb
                elif idx % 8 == 0:
                    log(f"  [CH D={D} {idx:3d}/{len(targets)}] N={N:4d} (m={best_m} opt={m_opt:.1f}) margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s] | d_beats={d_beats}")
                write_hb({"gpu": gpu_info, "wave": f"HOPF_D{D}", "idx": idx, "total": len(targets), "N": N, "new_beats": total_new})

            log(f"=== COLAB HOPF D={D} DONE: +{d_beats} certified beats ===")

    log(f"=== COLAB MULTI-D HOPF COMPLETE | Total New Beats: {total_new} ===")


if __name__ == "__main__":
    main()
