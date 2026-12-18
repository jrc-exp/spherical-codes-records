"""9800X3D 16-Core Zen-5 AVX-512 Multi-D Polar & Odd-Order Hopf Fibration Hunter!

Attacks completely untouched, ultra-high-yield Hopf regimes in parallel with both GPUs (ZERO overlap!):
  - Wave 1: D=5 Odd-Order Hopf C_m(1,1) (m=7,9,11,13,15 with 0,1,2 fixed poles!)
            + Even-Order Polar Suspended Hopf S_{2k}(1,1) with 2 fixed poles (N = K*2k + 2)!
            (Colab only tested 0-pole even S_{2k} and already won 122 5D records!)
  - Wave 2: D=6 Bottom-Up Complex Hopf L(m;1,1,1) on N=120..560 (meeting RTX 5070 Ti coming top-down!)
  - Wave 3: D=7 Odd-Order & Polar Hopf C_m(1,1,1) (0,1,2 poles) + 2-pole S_{2k}(1,1,1) across N=140..1024!

Uses:
  - 16-thread Zen-5 AVX-512 C++ L-BFGS + Hertzian Bisection (`tammes_hopf_cpu.dll`)
  - Persistent 16-worker ProcessPoolExecutor running HiGHS-DS `SymSLP-SOC` (with 8s LP timeout)
  - Instant downward cascades (N -> N-30) on every certified beat!
"""
from __future__ import annotations

import ctypes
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

from baselines import load_effective_baselines
from hunt_v5_overnight import REC_V5, _worker_init, certify_and_save
from hunt_v5_round3 import scan_all_d3
from slp_polish import slp_polish_sym

DLL_HOPF = ROOT / "build" / "tammes_hopf_cpu.dll"
_LIBH = None


def get_libh():
    global _LIBH
    if _LIBH is not None:
        return _LIBH
    lib = ctypes.CDLL(str(DLL_HOPF))
    dp = ctypes.POINTER(ctypes.c_double)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.batch_hopf_cpu.argtypes = [
        dp, dp, ip,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.batch_hopf_cpu.restype = None
    _LIBH = lib
    return lib


def build_hopf_mats(D: int, m: int, flip_last: int) -> list[np.ndarray]:
    G = []
    n_planes = D // 2
    for g in range(m):
        M = np.zeros((D, D), dtype=np.float64)
        ang = 2.0 * math.pi * g / m
        c, s = math.cos(ang), math.sin(ang)
        for p in range(n_planes):
            M[2 * p, 2 * p] = c; M[2 * p, 2 * p + 1] = -s
            M[2 * p + 1, 2 * p] = s; M[2 * p + 1, 2 * p + 1] = c
        if D % 2 == 1:
            M[D - 1, D - 1] = (-1.0 if (flip_last and (g % 2 == 1)) else 1.0)
        G.append(M)
    return G


def pack_reps_with_poles(free_reps: np.ndarray, D: int, n_poles: int, flip_last: int) -> np.ndarray:
    """Prepend exact fixed poles (0,...,0,+-1) as 0-DOF orbit reps for slp_polish_sym!"""
    if n_poles == 0:
        return free_reps
    if flip_last:
        # Under S_{2k}, +e_D generates the 2-point orbit {+e_D, -e_D} automatically!
        assert n_poles == 2
        pole = np.zeros((1, D), dtype=np.float64)
        pole[0, D - 1] = 1.0
        return np.vstack([pole, free_reps])
    else:
        # Under C_m (no flip), each pole is its own 1-point fixed orbit!
        poles = np.zeros((n_poles, D), dtype=np.float64)
        poles[0, D - 1] = 1.0
        if n_poles == 2:
            poles[1, D - 1] = -1.0
        return np.vstack([poles, free_reps])


def _polish_hopf_cpu_worker(args):
    D, m, flip_last, n_poles, free_reps, max_iter = args
    G = build_hopf_mats(D, m, flip_last)
    reps_full = pack_reps_with_poles(free_reps, D, n_poles, flip_last)
    r_p, X_p, c_p, _ = slp_polish_sym(G, reps_full, max_iter=max_iter, init_rho=0.04, tol_gain=1e-13, verbose=False)
    return float(c_p), X_p


def cascade_down_cpu(D: int, N_src: int, X_win: np.ndarray, tag_src: str, eff: dict, registry: dict, max_drop: int = 30) -> int:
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
        cert = certify_and_save(D, Nt, X_cur, f"chc_{tag_src}_f{N_src}", eff[D][Nt], registry)
        if cert is not None:
            hits += 1
            print(
                f"    >>> CPU HOPF CASCADE D={D} N={Nt:4d} (from {N_src}): "
                f"{cert['cos_12_up']} < {eff[D][Nt]} (+{base_f - cert['cos_float']:.3e}) <<<",
                flush=True,
            )
    return hits


def run_hopf_wave(
    D: int,
    n_list: list[int],
    mode_desc: str,
    eff: dict,
    registry: dict,
    pool: ProcessPoolExecutor,
) -> int:
    lib = get_libh()
    print(f"\n=== 9800X3D HOPF WAVE: D={D} ({mode_desc}) | {len(n_list)} candidate N ===", flush=True)
    beats = 0

    for idx, N in enumerate(n_list, 1):
        if N not in eff[D]:
            continue
        eff_cos = eff[D][N]
        base_f = float(eff_cos)
        theta = math.acos(max(-0.999999, min(0.999999, base_f)))
        m_opt = 2.0 * math.pi / theta
        m_hi = min(40, int(math.floor(m_opt - 1e-6)))
        m_lo = max(4, m_hi - 7)

        # Build candidate (m, flip_last, n_poles, K, tag)
        cands = []
        for m in range(m_hi, m_lo - 1, -1):
            if math.cos(2.0 * math.pi / m) >= base_f - 1e-9:
                continue
            if D % 2 == 1:
                if m % 2 == 1:
                    # Odd-order C_m(1,...,1) with 0, 1, or 2 fixed poles!
                    for npol in (0, 1, 2):
                        rem = N - npol
                        if rem > 0 and rem % m == 0 and 8 <= rem // m <= 120:
                            cands.append((m, 0, npol, rem // m, f"C{m}p{npol}"))
                else:
                    # Even-order S_m(1,...,1) with 2 fixed poles (N = K*m + 2, untouched by Colab!)
                    rem = N - 2
                    if rem > 0 and rem % m == 0 and 8 <= rem // m <= 120:
                        cands.append((m, 1, 2, rem // m, f"S{m}p2"))
                    # Also even C_m(1,...,1) with 1 pole (N = K*m + 1, untouched!)
                    rem1 = N - 1
                    if rem1 > 0 and rem1 % m == 0 and 8 <= rem1 // m <= 120:
                        cands.append((m, 0, 1, rem1 // m, f"C{m}p1"))
            else:
                if N % m == 0 and 8 <= N // m <= 120:
                    cands.append((m, 0, 0, N // m, f"L{m}"))

        cands = cands[:3]
        if not cands:
            continue

        gap = max(1e-3, 1.0 - base_f)
        slp_gate = base_f + max(8.0e-4, 0.016 * gap)
        t0 = time.perf_counter()
        best_c = 2.0
        best_tag = None
        win_X = None
        win_tag = None

        for m, flip_last, npol, K, tag in cands:
            B = 96 if K <= 75 else 64
            gens = 4 if K <= 85 else 3
            E_max = 12
            e_out = np.zeros((E_max, K, D), dtype=np.float64)
            e_mu = np.full(E_max, 2.0, dtype=np.float64)
            out_ne = np.zeros(1, dtype=np.int32)
            lib.batch_hopf_cpu(
                e_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                e_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                out_ne.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
                D, K, npol, m, flip_last,
                B, gens, E_max, 55, 16, ctypes.c_uint64(880000 + D * 10000 + N * 41 + m * 7 + npol),
            )
            ne = int(out_ne[0])
            if ne == 0:
                continue
            c_cpp = float(e_mu[0])
            if c_cpp < best_c:
                best_c, best_tag = c_cpp, tag
            if c_cpp < slp_gate:
                tasks = [
                    (D, m, flip_last, npol, e_out[ei], 50 if K <= 90 else 35)
                    for ei in range(min(8, ne))
                    if ei < 2 or float(e_mu[ei]) < slp_gate + 3.0e-4
                ]
                for cp, Xp in pool.map(_polish_hopf_cpu_worker, tasks):
                    if cp < best_c:
                        best_c, best_tag = cp, tag
                    cert = certify_and_save(D, N, Xp, f"hopf_{tag}", eff_cos, registry)
                    if cert is not None:
                        beats += 1
                        win_X, win_tag = Xp, tag
                        print(
                            f"  [CPU-H D={D} {idx:3d}/{len(n_list)}] *** BEAT N={N:4d} ({tag:6s} K={K:2d} opt={m_opt:.1f}): "
                            f"{cert['cos_12_up']} < {eff_cos} (+{base_f - cert['cos_float']:.3e}) [{time.perf_counter()-t0:.1f}s] ***",
                            flush=True,
                        )
        if win_X is not None:
            beats += cascade_down_cpu(D, N, win_X, win_tag, eff, registry, max_drop=30)
        elif idx % 10 == 0:
            print(
                f"  [CPU-H D={D} {idx:3d}/{len(n_list)}] N={N:4d} ({str(best_tag):6s} opt={m_opt:.1f}) "
                f"margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s] | wave_beats={beats}",
                flush=True,
            )

    print(f"=== 9800X3D HOPF WAVE D={D} COMPLETE: +{beats} certified beats ===", flush=True)
    return beats


def main():
    eff = load_effective_baselines()
    registry = scan_all_d3(eff)
    print(f"=== 9800X3D 16-CORE POLAR/ODD HOPF ENGINE | existing total beats: {len(registry)} ===", flush=True)

    with ProcessPoolExecutor(max_workers=16, initializer=_worker_init) as pool:
        list(pool.map(abs, range(16)))
        # Wave 1: D=5 Odd-Order C_m(0,1,2 poles) + Polar S_{2k}(2 poles) N=1024..140!
        b5 = run_hopf_wave(5, list(range(1024, 139, -1)), "Odd C_m(0/1/2 poles) + Polar S_2k(2 poles)", eff, registry, pool)
        # Wave 2: D=6 Bottom-Up Complex Hopf N=140..560 (meets RTX 5070 Ti coming top-down!)
        b6 = run_hopf_wave(6, list(range(140, 561)), "Bottom-Up Complex Hopf L(m;1,1,1)", eff, registry, pool)
        # Wave 3: D=7 Odd-Order & Polar Hopf N=1024..140!
        b7 = run_hopf_wave(7, list(range(1024, 139, -1)), "Odd C_m(0/1/2 poles) + Polar S_2k(2 poles)", eff, registry, pool)

    print(f"=== ALL 9800X3D HOPF WAVES COMPLETE: D5=+{b5}, D6=+{b6}, D7=+{b7} ===", flush=True)


if __name__ == "__main__":
    main()
