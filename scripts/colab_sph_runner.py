"""Colab Big-GPU (G4 / H100 / A100 / L4) Spherical-Code Runner.

Compiles/loads `libtammes_gpu.so` (from tammes_gpu_v2_linux.cu) and pairs massive
B=1024..2048 GPU memetic waves with multi-core Linux ProcessPool HiGHS-DS SymSLP-SOC
and exact 55-digit Decimal certification.

ZERO overlap with local RTX 5070 Ti:
  - Colab Wave 1: D=4 N=700..1024 ALL canonical Lens-Space L(m,q) + Q8,Q12,Q16,Q20,2T,Q24,2O
  - Colab Wave 2: D=3 N=750..1024 unbeaten targets via fixed-orbit SMEM kernel (B=1536..2048) + subgroup lifts
  - Colab Wave 3: D=3 N=500..749 + D=4 N=300..699 deep overdrive pass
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
from engine import SUBGROUP_MAP_S2, enumerate_orbit_decompositions, lift_point_cloud_to_subgroup
from hunt_d4 import build_free_group_4d
from slp_polish import build_point_group_s2, expand_orbits, slp_polish_sym
from verify import check_against_baseline, load_csv_code, save_csv_code

LOG_PATH = RES / "colab_sph.log"
HB_PATH = RES / "colab_sph_heartbeat.json"
LIB_PATH = WORK / "libtammes_gpu.so"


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


def _polish_d4_worker(args):
    gtag, kind, m, qs, reps, max_iter = args
    if kind == "cyc":
        G = build_cyclic_mats(4, m, qs)
    else:
        G = build_free_group_4d(gtag)
    r_p, X_p, c_p, st = slp_polish_sym(G, reps, max_iter=max_iter, init_rho=0.04, tol_gain=1e-13, verbose=False)
    return float(c_p), r_p, X_p


def _polish_d3_worker(args):
    gname, reps, max_iter = args
    G = build_point_group_s2(gname)
    r_p, X_p, c_p, st = slp_polish_sym(G, reps, max_iter=max_iter, init_rho=0.03, tol_gain=1e-13, verbose=False)
    return float(c_p), r_p, X_p


def build_cyclic_mats(D: int, m: int, qs: list[int]) -> list[np.ndarray]:
    G = []
    for g in range(m):
        M = np.zeros((D, D), dtype=np.float64)
        for p, q in enumerate(qs):
            ang = 2.0 * math.pi * (g * q) / m
            c, s = math.cos(ang), math.sin(ang)
            M[2 * p, 2 * p] = c; M[2 * p, 2 * p + 1] = -s
            M[2 * p + 1, 2 * p] = s; M[2 * p + 1, 2 * p + 1] = c
        G.append(M)
    return G


def build_cyclic_rot_f32(D: int, m: int, qs: list[int]) -> np.ndarray:
    rot = np.zeros((m, D), dtype=np.float32)
    for g in range(m):
        for p, q in enumerate(qs):
            ang = 2.0 * math.pi * (g * q) / m
            rot[g, 2 * p] = np.float32(math.cos(ang))
            rot[g, 2 * p + 1] = np.float32(math.sin(ang))
    return np.ascontiguousarray(rot)


def load_gpu_lib():
    lib = ctypes.CDLL(str(LIB_PATH))
    fp = ctypes.POINTER(ctypes.c_float)
    ip = ctypes.POINTER(ctypes.c_int)
    lib.colab_run_d4_gpu.argtypes = [
        fp, fp, fp, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int
    ]
    lib.colab_run_d4_gpu.restype = None
    lib.colab_run_s2_sym_gpu.argtypes = [
        fp, fp, fp, ip, ip, ip,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int
    ]
    lib.colab_run_s2_sym_gpu.restype = None
    return lib


def run_d4_memetic(lib, K: int, B: int, mode: int, rot_f32: np.ndarray, n_waves: int, seed: int):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(B, K, 4)).astype(np.float32)
    X /= np.linalg.norm(X, axis=2, keepdims=True)
    X = np.ascontiguousarray(X)
    BestMu = np.full(B, 2.0, dtype=np.float32)
    M_rot = int(rot_f32.shape[0])
    csteps = 260 if K * K * M_rot <= 80000 else (180 if K * K * M_rot <= 200000 else 120)

    for w in range(n_waves):
        lib.colab_run_d4_gpu(
            X.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            BestMu.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            rot_f32.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            B, K, mode, M_rot, 1, csteps,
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
                        src[mask] += amp * rng.normal(size=(int(mask.sum()), 4)).astype(np.float32)
                else:
                    src += (0.45 * amp) * rng.normal(size=(K, 4)).astype(np.float32)
                src /= np.linalg.norm(src, axis=1, keepdims=True)
                Xn[b] = src
            nf = B - (nk + n_mut)
            if nf > 0:
                xf = rng.normal(size=(nf, K, 4)).astype(np.float32)
                xf /= np.linalg.norm(xf, axis=2, keepdims=True)
                Xn[nk + n_mut:] = xf
            X = np.ascontiguousarray(Xn)
    ord_i = np.argsort(BestMu)
    return X[ord_i].astype(np.float64), BestMu[ord_i].astype(np.float64)


def run_d3_memetic(lib, decomp: dict, N: int, B: int, n_waves: int, seed: int):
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

    R = np.zeros((B, K, 3), dtype=np.float32)
    for b in range(B):
        for i, (_, vec, _) in enumerate(fixed):
            R[b, i] = vec.astype(np.float32)
    gr = rng.normal(size=(B, n_gen, 3)).astype(np.float32)
    gr /= np.linalg.norm(gr, axis=2, keepdims=True)
    R[:, n_fixed:, :] = gr
    R = np.ascontiguousarray(R)
    BestMu = np.full(B, 2.0, dtype=np.float32)
    csteps = 220

    for w in range(n_waves):
        lib.colab_run_s2_sym_gpu(
            R.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            BestMu.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            G_f32.ctypes.data_as(ctypes.POINTER(ctypes.c_float)),
            prov_rep.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            prov_g.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            first_pt.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            B, K, n_fixed, N, len(G), 1 if w > 0 else 0, csteps,
        )
        ord_i = np.argsort(BestMu)
        if w + 1 < n_waves:
            nk = max(24, B // 8)
            elites = R[ord_i[:nk]].copy()
            sp = math.sqrt(4.0 * math.pi / N)
            Rn = np.empty_like(R)
            Rn[:nk] = elites
            for b in range(nk, B):
                src = elites[b % nk].copy()
                if b < (3 * B) // 4:
                    amp = float(0.16 + 0.34 * rng.random()) * sp
                    mask = rng.random(n_gen) < 0.30
                    if mask.any():
                        src[n_fixed:][mask] += amp * rng.normal(size=(int(mask.sum()), 3)).astype(np.float32)
                        src[n_fixed:] /= np.linalg.norm(src[n_fixed:], axis=1, keepdims=True)
                else:
                    xr = rng.normal(size=(n_gen, 3)).astype(np.float32)
                    xr /= np.linalg.norm(xr, axis=1, keepdims=True)
                    src[n_fixed:] = xr
                Rn[b] = src
            R = np.ascontiguousarray(Rn)
    ord_i = np.argsort(BestMu)
    return R[ord_i].astype(np.float64), BestMu[ord_i].astype(np.float64), G


def all_d4_chiral_groups(N: int) -> list[tuple[str, int, str, int, list[int] | None]]:
    out = []
    for name, order in [("Q8", 8), ("Q12", 12), ("Q16", 16), ("Q20", 20), ("2T", 24), ("Q24", 24), ("2O", 48)]:
        if N % order == 0 and 8 <= N // order <= 160:
            out.append((name, order, "mat", order, None))
    for m in [8, 9, 10, 12, 6, 14, 15, 16, 18, 20, 7, 24]:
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


def certify_save_colab(D: int, N: int, X: np.ndarray, tag: str, eff_cos: str, best_map: dict) -> dict | None:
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
    r_d["file"] = str(out_p)
    return r_d


def main():
    gpu_info = subprocess.check_output(
        "nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader", shell=True, text=True
    ).strip()
    n_cpus = os.cpu_count() or 8
    n_workers = min(12, max(2, n_cpus))
    # Auto-scale batch size to Colab GPU class!
    if any(k in gpu_info for k in ("PRO 6000", "H100", "H200", "B200")):
        B_d4_hi, B_d3_hi = 1536, 2048
    elif "A100" in gpu_info:
        B_d4_hi, B_d3_hi = 1024, 1536
    else:
        B_d4_hi, B_d3_hi = 768, 1024

    log(f"=== COLAB SPHERICAL-CODE RUNNER START | {gpu_info} | CPUs={n_cpus} | B_d4={B_d4_hi} B_d3={B_d3_hi} ===")
    lib = load_gpu_lib()
    eff = load_effective_baselines(force_sync=False)

    # Load already-beaten (D, N) list uploaded from local so we skip redundant work
    skip_path = WORK / "already_beaten.json"
    best_map: dict[tuple[int, int], float] = {}
    if skip_path.exists():
        for item in json.loads(skip_path.read_text(encoding="utf-8")):
            best_map[(int(item["D"]), int(item["N"]))] = float(item["cos"])
    log(f"Loaded {len(best_map)} pre-existing certified beats from local.")

    total_new = 0
    with ProcessPoolExecutor(max_workers=n_workers, initializer=_worker_init) as pool:
        list(pool.map(abs, range(n_workers)))

        # ==================== COLAB WAVE 1: D=4 N=700..1024 ====================
        d4_targets = []
        for N in range(1024, 699, -1):
            if N not in eff[4]:
                continue
            cands = all_d4_chiral_groups(N)
            if not cands:
                continue
            c = float(eff[4][N])
            dip = c - 0.5 * (float(eff[4].get(N - 1, c)) + float(eff[4].get(N + 1, c)))
            prio = 0.002 * N + 250.0 * dip + (0.5 if (4, N) not in best_map else -0.5)
            d4_targets.append((prio, N, cands))
        d4_targets.sort(reverse=True)
        log(f"--- COLAB WAVE 1: D=4 N=700..1024 ({len(d4_targets)} targets) ---")

        for idx, (_, N, cands) in enumerate(d4_targets, 1):
            eff_cos = eff[4][N]
            base_f = float(eff_cos)
            gap = max(1e-3, 1.0 - base_f)
            slp_gate = base_f + max(3.5e-4, 0.010 * gap)
            t0 = time.perf_counter()
            best_c = 2.0
            best_g = None
            won = False

            for gi, (gtag, order, kind, m, qs) in enumerate(cands):
                K = N // order
                B = B_d4_hi if K <= 110 else max(512, B_d4_hi // 2)
                if kind == "cyc":
                    rot_f32 = build_cyclic_rot_f32(4, m, qs)
                    reps, mus = run_d4_memetic(lib, K, B, 2, rot_f32, n_waves=5, seed=310000 + N * 59 + gi)
                else:
                    G = build_free_group_4d(gtag)
                    rot_f32 = np.ascontiguousarray(np.asarray(G, dtype=np.float32).reshape(order, 16))
                    reps, mus = run_d4_memetic(lib, K, B, 3, rot_f32, n_waves=5, seed=310000 + N * 59 + gi)

                c_g = float(mus[0])
                if c_g < best_c:
                    best_c, best_g = c_g, gtag
                if c_g < slp_gate:
                    tasks = [
                        (gtag, kind, m, qs, reps[ei], 60)
                        for ei in range(min(n_workers, len(reps)))
                        if ei < 2 or float(mus[ei]) < slp_gate + 2.0e-4
                    ]
                    for cp, _, Xp in pool.map(_polish_d4_worker, tasks):
                        if cp < best_c:
                            best_c, best_g = cp, gtag
                        cert = certify_save_colab(4, N, Xp, gtag, eff_cos, best_map)
                        if cert is not None:
                            won = True
                            total_new += 1
                            log(f"*** COLAB D=4 BEAT N={N:4d} ({gtag} B={B}): {cert['cos_12_up']} < {eff_cos} (+{base_f-cert['cos_float']:.3e}) [{time.perf_counter()-t0:.1f}s] ***")
            if not won:
                log(f"  [CW1 {idx:3d}/{len(d4_targets)}] D=4 N={N:4d} miss best={best_c:.8f} ({best_g}) margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s]")
            write_hb({"gpu": gpu_info, "wave": "W1_D4", "idx": idx, "total": len(d4_targets), "N": N, "new_beats": total_new})

        # ==================== COLAB WAVE 2: D=3 N=750..1024 FIXED-ORBIT GPU B=2048 ====================
        d3_targets = [N for N in range(1024, 749, -1) if N in eff[3] and (3, N) not in best_map]
        log(f"--- COLAB WAVE 2: D=3 N=750..1024 Fixed-Orbit GPU B={B_d3_hi} ({len(d3_targets)} targets) ---")

        for idx, N in enumerate(d3_targets, 1):
            eff_cos = eff[3][N]
            base_f = float(eff_cos)
            slp_gate = base_f + max(3.5e-5, 0.008 * (1.0 - base_f))
            cands = []
            for gname in ("D5", "S10", "D3", "S6", "T", "D6", "C5", "D4", "D2"):
                for di, d in enumerate(enumerate_orbit_decompositions(gname, N, max_decomps=2)):
                    K = len(d["fixed"]) + d["n_gen"]
                    if K <= 230 and d["n_gen"] >= 3:
                        cands.append((gname, di, d, K))
                if len(cands) >= 6:
                    break
            if not cands:
                continue

            t0 = time.perf_counter()
            best_c = 2.0
            best_X = None
            best_g = None
            won = False
            for ci, (gname, di, d, K) in enumerate(cands):
                B = B_d3_hi if K <= 130 else max(768, B_d3_hi // 2)
                reps, mus, G = run_d3_memetic(lib, d, N, B=B, n_waves=4, seed=410000 + N * 67 + ci)
                c_g = float(mus[0])
                if c_g < best_c:
                    best_c, best_g = c_g, gname
                if c_g < slp_gate or ci == 0:
                    tasks = [(gname, reps[ei], 60) for ei in range(min(n_workers, len(reps)))]
                    for cp, _, Xp in pool.map(_polish_d3_worker, tasks):
                        if cp < best_c:
                            best_c, best_X, best_g = cp, Xp, gname
                        cert = certify_save_colab(3, N, Xp, f"{gname}_{di}", eff_cos, best_map)
                        if cert is not None:
                            won = True
                            total_new += 1
                            log(f"*** COLAB D=3 BEAT N={N:4d} ({gname} B={B}): {cert['cos_12_up']} (+{base_f-cert['cos_float']:.3e}) [{time.perf_counter()-t0:.1f}s] ***")

            # Subgroup lift on close near-misses or wins!
            if best_X is not None and best_g in SUBGROUP_MAP_S2 and best_c < base_f + 1.2e-5:
                for sub_g in SUBGROUP_MAP_S2[best_g][:2]:
                    lifted = lift_point_cloud_to_subgroup(best_X, sub_g)
                    if lifted is None:
                        continue
                    sub_dec, sub_reps = lifted
                    if len(sub_reps) > 360:
                        continue
                    cp, _, Xp = _polish_d3_worker((sub_g, sub_reps, 65))
                    if cp < best_c:
                        best_c, best_X = cp, Xp
                    cert = certify_save_colab(3, N, Xp, f"sub_{best_g}_{sub_g}", eff_cos, best_map)
                    if cert is not None:
                        won = True
                        total_new += 1
                        log(f"*** COLAB D=3 SUB BEAT N={N:4d} ({best_g}->{sub_g}): {cert['cos_12_up']} (+{base_f-cert['cos_float']:.3e}) ***")

            if not won:
                log(f"  [CW2 {idx:3d}/{len(d3_targets)}] D=3 N={N:4d} miss best={best_c:.8f} ({best_g}) margin={base_f-best_c:+.3e} [{time.perf_counter()-t0:.1f}s]")
            write_hb({"gpu": gpu_info, "wave": "W2_D3", "idx": idx, "total": len(d3_targets), "N": N, "new_beats": total_new})

    log(f"=== COLAB RUNNER COMPLETE | Total New Certified Beats: {total_new} ===")


if __name__ == "__main__":
    main()
