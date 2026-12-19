"""ctypes interface to the CPU engines in scripts/build/ + chiral orbit builders.

tammes_v5.dll is built from src/tammes_v5.cpp (see README, "Building the solvers").
tammes_engine.dll is the older v1 engine; its source is not part of this repository, so
get_lib() and the functions that use it (batch_optimize_s2, batch_optimize_sym_decomp,
batch_memetic_sym_decomp) only work where that DLL is already present.
"""
from __future__ import annotations

import ctypes
import math
import os
from pathlib import Path
import numpy as np

from slp_polish import build_point_group_s2, expand_orbits

DLL_PATH = Path(__file__).resolve().parent / "build" / "tammes_engine.dll"
DLL_V5_PATH = Path(__file__).resolve().parent / "build" / "tammes_v5.dll"

for mingw_cand in [
    os.environ.get("MINGW_BIN", ""),
    r"C:\msys64\ucrt64\bin",
    r"C:\mingw64\bin",
]:
    if mingw_cand and os.path.isdir(mingw_cand):
        try:
            os.add_dll_directory(mingw_cand)
        except OSError:
            pass
for p in os.environ.get("PATH", "").split(os.pathsep):
    if p and ("mingw" in p.lower() or "gcc" in p.lower() or "ucrt" in p.lower()) and os.path.isdir(p):
        try:
            os.add_dll_directory(p)
        except OSError:
            pass

_LIB = None
_LIB_V5 = None


def get_lib_v5():
    global _LIB_V5
    if _LIB_V5 is not None:
        return _LIB_V5
    lib = ctypes.CDLL(str(DLL_V5_PATH))
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)
    lib.batch_memetic_v5_s2.argtypes = [
        dptr, dptr, iptr,
        dptr, dptr, ctypes.c_int,
        iptr, iptr, iptr, iptr, dptr,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.batch_memetic_v5_s2.restype = None
    _LIB_V5 = lib
    return lib


def get_lib():
    global _LIB
    if _LIB is not None:
        return _LIB
    if not DLL_PATH.exists():
        raise FileNotFoundError(
            f"{DLL_PATH} not found: the v1 engine's source is not included in this repository. "
            "Use the v5 functions (batch_memetic_v5_decomp), built from src/tammes_v5.cpp."
        )
    lib = ctypes.CDLL(str(DLL_PATH))
    dptr = ctypes.POINTER(ctypes.c_double)
    iptr = ctypes.POINTER(ctypes.c_int)

    lib.batch_optimize_s2.argtypes = [
        dptr, dptr,
        ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.batch_optimize_s2.restype = None

    lib.batch_optimize_sym_s2.argtypes = [
        dptr, dptr,
        dptr, iptr, iptr, iptr, iptr, dptr,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.batch_optimize_sym_s2.restype = None

    lib.batch_memetic_sym_s2.argtypes = [
        dptr, dptr, iptr,
        dptr, dptr, ctypes.c_int,
        iptr, iptr, iptr, iptr, dptr,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.batch_memetic_sym_s2.restype = None
    _LIB = lib
    return lib


def batch_optimize_s2(
    coords: np.ndarray,
    n_inflate_rounds: int = 24,
    fire_steps: int = 350,
    lse_stages: int = 5,
    lse_iters: int = 120,
    shake_amp: float = 0.08,
    n_threads: int = 6,
    seed: int = 42,
) -> tuple[np.ndarray, np.ndarray]:
    lib = get_lib()
    arr = np.ascontiguousarray(coords, dtype=np.float64).copy()
    B, N, D = arr.shape
    assert D == 3
    out_mu = np.empty(B, dtype=np.float64)
    lib.batch_optimize_s2(
        arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B, N, n_inflate_rounds, fire_steps, lse_stages, lse_iters,
        float(shake_amp), int(n_threads), ctypes.c_uint64(seed),
    )
    return arr, out_mu


# Crystallographically compatible mirror-free point groups on S^2 (no k>=7 polar frustration!)
CHIRAL_GROUPS_S2 = [
    "I", "O", "T",
    "D6", "D5", "S10", "D4", "D3", "S6", "C6", "C5",
    "D2", "S4", "C4", "C3", "Ci", "C2",
]

TIER1_GROUPS_S2 = ["I", "O", "T", "D6", "D5", "S10", "D4", "D3", "S6", "C6", "C5", "D2", "S4", "C4"]
TIER2_GROUPS_S2 = ["C3", "Ci", "C2"]


def build_special_orbits_s2(group_name: str) -> dict[str, tuple[int, np.ndarray, np.ndarray]]:
    """Catalog of fixed (0-DOF) special-axis orbits for mirror-free 3D point groups."""
    G = build_point_group_s2(group_name)
    order = len(G)
    phi = (1.0 + math.sqrt(5.0)) / 2.0

    def proj_of(v: np.ndarray) -> tuple[int, np.ndarray, np.ndarray]:
        v = v / np.linalg.norm(v)
        stab = [g for g in G if np.linalg.norm(g @ v - v) < 1e-6]
        P = sum(stab) / len(stab)
        return order // len(stab), v, P

    out: dict[str, tuple[int, np.ndarray, np.ndarray]] = {}
    if group_name == "I":
        out["v12"] = proj_of(np.array([0.0, 1.0, phi]))
        out["f20"] = proj_of(np.array([1.0, 1.0, 1.0]))
        out["e30"] = proj_of(np.array([0.0, 0.0, 1.0]))
    elif group_name == "T":
        out["f4a"] = proj_of(np.array([1.0, 1.0, 1.0]))
        out["f4b"] = proj_of(np.array([-1.0, -1.0, -1.0]))
        out["e6"] = proj_of(np.array([0.0, 0.0, 1.0]))
    elif group_name == "O":
        out["v6"] = proj_of(np.array([0.0, 0.0, 1.0]))
        out["f8"] = proj_of(np.array([1.0, 1.0, 1.0]))
        out["e12"] = proj_of(np.array([1.0, 1.0, 0.0]))
    elif group_name.startswith("D") and group_name[1:].isdigit():
        k = int(group_name[1:])
        out["poles2"] = proj_of(np.array([0.0, 0.0, 1.0]))
        out["eq_a"] = proj_of(np.array([1.0, 0.0, 0.0]))
        ang = math.pi / k
        out["eq_b"] = proj_of(np.array([math.cos(ang), math.sin(ang), 0.0]))
    elif group_name.startswith("C") and group_name[1:].isdigit():
        out["pole_n"] = proj_of(np.array([0.0, 0.0, 1.0]))
        out["pole_s"] = proj_of(np.array([0.0, 0.0, -1.0]))
    elif group_name.startswith("S") and group_name[1:].isdigit():
        out["poles2"] = proj_of(np.array([0.0, 0.0, 1.0]))
    return out


def enumerate_orbit_decompositions(group_name: str, N: int, max_decomps: int = 4) -> list[dict]:
    """Find valid exact orbit partitions of N points under mirror-free group_name."""
    G = build_point_group_s2(group_name)
    order = len(G)
    specials = build_special_orbits_s2(group_name)

    # Verify strictly 0-DOF with tol=1e-6 (fixes v1 rank bug!)
    fixed_specs = []
    for k, (sz, vec, P) in specials.items():
        P_perp = (np.eye(3) - np.outer(vec, vec)) @ P @ (np.eye(3) - np.outer(vec, vec))
        if np.linalg.matrix_rank(P_perp, tol=1e-6) == 0 and sz < order:
            fixed_specs.append((k, (sz, vec, P)))

    decomps = []
    seen_sigs = set()
    n_fix = len(fixed_specs)

    for mask in range(1 << n_fix):
        used_pts = []
        used_labels = []
        used_vecs = []
        ok = True
        for bit in range(n_fix):
            if not (mask & (1 << bit)):
                continue
            lbl, (sz, vec, P) = fixed_specs[bit]
            orb = [g @ vec for g in G]
            if any(np.linalg.norm(v - w) < 1e-5 for v in orb for w in used_pts):
                ok = False
                break
            used_pts.extend(orb)
            used_labels.append(lbl)
            used_vecs.append((sz, vec, P))
        if not ok:
            continue
        fixed_sum = sum(s for s, _, _ in used_vecs)
        rem = N - fixed_sum
        if rem < 0 or rem % order != 0:
            continue
        n_gen = rem // order
        sig = (tuple(sorted(used_labels)), n_gen)
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            decomps.append({
                "group": group_name,
                "order": order,
                "fixed": list(used_vecs),
                "n_gen": n_gen,
                "fixed_labels": list(used_labels),
            })

    # Prefer FEWER fixed constraints (more general DOFs)
    decomps.sort(key=lambda d: (len(d["fixed"]), -d["n_gen"]))
    return decomps[:max_decomps]


def batch_optimize_sym_decomp(
    decomp: dict,
    B: int = 48,
    n_anneal_cycles: int = 8,
    lse_stages: int = 5,
    lse_iters: int = 150,
    kick_amp: float = 0.35,
    n_threads: int = 6,
    seed: int = 12345,
    init_reps: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    lib = get_lib()
    G = build_point_group_s2(decomp["group"])
    G_arr = np.ascontiguousarray(np.asarray(G, dtype=np.float64))
    rng = np.random.default_rng(seed)

    fixed = decomp["fixed"]
    n_gen = decomp["n_gen"]
    K = len(fixed) + n_gen

    P_rep = np.zeros((K, 3, 3), dtype=np.float64)
    template_reps = np.zeros((K, 3), dtype=np.float64)

    idx = 0
    for sz, vec, P in fixed:
        template_reps[idx] = vec
        P_rep[idx] = P
        idx += 1
    for _ in range(n_gen):
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        template_reps[idx] = v
        P_rep[idx] = np.eye(3)
        idx += 1

    X_tmp, prov = expand_orbits(G, template_reps, tol=1e-5)
    N = X_tmp.shape[0]
    expected_N = sum(s for s, _, _ in fixed) + n_gen * len(G)
    assert N == expected_N, f"Orbit collision: got {N}, expected {expected_N}"

    prov_rep = np.ascontiguousarray([p[0] for p in prov], dtype=np.int32)
    prov_g = np.ascontiguousarray([p[1] for p in prov], dtype=np.int32)
    first_pt = np.zeros(K, dtype=np.int32)
    orb_size = np.zeros(K, dtype=np.int32)
    for r in range(K):
        pts_r = np.where(prov_rep == r)[0]
        first_pt[r] = int(pts_r[0])
        orb_size[r] = int(pts_r.size)

    if init_reps is not None:
        reps_batch = np.ascontiguousarray(init_reps, dtype=np.float64).copy()
        B = reps_batch.shape[0]
    else:
        reps_batch = np.zeros((B, K, 3), dtype=np.float64)
        for b in range(B):
            i = 0
            for sz, vec, P in fixed:
                reps_batch[b, i] = vec
                i += 1
            for _ in range(n_gen):
                v = rng.normal(size=3)
                v /= np.linalg.norm(v)
                reps_batch[b, i] = v
                i += 1

    out_mu = np.empty(B, dtype=np.float64)
    P_flat = np.ascontiguousarray(P_rep.reshape(K, 9), dtype=np.float64)
    G_flat = np.ascontiguousarray(G_arr.reshape(len(G), 9), dtype=np.float64)

    lib.batch_optimize_sym_s2(
        reps_batch.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        G_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        prov_rep.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        prov_g.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        first_pt.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        orb_size.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        P_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B, K, N,
        n_anneal_cycles, lse_stages, lse_iters,
        float(kick_amp), int(n_threads), ctypes.c_uint64(seed),
    )
    return reps_batch, out_mu, G


def batch_memetic_sym_decomp(
    decomp: dict,
    B: int = 48,
    E_max: int = 12,
    n_gens: int = 6,
    lse_stages: int = 6,
    lse_iters: int = 130,
    kick_amp: float = 0.42,
    n_threads: int = 6,
    seed: int = 12345,
    init_reps: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Run ALL-IN-C++ v3 Memetic Symmetry GA with Latitude-Belt Crossover!"""
    lib = get_lib()
    gname = decomp["group"]
    G = build_point_group_s2(gname)
    G_arr = np.ascontiguousarray(np.asarray(G, dtype=np.float64))
    rng = np.random.default_rng(seed)

    fixed = decomp["fixed"]
    n_fixed = len(fixed)
    n_gen = decomp["n_gen"]
    K = n_fixed + n_gen

    P_rep = np.zeros((K, 3, 3), dtype=np.float64)
    template_reps = np.zeros((K, 3), dtype=np.float64)
    for i, (sz, vec, P) in enumerate(fixed):
        template_reps[i] = vec
        P_rep[i] = P
    for i in range(n_fixed, K):
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        template_reps[i] = v
        P_rep[i] = np.eye(3)

    X_tmp, prov = expand_orbits(G, template_reps, tol=1e-5)
    N = X_tmp.shape[0]
    expected_N = sum(s for s, _, _ in fixed) + n_gen * len(G)
    assert N == expected_N, f"Orbit collision: got {N}, expected {expected_N}"

    prov_rep = np.ascontiguousarray([p[0] for p in prov], dtype=np.int32)
    prov_g = np.ascontiguousarray([p[1] for p in prov], dtype=np.int32)
    first_pt = np.zeros(K, dtype=np.int32)
    orb_size = np.zeros(K, dtype=np.int32)
    for r in range(K):
        pts_r = np.where(prov_rep == r)[0]
        first_pt[r] = int(pts_r[0])
        orb_size[r] = int(pts_r.size)

    if init_reps is not None:
        reps_init = np.ascontiguousarray(init_reps, dtype=np.float64).copy()
        B = reps_init.shape[0]
    else:
        reps_init = np.zeros((B, K, 3), dtype=np.float64)
        for b in range(B):
            for i, (sz, vec, P) in enumerate(fixed):
                reps_init[b, i] = vec
            for i in range(n_fixed, K):
                v = rng.normal(size=3)
                v /= np.linalg.norm(v)
                reps_init[b, i] = v

    if gname in ("I", "O", "T"):
        axial_mode = 0
    elif gname.startswith("C") and gname != "Ci":
        axial_mode = 1
    else:
        axial_mode = 2  # D_k, S_{2k}, Ci all have z -> -z symmetry!

    elites_out = np.zeros((E_max, K, 3), dtype=np.float64)
    elites_mu = np.full(E_max, 2.0, dtype=np.float64)
    out_n = np.zeros(1, dtype=np.int32)

    P_flat = np.ascontiguousarray(P_rep.reshape(K, 9), dtype=np.float64)
    G_flat = np.ascontiguousarray(G_arr.reshape(len(G), 9), dtype=np.float64)

    lib.batch_memetic_sym_s2(
        elites_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        elites_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_n.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        reps_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        G_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        len(G),
        prov_rep.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        prov_g.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        first_pt.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        orb_size.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        P_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B, K, n_fixed, N,
        axial_mode, E_max, n_gens, lse_stages, lse_iters,
        float(kick_amp), int(n_threads), ctypes.c_uint64(seed),
    )
    ne = int(out_n[0])
    return elites_out[:ne], elites_mu[:ne], G


def batch_memetic_v5_decomp(
    decomp: dict,
    B: int = 128,
    E_max: int = 16,
    n_islands: int = 16,
    n_gens: int = 8,
    lse_stages: int = 4,
    lse_iters: int = 120,
    kick_amp: float = 0.42,
    run_bisect: int = 1,
    n_threads: int = 16,
    seed: int = 12345,
    init_reps: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Run v5 Zen-5 AVX-512 16-Island L3-Resident Memetic Symmetry GA (+ optional C++ bisection endgame)."""
    lib = get_lib_v5()
    gname = decomp["group"]
    G = build_point_group_s2(gname)
    G_arr = np.ascontiguousarray(np.asarray(G, dtype=np.float64))
    rng = np.random.default_rng(seed)

    fixed = decomp["fixed"]
    n_fixed = len(fixed)
    n_gen = decomp["n_gen"]
    K = n_fixed + n_gen

    P_rep = np.zeros((K, 3, 3), dtype=np.float64)
    template_reps = np.zeros((K, 3), dtype=np.float64)
    for i, (sz, vec, P) in enumerate(fixed):
        template_reps[i] = vec
        P_rep[i] = P
    for i in range(n_fixed, K):
        v = rng.normal(size=3)
        v /= np.linalg.norm(v)
        template_reps[i] = v
        P_rep[i] = np.eye(3)

    X_tmp, prov = expand_orbits(G, template_reps, tol=1e-5)
    N = X_tmp.shape[0]
    expected_N = sum(s for s, _, _ in fixed) + n_gen * len(G)
    assert N == expected_N, f"Orbit collision: got {N}, expected {expected_N}"

    prov_rep = np.ascontiguousarray([p[0] for p in prov], dtype=np.int32)
    prov_g = np.ascontiguousarray([p[1] for p in prov], dtype=np.int32)
    first_pt = np.zeros(K, dtype=np.int32)
    orb_size = np.zeros(K, dtype=np.int32)
    for r in range(K):
        pts_r = np.where(prov_rep == r)[0]
        first_pt[r] = int(pts_r[0])
        orb_size[r] = int(pts_r.size)

    if init_reps is not None:
        reps_init = np.ascontiguousarray(init_reps, dtype=np.float64).copy()
        B = reps_init.shape[0]
    else:
        reps_init = np.zeros((B, K, 3), dtype=np.float64)
        for b in range(B):
            for i, (sz, vec, P) in enumerate(fixed):
                reps_init[b, i] = vec
            for i in range(n_fixed, K):
                v = rng.normal(size=3)
                v /= np.linalg.norm(v)
                reps_init[b, i] = v

    if gname in ("I", "O", "T"):
        axial_mode = 0
    elif gname.startswith("C") and gname != "Ci":
        axial_mode = 1
    else:
        axial_mode = 2

    elites_out = np.zeros((E_max, K, 3), dtype=np.float64)
    elites_mu = np.full(E_max, 2.0, dtype=np.float64)
    out_n = np.zeros(1, dtype=np.int32)

    P_flat = np.ascontiguousarray(P_rep.reshape(K, 9), dtype=np.float64)
    G_flat = np.ascontiguousarray(G_arr.reshape(len(G), 9), dtype=np.float64)

    lib.batch_memetic_v5_s2(
        elites_out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        elites_mu.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_n.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        reps_init.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        G_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        len(G),
        prov_rep.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        prov_g.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        first_pt.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        orb_size.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        P_flat.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        B, K, n_fixed, N,
        axial_mode, E_max, int(n_islands), int(n_gens), int(lse_stages), int(lse_iters),
        float(kick_amp), int(run_bisect), int(n_threads), ctypes.c_uint64(seed),
    )
    ne = int(out_n[0])
    return elites_out[:ne], elites_mu[:ne], G


# Subgroups used for symmetry-breaking lifts (index in parentheses):
# T->D2 (3), T->C3 (4), D_k->C_k (2), S_2k->C_k (2), D6->D3 (2), D6->C6 (2), D6->D2 (3),
# I->T (5), I->D5 (6), I->D3 (10), O->T (2), O->D4 (3), O->D3 (4), D4->D2 (2), D4->C4 (2),
# C6->C3 (2), C6->C2 (3), D2->C2 (2), S4->C2 (2), C4->C2 (2).
# Note: S6 and S10 contain the inversion -I, so they are mirror-free but not chiral.
SUBGROUP_MAP_S2 = {
    "I": ["T", "D5", "D3"],
    "O": ["T", "D4", "D3"],
    "T": ["D2", "C3"],
    "D6": ["D3", "C6", "D2"],
    "D5": ["C5"],
    "S10": ["C5"],
    "D4": ["D2", "C4"],
    "D3": ["C3"],
    "S6": ["C3"],
    "C6": ["C3", "C2"],
    "D2": ["C2"],
    "S4": ["C2"],
    "C4": ["C2"],
}


def lift_point_cloud_to_subgroup(X: np.ndarray, sub_group: str, tol: float = 1e-4) -> tuple[dict, np.ndarray] | None:
    """Factor a symmetric N-point cloud X into an exact subgroup decomposition + initial reps!"""
    N = X.shape[0]
    G_sub = build_point_group_s2(sub_group)
    order = len(G_sub)
    # Partition X into G_sub orbits
    used = np.zeros(N, dtype=bool)
    orbits = []
    for i in range(N):
        if used[i]:
            continue
        orb_idx = []
        for g in G_sub:
            gv = g @ X[i]
            dots = X @ gv
            j = int(np.argmax(dots))
            if 1.0 - dots[j] > tol:
                return None  # X is not invariant under G_sub
            if j not in orb_idx:
                orb_idx.append(j)
        for j in orb_idx:
            used[j] = True
        orbits.append(orb_idx)

    # Match fixed orbits against special orbits catalog
    specials = build_special_orbits_s2(sub_group)
    fixed_specs = []
    for lbl, (sz, vec, P) in specials.items():
        P_perp = (np.eye(3) - np.outer(vec, vec)) @ P @ (np.eye(3) - np.outer(vec, vec))
        if np.linalg.matrix_rank(P_perp, tol=1e-6) == 0 and sz < order:
            fixed_specs.append((lbl, sz, vec, P))

    used_fixed = []
    used_labels = []
    gen_reps = []
    for orb in orbits:
        if len(orb) == order:
            gen_reps.append(X[orb[0]].copy())
        else:
            # Find matching fixed special orbit
            matched = False
            for lbl, sz, vec, P in fixed_specs:
                if sz == len(orb) and lbl not in used_labels:
                    if any(np.linalg.norm(X[j] - vec) < 1e-3 for j in orb):
                        used_fixed.append((sz, vec, P))
                        used_labels.append(lbl)
                        matched = True
                        break
            if not matched:
                return None

    decomp = {
        "group": sub_group,
        "order": order,
        "fixed": used_fixed,
        "n_gen": len(gen_reps),
        "fixed_labels": used_labels,
    }
    reps = np.zeros((len(used_fixed) + len(gen_reps), 3), dtype=np.float64)
    for i, (_, vec, _) in enumerate(used_fixed):
        reps[i] = vec
    for i, v in enumerate(gen_reps):
        reps[len(used_fixed) + i] = v
    return decomp, reps
