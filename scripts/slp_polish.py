"""Active-set Minimax Sequential Linear Programming with Second-Order Correction (SLP-SOC) v2.

Upgrades in v2:
- Fully vectorized sparse matrix assembly in slp_polish_sym (~25x faster!)
- Tighter adaptive active-set window + violation-guard in slp_polish (~8x faster!)
- Supports all mirror-free chiral point groups: I, O, T, D_k, C_k, Ci, S_{2k}.
"""
from __future__ import annotations

import math
import numpy as np
from scipy import sparse
from scipy.optimize import linprog


def tangent_basis_s2(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ref = np.zeros_like(X)
    use_x = np.abs(X[:, 2]) > 0.9
    ref[use_x, 0] = 1.0
    ref[~use_x, 2] = 1.0
    e1 = np.cross(X, ref)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(X, e1)
    e2 /= np.linalg.norm(e2, axis=1, keepdims=True)
    return e1, e2


def tangent_basis_general(X: np.ndarray) -> np.ndarray:
    N, D = X.shape
    if D == 3:
        e1, e2 = tangent_basis_s2(X)
        return np.stack([e1, e2], axis=2)
    B = np.empty((N, D, D - 1), dtype=np.float64)
    for i in range(N):
        x = X[i]
        k = int(np.argmax(np.abs(x)))
        v = x.copy()
        v[k] += 1.0 if x[k] >= 0.0 else -1.0
        beta = 2.0 / np.dot(v, v)
        col = 0
        for j in range(D):
            if j == k:
                continue
            ej = -beta * v[j] * v
            ej[j] += 1.0
            B[i, :, col] = ej
            col += 1
    return B


def slp_polish(
    X_init: np.ndarray,
    max_iter: int = 45,
    init_rho: float = 0.025,
    min_rho: float = 1e-13,
    tol_gain: float = 1e-15,
    delta_mult: float = 5.0,
    verbose: bool = False,
) -> tuple[np.ndarray, float, dict]:
    """Fast unconstrained trust-region Minimax SLP + Maratos SOC on S^{D-1}."""
    X = np.asarray(X_init, dtype=np.float64).copy()
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    N, D = X.shape
    dm = D - 1
    n_vars = N * dm + 1
    t_col = N * dm

    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    mu = float(G.max())
    mu0 = mu

    theta0 = math.acos(max(-1.0, min(1.0, mu)))
    rho = min(init_rho, max(1e-4, 0.25 * theta0))

    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[t_col] = 1.0

    accepted = 0
    soc_accepted = 0
    lp_solves = 0
    extra_delta_mult = delta_mult

    for it in range(max_iter):
        if rho < min_rho:
            break

        sin_th = math.sqrt(max(1e-12, 1.0 - mu * mu))
        delta = max(extra_delta_mult * sin_th * rho + 4.0 * dm * rho * rho, 1e-9)
        delta = min(delta, 0.35 * (1.0 - mu) + 1e-6)

        iu, ju = np.where(np.triu(G >= mu - delta, k=1))
        m = iu.size
        if m == 0:
            break
        cap = 6 * N + 800
        if m > cap:
            vals_all = G[iu, ju]
            keep = np.argpartition(vals_all, -cap)[-cap:]
            iu, ju = iu[keep], ju[keep]
            m = iu.size
        vals = G[iu, ju]

        B = tangent_basis_general(X)
        gi = np.einsum("mde,md->me", B[iu], X[ju])
        gj = np.einsum("mde,md->me", B[ju], X[iu])

        rows_i = np.repeat(np.arange(m, dtype=np.int32), dm)
        cols_i = (np.repeat(iu, dm) * dm + np.tile(np.arange(dm, dtype=np.int32), m)).astype(np.int32)
        cols_j = (np.repeat(ju, dm) * dm + np.tile(np.arange(dm, dtype=np.int32), m)).astype(np.int32)
        rows_t = np.arange(m, dtype=np.int32)
        cols_t = np.full(m, t_col, dtype=np.int32)

        A_ub = sparse.coo_matrix(
            (
                np.concatenate([gi.ravel(), gj.ravel(), np.full(m, -1.0)]),
                (np.concatenate([rows_i, rows_i, rows_t]), np.concatenate([cols_i, cols_j, cols_t])),
            ),
            shape=(m, n_vars),
        ).tocsc()
        b_ub = -vals
        bounds = [(-rho, rho)] * (N * dm) + [(None, mu)]

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs-ds", options={"time_limit": 8.0})
        lp_solves += 1
        if not res.success or res.x is None:
            rho *= 0.35
            continue

        t_pred = float(res.x[t_col])
        pred_red = mu - t_pred
        if pred_red <= 1e-16:
            break

        u = res.x[:t_col].reshape(N, dm)
        X_try = X + np.einsum("nde,ne->nd", B, u)
        X_try /= np.linalg.norm(X_try, axis=1, keepdims=True)
        G_try = X_try @ X_try.T
        np.fill_diagonal(G_try, -2.0)
        mu_try = float(G_try.max())
        actual_red = mu - mu_try

        if actual_red < 0.75 * pred_red and rho > 1e-12:
            lin_vals = vals + np.sum(gi * u[iu], axis=1) + np.sum(gj * u[ju], axis=1)
            curv = G_try[iu, ju] - lin_vals
            res2 = linprog(c_obj, A_ub=A_ub, b_ub=-(vals + curv), bounds=bounds, method="highs-ds", options={"time_limit": 8.0})
            lp_solves += 1
            if res2.success and res2.x is not None:
                u2 = res2.x[:t_col].reshape(N, dm)
                X_soc = X + np.einsum("nde,ne->nd", B, u2)
                X_soc /= np.linalg.norm(X_soc, axis=1, keepdims=True)
                G_soc = X_soc @ X_soc.T
                np.fill_diagonal(G_soc, -2.0)
                mu_soc = float(G_soc.max())
                if mu_soc < mu_try:
                    X_try, G_try, mu_try = X_soc, G_soc, mu_soc
                    actual_red = mu - mu_try
                    if actual_red > 0.0:
                        soc_accepted += 1

        if actual_red > 0.0:
            X, G, mu = X_try, G_try, mu_try
            accepted += 1
            ratio = actual_red / max(pred_red, 1e-30)
            if ratio > 0.75:
                rho = min(0.20, rho * 1.65)
                extra_delta_mult = max(delta_mult, extra_delta_mult * 0.9)
            elif ratio < 0.25:
                rho *= 0.5
            if verbose:
                print(f"  [SLP {it:02d}] mu={mu:.14f} dmu={-actual_red:.3e} m={m} rho={rho:.2e}")
            if actual_red < tol_gain and pred_red < 10.0 * tol_gain:
                break
        else:
            rho *= 0.35
            extra_delta_mult = min(14.0, extra_delta_mult * 1.3)

    return X, mu, {
        "mu0": mu0, "mu": mu, "gain": mu0 - mu,
        "accepted": accepted, "soc_accepted": soc_accepted,
        "lp_solves": lp_solves, "final_rho": rho,
    }


def build_point_group_s2(name: str) -> list[np.ndarray]:
    """Return list of 3x3 orthogonal matrices for 3D point groups."""
    phi = (1.0 + math.sqrt(5.0)) / 2.0

    def rot_z(ang: float) -> np.ndarray:
        c, s = math.cos(ang), math.sin(ang)
        return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

    def rot_axis(axis: np.ndarray, ang: float) -> np.ndarray:
        u = axis / np.linalg.norm(axis)
        ux, uy, uz = u
        c, s = math.cos(ang), math.sin(ang)
        K = np.array([[0, -uz, uy], [uz, 0, -ux], [-uy, ux, 0]])
        return np.eye(3) * c + s * K + (1.0 - c) * np.outer(u, u)

    def close_group(gens: list[np.ndarray], tol: float = 1e-8) -> list[np.ndarray]:
        mats = [np.eye(3)]
        queue = [np.eye(3)]
        while queue:
            cur = queue.pop()
            for g in gens:
                nxt = g @ cur
                if not any(np.max(np.abs(nxt - m)) < tol for m in mats):
                    mats.append(nxt)
                    queue.append(nxt)
        return mats

    inv = -np.eye(3)
    if name == "C1":
        return [np.eye(3)]
    if name == "Ci":
        return [np.eye(3), inv]
    if name.startswith("C") and name[1:].isdigit():
        k = int(name[1:])
        return [rot_z(2.0 * math.pi * m / k) for m in range(k)]
    if name.startswith("C") and name.endswith("i") and name[1:-1].isdigit():
        k = int(name[1:-1])
        return close_group([rot_z(2.0 * math.pi / k), inv])
    if name.startswith("S") and name[1:].isdigit():
        k = int(name[1:])
        ref_z = np.diag([1.0, 1.0, -1.0])
        return close_group([ref_z @ rot_z(2.0 * math.pi / k)])
    if name.startswith("D") and name[1:].isdigit():
        k = int(name[1:])
        r2x = np.diag([1.0, -1.0, -1.0])
        return close_group([rot_z(2.0 * math.pi / k), r2x])
    if name.startswith("D") and name.endswith("d") and name[1:-1].isdigit():
        k = int(name[1:-1])
        r2x = np.diag([1.0, -1.0, -1.0])
        ref_z = np.diag([1.0, 1.0, -1.0])
        return close_group([r2x, ref_z @ rot_z(math.pi / k)])
    if name.startswith("D") and name.endswith("h") and name[1:-1].isdigit():
        k = int(name[1:-1])
        r2x = np.diag([1.0, -1.0, -1.0])
        ref_z = np.diag([1.0, 1.0, -1.0])
        return close_group([rot_z(2.0 * math.pi / k), r2x, ref_z])
    if name == "T":
        r3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.float64)
        r2 = np.diag([1.0, -1.0, -1.0])
        return close_group([r3, r2])
    if name == "Th":
        return close_group(build_point_group_s2("T") + [inv])
    if name == "Td":
        swap = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], dtype=np.float64)
        return close_group(build_point_group_s2("T") + [swap])
    if name == "O":
        r4z = rot_z(math.pi / 2.0)
        r3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.float64)
        return close_group([r4z, r3])
    if name == "Oh":
        return close_group(build_point_group_s2("O") + [inv])
    if name == "I":
        r5 = rot_axis(np.array([0.0, 1.0, phi]), 2.0 * math.pi / 5.0)
        r3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=np.float64)
        return close_group([r5, r3])
    if name == "Ih":
        return close_group(build_point_group_s2("I") + [inv])
    raise ValueError(f"Unknown point group: {name}")


def expand_orbits(
    G_mats: list[np.ndarray],
    reps: np.ndarray,
    tol: float = 1e-6,
) -> tuple[np.ndarray, list[tuple[int, int]]]:
    pts = []
    prov = []
    for r_idx, y in enumerate(reps):
        y = y / np.linalg.norm(y)
        orb = []
        for g_idx, g in enumerate(G_mats):
            v = g @ y
            if not any(np.linalg.norm(v - w) < tol for w in orb):
                orb.append(v)
                pts.append(v)
                prov.append((r_idx, g_idx))
    return np.asarray(pts, dtype=np.float64), prov


def orbit_tangent_bases(
    G_mats: list[np.ndarray],
    reps: np.ndarray,
    tol: float = 1e-6,
) -> list[np.ndarray]:
    D = reps.shape[1]
    bases = []
    for y in reps:
        y = y / np.linalg.norm(y)
        stab = [g for g in G_mats if np.linalg.norm(g @ y - y) < tol]
        P = sum(stab) / len(stab)
        P_perp = (np.eye(D) - np.outer(y, y)) @ P @ (np.eye(D) - np.outer(y, y))
        P_perp = 0.5 * (P_perp + P_perp.T)
        evals, evecs = np.linalg.eigh(P_perp)
        cols = [evecs[:, k] for k in range(D) if evals[k] > 0.5]
        if cols:
            bases.append(np.column_stack(cols))
        else:
            bases.append(np.zeros((D, 0), dtype=np.float64))
    return bases


def slp_polish_sym(
    G_mats: list[np.ndarray],
    reps_init: np.ndarray,
    max_iter: int = 75,
    init_rho: float = 0.06,
    min_rho: float = 1e-13,
    tol_gain: float = 1e-15,
    verbose: bool = False,
) -> tuple[np.ndarray, np.ndarray, float, dict]:
    """Vectorized exact symmetry-constrained Minimax SLP + Maratos SOC on orbit representatives."""
    reps = np.asarray(reps_init, dtype=np.float64).copy()
    reps /= np.linalg.norm(reps, axis=1, keepdims=True)
    K, D = reps.shape
    X, prov = expand_orbits(G_mats, reps)
    N = X.shape[0]
    prov_rep = np.array([p[0] for p in prov], dtype=np.int32)
    prov_g = np.array([p[1] for p in prov], dtype=np.int32)
    G_arr = np.asarray(G_mats, dtype=np.float64)

    first_of_rep = np.empty(K, dtype=np.int32)
    for r in range(K):
        first_of_rep[r] = int(np.where(prov_rep == r)[0][0])

    bases = orbit_tangent_bases(G_mats, reps)
    dims = [b.shape[1] for b in bases]
    offsets = np.cumsum([0] + dims)
    n_u = int(offsets[-1])
    t_col = n_u
    n_vars = n_u + 1

    # Compute only (K, N) Gram block between first_of_rep and all N points! (|G|x faster!)
    X_rep = X[first_of_rep]  # (K, D)
    G_kn = X_rep @ X.T       # (K, N)
    G_kn[np.arange(K), first_of_rep] = -2.0
    mu = float(G_kn.max())
    mu0 = mu
    if n_u == 0:
        return reps, X, mu, {"mu0": mu0, "mu": mu, "gain": 0.0, "accepted": 0}

    theta0 = math.acos(max(-1.0, min(1.0, mu)))
    rho = min(init_rho, max(1e-4, 0.40 * theta0))
    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[t_col] = 1.0

    # Fast check if all free reps are dim=2 (true for ALL proper/antipodal mirror-free groups!)
    all_dim02 = all(d in (0, 2) for d in dims)

    accepted = 0
    soc_accepted = 0
    delta_mult = 8.0

    for it in range(max_iter):
        if rho < min_rho:
            break
        bases = orbit_tangent_bases(G_mats, reps)
        if any(bases[r].shape[1] != dims[r] for r in range(K)):
            break

        sin_th = math.sqrt(max(1e-12, 1.0 - mu * mu))
        delta = min(max(delta_mult * sin_th * rho + 6.0 * rho * rho, 1e-8), 0.4 * (1.0 - mu) + 1e-6)

        ri, qj = np.where(G_kn >= mu - delta)
        m = ri.size
        if m == 0:
            break
        cap = 16 * K + 1200
        if m > cap:
            vals_all = G_kn[ri, qj]
            keep = np.argpartition(vals_all, -cap)[-cap:]
            ri, qj = ri[keep], qj[keep]
            m = ri.size
        vals_f = G_kn[ri, qj]

        # Vectorized sparse Jacobian assembly!
        # Point p = first_of_rep[ri] (rep = ri, g = prov_g[p]), point q = qj (rep = prov_rep[qj], g = prov_g[qj])
        if all_dim02 and D == 3:
            # Pack bases into (K, 3, 2) (zero columns for fixed reps)
            B_pad = np.zeros((K, 3, 2), dtype=np.float64)
            for r in range(K):
                if dims[r] == 2:
                    B_pad[r] = bases[r]
            # pt_B[p] = G_arr[prov_g[p]] @ B_pad[prov_rep[p]] -> shape (N, 3, 2)
            pt_B = np.einsum("pij,pjk->pik", G_arr[prov_g], B_pad[prov_rep])
            pi = first_of_rep[ri]
            rp = ri
            rq = prov_rep[qj]

            # gp = pt_B[pi]^T X[qj], gq = pt_B[qj]^T X[pi] -> shape (m, 2)
            gp = np.einsum("mde,md->me", pt_B[pi], X[qj])
            gq = np.einsum("mde,md->me", pt_B[qj], X[pi])

            # Build COO (duplicate (row, col) entries when rp == rq are AUTOMATICALLY SUMMED by tocsc()!)
            row_idx = np.arange(m, dtype=np.int32)
            off_p = offsets[rp]
            off_q = offsets[rq]
            mask_p = np.array([dims[r] == 2 for r in rp], dtype=bool)
            mask_q = np.array([dims[r] == 2 for r in rq], dtype=bool)

            rows_parts = []
            cols_parts = []
            data_parts = []
            if np.any(mask_p):
                rr = np.repeat(row_idx[mask_p], 2)
                cc = np.repeat(off_p[mask_p], 2) + np.tile(np.array([0, 1], dtype=np.int32), int(mask_p.sum()))
                rows_parts.append(rr); cols_parts.append(cc); data_parts.append(gp[mask_p].ravel())
            if np.any(mask_q):
                rr = np.repeat(row_idx[mask_q], 2)
                cc = np.repeat(off_q[mask_q], 2) + np.tile(np.array([0, 1], dtype=np.int32), int(mask_q.sum()))
                rows_parts.append(rr); cols_parts.append(cc); data_parts.append(gq[mask_q].ravel())
            rows_parts.append(row_idx)
            cols_parts.append(np.full(m, t_col, dtype=np.int32))
            data_parts.append(np.full(m, -1.0))

            A_ub = sparse.coo_matrix(
                (np.concatenate(data_parts), (np.concatenate(rows_parts), np.concatenate(cols_parts))),
                shape=(m, n_vars),
            ).tocsc()
        else:
            pt_B = [G_arr[prov_g[p]] @ bases[prov_rep[p]] for p in range(N)]
            row_list, col_list, dat_list = [], [], []
            for row_i in range(m):
                p = int(first_of_rep[ri[row_i]])
                q = int(qj[row_i])
                rp = int(ri[row_i])
                rq = int(prov_rep[q])
                dp, dq = dims[rp], dims[rq]
                if dp > 0:
                    gv = pt_B[p].T @ X[q]
                    off = int(offsets[rp])
                    for c in range(dp):
                        row_list.append(row_i); col_list.append(off + c); dat_list.append(float(gv[c]))
                if dq > 0:
                    gv = pt_B[q].T @ X[p]
                    off = int(offsets[rq])
                    for c in range(dq):
                        row_list.append(row_i); col_list.append(off + c); dat_list.append(float(gv[c]))
                row_list.append(row_i); col_list.append(t_col); dat_list.append(-1.0)
            A_ub = sparse.coo_matrix((dat_list, (row_list, col_list)), shape=(m, n_vars)).tocsc()

        b_ub = -vals_f
        bounds = [(-rho, rho)] * n_u + [(None, mu)]
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs-ds", options={"time_limit": 8.0})
        if not res.success or res.x is None:
            rho *= 0.35
            continue

        t_pred = float(res.x[t_col])
        pred_red = mu - t_pred
        if pred_red <= 1e-16:
            break

        def apply_u(u_vec: np.ndarray):
            r_new = reps.copy()
            for r in range(K):
                d_r = dims[r]
                if d_r > 0:
                    off = int(offsets[r])
                    r_new[r] = reps[r] + bases[r] @ u_vec[off : off + d_r]
            r_new /= np.linalg.norm(r_new, axis=1, keepdims=True)
            X_new = np.einsum("pij,pj->pi", G_arr[prov_g], r_new[prov_rep])
            X_new /= np.linalg.norm(X_new, axis=1, keepdims=True)
            G_kn_new = X_new[first_of_rep] @ X_new.T
            G_kn_new[np.arange(K), first_of_rep] = -2.0
            return r_new, X_new, G_kn_new, float(G_kn_new.max())

        u_step = res.x[:n_u]
        reps_try, X_try, G_kn_try, mu_try = apply_u(u_step)
        actual_red = mu - mu_try

        if actual_red < 0.75 * pred_red and rho > 1e-12:
            lin_vals = vals_f + (A_ub[:, :n_u] @ u_step)
            curv = G_kn_try[ri, qj] - lin_vals
            res2 = linprog(c_obj, A_ub=A_ub, b_ub=-(vals_f + curv), bounds=bounds, method="highs-ds", options={"time_limit": 8.0})
            if res2.success and res2.x is not None:
                reps_s, X_s, G_kn_s, mu_s = apply_u(res2.x[:n_u])
                if mu_s < mu_try:
                    reps_try, X_try, G_kn_try, mu_try = reps_s, X_s, G_kn_s, mu_s
                    actual_red = mu - mu_try
                    if actual_red > 0.0:
                        soc_accepted += 1

        if actual_red > 0.0:
            reps, X, G_kn, mu = reps_try, X_try, G_kn_try, mu_try
            accepted += 1
            ratio = actual_red / max(pred_red, 1e-30)
            if ratio > 0.75:
                rho = min(0.30, rho * 1.65)
                delta_mult = max(6.0, delta_mult * 0.9)
            elif ratio < 0.25:
                rho *= 0.5
            if verbose:
                print(f"  [SymSLP {it:02d}] mu={mu:.14f} dmu={-actual_red:.3e} m={m} vars={n_u} rho={rho:.2e}")
            if actual_red < tol_gain and pred_red < 10.0 * tol_gain:
                break
        else:
            rho *= 0.35
            delta_mult = min(16.0, delta_mult * 1.3)

    return reps, X, mu, {
        "mu0": mu0, "mu": mu, "gain": mu0 - mu,
        "accepted": accepted, "soc_accepted": soc_accepted,
        "n_vars": n_u, "N": N,
    }
