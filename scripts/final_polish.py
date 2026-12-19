"""Final unconstrained polish of frontier codes (symmetry may be broken).

Two moves:
  * slp   - trust-region sequential linear programming on the active pairs (HiGHS LP),
            accepting a step only when the true float64 maximal cosine drops.
  * twist - for Hopf codes whose cosine equals the intra-fiber value cos(2*pi/m), push
            the points of each fiber off its great circle along a horizontal direction
            with phase exp(2*pi*i*j*k/m) (k = position on the fiber).  Intra-fiber
            cosines then drop at second order, which a first-order LP step cannot see.
            The best (direction seed, j, amplitude) from a small grid is kept, then slp runs.
A polished code is written only if its exact 12-decimal cosine is strictly lower than
the current file's.  Run make_cascades.py and build_audit.py afterwards.

Usage:
    python scripts/final_polish.py 3,521 4,360 4,703:19 6,720:10    (":m" = twist with fiber order m)
Requires numpy and scipy.
"""
from __future__ import annotations

import argparse
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify import array_to_tokens, exact_verify_tokens, read_code_tokens, save_csv_code  # noqa: E402


def max_cos(X):
    G = X @ X.T
    np.fill_diagonal(G, -2.0)
    return G.max(), G


def slp(X, tmax=600.0, iters=80, s=2e-6):
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    N, D = X.shape
    mu, G = max_cos(X)
    t0 = time.time()
    for _ in range(iters):
        if time.time() - t0 > tmax or s < 1e-12:
            break
        win = max(4 * s * np.sqrt(D), 1e-9)
        ii, jj = np.nonzero(np.triu(G >= mu - win, 1))
        B = np.zeros((N, D, D - 1))
        for i in range(N):
            Q, _ = np.linalg.qr(np.column_stack([X[i], np.eye(D)]))
            B[i] = Q[:, 1:D]
        nv, m = N * (D - 1), len(ii)
        gi = np.einsum("kd,kde->ke", X[jj], B[ii])
        gj = np.einsum("kd,kde->ke", X[ii], B[jj])
        rows = np.repeat(np.arange(m), D - 1)
        A = coo_matrix((np.concatenate([gi.ravel(), gj.ravel(), -np.ones(m)]),
                        (np.concatenate([rows, rows, np.arange(m)]),
                         np.concatenate([(ii[:, None] * (D - 1) + np.arange(D - 1)).ravel(),
                                         (jj[:, None] * (D - 1) + np.arange(D - 1)).ravel(),
                                         np.full(m, nv)]))), shape=(m, nv + 1)).tocsr()
        c = np.zeros(nv + 1)
        c[-1] = 1
        res = linprog(c, A_ub=A, b_ub=mu - G[ii, jj], bounds=[(-s, s)] * nv + [(None, None)],
                      method="highs", options={"time_limit": 90})
        if res.x is None:
            s /= 4
            continue
        Xn = X + np.einsum("nde,ne->nd", B, res.x[:nv].reshape(N, D - 1))
        Xn /= np.linalg.norm(Xn, axis=1, keepdims=True)
        mun, Gn = max_cos(Xn)
        if mun < mu - 1e-16:
            X, mu, G = Xn, mun, Gn
            s = min(s * 2, 2e-5)
        else:
            s /= 4
    return X


def twist(X, m):
    Z = X[:, 0::2] + 1j * X[:, 1::2]
    H = np.abs(Z @ Z.conj().T)
    lab = -np.ones(len(Z), int)
    f = 0
    for i in range(len(Z)):
        if lab[i] < 0:
            lab[(H[i] > 1 - 1e-9) & (lab < 0)] = f
            f += 1
    best = (max_cos(X)[0], X)
    for seed in range(4):
        rng = np.random.default_rng(seed)
        V = []
        for fb in range(f):
            z0 = Z[np.where(lab == fb)[0][0]]
            v = rng.normal(size=len(z0)) + 1j * rng.normal(size=len(z0))
            v -= (z0.conj() @ v) * z0
            V.append(v / np.linalg.norm(v))
        for j in range(1, m):
            for eps in (1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3):
                Zn = Z.copy()
                for fb in range(f):
                    idx = np.where(lab == fb)[0]
                    z0 = Z[idx[0]]
                    k = np.round(np.angle(Z[idx] @ z0.conj()) / (2 * np.pi / m)).astype(int) % m
                    Zn[idx] = Z[idx] + eps * np.exp(2j * np.pi * j * k / m)[:, None] * V[fb][None, :]
                Xn = np.empty_like(X)
                Xn[:, 0::2], Xn[:, 1::2] = Zn.real, Zn.imag
                Xn /= np.linalg.norm(Xn, axis=1, keepdims=True)
                mu = max_cos(Xn)[0]
                if mu < best[0]:
                    best = (mu, Xn)
    return best[1]


def polish_file(path: Path, m: int | None = None, out: Path | None = None) -> tuple[str, str]:
    pts, _ = read_code_tokens(path)
    old = exact_verify_tokens(pts)["cos_12_up"]
    X = np.array([[float(t) for t in r] for r in pts])
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    if m:
        X = twist(X, m)
    X = slp(X)
    new = exact_verify_tokens(array_to_tokens(X))["cos_12_up"]
    if Decimal(new) < Decimal(old):
        save_csv_code(out or path, X)
        return old, new
    return old, old


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("codes", nargs="*", help="D,N or D,N:m")
    ap.add_argument("--repo", type=Path, default=HERE.parent)
    args = ap.parse_args()
    for spec in args.codes:
        dn, _, m = spec.partition(":")
        D, N = map(int, dn.split(","))
        p = args.repo / "records" / f"d{D}" / f"code_{D}_{N}.csv"
        old, new = polish_file(p, int(m) if m else None)
        print(f"D={D} N={N}: {old} -> {new}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
