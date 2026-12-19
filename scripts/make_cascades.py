"""Regenerate the smaller-N ("cascade") records from the frontier codes by point deletion.

Rule (deterministic):
  * A frontier code is a record that no larger code in records/ dominates.
  * For every N whose effective table value  min_{N' >= N} cos_table(D, N')  is beaten by
    the best frontier code with N' >= N, and which has no frontier code of its own, write
    records/d{D}/code_{D}_{N}.csv by deleting points from the smallest frontier code
    N' > N, one at a time: each step removes the point that lies in the most pairs within
    1e-12 of the current maximal cosine (ties: lowest index).
Deleting points never raises the maximal cosine, so each cascade code is at least as good
as its parent.  Run build_audit.py afterwards to recertify everything.

Usage:  python scripts/make_cascades.py [--repo PATH] [--out PATH]
"""
from __future__ import annotations

import argparse
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from baselines import load_effective_baselines, load_table  # noqa: E402
from verify import exact_verify_tokens, read_code_tokens  # noqa: E402


def delete_points(X: np.ndarray, k: int) -> np.ndarray:
    keep = np.ones(len(X), dtype=bool)
    U = X / np.linalg.norm(X, axis=1, keepdims=True)
    G = U @ U.T
    np.fill_diagonal(G, -2.0)
    for _ in range(k):
        sub = np.where(keep)[0]
        Gs = G[np.ix_(sub, sub)]
        mx = Gs.max()
        deg = (Gs >= mx - 1e-12).sum(axis=1)
        keep[sub[int(np.argmax(deg))]] = False
    return X[keep]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", type=Path, default=HERE.parent)
    ap.add_argument("--out", type=Path, default=None, help="write CSVs under this root instead of --repo")
    args = ap.parse_args()
    repo, out = args.repo, (args.out or args.repo)

    eff = load_effective_baselines(plain_path=repo / "baselines" / "plain.txt")
    table = load_table(repo / "baselines" / "plain.txt")
    codes: dict[tuple[int, int], tuple[Path, Decimal]] = {}
    for p in sorted((repo / "records").rglob("code_*_*.csv")):
        D, N = map(int, p.stem.split("_")[1:3])
        pts, _ = read_code_tokens(p)
        codes[(D, N)] = (p, Decimal(exact_verify_tokens(pts)["cos_12_up"]))

    written = 0
    for D in sorted({d for d, _ in codes}):
        mine = {n: c for (d, n), (_, c) in codes.items() if d == D}
        frontier = sorted(n for n, c in mine.items() if c < min([c2 for n2, c2 in mine.items() if n2 > n], default=Decimal(2)))
        lo = min(table[D])
        for N in range(lo, max(frontier)):
            if N in frontier or N <= 2 * D:
                continue
            parent = min(n for n in frontier if n > N)
            if not mine[parent] < Decimal(eff[D][N]):
                continue
            pp = codes[(D, parent)][0]
            X = np.array([[float(t) for t in r] for r in read_code_tokens(pp)[0]])
            Y = delete_points(X, parent - N)
            dest = out / "records" / f"d{D}" / f"code_{D}_{N}.csv"
            dest.parent.mkdir(parents=True, exist_ok=True)
            # keep the parent's exact digits for the surviving points
            keep_rows = {tuple(r) for r in Y.tolist()}
            rows = [r for r in read_code_tokens(pp)[0] if tuple(float(t) for t in r) in keep_rows]
            assert len(rows) == N, (D, N, len(rows))
            with open(dest, "w", encoding="utf-8", newline="\n") as f:
                for r in rows:
                    f.write(",".join(r) + "\n")
            written += 1
    print(f"wrote {written} cascade files under {out / 'records'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
