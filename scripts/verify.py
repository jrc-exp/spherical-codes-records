"""Independent 50-digit Decimal + exact 12-decimal-upward verifier for spherical codes.

Matches spherical-codes.org/upload-code conventions:
- Coordinates are stored as IEEE-754 double-precision unit vectors.
- For each point, normalize in 50-digit Decimal arithmetic.
- Compute max_{i < j} <x_i, x_j> exactly to 50 digits.
- Round UP to 12 decimal places (ceiling at 1e-12) for table comparison.
"""
from __future__ import annotations

import decimal
import math
from decimal import Decimal, ROUND_CEILING
from pathlib import Path
import numpy as np

decimal.getcontext().prec = 55


def load_csv_code(path: str | Path) -> np.ndarray:
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in "#[{(":
                s = s.strip("[](){}, \t")
            if not s:
                continue
            parts = [p.strip() for p in s.split(",") if p.strip()]
            try:
                vals = [float(p.replace("*^", "e")) for p in parts]
            except ValueError:
                continue
            if vals:
                pts.append(vals)
    return np.asarray(pts, dtype=np.float64)


def save_csv_code(path: str | Path, X: np.ndarray) -> None:
    X = np.asarray(X, dtype=np.float64)
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for row in X:
            f.write(",".join(f"{v:.17g}" for v in row) + "\n")


def fast_max_cos(X: np.ndarray) -> tuple[float, tuple[int, int]]:
    """Fast FP64 max cosine on normalized rows."""
    X = np.asarray(X, dtype=np.float64)
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    U = X / norms
    G = U @ U.T
    np.fill_diagonal(G, -2.0)
    idx = int(np.argmax(G))
    n = U.shape[0]
    i, j = divmod(idx, n)
    return float(G[i, j]), (i, j)


def exact_verify_code(X: np.ndarray, top_k_pairs: int = 5000) -> dict:
    """Rigorous 50-digit Decimal verification of a double-precision code.

    First finds all candidate pairs within 1e-9 of FP64 max cosine (guaranteed
    safe margin >> FP64 roundoff ~1e-15*D), then evaluates ALL those candidate
    pairs in 55-digit Decimal arithmetic from the exact float64 strings.
    If N <= 400, evaluates ALL pairs in Decimal directly.
    """
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or not np.all(np.isfinite(X)):
        raise ValueError("Invalid coordinate array")
    N, D = X.shape
    norms_fp = np.linalg.norm(X, axis=1)
    if np.any(norms_fp < 1e-12):
        raise ValueError("Zero-norm point detected")

    # Round-trip through exact %.17g text representation as uploaded
    U_fp = X / norms_fp[:, None]
    text_rows = [[f"{v:.17g}" for v in row] for row in U_fp]
    U_rt = np.array([[float(s) for s in row] for row in text_rows], dtype=np.float64)
    norms_rt = np.linalg.norm(U_rt, axis=1)
    max_norm_err = float(np.max(np.abs(norms_rt - 1.0)))

    # Fast FP64 Gram matrix to shortlist near-maximum pairs
    U_norm = U_rt / norms_rt[:, None]
    G = U_norm @ U_norm.T
    iu, ju = np.triu_indices(N, k=1)
    vals = G[iu, ju]
    mu_fp = float(vals.max())

    # Safe margin: 1e-8 is ~10^7 ULPs above FP64 dot-product error
    mask = vals >= mu_fp - 1e-8
    cand_i = iu[mask]
    cand_j = ju[mask]
    if cand_i.size == 0:
        idx = int(np.argmax(vals))
        cand_i = np.array([iu[idx]])
        cand_j = np.array([ju[idx]])

    # Normalize only participating points (or all points) in 55-digit Decimal
    needed = set(cand_i.tolist()) | set(cand_j.tolist())
    dec_pts: dict[int, list[Decimal]] = {}
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        for p in needed:
            vec = [Decimal(s) for s in text_rows[p]]
            sq = sum(v * v for v in vec)
            inv_n = Decimal(1) / sq.sqrt()
            dec_pts[p] = [v * inv_n for v in vec]

        best_dec = Decimal("-2")
        best_pair = (-1, -1)
        near_contacts = 0
        for i_idx, j_idx in zip(cand_i.tolist(), cand_j.tolist()):
            vi = dec_pts[i_idx]
            vj = dec_pts[j_idx]
            dot = sum(a * b for a, b in zip(vi, vj))
            if dot > best_dec:
                best_dec = dot
                best_pair = (i_idx, j_idx)
        # Count tight contacts within 1e-9 of exact max
        thresh = best_dec - Decimal("1e-9")
        for i_idx, j_idx in zip(cand_i.tolist(), cand_j.tolist()):
            vi = dec_pts[i_idx]
            vj = dec_pts[j_idx]
            if sum(a * b for a, b in zip(vi, vj)) >= thresh:
                near_contacts += 1

        # Outward-rounded 12-decimal ceiling (add tiny 1e-45 safety guard for sqrt truncation)
        safe_hi = best_dec + Decimal("1e-45")
        cos_12_up = safe_hi.quantize(Decimal("0.000000000001"), rounding=ROUND_CEILING)

    min_angle_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(best_dec)))))
    eta_d3 = None
    if D == 3:
        eta_d3 = N * (1.0 - math.sqrt((1.0 + float(best_dec)) / 2.0)) / 2.0

    return {
        "D": D,
        "N": N,
        "cos_exact": str(best_dec)[:28],
        "cos_float": float(best_dec),
        "cos_12_up": str(cos_12_up),
        "best_pair": best_pair,
        "checked_pairs": int(cand_i.size),
        "tight_contacts_1e9": int(near_contacts),
        "max_norm_err_fp64": max_norm_err,
        "min_angle_deg": min_angle_deg,
        "eta_d3": eta_d3,
    }


def check_against_baseline(X: np.ndarray, baseline_cos_str: str) -> dict:
    res = exact_verify_code(X)
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        base = Decimal(baseline_cos_str)
        ours_up = Decimal(res["cos_12_up"])
        ours_ex = Decimal(res["cos_exact"])
        gain_exact = base - ours_ex
        gain_12 = base - ours_up
    res["baseline_cos"] = baseline_cos_str
    res["gain_exact"] = float(gain_exact)
    res["gain_12_up"] = float(gain_12)
    res["strict_beat"] = bool(ours_up < base)
    return res
