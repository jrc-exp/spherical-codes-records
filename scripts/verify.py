"""Exact verifier for spherical codes, following https://spherical-codes.org/upload-code.

How a code is judged
--------------------
* Coordinates are read as exact decimal numbers straight from the file's text
  (``read_code_tokens``); nothing is rounded through float64 on the way.
* The site stores codes as unit vectors, so each point is normalized exactly.  For
  points x_i, x_j with integer-scaled coordinates the cosine is
      cos_ij = <x_i, x_j> / sqrt(|x_i|^2 |x_j|^2),
  and every comparison with a 12-decimal value k / 10^12 is decided in exact integer
  arithmetic by comparing <x_i, x_j>^2 * 10^24 with k^2 |x_i|^2 |x_j|^2.
* The reported value ``cos_12_up`` is the maximal cosine rounded UP to twelve decimal
  places, exactly as the table lists it.  A code is accepted iff ``cos_12_up`` is
  strictly smaller than the current value for (D, N), including values derived from
  larger N (see baselines.load_effective_baselines).
* A float64 Gram matrix is used only to shortlist candidate pairs.  The shortlist keeps
  every pair within 1e-9 of the float64 maximum (and of the acceptance threshold),
  which is more than 10^5 times the float64 rounding error of a dot product in D <= 32.

``check_against_baseline(X, baseline)`` keeps the old array-based interface used by the
search scripts: it formats X exactly as ``save_csv_code`` writes it (normalized rows,
``%.17g``) and verifies that text.  ``verify_file`` checks a file on disk byte for byte.
"""
from __future__ import annotations

import math
import re
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

MAX_FILE_BYTES = 8 * 1024 * 1024          # upload-code: at most 8 MiB per file
MAX_COORD_CHARS = 128                     # upload-code: at most 128 characters per coordinate
SHORTLIST_MARGIN = 1e-9

_NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+|\*\^[+-]?\d+)?$")


# ----------------------------------------------------------------------------- reading
def read_code_tokens(path: str | Path) -> tuple[list[list[str]], list[str]]:
    """Parse a code file the way upload-code describes it.

    Returns (points as lists of coordinate strings, list of format problems).
    Blank lines, lines containing text and lines consisting only of brackets are
    ignored; brackets around a point, a trailing comma and exponents such as 1.5e-3 or
    1.5*^-3 are allowed.
    """
    problems: list[str] = []
    raw = Path(path).read_bytes()
    if len(raw) > MAX_FILE_BYTES:
        problems.append(f"file is {len(raw)} bytes (> 8 MiB)")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        return [], [f"not valid UTF-8: {e}"]
    if text.startswith("\ufeff"):
        problems.append("starts with a byte-order mark")
    pts: list[list[str]] = []
    for line in text.splitlines():
        s = line.strip().strip("[](){}").strip()
        if not s:
            continue
        if s.endswith(","):
            s = s[:-1]
        toks = [t.strip().strip("[](){}").strip() for t in s.split(",")]
        if not toks or not all(_NUM.match(t) for t in toks):
            continue  # a line containing text is ignored by the site
        for t in toks:
            if len(t) > MAX_COORD_CHARS:
                problems.append(f"coordinate longer than {MAX_COORD_CHARS} characters")
        pts.append(toks)
    if pts and len({len(p) for p in pts}) != 1:
        problems.append("points have different numbers of coordinates")
    return pts, problems


def load_csv_code(path: str | Path) -> np.ndarray:
    """Float64 view of a code file (for searching and plotting, not for certification)."""
    pts, _ = read_code_tokens(path)
    return np.asarray([[float(t.replace("*^", "e")) for t in p] for p in pts], dtype=np.float64)


def array_to_tokens(X: np.ndarray) -> list[list[str]]:
    """Normalize rows in float64 and format them exactly as save_csv_code writes them."""
    X = np.asarray(X, dtype=np.float64)
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    return [[f"{v:.17g}" for v in row] for row in X]


def save_csv_code(path: str | Path, X: np.ndarray) -> None:
    """Write normalized double-precision rows, comma separated, LF line endings."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for row in array_to_tokens(X):
            f.write(",".join(row) + "\n")


def fast_max_cos(X: np.ndarray) -> tuple[float, tuple[int, int]]:
    """Float64 max cosine on normalized rows (search use only)."""
    U = np.asarray(X, dtype=np.float64)
    U = U / np.linalg.norm(U, axis=1, keepdims=True)
    G = U @ U.T
    np.fill_diagonal(G, -2.0)
    idx = int(np.argmax(G))
    i, j = divmod(idx, U.shape[0])
    return float(G[i, j]), (i, j)


# ----------------------------------------------------------------------------- exact core
def _to_scaled_ints(pts: list[list[str]]) -> tuple[list[list[int]], int]:
    fr = [[Fraction(Decimal(t.replace("*^", "e"))) for t in p] for p in pts]
    den = 1
    for row in fr:
        for q in row:
            den = den * q.denominator // math.gcd(den, q.denominator)
    return [[int(q * den) for q in row] for row in fr], den


def _ceil12(dot: int, n2: int) -> int:
    """Smallest integer k with k / 10^12 >= dot / sqrt(n2)  (n2 = |x_i|^2 |x_j|^2 > 0)."""
    if dot >= 0:
        num = dot * dot * 10**24
        k = math.isqrt(num // n2)
        while k * k * n2 < num:
            k += 1
        while k > 0 and (k - 1) * (k - 1) * n2 >= num:
            k -= 1
        return k
    # negative cosine: ceil(-a) = -floor(a) with a = |dot| / sqrt(n2) * 10^12
    num = dot * dot * 10**24
    f = math.isqrt(num // n2)
    while (f + 1) * (f + 1) * n2 <= num:
        f += 1
    while f * f * n2 > num:
        f -= 1
    return -f


def exact_verify_tokens(pts: list[list[str]], threshold12: str | None = None) -> dict:
    """Exact maximal cosine of the code given by coordinate strings."""
    N = len(pts)
    if N < 2:
        raise ValueError("need at least two points")
    D = len(pts[0])
    I, _ = _to_scaled_ints(pts)
    n2 = [sum(v * v for v in r) for r in I]
    if any(n == 0 for n in n2):
        raise ValueError("zero vector")
    X = np.array([[float(t.replace("*^", "e")) for t in p] for p in pts])
    U = X / np.linalg.norm(X, axis=1, keepdims=True)
    G = U @ U.T
    np.fill_diagonal(G, -2.0)
    fpmax = float(G.max())
    lo = fpmax - SHORTLIST_MARGIN
    if threshold12 is not None:
        lo = min(lo, float(Decimal(threshold12)) - 1e-12 - SHORTLIST_MARGIN)
    ii, jj = np.nonzero(np.triu(G >= lo, 1))
    best_k, best_pair, best_key = None, None, None
    viol = 0
    tk = None if threshold12 is None else int(Decimal(threshold12).scaleb(12))
    for i, j in zip(ii.tolist(), jj.tolist()):
        dot = sum(a * b for a, b in zip(I[i], I[j]))
        k = _ceil12(dot, n2[i] * n2[j])
        # exact ordering key for the maximum: compare dot/sqrt(n) via dot*|dot| / n as a Fraction
        key = Fraction(dot * abs(dot), n2[i] * n2[j])
        if best_key is None or key > best_key:
            best_key, best_pair, best_k = key, (i, j), k
        if tk is not None and k >= tk:
            viol += 1
    i, j = best_pair
    dot = sum(a * b for a, b in zip(I[i], I[j]))
    with localcontext() as ctx:
        ctx.prec = 60
        cos_exact = Decimal(dot) / (Decimal(n2[i]) * Decimal(n2[j])).sqrt()
    norm_err = float(np.max(np.abs(np.linalg.norm(X, axis=1) - 1.0)))
    contacts = int(np.count_nonzero(np.triu(G >= fpmax - SHORTLIST_MARGIN, 1)))
    k = best_k
    cos12 = ("-" if k < 0 else "") + f"{abs(k) // 10**12}.{abs(k) % 10**12:012d}"
    out = {
        "D": D, "N": N,
        "cos_exact": str(cos_exact)[:30],
        "cos_12_up": cos12,
        "best_pair": best_pair,
        "checked_pairs": int(ii.size),
        "tight_contacts_1e9": contacts,
        "max_norm_err_fp64": norm_err,
        "min_angle_deg": math.degrees(math.acos(max(-1.0, min(1.0, float(cos_exact))))),
        "eta_d3": (N * (1.0 - math.sqrt((1.0 + float(cos_exact)) / 2.0)) / 2.0) if D == 3 else None,
    }
    if threshold12 is not None:
        out["pairs_at_or_above_threshold"] = viol
    return out


def _compare(res: dict, baseline_cos_str: str) -> dict:
    with localcontext() as ctx:
        ctx.prec = 60
        base = Decimal(baseline_cos_str)
        res["baseline_cos"] = baseline_cos_str
        res["gain_exact"] = float(base - Decimal(res["cos_exact"]))
        res["gain_12_up"] = float(base - Decimal(res["cos_12_up"]))
        res["strict_beat"] = bool(Decimal(res["cos_12_up"]) < base)
    return res


def check_against_baseline(X: np.ndarray, baseline_cos_str: str) -> dict:
    """Verify an array exactly as save_csv_code would write it."""
    return _compare(exact_verify_tokens(array_to_tokens(X), baseline_cos_str), baseline_cos_str)


def exact_verify_code(X: np.ndarray) -> dict:
    """Backward-compatible name: exact verification of an array as it would be saved."""
    return exact_verify_tokens(array_to_tokens(X))


def format_problems(pts: list[list[str]], D: int | None = None, N: int | None = None) -> list[str]:
    """Problems that would make spherical-codes.org reject or misread the file."""
    probs = []
    if not pts:
        return ["no points"]
    d, n = len(pts[0]), len(pts)
    if D is not None and d != D:
        probs.append(f"dimension {d} != {D}")
    if N is not None and n != N:
        probs.append(f"{n} points != {N}")
    if not 3 <= d <= 32:
        probs.append("dimension outside 3..32")
    if not (2 * d < n <= 1024):
        probs.append("number of points must be > 2*dimension and <= 1024")
    if len({tuple(p) for p in pts}) != n:
        probs.append("repeated point")
    return probs


def verify_file(path: str | Path, baseline_cos_str: str | None = None,
                D: int | None = None, N: int | None = None) -> dict:
    """Byte-exact verification of a code file on disk (format + cosine + optional baseline)."""
    pts, probs = read_code_tokens(path)
    probs = probs + format_problems(pts, D, N)
    if not pts:
        return {"file": str(path), "format_problems": probs, "strict_beat": False}
    res = exact_verify_tokens(pts, baseline_cos_str)
    res["file"] = str(path)
    res["format_problems"] = probs
    raw = Path(path).read_bytes()
    res["crlf"] = b"\r\n" in raw
    if baseline_cos_str is not None:
        _compare(res, baseline_cos_str)
    return res
