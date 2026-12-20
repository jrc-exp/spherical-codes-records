"""Refine one spherical code. All inputs and outputs are local CSV files."""

from __future__ import annotations

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

from verify import (
    MAX_FILE_BYTES,
    _ceil12,
    _to_scaled_ints,
    array_to_tokens,
    exact_verify_tokens,
    format_problems,
    read_code_tokens,
)

LIBRARY_DIR = Path(__file__).resolve().parent / "build" / "methods"
SCALE = 10**12
CHECKS = ("repeat", "dual", "tight")
BROAD = ("braid", "spiral", "clamp", "summit")


def normalize(x):
    x = np.asarray(x, dtype=np.float64)
    norms = np.linalg.norm(x, axis=-1, keepdims=True)
    if not np.isfinite(norms).all() or (norms == 0).any():
        raise ValueError("Each point must have a finite, positive norm")
    return x / norms


def max_cosine(x):
    y = normalize(x)
    gram = y @ y.T
    np.fill_diagonal(gram, -2.0)
    return float(gram.max())


def load_code(path):
    if path.stat().st_size > MAX_FILE_BYTES:
        raise ValueError("Input is larger than 8 MiB")
    tokens, problems = read_code_tokens(path)
    problems.extend(format_problems(tokens))
    if problems or len(path.read_bytes().splitlines()) != len(tokens):
        raise ValueError(", ".join(problems) or "Expected one CSV point per line")
    x = normalize([[float(v.replace("*^", "e")) for v in row] for row in tokens])
    if not 0 < max_cosine(x) < 1:
        raise ValueError("Expected a code with maximal cosine strictly between 0 and 1")
    return tokens, x


def bound(tokens):
    """Compute the upward-rounded maximal cosine, checking every pair exactly.

    With N > 2D the maximum is positive. Compare against the best rounded
    value by squaring only positive dot products. Avoid square roots for
    every pair that cannot raise the current bound.
    """
    rows, _ = _to_scaled_ints(tokens)
    lengths = [sum(a * a for a in x) for x in rows]
    if not all(lengths):
        raise ValueError("Zero vector")
    best = 0
    for i, x in enumerate(rows):
        for j in range(i):
            dot = sum(a * b for a, b in zip(x, rows[j]))
            if dot <= 0:
                continue
            product = lengths[i] * lengths[j]
            if (dot * SCALE) ** 2 > best**2 * product:
                best = _ceil12(dot, product)
    if best <= 0:
        raise ValueError("Expected N > 2D")
    return best


def decimal(k):
    return f"{k // SCALE}.{k % SCALE:012d}"


def write_code(path, tokens):
    """Check the final decimal points independently of the optimizer."""
    issues = format_problems(tokens)
    if issues:
        raise ValueError(", ".join(issues))
    ceiling = bound(tokens)
    if exact_verify_tokens(tokens)["cos_12_up"] != decimal(ceiling):
        raise ArithmeticError("The two verification paths disagree")
    data = "".join(",".join(row) + "\n" for row in tokens).encode("utf-8")
    if len(data) > MAX_FILE_BYTES:
        raise ValueError("Output is larger than 8 MiB")
    with path.open("xb") as stream:
        stream.write(data)
    n = len(tokens)
    return dict(
        points=n,
        dimension=len(tokens[0]),
        pairs=n * (n - 1) // 2,
        cos_12_up=decimal(ceiling),
        sha256=hashlib.sha256(data).hexdigest(),
    )


@lru_cache(maxsize=None)
def native_solver(name):
    """Load each solver separately. They use different template specializations."""
    stem = {"pressure": "pressure", "dual": "multipliers", "inertia": "inertia"}[name]
    lib = LIBRARY_DIR / (stem + (".dll" if os.name == "nt" else ".so"))
    if not lib.exists():
        raise FileNotFoundError(f"Build the CPU solvers first (missing {lib.name}). See README.md.")
    routine = getattr(ct.CDLL(str(lib)), name)
    routine.argtypes = [
        ct.c_void_p,
        ct.c_int,
        ct.c_int,
        ct.c_double,
        ct.c_int,
        ct.c_void_p,
        ct.c_void_p,
    ]
    if name != "inertia":
        routine.argtypes += [ct.c_void_p]
    routine.restype = ct.c_double
    return routine


def schedule(mode):
    """Pressure and iteration limit at each stage, coarse to fine."""
    if mode == "repeat":
        return [(p, 440) for p in np.geomspace(2e-7, 1e-14, 11)]
    if mode == "tight":
        return [(p, 525 if p > 2e-11 else 245) for p in np.geomspace(1.6e-10, 3e-16, 9)]
    if mode == "dual":
        return [
            (7e-8, 970),
            (9e-9, 940),
            (9e-10, 740),
            (6e-11, 670),
            (3e-12, 580),
            (2e-13, 480),
            (6e-15, 340),
            (4e-16, 240),
        ]
    if mode == "braid":
        return [
            (1.2e-6, 5200),
            (2.7e-7, 7950),
            (5.0e-8, 7300),
            (7.5e-9, 5000),
            (1.4e-9, 3750),
            (2.5e-10, 3550),
            (1.5e-11, 2400),
            (6.0e-13, 1900),
            (3.0e-14, 1290),
            (7.0e-16, 860),
            (4.0e-17, 320),
        ]
    if mode == "spiral":
        return [
            (3.2e-5, 3610),
            (4.5e-6, 6710),
            (7.5e-7, 7100),
            (1.1e-7, 6000),
            (2.0e-8, 4010),
            (2.4e-9, 2780),
            (2.0e-10, 2250),
            (1.1e-11, 1700),
            (6.0e-13, 1250),
            (1.0e-14, 860),
            (8.0e-16, 560),
            (5.0e-17, 280),
        ]
    if mode == "clamp":
        return [
            (2.0e-8, 5660),
            (1.6e-9, 6000),
            (1.5e-10, 8990),
            (1.3e-11, 5100),
            (1.6e-12, 3900),
            (2.0e-13, 2130),
            (7.0e-15, 1200),
            (1.0e-16, 850),
            (2.0e-17, 240),
        ]
    if mode == "summit":
        return [
            (3.1e-4, 3550),
            (8.4e-5, 7200),
            (1.4e-5, 10300),
            (1.6e-6, 12500),
            (2.0e-7, 8900),
            (3.3e-8, 7610),
            (4.7e-9, 5380),
            (3.1e-10, 4100),
            (1.9e-11, 3100),
            (6.0e-13, 1650),
            (7.0e-15, 870),
            (2.0e-16, 470),
        ]
    if mode == "ridge":
        return [
            (1.2e-4, 2650),
            (2.4e-5, 5400),
            (3.0e-6, 6950),
            (3.6e-7, 6700),
            (4.2e-8, 4950),
            (4.0e-9, 3600),
            (3.0e-10, 2200),
            (1.5e-11, 1800),
            (4.0e-13, 1100),
            (6.0e-15, 770),
            (1.0e-16, 360),
        ]
    raise ValueError(f"Unknown schedule {mode}")


def trial(x, mode):
    """One deterministic minimization, always on a private contiguous buffer."""
    y = np.ascontiguousarray(normalize(x), dtype=np.float64)
    n, d = y.shape
    mu = max_cosine(y)
    if not (3 <= d <= 32 and 2 * d < n <= 1024 and 0 < mu < 1):
        raise ValueError("Invalid code shape or initial cosine")
    levels = schedule(mode)
    trace = np.empty(len(levels), np.float64)
    params = (y.ctypes.data, n, d, math.ceil(mu * SCALE) / SCALE, len(levels))
    if params[3] >= 1:
        raise ValueError("Two directions coincide to the working precision")
    if mode in CHECKS:
        pressures = np.array([p for p, _ in levels], np.float64)
        limits = np.array([steps for _, steps in levels], np.int32)
        fn = native_solver("dual" if mode == "dual" else "pressure")
        score = fn(*params, pressures.ctypes.data, limits.ctypes.data, trace.ctypes.data)
    else:
        # Negative memory parameter selects the sparse L-BFGS path.
        options = np.array([(p, it, -5, 0, 0) for p, it in levels], np.float64)
        score = native_solver("inertia")(*params, options.ctypes.data, trace.ctypes.data)
    if not math.isfinite(score) or abs(max_cosine(y) - score) > 1e-12:
        raise ArithmeticError("Sparse and dense scores disagree")
    return normalize(y)


def polish(tokens, *, workers=1, thorough=False, max_rounds=None):
    """A strict gain invalidates all previous checks. Re-read rounded points."""
    best = bound(tokens)
    rounds = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while max_rounds is None or rounds < max_rounds:
            x = normalize([[float(v.replace("*^", "e")) for v in row] for row in tokens])
            modes = CHECKS
            if thorough:
                if rounds == 0:
                    modes += BROAD
                elif rounds == 1 or rounds % 8 == 6:
                    modes += ("summit", "spiral", "ridge")
            outputs = list(pool.map(lambda mode: trial(x, mode), modes))
            rounds += 1
            winner = None
            for points in sorted(outputs, key=max_cosine):
                if max_cosine(points) * SCALE > best - 0.98:
                    continue
                candidate = array_to_tokens(points)
                value = bound(candidate)
                if value < best:
                    winner, best = candidate, value
            if winner is None:
                return tokens, rounds, True
            tokens = winner
    return tokens, rounds, False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--thorough", action="store_true", help="Include broader continuation schedules"
    )
    parser.add_argument("--max-rounds", type=int, help="Stop early even if still improving")
    a = parser.parse_args()
    if not 1 <= a.workers <= 7 or (a.max_rounds is not None and a.max_rounds < 1):
        parser.error("Use 1–7 workers and a positive round limit")
    if a.output.exists():
        parser.error("Choose a new output filename")
    original, _ = load_code(a.source)
    result, rounds, stable = polish(
        original, workers=a.workers, thorough=a.thorough, max_rounds=a.max_rounds
    )
    record = write_code(a.output, result)
    record.update(
        initial=decimal(bound(original)),
        rounds=rounds,
        checks_passed=stable,
        parent_sha256=hashlib.sha256(a.source.read_bytes()).hexdigest(),
    )
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
