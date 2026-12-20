"""Generate a spherical code by deleting points from a parent or by random starts."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from polish_codes import load_code, max_cosine, normalize, trial, write_code
from verify import array_to_tokens


def contact_order(x, deletions, rng):
    """Greedily cover heavily weighted near-contacts, updating after each cut."""
    gaps = x @ x.T
    np.fill_diagonal(gaps, -2.0)
    gaps -= gaps.max()
    weights = np.exp(np.maximum(gaps / 2e-8, -80))
    weights += 0.1 * np.exp(np.maximum(gaps / 6e-6, -80))
    np.fill_diagonal(weights, 0.0)
    mass = weights.sum(axis=1)
    remaining = mass + rng.uniform(0, 1e-5, len(x))
    indices = []
    for _ in range(deletions):
        i = int(remaining.argmax())
        indices.append(i)
        remaining -= weights[i]
        remaining[i] = -np.inf
    return indices, mass


def punctures(parent, n, starts, seed):
    """Return distinct subsets and the removed zero-based row indices."""
    x = normalize(parent)
    m, d = x.shape
    if not (3 <= d <= 32 and 2 * d < n < m <= 1024):
        raise ValueError("Expected 2D < N < number of parent points <= 1024")
    rng = np.random.default_rng([d, n, m, seed])
    order, mass = contact_order(x, m - n, rng)
    seen = set()
    for i in range(starts):
        if i == 0:
            indices = order
            method = "contacts"
        else:
            axis = x[rng.integers(m)] if i == 1 else normalize(rng.normal(size=d))
            projection = x @ axis
            if i == 1:
                scores = projection
                method = "cap"
            elif i % 3 == 2:
                scores = np.abs(projection)
                method = "both_poles"
            elif i % 3 == 0:
                scores = -np.abs(projection)
                method = "band"
            else:
                scores = np.sqrt(mass + 1) * rng.random(m)
                method = "random_contacts"
            indices = np.argpartition(scores, n)[n:]
        removed = tuple(sorted(map(int, indices)))
        if removed in seen:
            continue
        seen.add(removed)
        yield np.delete(x, removed, axis=0), method, removed


def relax(codes, backend):
    """Keep the untreated geometry as a control even when search moves uphill."""
    if backend == "cpu":
        result = [trial(x, "summit") for x in codes]
    elif backend == "cuda":
        from cuda_search import search

        result = search(codes)
    elif backend == "opencl":
        from opencl_search import search

        result = search(codes)
    else:
        raise ValueError(f"Unknown backend {backend}")
    if len(result) != len(codes):
        raise ArithmeticError("Incomplete search result")
    return [min((x, y), key=max_cosine) for x, y in zip(codes, result)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--parent", type=Path, help="Larger CSV code in the same dimension")
    source.add_argument("--dimension", type=int, help="Use independent random starts")
    parser.add_argument("--points", required=True, type=int)
    parser.add_argument("--starts", type=int, default=6, help="Maximum number of starts")
    parser.add_argument("--backend", choices=["cpu", "cuda", "opencl"], default="cpu")
    parser.add_argument("--seed", type=int, default=20261220)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output filename")
    if not 1 <= args.starts <= 128 or args.seed < 0:
        parser.error("Use 1–128 starts and a nonnegative seed")
    n = args.points
    if args.parent:
        _, parent = load_code(args.parent)
        options = list(punctures(parent, n, args.starts, args.seed))
        origin = hashlib.sha256(args.parent.read_bytes()).hexdigest()
    else:
        d = args.dimension
        if not (3 <= d <= 32 and 2 * d < n <= 1024):
            parser.error("Expected 3 <= D <= 32 and 2D < N <= 1024")
        rng = np.random.default_rng(args.seed)
        options = [(normalize(rng.normal(size=(n, d))), "random", ()) for _ in range(args.starts)]
        origin = None
    codes = relax([x for x, _, _ in options], args.backend)
    best = min(range(len(codes)), key=lambda i: max_cosine(codes[i]))
    _, method, removed = options[best]
    details = write_code(args.output, array_to_tokens(codes[best]))
    details.update(
        backend=args.backend,
        seed=args.seed,
        starts=len(codes),
        best_start=best,
        method=method,
        removed=removed,
        parent_sha256=origin,
    )
    print(json.dumps(details, indent=2))


if __name__ == "__main__":
    main()
