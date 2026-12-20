"""Build spherical-code seeds by assigning signed bases to layers.

The supports below come from the 512-point Ericson–Zinoviev configuration
archived in Henry Cohn's Table of spherical codes. Bit j marks coordinate j.
The demo uses an icosahedron for the extra coordinates. A layout CSV may
instead supply one (a, b_1, ..., b_k) row for the core followed by one per
full frame. Each row is normalized before lifting u to (a*u, b).
"""

import argparse
import json
from decimal import Decimal, InvalidOperation
from itertools import product
from pathlib import Path

import numpy as np

from polish_codes import SCALE, normalize, write_code
from verify import array_to_tokens, exact_verify_tokens

SUPPORTS = (
    3342,
    4547,
    6706,
    10064,
    11425,
    12396,
    16820,
    19013,
    22152,
    24603,
    33577,
    35032,
    37909,
    41606,
    50274,
    63744,
)


def design_and_frames():
    """Return the core and all frames, with integer coordinates scaled by sqrt(6) and 4."""
    bit = np.arange(16)
    active = (np.array(SUPPORTS)[:, None] >> bit) & 1
    if not np.array_equal(active @ active.T, 2 + 4 * np.eye(16)):
        raise ArithmeticError("Invalid design")
    signs = np.array([s for s in product((-1, 1), repeat=6) if np.prod(s) == 1])
    core = np.zeros((16, 32, 16), dtype=np.int16)
    for block, support in zip(core, active):
        block[:, support.astype(bool)] = signs
    core = core.reshape(-1, 16)

    # Axes, flat signs of odd parity on every block, and signed four-subsets
    # meeting each block in at most two positions. All lengths are 4.
    words = np.arange(1 << 16)
    weight = np.fromiter(map(int.bit_count, range(1 << 16)), dtype=np.uint8)
    odd = words
    four = words[weight == 4]
    for mask in SUPPORTS:
        odd = odd[weight[odd & mask] % 2 == 1]
        four = four[weight[four & mask] <= 2]
    flat = 1 - 2 * ((odd[:, None] >> bit) & 1)
    sparse = np.zeros((len(four), 16, 16), dtype=np.int16)
    for block, mask in zip(sparse, four):
        block[:, ((mask >> bit) & 1).astype(bool)] = list(product((-2, 2), repeat=4))
    axes = 4 * np.eye(16, dtype=np.int16)
    x = np.vstack([axes, -axes, flat, sparse.reshape(-1, 16)]).astype(np.int16)
    if x.shape != (2016, 16) or np.max(np.abs(core @ x.T)) != 4:
        raise ArithmeticError("Unexpected supplemental directions")

    # Members of one frame have the same set of absolute 1/4 products.
    gram = x @ x.T
    keys = np.packbits(np.abs(gram) == 4, axis=1)
    _, ids, counts = np.unique(keys, axis=0, return_inverse=True, return_counts=True)
    if len(counts) != 63 or np.any(counts != 32):
        raise ArithmeticError("Expected 63 signed bases")
    order = np.argsort(ids.ravel(), kind="stable")
    frames = x[order].reshape(63, 32, 16)
    within = frames @ frames.transpose(0, 2, 1)
    if not (
        np.all((within == 16).sum(2) == 1)
        and np.all((within == -16).sum(2) == 1)
        and np.all((within == 0).sum(2) == 30)
    ):
        raise ArithmeticError("Invalid signed basis")
    peaks = gram[np.ix_(order, order)].reshape(63, 32, 63, 32).max(axis=(1, 3))
    if set(peaks[np.triu_indices(63, 1)]) != {4, 8}:
        raise ArithmeticError("Unexpected cross products")
    return core, frames, (peaks == 4).astype(np.uint8)


def symplectic_labels(graph):
    """Recover six independent binary columns and verify the alternating form."""
    reduced = graph.copy()
    columns = []
    for row in reduced:
        if row.any():
            i = int(row.argmax())
            columns.append(i)
            reduced ^= np.outer(reduced[:, i], row)
    if len(columns) != 6:
        raise ArithmeticError("Expected binary rank six")
    labels = graph[:, columns] @ (1 << np.arange(6))
    if not np.array_equal(np.sort(labels), np.arange(1, 64)):
        raise ArithmeticError("Frame labels must exhaust the nonzero six-bit words")
    pairing = np.zeros((64, 64), dtype=np.uint8)
    pairing[np.ix_(labels, labels)] = graph
    ids = np.arange(64)
    # Bilinearity in one argument plus symmetry gives bilinearity in both.
    if (
        not np.array_equal(pairing, pairing.T)
        or pairing.diagonal().any()
        or not np.array_equal(
            pairing[:, None] ^ pairing[None, :], pairing[ids[:, None] ^ ids[None, :]]
        )
    ):
        raise ArithmeticError("Invalid symplectic form")
    return labels, pairing


def assign(required, pairing, budget=100_000):
    """Search for distinct nonzero labels with pairing 1 on every required edge."""
    n = len(required)
    chosen = {}
    visits = 0

    def visit(span):
        nonlocal visits
        if len(chosen) == n:
            return [chosen[i] for i in range(n)]
        visits += 1
        if visits > budget:
            raise RuntimeError("Search budget reached before resolving this layout")
        used = set(chosen.values())
        available = set(range(1, 64)) - used
        options = []
        for i in range(n):
            if i in chosen:
                continue
            domain = available.copy()
            for j, label in chosen.items():
                if required[i, j]:
                    domain.intersection_update(np.flatnonzero(pairing[label]).tolist())
            if not domain:
                return None
            options.append((len(domain), -int(required[i].sum()), i, domain))
        _, _, i, domain = min(options)
        seen = set()
        for v in sorted(domain):
            # Outside the span, two words with the same pairings against
            # assigned labels are equivalent by Witt's extension lemma.
            if v not in span:
                signature = tuple(pairing[v, u] for u in chosen.values())
                if signature in seen:
                    continue
                seen.add(signature)
            chosen[i] = v
            result = visit(span | {u ^ v for u in span})
            if result is not None:
                return result
            del chosen[i]
        return None

    return visit({0})


def demo_layout():
    phi = (1 + np.sqrt(5)) / 2
    axes = [np.roll([0, a, b * phi], k) for a in (-1, 1) for b in (-1, 1) for k in range(3)]
    return np.vstack(([1, 0, 0, 0], np.column_stack((np.full(12, np.sqrt(2)), normalize(axes)))))


def construct(layout, ceiling):
    rows = np.asarray(layout, dtype=np.float64)
    if rows.ndim != 2 or not (2 <= len(rows) <= 17 and 2 <= rows.shape[1] <= 17):
        raise ValueError("Use one core, 1–16 signed frames, and 1–16 extra coordinates")
    rows = normalize(rows)
    if np.any(rows[:, 0] <= 0) or not 0 < ceiling < 1:
        raise ValueError("Use positive horizontal scales and a ceiling strictly between 0 and 1")
    core, frames, graph = design_and_frames()
    ids, pairing = symplectic_labels(graph)
    a, b = rows[1:, 0], rows[1:, 1:]
    # These inequalities choose labels in floating point. The command checks
    # the assembled decimal code independently before writing it.
    vertical = b @ b.T
    scale = np.outer(a, a)
    required = vertical + scale / 2 > ceiling
    np.fill_diagonal(required, False)
    if np.any(np.triu(vertical + scale / 4 > ceiling, 1)):
        raise ValueError("Two layers are too close even with unbiased frames")
    selected = assign(required, pairing)
    if selected is None:
        raise ValueError("No compatible assignment for this layout")
    lookup = {int(label): frame for label, frame in zip(ids, frames)}
    groups = [core / np.sqrt(6), *(lookup[i] / 4 for i in selected)]
    points = np.vstack(
        [
            np.column_stack((row[0] * group, np.tile(row[1:], (len(group), 1))))
            for row, group in zip(rows, groups)
        ]
    )
    return points, selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--layout", type=Path, help="Layer coordinates in CSV format")
    parser.add_argument("--ceiling", default="0.333333333334", help="Maximum allowed cosine")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output filename")
    try:
        limit = Decimal(args.ceiling)
    except InvalidOperation:
        parser.error("Supply a decimal ceiling")
    if not limit.is_finite() or not 0 < limit < 1 or limit * SCALE != int(limit * SCALE):
        parser.error("Supply a positive ceiling below one with at most 12 decimal places")
    layout = np.loadtxt(args.layout, delimiter=",", ndmin=2) if args.layout else demo_layout()
    try:
        points, selected = construct(layout, float(limit))
    except ValueError as error:
        parser.error(str(error))
    tokens = array_to_tokens(points)
    if Decimal(exact_verify_tokens(tokens)["cos_12_up"]) > limit:
        parser.error("The expanded code exceeds the ceiling")
    result = write_code(args.output, tokens)
    print(json.dumps(dict(result, labels=selected), indent=2))


if __name__ == "__main__":
    main()
