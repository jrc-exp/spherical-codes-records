"""Offline regression tests for candidate generation and refinement."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from generate_codes import punctures
from polish_codes import CHECKS, bound, load_code, normalize, polish, write_code
from symplectic_frames import assign, construct, demo_layout, design_and_frames, symplectic_labels
from verify import array_to_tokens


def seven(y="0.8"):
    """The six axis directions and one point in the first quadrant."""
    rows = np.vstack((np.eye(3, dtype=int), -np.eye(3, dtype=int)))
    return rows.astype(str).tolist() + [["0.6", y, "0"]]


class MethodTests(unittest.TestCase):
    def test_exact_decimal_boundary(self):
        self.assertEqual(bound(seven()), 800_000_000_000)
        self.assertEqual(bound(seven("0.80000000000000001")), 800_000_000_001)

    def test_distinct_subsets(self):
        x = normalize(np.random.default_rng(18).normal(size=(24, 5)))
        variants = list(punctures(x, 20, 12, 7))
        removed = [v[2] for v in variants]
        self.assertGreater(len(removed), 1)
        self.assertEqual(len(set(removed)), len(removed))
        self.assertEqual(removed, [v[2] for v in punctures(x, 20, 12, 7)])
        for points, _, indices in variants:
            self.assertEqual(points.shape, (20, 5))
            np.testing.assert_allclose(points, np.delete(x, indices, axis=0))

    def test_frame_pairing(self):
        core, frames, graph = design_and_frames()
        self.assertEqual(core.shape, (512, 16))
        self.assertEqual(frames.shape, (63, 32, 16))
        self.assertTrue(np.all(graph.sum(1) == 32))
        ids, form = symplectic_labels(graph)
        np.testing.assert_array_equal(form[np.ix_(ids, ids)], graph)
        # Seven pairwise unbiased frames fit. Eight would require a binary
        # Gram matrix of rank eight in a six-dimensional symplectic space.
        adjacent = np.ones((8, 8), dtype=bool) ^ np.eye(8, dtype=bool)
        seven_ids = assign(adjacent[:7, :7], form)
        np.testing.assert_array_equal(form[np.ix_(seven_ids, seven_ids)], adjacent[:7, :7])
        self.assertIsNone(assign(adjacent, form))

    def test_frame_lift(self):
        points, labels = construct(demo_layout(), 0.333333333334)
        self.assertEqual(len(set(labels)), 12)
        self.assertEqual(points.shape, (512 + 12 * 32, 19))
        self.assertEqual(bound(array_to_tokens(points)), 333_333_333_334)

    def test_csv_round_trip(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / "points.csv"
            self.assertEqual(write_code(p, seven())["pairs"], 21)
            self.assertEqual(load_code(p)[0], seven())
            with self.assertRaises(FileExistsError):
                write_code(p, seven())
            with p.open("a") as f:
                f.write("unexpected line\n")
            with self.assertRaises(ValueError):
                load_code(p)

    def test_strict_improvement_restarts_every_check(self):
        calls = []

        def improve(x, mode):
            calls.append(mode)
            x = x.copy()
            x[-1] = normalize([1, 1, 1])
            return x

        with patch("polish_codes.trial", improve):
            _, rounds, stable = polish(seven(), max_rounds=1)
            self.assertEqual((rounds, stable), (1, False))
            calls.clear()
            tokens, rounds, stable = polish(seven())
        self.assertEqual((rounds, stable), (2, True))
        self.assertEqual(calls, list(CHECKS) * 2)
        self.assertEqual(bound(tokens), 577_350_269_190)

    def test_native_solvers_on_icosahedron(self):
        phi = (1 + np.sqrt(5)) / 2
        x = [np.roll([0, a, b * phi], k) for a in (-1, 1) for b in (-1, 1) for k in range(3)]
        tokens = array_to_tokens(np.array(x))
        result, rounds, stable = polish(tokens, workers=3, thorough=True, max_rounds=2)
        self.assertEqual((rounds, stable), (1, True))
        self.assertEqual(bound(result), 447_213_595_500)


if __name__ == "__main__":
    unittest.main()
