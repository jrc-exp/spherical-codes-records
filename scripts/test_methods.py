"""Offline regression tests for candidate generation and refinement."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from generate_codes import punctures
from polish_codes import CHECKS, bound, load_code, normalize, polish, write_code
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
