import os
import tempfile
import unittest

from shelflife.data import groups_for, load_study
from shelflife.pool import poolability
from tools import gen_samples

T = [0.0, 3.0, 6.0, 9.0, 12.0, 18.0, 24.0]
NOISE = [0.1, -0.2, 0.15, 0.0, -0.1, 0.2, -0.15]


def make(params):
    """params: list of (intercept, slope); all batches share one noise pattern."""
    return {f"B{i}": (T, [a + b * t + e for t, e in zip(T, NOISE)])
            for i, (a, b) in enumerate(params)}


class TestPool(unittest.TestCase):
    def test_pooled(self):
        r = poolability(make([(100, -0.15)] * 3))
        self.assertEqual(r["model"], "pooled")

    def test_common_slope(self):
        r = poolability(make([(100, -0.15), (101, -0.15), (102, -0.15)]))
        self.assertEqual(r["model"], "common-slope")
        self.assertLess(r["p_intercept"], 0.25)

    def test_separate(self):
        r = poolability(make([(100, -0.15), (100, -0.15), (100, -0.30)]))
        self.assertEqual(r["model"], "separate")
        self.assertIsNone(r["p_intercept"])

    def test_one_batch(self):
        r = poolability(make([(100, -0.15)]))
        self.assertEqual(r["model"], "single")
        self.assertIsNone(r["p_slope"])

    def test_alpha_changes_choice(self):
        # Sample PH has 0.05 < p_slope < 0.25.
        with tempfile.TemporaryDirectory() as d:
            gen_samples.main(d)
            g = groups_for(load_study(os.path.join(d, "study.csv")), "PH")
        r25, r05 = poolability(g, 0.25), poolability(g, 0.05)
        self.assertTrue(0.05 < r25["p_slope"] < 0.25)
        self.assertEqual(r25["model"], "separate")
        self.assertNotEqual(r05["model"], "separate")

    def test_p_values_in_range(self):
        cases = [[(100, -0.15)] * 3, [(100, -0.15), (101, -0.15), (102, -0.15)],
                 [(100, -0.1), (100, -0.12), (99, -0.11)]]
        for params in cases:
            r = poolability(make(params))
            for p in (r["p_slope"], r["p_intercept"]):
                if p is not None:
                    self.assertGreaterEqual(p, 0.0)
                    self.assertLessEqual(p, 1.0)


if __name__ == "__main__":
    unittest.main()
