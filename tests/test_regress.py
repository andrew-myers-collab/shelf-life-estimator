import math
import random
import unittest

from shelflife.estimate import estimate_attribute
from shelflife.pool import poolability
from shelflife.regress import fit_common_slope, fit_full, fit_line, fit_pooled

XS = [0.0, 1.0, 2.0, 3.0]
YS = [1.0, 3.0, 2.0, 5.0]


def noisy_groups(seed=1, k=3, slope=-0.15):
    rng = random.Random(seed)
    t = [0, 3, 6, 9, 12, 18, 24]
    return {f"B{i}": ([float(x) for x in t], [100 + slope * x + rng.gauss(0, 0.3) for x in t])
            for i in range(k)}


class TestRegress(unittest.TestCase):
    def test_exact_line_zero_s(self):
        f = fit_line([0, 3, 6, 9], [100 - 0.2 * x for x in (0, 3, 6, 9)])
        self.assertAlmostEqual(f["s"], 0.0, places=7)
        self.assertAlmostEqual(f["slope"], -0.2, places=10)

    def test_slope_intercept_hand(self):
        f = fit_line(XS, YS)
        self.assertAlmostEqual(f["slope"], 1.1, places=12)
        self.assertAlmostEqual(f["intercept"], 1.1, places=12)

    def test_sxx(self):
        self.assertAlmostEqual(fit_line(XS, YS)["sxx"], 5.0, places=12)

    def test_standard_errors(self):
        f = fit_line(XS, YS)
        s = math.sqrt(2.7 / 2)
        self.assertAlmostEqual(f["sse"], 2.7, places=12)
        self.assertAlmostEqual(f["s"], s, places=12)
        self.assertAlmostEqual(f["se_slope"], s / math.sqrt(5.0), places=12)
        self.assertAlmostEqual(f["se_intercept"], s * math.sqrt(0.25 + 2.25 / 5.0), places=12)

    def test_common_slope_hand(self):
        c = fit_common_slope({"A": ([0, 1, 2], [0, 1, 2]), "B": ([0, 1, 2], [5, 7, 9])})
        self.assertAlmostEqual(c["slope"], 1.5, places=12)
        self.assertAlmostEqual(c["intercepts"]["A"], -0.5, places=12)
        self.assertAlmostEqual(c["intercepts"]["B"], 5.5, places=12)
        self.assertAlmostEqual(c["sxx"], 4.0, places=12)

    def test_sse_order(self):
        for seed in range(5):
            g = noisy_groups(seed)
            full, cs, p = fit_full(g), fit_common_slope(g), fit_pooled(g)
            self.assertLessEqual(full["sse"], cs["sse"] + 1e-12)
            self.assertLessEqual(cs["sse"], p["sse"] + 1e-12)

    def test_df_values(self):
        g = {b: ([0, 3, 6, 9], [1, 2, 4, 3]) for b in ("A", "B", "C")}
        self.assertEqual(fit_full(g)["df"], 12 - 6)
        self.assertEqual(fit_common_slope(g)["df"], 12 - 3 - 1)
        self.assertEqual(fit_pooled(g)["df"], 12 - 2)

    def test_single_batch_path(self):
        g = noisy_groups(3, k=1)
        self.assertEqual(poolability(g)["model"], "single")
        r = estimate_attribute("X", g, {"lower": 95.0, "trend": "decrease"})
        self.assertEqual(r["model"], "single")
        self.assertEqual(r["df"], 5)
        self.assertIsNone(r["p_slope"])


if __name__ == "__main__":
    unittest.main()
