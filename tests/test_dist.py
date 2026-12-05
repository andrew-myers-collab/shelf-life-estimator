import math
import unittest

from shelflife.dist import betainc, f_sf, t_cdf, t_ppf


class TestDist(unittest.TestCase):
    def test_t_quantile_df1(self):
        self.assertAlmostEqual(t_ppf(0.95, 1), 6.314, delta=1e-3)

    def test_t_quantile_df4(self):
        self.assertAlmostEqual(t_ppf(0.95, 4), 2.132, delta=1e-3)

    def test_t_quantile_df10(self):
        self.assertAlmostEqual(t_ppf(0.95, 10), 1.812, delta=1e-3)

    def test_t_quantile_df30(self):
        self.assertAlmostEqual(t_ppf(0.95, 30), 1.697, delta=1e-3)

    def test_t_cdf_at_zero(self):
        for df in (1, 2.5, 7, 100):
            self.assertAlmostEqual(t_cdf(0.0, df), 0.5, places=12)

    def test_f_tail_equal_df_at_one(self):
        for d in (1, 3, 10, 40):
            self.assertAlmostEqual(f_sf(1.0, d, d), 0.5, places=10)

    def test_f_tail_against_integration(self):
        d1, d2, f = 3.0, 10.0, 2.5
        lnb = math.lgamma(d1 / 2) + math.lgamma(d2 / 2) - math.lgamma((d1 + d2) / 2)

        def pdf(x):
            if x == 0:
                return 0.0
            return math.exp(0.5 * (d1 * math.log(d1 * x) + d2 * math.log(d2)
                                   - (d1 + d2) * math.log(d1 * x + d2)) - math.log(x) - lnb)

        n = 20000  # Simpson rule on [0, f]
        h = f / n
        total = pdf(0) + pdf(f) + sum((4 if i % 2 else 2) * pdf(i * h) for i in range(1, n))
        self.assertAlmostEqual(f_sf(f, d1, d2), 1.0 - total * h / 3, delta=1e-6)

    def test_beta_symmetry(self):
        for a, b, x in ((2.0, 3.0, 0.3), (0.5, 7.0, 0.9), (10.0, 1.5, 0.05)):
            self.assertAlmostEqual(betainc(a, b, x), 1.0 - betainc(b, a, 1.0 - x), places=12)

    def test_extreme_df(self):
        self.assertAlmostEqual(t_ppf(0.95, 1e6), 1.6449, delta=1e-3)
        self.assertAlmostEqual(t_ppf(0.999, 1), 318.309, delta=1e-2)
        self.assertLess(f_sf(1000.0, 1, 1000), 1e-12)

    def test_bad_arguments_raise(self):
        with self.assertRaises(ValueError):
            t_ppf(1.0, 5)
        with self.assertRaises(ValueError):
            t_ppf(0.95, 0)
        with self.assertRaises(ValueError):
            f_sf(1.0, -1, 3)
        with self.assertRaises(ValueError):
            betainc(1.0, 1.0, 1.5)


if __name__ == "__main__":
    unittest.main()
