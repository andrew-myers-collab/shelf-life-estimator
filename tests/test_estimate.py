import math
import unittest

from shelflife.estimate import bound, crossing, estimate_attribute

T = [0.0, 3.0, 6.0, 9.0, 12.0]
NOISE = [0.1, -0.2, 0.15, 0.0, -0.1]
LOWER = {"lower": 95.0, "trend": "decrease"}
UPPER = {"upper": 0.5, "trend": "increase"}


def exact(a, b, times=T):
    return (list(times), [a + b * t for t in times])


def noisy(a, b, scale=1.0):
    return (list(T), [a + b * t + scale * e for t, e in zip(T, NOISE)])


def codes(r):
    return [f["code"] for f in r["findings"]]


LINE = {"a": 100.0, "b": -0.2, "s": 0.5, "n": 10, "xbar": 6.0, "sxx": 200.0, "t": 1.8}


class TestEstimate(unittest.TestCase):
    def test_lower_bound(self):
        se = 0.5 * math.sqrt(0.1 + (20 - 6) ** 2 / 200)
        self.assertAlmostEqual(bound(LINE, 20, "lower"), 100 - 4 - 1.8 * se, places=12)

    def test_upper_bound(self):
        se = 0.5 * math.sqrt(0.1 + (0 - 6) ** 2 / 200)
        self.assertAlmostEqual(bound(LINE, 0, "upper"), 100 + 1.8 * se, places=12)

    def test_crossing_bisection(self):
        line = dict(LINE, b=-0.3, s=0.0)
        status, x = crossing(line, "lower", 95.0, 60.0)
        self.assertEqual(status, "cross")
        self.assertAlmostEqual(x, 5 / 0.3, delta=1e-4)

    def test_floor_whole_months(self):
        r = estimate_attribute("A", {"B1": exact(100, -0.3)}, LOWER)
        self.assertAlmostEqual(r["crossing_months"], 16.6667, delta=1e-3)
        self.assertEqual(r["shelf_life_months"], 16)
        self.assertFalse(r["capped"])

    def test_minimum_over_batches(self):
        g = {"B1": noisy(0.05, 0.012, 0.01), "B2": noisy(0.10, 0.012, 0.01),
             "B3": noisy(0.15, 0.012, 0.01)}
        r = estimate_attribute("I", g, UPPER, max_months=60)
        self.assertEqual(r["model"], "common-slope")
        self.assertEqual(r["limiting_batch"], "B3")
        self.assertLess(r["crossing_months"], (0.5 - 0.15) / 0.012)

    def test_cap_and_sle010(self):
        r = estimate_attribute("A", {"B1": exact(100, -0.3)}, LOWER, max_months=10)
        self.assertEqual(r["shelf_life_months"], 10)
        self.assertTrue(r["capped"])
        self.assertIn("SLE010", codes(r))

    def test_sle020_outside_at_time_zero(self):
        r = estimate_attribute("A", {"B1": noisy(94.5, -0.1)}, LOWER)
        self.assertIn("SLE020", codes(r))
        self.assertIn("SLE003", codes(r))
        self.assertIsNone(r["shelf_life_months"])

    def test_sle021_no_crossing_no_cap(self):
        r = estimate_attribute("P", {"B1": exact(6.8, 0.0)},
                               {"lower": 6.0, "upper": 7.5, "trend": "either"}, no_cap=True)
        self.assertIn("SLE021", codes(r))
        self.assertIsNone(r["shelf_life_months"])
        self.assertEqual(r["bound_side"], "both")

    def test_either_uses_earlier_side(self):
        spec = {"lower": 95.0, "upper": 105.0, "trend": "either"}
        r = estimate_attribute("A", {"B1": exact(100, 0.5)}, spec, no_cap=True)
        self.assertEqual(r["bound_side"], "upper")
        self.assertAlmostEqual(r["crossing_months"], 10.0, delta=1e-3)

    def test_sle001_short_batch_named(self):
        g = {"B1": noisy(100, -0.15), "B2": noisy(101, -0.15),
             "B3": exact(100, -0.15, [0.0, 3.0])}
        r = estimate_attribute("A", g, LOWER)
        msgs = [f["message"] for f in r["findings"] if f["code"] == "SLE001"]
        self.assertEqual(len(msgs), 1)
        self.assertIn("B3", msgs[0])
        self.assertEqual(r["model"], "common-slope")
        self.assertNotIn("B3", r["batches"])
        self.assertIn("skipped", msgs[0])

    def test_sle002_slope_against_trend(self):
        r = estimate_attribute("A", {"B1": noisy(100, 0.1)}, LOWER, max_months=24)
        self.assertIn("SLE002", codes(r))


if __name__ == "__main__":
    unittest.main()
