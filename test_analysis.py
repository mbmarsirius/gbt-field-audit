"""Checks against paper values and decision-rule boundaries."""
import unittest

import analyze


class GreenBank(unittest.TestCase):
    def test_population(self):
        c = analyze.census(analyze.load("census"))
        self.assertEqual((c["scans"], c["matched"], c["separated"]), (13166, 12127, 63))
        self.assertEqual(c["groups"]["negative"], dict(total=3037, offset=2242))
        self.assertEqual(c["groups"]["nonnegative"], dict(total=10129, offset=3))
        self.assertAlmostEqual(c["difference_percentage_points"], 73.79, places=2)
        lo, hi = c["leave_one_session_out_range"]
        self.assertAlmostEqual(lo, 73.55, places=2)
        self.assertAlmostEqual(hi, 74.68, places=2)

    def test_transfer(self):
        rows = analyze.load("products")
        self.assertEqual(len({r["fine_id"] for r in rows}), 192)
        p = analyze.products(rows)
        self.assertEqual(p["negative"]["within_1_mas"], 72)
        self.assertEqual(p["positive"]["within_1_mas"], 120)
        self.assertLess(p["negative"]["max_abs_mas"], 0.914)
        self.assertLess(p["positive"]["max_abs_mas"], 0.939)
        self.assertAlmostEqual(p["negative"]["median_abs_hz_per_GHz"], 320.7, places=1)

    def test_boundaries(self):
        r = dict(kept_fraction=.8, channels=120, spikes=10, similarity=.89,
                 r_H=.8, r_S=.5, thirds=2, stable="1", lag=-3)
        self.assertEqual(analyze.classify(r), "H")
        self.assertEqual(analyze.classify(dict(r, r_H=.9, r_S=.8)), "H")
        self.assertEqual(analyze.classify(dict(r, r_H=.5, r_S=.8)), "S")
        for field in [dict(lag=4), dict(thirds=1), dict(similarity=.9),
                      dict(stable="0"), dict(r_H=.79), dict(r_S=.75)]:
            self.assertEqual(analyze.classify(dict(r, **field)), "inconclusive")
        for field in [dict(spikes=11), dict(kept_fraction=.79), dict(channels=119)]:
            self.assertEqual(analyze.classify(dict(r, **field)), "excluded")

    def test_samples(self):
        rows = analyze.load("spectra")
        for key in ("medium_id", "fine_id"):
            self.assertEqual(len({r[key] for r in rows}), len(rows))
        expected = {"initial": (6, 0, 6, 6, 0), "other_initial": (24, 0, 1, 0, 0),
                    "packing": (26, 2, 0, 0, 5), "sign": (3, 0, 3, 2, 0),
                    "repeat": (3, 0, 1, 1, 0), "primary": (51, 5, 46, 23, 0),
                    "wider": (3, 0, 3, 3, 0)}
        self.assertEqual(len(rows), 116)
        for group, target in expected.items():
            summary = analyze.spectra([r for r in rows if r["cohort"] == group])
            self.assertEqual(tuple(summary[k] for k in
                                   ("selected", "excluded", "prefer_H", "H", "S")), target)

    def test_robustness(self):
        rows = [r for r in analyze.load("spectra") if r["cohort"] == "primary"]
        p = analyze.spectra(rows)
        self.assertEqual(p["fixed_H_above_S_bound"], 45)
        self.assertEqual(p["free_H_above_S_bound"], 46)
        self.assertEqual(p["free_prefer_H"], 46)
        self.assertAlmostEqual(p["median_delta"], .107, places=3)
        fresh = analyze.spectra([r for r in rows if r["prior_day"] == "0"])
        self.assertEqual((fresh["usable"], fresh["H"]), (12, 5))

    def test_clock(self):
        rows = analyze.load("timing")
        t = analyze.timing(rows)
        self.assertEqual(t["reference"], 1429)
        self.assertAlmostEqual(t["overhead_s"], 35.01, places=2)
        self.assertEqual(t["all"]["mixed_wins"], 83)
        group = t["separated"]
        self.assertEqual((group["moves"], group["mixed_wins"]), (74, 74))
        self.assertAlmostEqual(group["mixed_median_abs_s"], 8.58, places=2)
        self.assertAlmostEqual(group["star_median_abs_s"], 56.95, places=2)
        self.assertEqual(analyze.timing(rows, overhead=45)["separated"]["mixed_wins"], 73)
        self.assertEqual(analyze.timing(rows, az_speed=35.2/60)["separated"]["mixed_wins"], 74)


if __name__ == "__main__":
    unittest.main()
