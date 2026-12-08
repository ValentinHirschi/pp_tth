"""Tests for the n_l^2 double-virtual fixtures and their independent checks.

    python -B -m unittest discover -s light_squared_double_virtual -p 'test_double_virtual.py' -v
"""
import hashlib
import json
import math
import sys
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_double_virtual as c  # noqa: E402

MANIFEST = c.HERE / "fixtures" / "manifest.json"


class Fixtures(unittest.TestCase):
    def test_hashes_match_manifest(self):
        m = json.loads(MANIFEST.read_text())
        for rel, digest in m["sha256"].items():
            self.assertEqual(hashlib.sha256((c.ROOT / rel).read_bytes()).hexdigest(), digest, rel)

    def test_events_are_the_one_loop_squared_events(self):
        native, events = c.load()
        self.assertEqual(sorted(events), ["archived_500gev", "authors_1tev"])
        for name, (row, ref) in events.items():
            k = ref["kinematics"]
            self.assertEqual(row["top_mass"], k["top_mass"])
            self.assertEqual(row["mu_squared"], k["mu_squared"])
            self.assertEqual(row["momenta"], k["momenta"])


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.native, cls.checks = c.run()

    def test_all_checks_pass(self):
        self.assertEqual(c.failures(self.checks), {})
        self.assertGreaterEqual(len(self.checks), 100)

    def test_every_order_through_finite_is_reported(self):
        for row in self.native["events"]:
            for ch in ("qqbar", "gg"):
                for scheme in ("bare", "renormalized", "hard"):
                    for piece in ("born_two_loop", "one_loop_squared", "double_virtual"):
                        for spin in ("hv", "cdr"):
                            v = row[ch][scheme][piece][spin]
                            self.assertEqual(len(v), 6)
                            self.assertTrue(all(math.isfinite(x) for x in v))

    def test_leading_poles_closed_form(self):
        for row in self.native["events"]:
            q, g = row["qqbar"], row["gg"]
            self.assertAlmostEqual(q["bare"]["double_virtual"]["hv"][2] / (3 * c.C ** 2 * q["born_hv"]), 1, 12)
            self.assertAlmostEqual(g["renormalized"]["double_virtual"]["hv"][2] / (3 * c.C ** 2 * g["born_hv"]), 1, 12)

    def test_nl5_is_25_times_coefficient(self):
        for r in c.summary_table(self.native):
            for a, b in zip(r["nl5_contribution_hv"], r["double_virtual_hv"]):
                self.assertEqual(a, 25 * b)

    def test_published_quark_formula_scale(self):
        # Agarwal et al. finite qq n_l^2 term at mu^2 = s/4 is (4/9)[(5/3 - ln 4)^2 - pi^2] in
        # their normalization, i.e. Re(A^2) with A = 5/3 + ln(mu^2/s) + i pi times (4/3 T_F)^2.
        a = complex(5 / 3 - math.log(4), math.pi)
        self.assertAlmostEqual((4 / 9) * (a * a).real, (4 / 9) * ((5 / 3 - math.log(4)) ** 2 - math.pi ** 2), 14)
        sc = c.Scalars(4.0, 1.0, 1.0)            # s/mt^2 = 4, mu^2/mt^2 = 1 -> mu^2 = s/4
        p = c.laurent(sc.p, -1, 0)
        self.assertAlmostEqual(abs(p[-1] + c.C), 0, 15)
        self.assertAlmostEqual(abs(p[0] + c.C * a), 0, 13)


class NegativeControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.native, _ = c.load()

    def test_each_data_mutation_is_caught(self):
        for m in c.MUTATIONS:
            with self.subTest(mutation=m):
                _, checks = c.run(native_obj=c.mutate_native(self.native, m))
                bad = c.failures(checks)
                self.assertTrue(bad, m)
                # caught by a physics check, not only by the bookkeeping sum
                physics = [k for k in bad if "sum_equals_parts" not in k]
                self.assertTrue(physics, m)

    def test_wrong_absorptive_sheet_is_caught(self):
        _, checks = c.run(mutate={"flip_absorptive"})
        bad = c.failures(checks)
        self.assertTrue(any("born_two_loop_vs_exact_scalars" in k for k in bad))

    def test_unconjugated_square_breaks_positivity_or_route(self):
        _, checks = c.run(native_obj=c.mutate_native(self.native, "square_without_conjugation"))
        bad = c.failures(checks)
        self.assertTrue(any("one_loop_squared_vs_exporter_L" in k for k in bad))
        self.assertTrue(any("conjugate_convolution" in k for k in bad))


if __name__ == "__main__":
    unittest.main()
