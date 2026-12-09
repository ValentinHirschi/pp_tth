"""Regression and physics tests for the CDR gluon one-loop cross at eps^1."""

import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import cdr_cross  # noqa: E402
import light_tensor  # noqa: E402

D = cdr_cross.load_inputs()
BASE = cdr_cross.assemble(D)
PRODUCT = json.loads((HERE / "fixtures" / "gg-cdr-positive-cross.json").read_text())


class Release(unittest.TestCase):
    def test_product_is_reproduced_byte_for_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "p.json"
            out.write_text(json.dumps(cdr_cross.build_product(D), indent=1, sort_keys=True) + "\n")
            self.assertEqual(out.read_bytes(), (HERE / "fixtures" / "gg-cdr-positive-cross.json").read_bytes())

    def test_status_all_green(self):
        self.assertEqual(PRODUCT["status"], {"gates_pass": True, "structural_pass": True, "controls_all_refused": True})

    def test_hv_values_are_the_released_ones(self):
        for ev, short, idx, prim, aux in cdr_cross.EVENTS:
            pos = D["pos"]["events"][idx]["oriented_cross_eps1"]
            hv = PRODUCT["events"][ev]["hv_eps1"][prim]
            self.assertEqual(hv["bare"]["2<L|H>"], pos["bare"])
            self.assertEqual(hv["uv"]["2<L|H>"], pos["renormalized"])

    def test_cdr_equals_hv_plus_shift(self):
        for ev, *_ in cdr_cross.EVENTS:
            e = PRODUCT["events"][ev]
            for sc in e["cdr_eps1"]:
                for k, sk in (("bare", "bare_and_hard"), ("hard", "bare_and_hard"), ("uv", "uv_5F")):
                    z = complex(*e["hv_eps1"][sc][k]["2<L|H>"]) + complex(*e["shift_eps1"][sc][sk]["2<L|H>"])
                    self.assertLessEqual(abs(z - complex(*e["cdr_eps1"][sc][k]["2<L|H>"])), 1e-24)

    def test_orientation_and_physical_factor(self):
        for ev in PRODUCT["events"].values():
            for sc in ev["cdr_eps1"].values():
                for v in sc.values():
                    self.assertEqual(v["2<H|L>"], [v["2<L|H>"][0], -v["2<L|H>"][1]])
                    self.assertEqual(v["physical_2Re_times_5"], 5 * v["physical_2Re_per_unit"])

    def test_exact_scale_law_between_the_two_scales(self):
        c = cdr_cross.C_LIGHT
        for ev, short, idx, prim, aux in cdr_cross.EVENTS:
            a = BASE[ev]
            ell = a["ell_prim_to_aux"]
            x0 = a["hv"]["X0"]
            bare = a["cdr"][aux]["bare"] - a["cdr"][prim]["bare"]
            self.assertLess(abs(bare - 2 * ell * x0), 1e-20)
            v = a["hv"]["V"]
            dv = (ell * v[1] + 0.5 * ell * ell * v[0]) + ell * a["p"]["dV1"]
            uv = a["cdr"][aux]["uv"] - a["cdr"][prim]["uv"]
            self.assertLess(abs(uv - bare - c * dv), 1e-18 * max(1.0, abs(uv) * 1e12))

    def test_shift_starts_at_eps1(self):
        # Extra spin multiplicities are O(eps): no CDR-HV change through eps^0 of the isolated cross.
        for ev in PRODUCT["events"]:
            self.assertEqual(PRODUCT["structural"]["zeros"][ev]["extra_eps0_max"], 0.0)

    def test_census(self):
        for ev in PRODUCT["structural"]["census"].values():
            self.assertTrue(ev["ok"])
            self.assertEqual(sum(ev["upstream_inputs_json_counts"].values()), 26)
            self.assertEqual(len(ev["upstream_inputs_json_counts"]), 7)

    def test_every_corruption_refused_from_cli(self):
        for name in ("omit_unequal_axis_pairs", "published_opposite_orientation", "swap_scale_labels"):
            asm = cdr_cross.assemble(D, cdr_cross.CONTROLS[name][0])
            self.assertTrue(cdr_cross.failed(cdr_cross.gates(D, asm)), name)

    def test_light_tensor_structure_D6(self):
        rep = light_tensor.run(dims=(6,), points=((0.31, 0.43),))
        self.assertTrue(light_tensor.passes(rep))

    def test_radii_are_recomputed_sums(self):
        for ev in PRODUCT["events"].values():
            con = ev["radii"]["consistency"]
            for k in ("bare_sum_rel", "c_sum_rel", "box_c1_rel", "weyl_rel", "box_v2_rel"):
                self.assertLess(con[k], 1e-12, k)
            self.assertLess(con["native_rel"], 1e-3)
            self.assertIsNone(ev["radii"]["auxiliary_scale"]["cdr_radius"])

    def test_constants(self):
        self.assertAlmostEqual(cdr_cross.C_LIGHT, 1 / (24 * math.pi ** 2), places=18)
        self.assertAlmostEqual(cdr_cross.W0_LIGHT, -1 / (48 * math.pi ** 2), places=18)


if __name__ == "__main__":
    unittest.main()
