#!/usr/bin/env python3
"""Unit tests of the HV eps^2 numerator-holdout release (standard library)."""

import cmath
import json
import math
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import extract_evidence  # noqa: E402
import holdout_check as hc  # noqa: E402
import manifest  # noqa: E402

EVIDENCE = hc.load_evidence()
PRODUCT = json.loads((HERE / "fixtures" / "v2-holdout.json").read_text())


def rows(spec):
    """spec: {variant: {(graph, helicity[, colour]): complex}} -> shift_statistics input."""
    out = {}
    for name, cells in spec.items():
        graphs, hel = {}, {}
        for key, z in cells.items():
            graphs[key[0]] = graphs.get(key[0], 0) + z
            hel[key[:2]] = hel.get(key[:2], 0) + z
        out[name] = {"total": sum(cells.values()), "graphs": graphs, "helicity": hel}
        if any(len(k) == 3 for k in cells):
            out[name]["colour"] = cells
    return out


class Statistics(unittest.TestCase):
    """Coherent, componentwise, variant-outer and variant-inner measures answer different questions (F4)."""

    def test_cancelling_helicities(self):
        s = hc.shift_statistics(rows({"v": {("g", 0): 1 + 0j, ("g", 1): -1 + 0j}}))
        self.assertEqual(s["coherent_complex_max"], 0.0)
        self.assertEqual(s["componentwise_modulus"], 0.0)
        self.assertEqual(s["variant_outer_g_L1"], 0.0)  # cancels inside the graph
        self.assertEqual(s["variant_outer_gh_L1"], 2.0)

    def test_cancelling_graphs(self):
        s = hc.shift_statistics(rows({"v": {("g1", 0): 2j, ("g2", 0): -2j}}))
        self.assertEqual(s["coherent_complex_max"], 0.0)
        self.assertEqual(s["variant_outer_g_L1"], 4.0)

    def test_cancelling_colours(self):
        s = hc.shift_statistics(rows({"v": {("g", 0, 0): 1 + 0j, ("g", 0, 2): -1 + 0j}}))
        self.assertEqual(s["variant_outer_gh_L1"], 0.0)
        self.assertEqual(s["variant_outer_ghk_L1"], 2.0)

    def test_componentwise_from_different_variants(self):
        s = hc.shift_statistics(rows({"a": {("g", 0): 3 + 0j}, "b": {("g", 0): 3j}}))
        self.assertEqual(s["coherent_complex_max"], 3.0)
        self.assertEqual((s["componentwise_max_Re_variant"], s["componentwise_max_Im_variant"]), ("a", "b"))
        self.assertAlmostEqual(s["componentwise_modulus"], 3 * math.sqrt(2), places=14)

    def test_variant_inner_exceeds_variant_outer(self):
        s = hc.shift_statistics(rows({"a": {("g1", 0): 1 + 0j, ("g2", 0): 0j}, "b": {("g1", 0): 0j, ("g2", 0): 1j}}))
        self.assertEqual(s["variant_outer_gh_L1"], 1.0)
        self.assertEqual(s["variant_inner_gh_L1"], 2.0)
        self.assertEqual(s["variant_outer_g_L1"], 1.0)
        self.assertEqual(s["variant_inner_g_L1"], 2.0)

    def test_measures_on_the_data(self):
        sm = PRODUCT["refit_propagation"]["archived_500gev"]["mu2_1"]["summary"]
        chain = [sm[k] for k in ("coherent_complex_max", "variant_outer_g_L1", "variant_outer_gh_L1", "variant_outer_ghk_L1")]
        self.assertEqual(chain, sorted(chain))
        for cell in ("g", "gh", "ghk"):
            self.assertLessEqual(sm[f"variant_outer_{cell}_L1"], sm[f"variant_inner_{cell}_L1"])
        self.assertEqual(sm["componentwise_max_Re_variant"], "dims79_shift_a")
        self.assertEqual(sm["componentwise_max_Im_variant"], "shift_b_scale075")
        ge = PRODUCT["global_extremes"]
        self.assertEqual(f"{ge['peak_coherent_refit']['abs_delta_cV2']:.2e}", "1.41e-19")
        self.assertEqual(f"{ge['strongest_all_colour_envelope']['value']:.2e}", "1.40e-18")


class SpinDimension(unittest.TestCase):
    """F3: the driver's 2 hi - lo check is a holdout only for dims = [5, 6, 7]."""

    def test_non_constant_numerator_detects_cartesian_formula(self):
        A, B = 0.5 - 1j, 0.25 + 2j

        def n(d):
            return A + (d - 4) * B

        for dims, valid in (([5, 6, 7], True), ([7, 8, 5], False), ([7, 9, 6], False), ([6, 8, 7], False)):
            da, db, dv = dims
            self.assertEqual(hc.spin_dimension_value(n(da), n(db), da, db, dv), n(dv))
            cart = 2 * n(db) - n(da)
            self.assertEqual(cart == n(dv), valid)
            self.assertEqual(cart, n(hc.rust_cartesian_dimension(da, db)))
        # a numerator constant in D (the HV closed-top case) hides the problem
        self.assertEqual(2 * A - A, A)

    def test_product_reports_validity(self):
        f = PRODUCT["fit_consistency"]
        self.assertTrue(f["dims68_shift_c"]["authors_1tev"]["builtin_cartesian_check"]["dimension_actually_evaluated"] == 10)
        self.assertFalse(f["dims79_shift_a"]["archived_500gev"]["builtin_cartesian_check"]["valid_as_holdout"])
        self.assertTrue(f["shift_a"]["archived_500gev"]["builtin_cartesian_check"]["valid_as_holdout"])
        self.assertEqual(f["sample_ulp_seed1"]["archived_500gev"]["graphs_with_native_scale_epsilon_zero"], 20)


class Physics(unittest.TestCase):
    def test_singlet_furry(self):
        for ev in hc.EVENTS:
            sc = PRODUCT["directions"][ev]["singlet_colour"]
            self.assertGreater(sc["max_abs_per_graph_by_class"]["box"], 1e-4)
            self.assertLess(max(sc["max_abs_class_sum_by_class"].values()), 1e-16)
            self.assertLess(sc["V2_share_of_26_graph_singlet"], 1e-14)

    def test_released_cross_ell_shift(self):
        x = PRODUCT["native_gate"]["authors_1tev"]["released_hv_cross"]
        self.assertFalse(x["V2_bitwise_equal_before_shift"])
        self.assertTrue(x["V2_after_ell_shift_bitwise_equal"] and x["radius_after_ell_shift_bitwise_equal"])

    def test_public_anchor_and_common_mode(self):
        a = PRODUCT["public_anchor_40f257e"]["rows"]
        self.assertLess(a["archived_500gev"]["mu2_1"]["difference_over_c_native_V2_radius"], 1e-3)
        self.assertTrue(a["archived_500gev"]["mu2_1"]["common_mode_injection_detected"])
        self.assertFalse(a["authors_1tev"]["mu2_1"]["common_mode_injection_detected"])
        for ev in hc.EVENTS:
            for s in hc.SCALES:
                self.assertEqual(PRODUCT["common_mode_control"]["rows"][ev][s]["coherent_change_abs"], 0.0)


class Transport(unittest.TestCase):
    def test_exact_scale_law(self):
        # V(mu) = (mu^2)^eps f(eps); f has five Laurent coefficients from eps^-2
        f = [0.3 - 0.1j, -1.2 + 0.5j, 2.0 + 0j, 0.7 - 2j, -0.4 + 0.9j]
        L = -math.log(173.3**2)
        got = hc.transport(f, L)
        for k in range(5):
            want = sum(f[k - j] * L**j / math.factorial(j) for j in range(k + 1))
            self.assertEqual(got[k], want)
        # numerical eps-expansion of exp(eps L) * f(eps): residue check via a small circle
        n, r = 64, 0.05
        for k in range(5):
            coeff = sum(cmath.exp(r * cmath.exp(2j * math.pi * m / n) * L)
                        * sum(f[i] * (r * cmath.exp(2j * math.pi * m / n)) ** (i - 2) for i in range(5))
                        * (r * cmath.exp(2j * math.pi * m / n)) ** (-(k - 2)) for m in range(n)) / n
            self.assertLess(abs(coeff - got[k]), 1e-9 * max(1, abs(got[k])))


class Release(unittest.TestCase):
    def test_product_rebuilds_identically(self):
        pub, dig = hc.load_public()
        doc, g = hc.product(EVIDENCE, pub, dig)
        self.assertEqual(g.failures, [])
        self.assertEqual(hc.write(doc), (HERE / "fixtures" / "v2-holdout.json").read_text())

    def test_every_corruption_refused(self):
        self.assertEqual(len(PRODUCT["corruption_controls"]), 23)
        self.assertTrue(all(c["refused"] for c in PRODUCT["corruption_controls"]))

    def test_signed_shifts_directly_from_evidence(self):
        runs = {v["name"]: v for v in EVIDENCE["runs"]["refits"]["variants"]}
        for ev in hc.EVENTS:
            for s in hc.SCALES:
                nat = complex(*runs["native"]["events"][ev]["all"][s]["V"][4])
                for name in hc.REFITS:
                    d = hc.C_LIGHT * (complex(*runs[name]["events"][ev]["all"][s]["V"][4]) - nat)
                    rec = PRODUCT["refit_propagation"][ev][s]["variants"][name]["delta_cV2"]
                    self.assertEqual(rec, [d.real, d.imag])

    def test_primary_ratios(self):
        r = PRODUCT["refit_propagation"]
        a = r["archived_500gev"]["mu2_1"]["summary"]["ratios"]
        t = r["authors_1tev"]["mu_mt"]["summary"]["ratios"]
        self.assertEqual(f"{a['coherent_complex_max_over_hv_X_uv_eps1']:.1e}", "5.7e-06")
        self.assertEqual(f"{a['variant_outer_gh_L1_over_hv_X_uv_eps1']:.1e}", "3.9e-05")
        self.assertEqual(f"{a['variant_inner_gh_L1_over_hv_X_uv_eps1']:.1e}", "5.3e-05")
        self.assertEqual(f"{t['coherent_complex_max_over_hv_X_uv_eps1']:.1e}", "1.6e-09")
        self.assertEqual(f"{t['variant_outer_gh_L1_over_hv_X_uv_eps1']:.1e}", "8.8e-09")
        self.assertEqual(f"{t['variant_inner_gh_L1_over_hv_X_uv_eps1']:.1e}", "9.6e-09")
        for ev in hc.EVENTS:
            aux = [s for s in hc.SCALES if s != hc.PRIMARY[ev]][0]
            self.assertFalse(r[ev][aux]["summary"]["published_X_uv_radius_exists"])
            self.assertFalse(any("X_uv" in k for k in r[ev][aux]["summary"]["ratios"]))

    def test_extract_compare_ignores_only_timings(self):
        a = {"seconds": 1.0, "V": [[1.0, 2.0]], "x": {"projection_seconds": 3}}
        b = {"seconds": 9.0, "V": [[1.0, 2.0]], "x": {"projection_seconds": 4}}
        self.assertEqual(extract_evidence.differences(a, b), [])
        b["V"][0][1] = math.nextafter(2.0, 3.0)
        self.assertEqual(extract_evidence.differences(a, b), ["/V[0][1]"])

    def test_manifest(self):
        self.assertEqual(manifest.check(), [])

    def test_no_operator_paths(self):
        import verify_archive
        problems, _ = verify_archive.scan(HERE, manifest)
        self.assertEqual(problems, [])


if __name__ == "__main__":
    unittest.main()
