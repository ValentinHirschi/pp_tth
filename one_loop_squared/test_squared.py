"""Tests for the one-loop squared replay.

  python -B -m unittest discover -s one_loop_squared -p 'test_squared.py' -v
"""
import getpass
import gzip
import json
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import replay_squared as rs  # noqa: E402

REPORT = rs.report()


def orders(point, ch, scheme, piece, rep=REPORT):
    return rep["points"][point]["channels"][ch]["schemes"][scheme]["orders"][piece]


class MutatedFixtures:
    """Copy the fixtures to a temporary directory, apply `edit(point -> doc)` and replay."""

    def __init__(self, edit):
        self.edit = edit

    def __enter__(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = Path(self.tmp.name)
        for f in rs.FIXTURES.iterdir():
            shutil.copy(f, d / f.name)
        for point, tag in rs.POINTS.items():
            p = d / f"squared_amplitudes_{tag}.json"
            doc = json.loads(p.read_text())
            self.edit(point, doc)
            p.write_text(json.dumps(doc))
        return rs.report(fixtures=d, verify=False)

    def __exit__(self, *exc):
        self.tmp.cleanup()


class Integrity(unittest.TestCase):
    def test_manifest_hashes(self):
        m = rs.verify_manifest()
        self.assertEqual(set(m["files"]), {"squared_amplitudes_500gev.json", "squared_amplitudes_1tev.json",
                                           "squared_masters_qqbar_1tev.json.gz", "squared_masters_gg_1tev.json.gz"})
        for ch in rs.CHANNELS:
            raw = gzip.decompress((rs.FIXTURES / f"squared_masters_{ch}_1tev.json.gz").read_bytes())
            self.assertEqual(rs.sha256_bytes(raw), m["files"][f"squared_masters_{ch}_1tev.json.gz"]["decompressed_sha256"])

    def test_single_byte_edit_is_rejected(self):
        with tempfile.TemporaryDirectory() as t:
            d = Path(t)
            for f in rs.FIXTURES.iterdir():
                shutil.copy(f, d / f.name)
            p = d / "squared_amplitudes_1tev.json"
            text = p.read_text()
            i = text.index('"renormalized":[[[') + len('"renormalized":[[[')
            digit = text[i + 1] if text[i] == "-" else text[i]
            p.write_text(text[:i] + text[i:].replace(digit, str((int(digit) + 1) % 10) if digit.isdigit() else digit, 1))
            with self.assertRaises(SystemExit):
                rs.verify_manifest(d)

    def test_public_path_safety(self):
        user = getpass.getuser()
        texts = [f.read_text() for f in rs.FIXTURES.glob("*.json")]
        texts += [gzip.decompress(f.read_bytes()).decode() for f in rs.FIXTURES.glob("*.gz")]
        texts.append(json.dumps(REPORT))
        for t in texts:
            for bad in ("/shared/", "/home/", "/common/", "/tmp/", "/Users/", "/nix/store", f"/{user}/"):
                self.assertNotIn(bad, t)

    def test_deterministic_archive_encoding(self):
        import archive_squared
        for point, tag in rs.POINTS.items():
            text = (rs.FIXTURES / f"squared_amplitudes_{tag}.json").read_text()
            self.assertEqual(archive_squared.dumps(json.loads(text)), text)


class Labels(unittest.TestCase):
    def test_component_is_one_loop_squared_not_two_loop_interference(self):
        conv = REPORT["conventions"]
        self.assertEqual(conv["component"], "one_loop_squared")
        self.assertIn("distinct from born_two_loop_interference", conv["definition"])
        for point in rs.POINTS:
            self.assertIn("not born_two_loop_interference", rs.load_fixture(point)["component"])

    def test_leading_pole_is_a_square(self):
        # |M1|^2 starts at eps^-4 with r^2 * Born (a square), unlike 2Re<M0|M2>.
        for point, pr in REPORT["points"].items():
            for ch, c in pr["channels"].items():
                for s, sc in c["schemes"].items():
                    born = sum(h["born"] for h in sc["helicities"])
                    v = sc["orders"]["total"]["-4"]["value"]
                    self.assertGreater(v, 0)
                    self.assertAlmostEqual(v / (rs.r_universal(ch) ** 2 * born), 1, places=8)

    def test_all_channels_and_schemes(self):
        for pr in REPORT["points"].values():
            self.assertEqual(set(pr["channels"]), {"qqbar", "gg"})
            for c in pr["channels"].values():
                self.assertEqual(set(c["schemes"]), {"bare", "renormalized"})
                for sc in c["schemes"].values():
                    self.assertEqual(set(sc["orders"]), set(rs.PIECES))


class Coverage(unittest.TestCase):
    def test_1tev_finite_complete_for_every_piece(self):
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                for piece in rs.PIECES:
                    o = orders("authors", ch, s, piece)["0"]
                    self.assertEqual(o["status"], "complete", (ch, s, piece))
                    self.assertTrue(math.isfinite(o["value"]) and math.isfinite(o["modelled_abs_error"]))

    def test_1tev_finite_values(self):
        want = {("qqbar", "renormalized"): (5.474294246e-06, 2.6e-09), ("gg", "renormalized"): (1.796556224e-05, 4.0e-08)}
        for (ch, s), (v, e) in want.items():
            o = orders("authors", ch, s, "total")["0"]
            self.assertAlmostEqual(o["value"] / v, 1, places=9)
            self.assertLess(o["modelled_abs_error"], e)

    def test_500gev_is_explicitly_incomplete(self):
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                for n in ("-1", "0"):
                    for piece in ("total", "nl0"):
                        o = orders("archived", ch, s, piece)[n]
                        self.assertEqual(o["status"], "incomplete")
                        self.assertIsNone(o["value"])          # never a numerical 0
                        self.assertIsNone(o["modelled_abs_error"])
                    part = orders("archived", ch, s, "total")[n]["partial"]
                    self.assertTrue(any(m.startswith("V_") for m in part["missing_inputs"]))
                    self.assertIn("NOT known_part alone", part["value_is"])
                sc = REPORT["points"]["archived"]["channels"][ch]["schemes"][s]
                self.assertEqual(sc["finite"], "incomplete")
                self.assertEqual(sc["complete_through"]["total"], -2)

    def test_500gev_complete_flavour_pieces(self):
        want = {("qqbar", "renormalized", "nl1"): -3.689621225e-04, ("qqbar", "renormalized", "nl2"): 3.480950317e-06, ("qqbar", "bare", "nl2"): 6.465113306e-06,
                ("gg", "bare", "nl1"): 2.370153020e-05, ("gg", "renormalized", "nl2"): 1.167301642e-07}
        for (ch, s, piece), v in want.items():
            o = orders("archived", ch, s, piece)["0"]
            self.assertEqual(o["status"], "complete")
            self.assertAlmostEqual(o["value"] / v, 1, places=9)
        self.assertEqual(orders("archived", "qqbar", "bare", "nl1")["0"]["status"], "incomplete")
        self.assertEqual(orders("archived", "gg", "renormalized", "nl1")["0"]["status"], "incomplete")

    def test_expected_values(self):
        want = json.loads(rs.EXPECTED.read_text())
        got = rs.compact(REPORT)
        self.assertEqual(set(want), set(got))
        for k in want:
            self.assertTrue(rs.same(want[k], got[k]), k)


class ErrorScope(unittest.TestCase):
    def test_breakdown_adds_up_and_scalar_fit_dominates_1tev(self):
        for ch in rs.CHANNELS:
            for s in rs.SCHEMES:
                for piece in ("total", "nl0", "nl1"):
                    o = orders("authors", ch, s, piece)["0"]
                    parts = o["error_breakdown"]
                    self.assertAlmostEqual(sum(parts.values()) / o["modelled_abs_error"], 1, places=6)
                    if piece != "nl1":   # the small n_l^1 piece can be roundoff-dominated
                        self.assertGreater(parts["scalar_sources"] / o["modelled_abs_error"], 0.99)
                    self.assertGreater(parts["numerator_roundoff"], 0)

    def test_light_error_zeros_are_not_certified(self):
        for point in rs.POINTS:
            doc = rs.load_fixture(point)
            gg = doc["channels"]["gg"]["light"]["reported_abs_error"]
            self.assertIsNone(gg[0])                       # the source wrote 0.0 here
            self.assertTrue(all(e is None or e > 0 for c in doc["channels"].values()
                                for e in c["light"]["reported_abs_error"]))
            for c in REPORT["points"][point]["channels"].values():
                for sc in c["schemes"].values():
                    self.assertEqual(sc["light_error_unestimated_orders_used"], [])
        # the pure light piece carries a nonzero light-source bound wherever its value is nonzero
        for point in rs.POINTS:
            for ch in rs.CHANNELS:
                for s in rs.SCHEMES:
                    for n, o in orders(point, ch, s, "nl2").items():
                        if o["status"] == "complete" and o["value"] != 0:
                            self.assertGreater(o["error_breakdown"]["light_source"], 0)

    def test_exact_pole_identities_within_modelled_error(self):
        seen = set()
        for p, pr in REPORT["points"].items():
            for ch, c in pr["channels"].items():
                for i in c["exact_pole_identities"]:
                    seen.add((ch, i["scheme"], i["identity"]))
                    self.assertLessEqual(i["residual"], i["modelled_abs_error"], (p, ch, i))
        self.assertIn(("qqbar", "bare", "nl1 eps^-3"), seen)
        self.assertIn(("gg", "renormalized", "nl1 eps^-3"), seen)
        self.assertIn(("gg", "renormalized", "total eps^-4"), seen)

    def test_no_zero_error_on_a_nonzero_value(self):
        for p, pr in REPORT["points"].items():
            for ch, c in pr["channels"].items():
                for s, sc in c["schemes"].items():
                    for piece, o in sc["orders"].items():
                        for n, v in o.items():
                            if v["status"] == "complete" and v["value"] != 0:
                                self.assertGreater(v["modelled_abs_error"], 0, (p, ch, s, piece, n))

    def test_leading_uncertainty_counted_once(self):
        # eps^-4 = |M_-2|^2 carries only the colour-component error of M_-2, no spin-summed V_-2 term
        G = rs.gram("gg")
        d = rs.channel_data(rs.load_fixture("authors"), "gg")
        want = 0.0
        for r in d["rows"]:
            M = rs.Series(r["amps"]["renormalized"], d["lo"], -2, rs.m_error(r, "scalar"))
            want += rs.inner(M, M, G, -4)[1]
        got = orders("authors", "gg", "renormalized", "total")["-4"]["error_breakdown"]["scalar_sources"]
        self.assertAlmostEqual(got / want, 1, places=12)

    def test_archived_light_square_reach(self):
        a = REPORT["points"]["archived"]["channels"]
        self.assertEqual(a["qqbar"]["schemes"]["bare"]["complete_through"]["nl2"], 1)
        self.assertEqual(a["qqbar"]["schemes"]["renormalized"]["complete_through"]["nl2"], 2)
        self.assertEqual(a["gg"]["schemes"]["bare"]["complete_through"]["nl2"], 2)
        self.assertEqual(a["gg"]["schemes"]["renormalized"]["complete_through"]["nl2"], 1)

    def test_error_bound_covers_perturbation(self):
        rng = np.random.default_rng(5)
        G = rs.gram("gg")
        coef = [rng.normal(size=3) + 1j * rng.normal(size=3) for _ in range(5)]
        M = rs.Series(coef, -2, -2, [np.full(3, 1e-6) for _ in range(5)])
        for _ in range(20):
            Mp = rs.Series([c + 1e-6 * np.exp(2j * math.pi * rng.random(3)) * rng.random(3) for c in coef], -2)
            for n in range(-4, 1):
                z, e = rs.inner(M, M, G, n)
                self.assertLessEqual(abs(rs.inner(Mp, Mp, G, n)[0] - z), e * (1 + 1e-9))


class Checks(unittest.TestCase):
    def test_physics_checks(self):
        for p, pr in REPORT["points"].items():
            for ch, c in pr["channels"].items():
                k = c["checks"]
                self.assertLess(k["double_pole_colour_vector_equals_universal_r_times_born_max_rel"], 1e-10, (p, ch))
                self.assertLess(k["born_square_from_colour_vector_max_rel"], 1e-12)
                self.assertLess(k["light_counterterm_pure_pole_max_rel"], 1e-10)
                self.assertLess(k["explicit_gram_max_abs_difference"], 1e-13)
                self.assertLess(k["finite_regulator_dft_vs_convolution_max_rel"], 1e-9)
                self.assertGreater(k["finite_regulator_positivity_min_over_real_eps"], 0)
                for s, sc in c["schemes"].items():
                    self.assertLess(sc["flavour_closure_max_rel"], 1e-12, (p, ch, s))
                    self.assertLess(sc["hermiticity_imag_over_abs_max"], 1e-12)
                    fr = c["flavour_reconstruction_from_n_0_1_2"][s]
                    self.assertLess(fr["pieces_from_n_0_1_2_max_rel"], 1e-13)
                    self.assertLess(fr["prediction_n_5_vs_direct_total_max_rel"], 1e-12)
                    self.assertEqual(fr["orders"][1], sc["complete_through"]["total"])
            lc = pr["light_checks"]
            self.assertLess(lc["qqbar_light_amplitude_vs_closed_form_max_rel_eps^-1..2"], 1e-14)
            self.assertLess(lc["qqbar_bare_nl2_spin_sum_vs_closed_form_max_rel_eps^-2..0"], 1e-14)
        a = REPORT["points"]["archived"]
        self.assertLess(a["channels"]["qqbar"]["madloop_anchor"]["M_minus2_row_vs_MadLoop_max_rel"], 1e-11)
        self.assertLess(a["channels"]["gg"]["madloop_anchor"]["M_minus2_row_vs_MadLoop_max_rel"], 1e-9)
        self.assertLess(max(a["light_checks"]["gg_light_interference_vs_MadLoop_max_over_born"].values()), 1e-11)
        self.assertEqual(REPORT["points"]["authors"]["gg_benchmark_reproduction"]["max_abs_difference_over_value"], 0.0)

    def test_closed_form_bubble_against_finite_eps(self):
        s, mu2 = 3.3, 1.0
        r = rs.massless_bubble_ratio(s, mu2)

        def f(e):
            D = 4 - 2 * e
            lg = complex(math.log(s / mu2), -math.pi)
            return (-(2 * rs.TF) * (D - 2) / (D - 1) * math.exp(e * rs.EULER) * math.gamma(e)
                    * math.gamma(1 - e) ** 2 / math.gamma(2 - 2 * e) * np.exp(-e * lg)) * rs.LOOP
        for e in (1e-2, -1e-2, 2e-2):
            self.assertLess(abs(f(e) - sum(r[k] * e ** k for k in range(-1, 3))) / abs(f(e)), 250 * abs(e) ** 4)


class Mutations(unittest.TestCase):
    """Each corruption of the archived amplitudes must be caught by an independent check."""

    def test_light_loop_qqbar_mutation_caught_by_closed_form(self):
        def edit(point, doc):
            h = doc["channels"]["qqbar"]["helicities"][5]
            for key in ("light_bare", "light_renormalized"):
                h[key][2][0] = [x * 1.001 for x in h[key][2][0]]
        with MutatedFixtures(edit) as rep:
            for p in rs.POINTS:
                self.assertGreater(rep["points"][p]["light_checks"]["qqbar_light_amplitude_vs_closed_form_max_rel_eps^-1..2"], 1e-4)
                # the full |M1|^2 does not depend on the split, the pieces do
                self.assertEqual(orders(p, "qqbar", "renormalized", "total", rep)["-2"]["value"],
                                 orders(p, "qqbar", "renormalized", "total")["-2"]["value"])

    def test_light_loop_gg_mutation_caught_by_madloop(self):
        def edit(point, doc):
            h = doc["channels"]["gg"]["helicities"][3]
            h["light_bare"][2][0] = [x * 1.001 for x in h["light_bare"][2][0]]
        with MutatedFixtures(edit) as rep:
            self.assertGreater(rep["points"]["archived"]["light_checks"]["gg_light_interference_vs_MadLoop_max_over_born"]["bare"], 1e-6)
            self.assertGreater(rep["points"]["archived"]["channels"]["gg"]["checks"]["light_furry_TaTb_plus_TbTa_over_norm_max"], 1e-5)

    def test_double_pole_mutation(self):
        def edit(point, doc):
            h = doc["channels"]["gg"]["helicities"][7]
            h["renormalized"][0][1] = [x * (1 + 1e-6) for x in h["renormalized"][0][1]]
        with MutatedFixtures(edit) as rep:
            for p in rs.POINTS:
                self.assertGreater(rep["points"][p]["channels"]["gg"]["checks"]["double_pole_colour_vector_equals_universal_r_times_born_max_rel"], 1e-8)

    def test_deep_coefficient_mutation_changes_pinned_finite_value(self):
        def edit(point, doc):
            if point == "authors":
                h = doc["channels"]["qqbar"]["helicities"][9]
                h["renormalized"][4][0][1] = -h["renormalized"][4][0][1]     # conjugate-sign slip at eps^2
        with MutatedFixtures(edit) as rep:
            want = json.loads(rs.EXPECTED.read_text())
            got = rs.compact(rep)
            bad = [k for k in want if not rs.same(want[k], got[k])]
            self.assertIn("authors/qqbar/renormalized/total/0", bad)
            self.assertTrue(all(k.startswith("authors/qqbar/renormalized/") for k in bad))

    def test_swapped_schemes_caught_by_counterterm(self):
        def edit(point, doc):
            h = doc["channels"]["qqbar"]["helicities"][5]
            h["light_bare"], h["light_renormalized"] = h["light_renormalized"], h["light_bare"]
        with MutatedFixtures(edit) as rep:
            self.assertGreater(rep["points"]["authors"]["channels"]["qqbar"]["checks"]["light_counterterm_pure_pole_max_rel"], 0.1)

    def test_flavour_count_matches_exported_amplitude(self):
        # The split M = A + n_l L cannot be checked from M alone; it relies on the exporter's
        # n_l = 5 and on L being verified independently (closed form, MadLoop).
        for point in rs.POINTS:
            for c in rs.load_fixture(point)["channels"].values():
                self.assertEqual(c["n_light_in_full_amplitude"], rs.N_LIGHT)
                self.assertEqual(c["light"]["n_light"], 1)

    def test_reconstruction_recovers_a_synthetic_split(self):
        rng = np.random.default_rng(7)
        G = rs.gram("gg")
        A = rs.Series([rng.normal(size=3) + 1j * rng.normal(size=3) for _ in range(5)], -2)
        L = rs.Series([np.zeros(3)] + [rng.normal(size=3) + 1j * rng.normal(size=3) for _ in range(4)], -2, -1)
        M = A + L.scaled(rs.N_LIGHT)
        d = {"lo": -2, "rows": [{"amps": {"bare": [M.get(k) for k in range(-2, 3)], "renormalized": [M.get(k) for k in range(-2, 3)]},
                                 "light": {"bare": [L.get(k) for k in range(-2, 3)], "renormalized": [L.get(k) for k in range(-2, 3)]}}]}
        old = dict(rs.LIGHT_LEAD)
        try:
            rs.LIGHT_LEAD[("gg", "bare")] = rs.LIGHT_LEAD[("gg", "renormalized")] = -1
            fr = rs.flavour_reconstruction("gg", d)
        finally:
            rs.LIGHT_LEAD.update(old)
        for s in rs.SCHEMES:
            self.assertLess(fr[s]["pieces_from_n_0_1_2_max_rel"], 1e-14)
            self.assertLess(fr[s]["prediction_n_5_vs_direct_total_max_rel"], 1e-13)


if __name__ == "__main__":
    unittest.main()
