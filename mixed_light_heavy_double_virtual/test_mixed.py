#!/usr/bin/env python3
"""Unit tests and negative controls for the n_l n_h double virtual.

    python -B -m unittest discover -s mixed_light_heavy_double_virtual -p 'test_mixed.py' -v

Each negative control corrupts the primary colour-vector route in one physical
way (mixed.py is patched only while it writes a temporary results.json), then
runs the unpatched independent checks.  Every corruption must fail at least
one physics check, not only a bookkeeping identity.
"""

import copy
import contextlib
import json
import math
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import audit
import cdr
import manifest
import check  # noqa: E402
import mixed  # noqa: E402
import positive_cross


def run_mixed(tmp):
    with open(os.devnull, "w") as null, contextlib.redirect_stdout(null):
        mixed.main(["--out", tmp])
    return os.path.join(tmp, "results.json")


@contextlib.contextmanager
def patched(obj, name, value):
    old = getattr(obj, name)
    setattr(obj, name, value)
    try:
        yield
    finally:
        setattr(obj, name, old)


def failures(results_path):
    report, _ = check.run(results_path)
    return [r["check"] for r in report.rows if not r["pass"]]


PHYSICS = (
    "scalar route",
    "native-weight",
    "polarization identity",
    "flavour polynomial",
    "poles vanish",
    "6 c^2",
    "D_ren - D_hard",
    "scale:",
)


class Production(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.path = run_mixed(cls.tmp)
        with open(cls.path) as fh:
            cls.res = json.load(fh)

    def test_all_checks_pass(self):
        self.assertEqual(failures(self.path), [])

    def test_fixture_matches_regeneration(self):
        with open(os.path.join(HERE, "fixtures", "results.json")) as fh:
            fix = json.load(fh)
        self.assertEqual(fix, self.res)

    def test_structural_zeros(self):
        for key, row in self.res["results"].items():
            for scheme, s in row["schemes"].items():
                for piece in ("one_loop_cross_2L_H", "total"):
                    for p in ("-4", "-3"):
                        self.assertEqual(s[piece][p][0], 0.0, (key, scheme, piece, p))
                if key.endswith("gg") and scheme in ("bare", "hard"):
                    for p in ("-2", "-1"):
                        self.assertEqual(s["one_loop_cross_2L_H"][p][0], 0.0)
                self.assertGreaterEqual(s["cross_complete_through_power"], 0)

    def test_every_order_complete_through_eps0(self):
        for row in self.res["results"].values():
            for s in row["schemes"].values():
                self.assertTrue(all(v is not None for v in s["total"].values()))

    def test_physical_multiplier(self):
        self.assertIn("5 x 1 = 5", self.res["conventions"]["multiplier"])


class NegativeControls(unittest.TestCase):
    def assert_physics_failure(self, tmp_results):
        f = failures(tmp_results)
        self.assertTrue(f, "corruption was not detected")
        self.assertTrue(any(any(k in name for k in PHYSICS) for name in f), f)
        return f

    def test_missing_conjugation(self):
        def no_conj(a, b, top):
            out = {}
            for i, x in a.items():
                for j, y in b.items():
                    if i + j <= top:
                        out[i + j] = out.get(i + j, 0j) + x * y
            return out

        with tempfile.TemporaryDirectory() as t:
            with patched(mixed, "conj_convolve", no_conj):
                p = run_mixed(t)
            self.assert_physics_failure(p)

    def test_factor_two_dropped(self):
        with tempfile.TemporaryDirectory() as t:
            with patched(mixed, "double_inner", lambda s: {k: v for k, v in s.items()}):
                p = run_mixed(t)
            self.assert_physics_failure(p)

    def test_heavy_normalization_doubled(self):
        orig = mixed.heavy_vectors

        def doubled(ev, ch, kind):
            return [(h, [{p: 2 * v for p, v in s.items()} for s in vec]) for h, vec in orig(ev, ch, kind)]

        with tempfile.TemporaryDirectory() as t:
            with patched(mixed, "heavy_vectors", doubled):
                p = run_mixed(t)
            self.assert_physics_failure(p)

    def test_diagonal_colour_metric(self):
        g = {"qqbar": [[2.0, 0.0], [0.0, 9.0]], "gg": [[16 / 3, 0, 0], [0, 16 / 3, 0], [0, 0, 24.0]]}
        with tempfile.TemporaryDirectory() as t:
            with patched(mixed, "GRAM", g):
                p = run_mixed(t)
            self.assert_physics_failure(p)

    def test_cross_term_included_twice(self):
        with tempfile.TemporaryDirectory() as t:
            p = run_mixed(t)
            with open(p) as fh:
                d = json.load(fh)
            for row in d["results"].values():
                for s in row["schemes"].values():
                    for k, v in s["total"].items():
                        x = s["one_loop_cross_2L_H"][k]
                        s["total"][k] = [v[0] + x[0], v[1] + x[1]]
            with open(p, "w") as fh:
                json.dump(d, fh)
            self.assert_physics_failure(p)

    def test_heavy_uv_counterterm_missing(self):
        orig = mixed.heavy_vectors
        with tempfile.TemporaryDirectory() as t:
            with patched(mixed, "heavy_vectors", lambda ev, ch, kind: orig(ev, ch, "bare")):
                p = run_mixed(t)
            self.assert_physics_failure(p)

    def test_ir_subtraction_skipped_in_gg(self):
        with tempfile.TemporaryDirectory() as t:
            with patched(mixed, "subtract_ir", lambda l, b, z: l):
                p = run_mixed(t)
            f = self.assert_physics_failure(p)
        self.assertTrue(any("hard" in n for n in f))

    def test_wrong_absorptive_sheet(self):
        orig = check.massless_bubble

        def wrong(x, timelike=True):
            return {p: v.conjugate() for p, v in orig(x, timelike).items()}

        with patched(check, "massless_bubble", wrong):
            report, _ = check.run(os.path.join(HERE, "fixtures", "results.json"))
        self.assertTrue(any(not r["pass"] and "exact P_l" in r["check"] for r in report.rows))

    def test_hv_substituted_for_cdr_is_detected(self):
        # Filling CDR from HV (e0 = e1 = 0) cannot reproduce the released CDR two-loop data.
        docs = {k: mixed.load(k) for k in ("two_loop_qq", "two_loop_gg")}
        two = mixed.two_loop_inputs(docs["two_loop_qq"], docs["two_loop_gg"])[("archived", "qqbar")]
        self.assertGreater(abs(two["cdr_bare"][0] - two["bare"][0]), 1e-3 * abs(two["bare"][0]))


class ReleaseControls(unittest.TestCase):
    def test_heavy_logical_identity_ignores_metadata_and_order(self):
        events = mixed.load("heavy_fixed")["events"]
        original = manifest.identity(events)
        self.assertEqual(len(original), 448)
        for event in events:
            for ch in ("qqbar", "gg"):
                event[ch]["helicities"].reverse()
            event["diagnostic_seconds"] = -1
        events.reverse()
        self.assertEqual(manifest.identity(events), original)
        events[0]["gg"]["helicities"][0]["M1_ordered"][2][0]["im"] += 1e-9
        self.assertNotEqual(manifest.identity(events), original)

    def test_missing_helicity_or_laurent_cell(self):
        heavy = mixed.load("heavy_fixed")["events"][0]
        rows = heavy["gg"]["helicities"]
        with self.assertRaises(ValueError):
            mixed.helicities(rows[:-1], "helicity")
        with self.assertRaises(ValueError):
            mixed.helicities(rows[:-1] + [rows[0]], "helicity")
        rows[0]["M1_ordered"][0].pop()
        with self.assertRaises(ValueError):
            manifest.identity([heavy, mixed.load("heavy_fixed")["events"][1]])

    def test_gg_evanescent_class_omission(self):
        docs = {k: mixed.load(k) for k in mixed.INPUTS}
        with open(os.path.join(HERE, "fixtures", "results.json")) as f:
            results = json.load(f)
        for ev in mixed.EVENTS:
            fi = next(z for z in docs["two_loop_gg"]["points"] if z["point"] == ev)
            fi["one_loop_CDR_minus_HV_external_spin_ingredients"]["symmetric_closed_higgs_heavy"] = {
                "re": 0.0,
                "im": 0.0,
            }
            _, checks = cdr.gluon_rows(docs, results, ev, mixed.C_LIGHT)
            self.assertGreater(
                checks["three spin classes reproduce the complete Born-heavy extra overlap"], 1e-6
            )

    def test_wrong_flavour_or_hidden_imaginary_part(self):
        with open(os.path.join(HERE, "fixtures", "results.json")) as f:
            results = json.load(f)
        with open(os.path.join(HERE, "fixtures", "monomials.json")) as f:
            weighted = json.load(f)
        bad = copy.deepcopy(weighted)
        bad["rows"][0]["physical_multipliers"]["nlnh"] = 10
        with self.assertRaises(ValueError):
            audit.evaluate(results, bad)
        weighted["rows"][0]["closed_flavour_quadratic_part_nl5_nh1"][4] *= -1
        self.assertFalse(audit.evaluate(results, weighted)["all_pass"])
        with open(os.path.join(HERE, "fixtures", "monomials.json")) as f:
            weighted = json.load(f)
        row = results["results"]["authors/gg"]["schemes"]["hard"]["cross_per_helicity_complex_2LH"][0]
        row[1]["0"][1] += 1e-10
        self.assertFalse(audit.evaluate(results, weighted)["all_pass"])

    def test_heavy_complex_cell_perturbation_is_covered(self):
        # One native parent/colour cell can move perpendicular to H, even
        # when the first-order variation of its square vanishes.
        docs = {k: mixed.load(k) for k in mixed.INPUTS}
        light = docs["light_1tev"]
        event = mixed.fixed_event(docs, "authors")
        he = mixed.heavy_event(docs, "authors")
        primary = mixed.compute_cross(light, he, "gg")["renormalized"]
        budget = mixed.errors.cross_budget(
            event,
            light,
            primary["left"],
            primary["right"],
            "gg",
            "renormalized",
            mixed.GRAM["gg"],
            mixed.POWERS,
        )
        names, radii = mixed.errors.gluon_radii(event)
        for src in names:
            direct = 0.0
            for spin, l in primary["left"]:
                # Alternate commutator and symmetric combinations through their
                # original ordered components. Rotate each input independently.
                for p in (0, 1):
                    for k in range(3):
                        w = sum(l[j].get(-p, 0j).conjugate() * mixed.GRAM["gg"][j][k] for j in range(3))
                        radius = radii[spin][src][p, k]
                        phase = complex(0.6, 0.8) if k == 0 else complex(-0.8, 0.6)
                        direct += (2 * w * radius * phase).imag
            self.assertLessEqual(abs(direct), budget["complex_absolute_by_source"][src][0])
        loose = budget["conditional_absolute_sum"][0]
        self.assertGreater(loose, budget["complex_absolute_by_source"]["bank_scalar"][0])


class PositiveGluonCross(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.docs = {key: mixed.load(key) for key in positive_cross.INPUT_KEYS}
        with open(os.path.join(mixed.ROOT, positive_cross.SOURCE)) as stream:
            cls.native = json.load(stream)["native"]

    def test_displaced_or_wrong_second_order_native_projection(self):
        row = copy.deepcopy(self.native["archived_500gev"])
        row["projections"]["all:central@mu2=1"] = row["projections"]["all:total@mu2=1"]
        with self.assertRaisesRegex(ValueError, "direct-scale"):
            positive_cross.event_result("archived", row, self.docs)

    def test_second_order_colour_phase_is_checked(self):
        row = copy.deepcopy(self.native["authors_1tev"])
        row["projections"]["all:central"]["per_helicity_ordered_colour"][0][4][0][1] *= -1
        with self.assertRaisesRegex(ValueError, "colour-to-Born"):
            positive_cross.event_result("authors", row, self.docs)

    def test_consistent_mass_derivative_substitution_at_second_order(self):
        # Keep the total, each helicity, all ordered colours and both scales
        # consistent with one another while substituting the wrong epsilon^2 slice.
        row = copy.deepcopy(self.native["archived_500gev"])
        central = row["projections"]["all:central"]
        derivative = row["projections"]["all:total"]
        central["2<B|.>_hv"][4] = derivative["2<B|.>_hv"][4]
        for field in ("per_helicity_2<B|.>", "per_helicity_ordered_colour"):
            for current, delta in zip(central[field], derivative[field], strict=True):
                current[4] = delta[4]
        raw = mixed.series_from_pairs(central["2<B|.>_hv"], range(-2, 3))
        target = positive_cross.shifted(raw, math.log(1 / row["mu_squared"]), 2)
        row["projections"]["all:central@mu2=1"]["2<B|.>_hv"][4] = mixed.pair(target)
        with self.assertRaisesRegex(ValueError, "seven undisplaced"):
            positive_cross.event_result("archived", row, self.docs)

    def test_Born_projection_radius_contributes_only_to_uv(self):
        row = copy.deepcopy(self.native["archived_500gev"])
        before = positive_cross.event_result("archived", row, self.docs)
        row["projections"]["all:central@mu2=1"]["abs_error"][4] += 1e-5
        after = positive_cross.event_result("archived", row, self.docs)
        self.assertEqual(after["oriented_cross_eps1"], before["oriented_cross_eps1"])
        a, b = after["conditional_absolute_sum"], before["conditional_absolute_sum"]
        self.assertEqual(a["bare_and_hard"], b["bare_and_hard"])
        self.assertAlmostEqual(a["renormalized"] - b["renormalized"], mixed.C_LIGHT * 1e-5, delta=1e-22)


if __name__ == "__main__":
    unittest.main()
