"""Fixed-chart physical pins and falsifiers for the signed native-247 feed."""

import sys
import unittest
from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import feed
import field_checks as field
from sector213_rational import peval
from triangle import mask


class TestFeed(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result, cls.subsets = feed.run()
        cls.packet = feed.load("coefficients")
        cls.plans = feed.load("triangle-plans")
        cls.historical = feed.load("campaign")["campaign"]
        cls.roots, cls.masters, cls.links = feed.s95.physics_inputs(cls.packet)

    def test_both_orderings_and_boundaries_against_historical_reassembly(self):
        for plan in ("k", "kalt"):
            for f, label in (
                ("n_l1", "n_l^1 (D0937+D0939)"),
                ("n_l0", "n_l^0 (D0496)"),
            ):
                ref = self.historical[plan + "/summary"]["flavours"][label]
                for c in feed.CLASSES:
                    for name, v in (
                        (
                            "top",
                            self.result["fixed_master_feed"][f][c]["T1_78_plus_79"],
                        ),
                        (
                            "lower",
                            self.result["ordering_dependent_diagnostics"][plan][f][c][
                                "proper_17_rows"
                            ],
                        ),
                        (
                            "total",
                            self.result["ordering_dependent_diagnostics"][plan][f][c][
                                "whole_word_19_rows"
                            ],
                        ),
                    ):
                        hist = ref[name + ":" + c]
                        for b in feed.BOUNDARIES:
                            wanted = [
                                mp.mpf(hist["raw"][str(k)]) for k in feed.s95.ORDERS
                            ] + [mp.mpf(hist["finite_with_exp_2gammaE_eps"])]
                            actual = [*v[b]["raw"], v[b]["finite_with_exp"]]
                            for y, x in zip(wanted, actual, strict=True):
                                self.assertLess(
                                    abs(y - mp.mpf(x)),
                                    mp.mpf("6e-17"),
                                    (plan, f, name, c, b),
                                )
        self.assertEqual(self.result["ordinary_fit_field_cells_checked"], 4046)

    def test_native_rank_and_daughter_residues(self):
        receipt = self.result["source_proof"]
        self.assertEqual(
            (
                receipt["individual_parent_targets"],
                receipt["alternate_full_rank_parent_minor"],
            ),
            (297, 305),
        )
        self.assertEqual(
            (receipt["signed_daughter_residues"], receipt["signed_cut_probes"]),
            (61896, 864),
        )
        p = deepcopy(self.plans)
        p["plans"]["kalt"] = p["plans"]["kalt"][:-1]
        with self.assertRaisesRegex(ValueError, "rank certificate"):
            field.Plan(p, "kalt")
        e = Q(29, 83)
        result = field.run(feed.s95, self.plans, None, None, None, exact=e)
        weights = feed.load("daughter215-weights")
        idx = {tuple(w): i for i, w in enumerate(weights["words"])}
        den = peval(list(map(Q, weights["denominator"])), e)
        for f in feed.FLAVOURS:
            allrows = result["daughter_words"][f]
            self.assertEqual(Counter(mask(w) for w, v in allrows), field.COUNTS)
            for w, v in allrows:
                if mask(w) != 215:
                    continue
                i = idx[tuple(w)]
                expected = [
                    peval(list(map(Q, n)), e) / den
                    for c in ("total", "induced")
                    for n in weights["columns"][f + "-" + c][i]
                ]
                self.assertEqual(list(map(Q, v)), expected)

    def test_ordinary_field_and_physical_sheet_failures(self):
        key = "k/n_l1-total-16"
        col = deepcopy(self.packet["columns"][key])
        h = col["ordinary_holdouts"][0]
        params = (
            [*self.packet["ordinary_directions"]],
            self.links,
            h["prime"],
            h["epsilon_residues"][0],
        )
        col["fresh_field"] = h["weights"][0].copy()
        weights, roots = feed.s95.canonical_weights(col, *params)
        flipped = dict(self.roots)
        flipped["sqrtC2"] = -flipped["sqrtC2"]
        with self.assertRaisesRegex(ValueError, "six_line"):
            feed.s95.check_amplitudes(
                weights, roots, flipped, self.masters, col["amplitude_check"], key
            )
        col["fresh_field"][4] ^= 1
        with self.assertRaisesRegex(ValueError, "modular elimination"):
            feed.s95.canonical_weights(col, *params)

    def test_alternate_and_open_sector_witnesses(self):
        p = deepcopy(self.packet)
        key = "n_l1-total-11"
        p["ordering_top"][key][1]["79"][1][1][0][0] = "17/3"
        with self.assertRaisesRegex(ValueError, "Ordering changed"):
            feed.check_orderings(p)
        p["ordering_top"] = self.packet["ordering_top"]
        witness = p["ordering_lower_witness"][key]
        witness[2] = witness[1]
        with self.assertRaisesRegex(ValueError, "proper-sector"):
            feed.check_orderings(p)
        route = self.result["graph_and_daughters"]
        self.assertEqual(route["sectors"]["247"]["T1_sector"], 223)
        self.assertEqual(route["sectors"]["215"]["published_rows"], [78, 79])
        self.assertEqual(route["sectors"]["245"]["published_rows"], [85, 86])
        self.assertEqual(
            route["open_non_scaleless_daughters"], [245, 231, 246, 183, 119]
        )
        self.assertEqual(
            route["remaining_native_255_masters"],
            [[1] * 8 + [0, 0, j] for j in (-2, -1, 0)],
        )

    def test_helicity_projection_and_sign(self):
        for f in feed.FLAVOURS:
            hels = self.result["helicities"][f]
            self.assertEqual(len(hels), 16)
            for b in feed.BOUNDARIES:
                ref = self.result["fixed_master_feed"][f]["total"]["T1_78_plus_79"][b]
                for i, y in enumerate(ref["raw"]):
                    x = mp.fsum(mp.mpf(h["projected_Born"][b]["raw"][i]) for h in hels)
                    self.assertLess(abs(x - mp.mpf(y)), mp.mpf("1e-34"))
            top = self.packet["ordering_top"]
            cols = [
                (
                    tuple(map(Q, h["Born_projector_Re_Im"])),
                    top[f + "-total-" + str(i)][0],
                )
                for i, h in enumerate(hels)
                if i != 7
            ]
            with self.assertRaisesRegex(ValueError, "Signed coefficient"):
                feed.assert_same(
                    feed.combine_top(cols), top[f + "-total-16"][0], "missing H7"
                )
        data = feed.s95.data("zero_packet")
        data["component_projectors_conj_B_G"][0][2][1] = str(
            -Q(data["component_projectors_conj_B_G"][0][2][1])
        )
        with self.assertRaisesRegex(ValueError, "Born phase"):
            field.check_projectors(feed.load("born_tree"), data)

    def test_overlap_poles_and_native_direct_finite_sum(self):
        for f in feed.FLAVOURS:
            for c in ("total", "induced"):
                groups = self.result["overlap_115_shared_435_new"][f][c]
                for row in ("78", "79"):
                    pair = [
                        list(
                            map(
                                Q,
                                groups[k]["epsilon_minus5_coefficients_before_roots"][
                                    row
                                ],
                            )
                        )
                        for k in ("shared", "new")
                    ]
                    self.assertTrue(all(pair[0]))
                    self.assertEqual(pair[0], [-v for v in pair[1]])
                    self.assertNotIn("complete_through_finite", groups["shared"])
                with self.assertRaisesRegex(ValueError, "higher transport weight"):
                    feed.top_jets(self.subsets[f][c]["shared"])
            d = self.result["overlap_115_shared_435_new"][f]["direct"]
            for b in feed.BOUNDARIES:
                parts = [v["complete_through_finite"][b] for v in d.values()]
                ref = self.result["fixed_master_feed"][f]["direct"]["T1_78_plus_79"][b]
                self.assertLess(
                    abs(
                        sum(mp.mpf(x["raw"][-1]) for x in parts)
                        - mp.mpf(ref["raw"][-1])
                    ),
                    mp.mpf("1e-34"),
                )

    def test_spin_curvature_and_restricted_sum(self):
        controls = self.result["controls"]["D0496_spin_fit"]["total"]
        mode = "default_whole_word_diagnostic"
        shift = controls["full_quadratic_minus_L68"][mode]["s4"]
        self.assertLess(
            abs(mp.mpf(shift["raw"][-1]) - mp.mpf("-5.49831162971e-12")),
            mp.mpf("5e-24"),
        )
        self.assertLess(
            abs(mp.mpf(shift["finite_with_exp"]) - mp.mpf("-6.43324913086e-12")),
            mp.mpf("5e-24"),
        )
        for mode in ("fixed_top_rows", "default_whole_word_diagnostic"):
            packed, full, quad = (
                mp.mpf(controls[x][mode]["s4"]["raw"][-1])
                for x in ("packed_linear", "full_quadratic_minus_L68", "quadratic_term")
            )
            self.assertGreater(abs(full - packed), mp.mpf("4e-14"))
            self.assertLess(abs(full - packed - quad), mp.mpf("1e-45"))
        for f, row in self.result["restricted_fixed_master_sum"].items():
            for b in feed.BOUNDARIES:
                before = mp.mpf(row["previous_438_on_T1_78_79"][b]["raw"][-1])
                after = mp.mpf(
                    row["previous_438_plus_247_feed_on_T1_78_79"][b]["raw"][-1]
                )
                add = mp.mpf(
                    self.result["fixed_master_feed"][f]["total"]["T1_78_plus_79"][b][
                        "raw"
                    ][-1]
                )
                self.assertLess(abs(before + add - after), mp.mpf("1e-34"))


if __name__ == "__main__":
    unittest.main()
