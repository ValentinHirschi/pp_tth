"""Nonmutating checks for the six-line projection, its sources and the proper handoff."""

import sys
import unittest
from copy import deepcopy
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpmath as mp
import release245 as run
from cut245 import Family, Plan, load, mu, parent
from evidence245 import proper_checks
from field_checks import COUNTS, projectors
from physical245 import ROWS, bindings, compare_plans, d0409, jets, model, transports
from sector213_rational import padd


class ReleaseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mp.mp.dps = 84
        cls.packet = load("plans.json.gz")
        cls.fits = load("native-fits.json.gz")
        cls.base = parent.load("campaign")
        cls.route = parent.route(run.s95, cls.base, parent.load("scaleless"), COUNTS)
        cls.bank = run.s95.data("primary")
        cls.alt = run.s95.data("alternate")
        cls.paper = load("paper-tables.json")
        cls.roots = bindings(cls.bank, cls.paper, cls.route)
        cls.masters = transports(cls.bank, cls.alt, cls.paper)

    def test_doubled_native_line_and_transverse_sign(self):
        family = Family(self.packet["chart"])
        for change in ({"projection_sign": 1}, {"dot": 0}):
            wrong = dict(
                self.packet,
                mu=[[list(w), str(x)] for w, x in mu(family, **change).items()],
            )
            with self.assertRaisesRegex(ValueError, "Gram or doubled"):
                Plan(wrong, "default")
        crossed = deepcopy(self.route)
        crossed["native_D_to_D0409_and_T1"][3]["T1_rho"] = 7
        with self.assertRaisesRegex(ValueError, "ρ5"):
            bindings(self.bank, self.paper, crossed)

    def test_chart_and_source_identity(self):
        wrong = deepcopy(self.packet)
        wrong["chart"][2] = str(Q(wrong["chart"][2]) + Q(1, 2**40))
        with self.assertRaisesRegex(ValueError, "Gram"):
            Plan(wrong, "default")
        wrong = dict(
            self.packet, sources=[*self.packet["sources"], self.packet["sources"][0]]
        )
        with self.assertRaisesRegex(ValueError, "549-word"):
            Plan(wrong, "default")

    def test_mutated_ibp_mu_against_independent_signed_residues(self):
        record = load("review.json")["receipts"]["wrong_dot_mu_controls"]
        e, p = Q(record["eps"]), record["prime"]
        plan = Plan(self.packet, "default")
        pivot, _ = plan.echelon(e, p)
        family = Family(self.packet["chart"])
        shapes = {
            "nominal_dot_D3_rho5": (2, -1),
            "wrong_dot_D1_rho1": (0, -1),
            "wrong_dot_D5_rho7": (4, -1),
            "wrong_dot_D6_rho8": (5, -1),
            "wrong_dot_D7_rho2": (6, -1),
            "wrong_dot_D8_rho3": (7, -1),
            "wrong_mu11_plusproj_on_245": (2, 1),
        }
        for name, (dot, sign) in shapes.items():
            ref = record["variants"][name]
            cut = plan.kernels(
                e,
                p,
                mu_definition=mu(family, dot=dot, projection_sign=sign),
                pivots=pivot,
            )
            self.assertEqual(cut.mu, (ref["c0_mod_p"], ref["c1_mod_p"]))
        with self.assertRaisesRegex(ValueError, "Singular physical"):
            plan.kernels(
                e, p, mu_definition=mu(family, projection_sign=0), pivots=pivot
            )

    def test_mass_and_polarized_sheet(self):
        doc = load("feed.json")
        audit = doc["reviewed_conventions"]
        with localcontext() as ctx:
            ctx.prec = 70
            ratio = D("173.3") / D.from_float(173.3)
            for f in run.FLAVOURS:
                for cl, entry in doc["fixed_master_feed"][f].items():
                    varied = audit["normalization_mass"][f][cl]
                    for b in ("s4", "s0"):
                        a = D(entry["T1_85_plus_86"][b]["raw"][-1])
                        v = D(varied["binary64"][b]["raw"][-1])
                        self.assertLess(abs(v / a - ratio), D("2e-33"))
                        self.assertNotEqual(v, a)
                sheet = audit["opposite_raw_i0_minus_physical"][f]
                shifts = [D(t["s4"]["raw"]) for t in sheet["total_per_helicity"]]
                self.assertGreater(max(map(abs, shifts)), D("1e-3"))
                self.assertLess(
                    abs(sum(shifts) - D(sheet["total"]["s4"]["raw"])), D("1e-33")
                )
        conjugate = {
            r: [(mp.conj(a), mp.conj(b), da, db) for a, b, da, db in cells]
            for r, cells in self.masters.items()
        }
        with self.assertRaisesRegex(ValueError, "D0409 sheet"):
            d0409({r: mp.conj(z) for r, z in self.roots.items()}, conjugate)

    def test_sheet_and_external_d0409_weights(self):
        expected = d0409(self.roots, self.masters)
        self.assertEqual(set(expected), set(ROWS))
        for r in ROWS:
            wrong = dict(self.roots)
            wrong[r] = -wrong[r]
            with self.assertRaisesRegex(ValueError, "D0409 sheet"):
                d0409(wrong, self.masters)
            bank = deepcopy(self.bank)
            target = next(v for v in bank["six_line_targets"] if v["master"] == r)
            for key in ("root_re", "root_im"):
                target[key] = str(-D(target[key]))
            with self.assertRaisesRegex(ValueError, "physical sheet"):
                bindings(bank, self.paper, self.route)

    def test_poles_and_transport(self):
        table = deepcopy(self.paper)
        table["master_rules"]["T1[86,2]"] = "1"
        with self.assertRaisesRegex(ValueError, "leading-weight rules"):
            transports(self.bank, self.alt, table)
        bank = deepcopy(self.bank)
        row = next(r for r in bank["canonical"] if r["published_row"] == 85)
        row["coefficients"][1]["im"] = "0.5"
        with self.assertRaisesRegex(ValueError, "violates a published zero"):
            transports(bank, self.alt, self.paper)
        with self.assertRaisesRegex(ValueError, "weight above four"):
            jets(([[1], [], [], []], [0, 1]))

    def test_two_orderings_and_native215(self):
        default, _ = model(self.fits["default"])
        alternate, _ = model(self.fits["alternate"])
        compare_plans(default, alternate)
        mutated = deepcopy(alternate)
        nums, _ = mutated["n_l0-16-induced"]
        nums[0] = padd(nums[0], [Q(1)])
        with self.assertRaisesRegex(ValueError, "two plans differ"):
            compare_plans(default, mutated)
        self.assertEqual(run.verify_parent(self.fits["parent_215_control"]), 16)

    def test_helicity_projector(self):
        pack = load("all-spins.json.gz")
        nums = {
            k: [list(map(Q, p)) for p in parts] for k, parts in pack["rows"].items()
        }
        zero = run.s95.data("zero_packet")
        factors = {f: projectors(zero, f == "n_l1") for f in run.FLAVOURS}
        run.verify_spin_sum(nums, factors)
        nums["n_l0-8-total"][0] = padd(nums["n_l0-8-total"][0], [Q(1)])
        with self.assertRaisesRegex(ValueError, "16 helicities"):
            run.verify_spin_sum(nums, factors)

    def test_proper_signed_correction(self):
        campaign = load("campaign.json")
        correction = load("proper-correction.json")
        certs = {n: load(f"lower-{n}.json.gz") for n in ("default", "alternate")}
        args = (
            self.fits,
            self.packet,
            self.route,
            self.base["published_T1_row_sectors"],
        )
        out = proper_checks(campaign, correction, certs, *args)
        self.assertEqual(out["shared_words_between_245_orders"], 4100)
        w = correction["omitted_terms"][0][0]
        cert = certs["default"]
        cert["values"][0][cert["words"].index(w)] += 1
        with self.assertRaisesRegex(ValueError, "historical handoff"):
            proper_checks(campaign, correction, certs, *args)

    def test_all_signed_spin_row_and_source_sums(self):
        doc = load("feed.json")

        def components(record, b):
            return list(map(D, [*record[b]["raw"], record[b]["finite_with_exp"]]))

        def check_sum(total, terms, b):
            expected = components(total, b)
            actual = [
                sum(v) for v in zip(*(components(t, b) for t in terms), strict=True)
            ]
            self.assertTrue(
                all(
                    abs(a - x) < D("2e-33")
                    for a, x in zip(actual, expected, strict=True)
                )
            )

        with localcontext() as ctx:
            ctx.prec = 70
            for f in run.FLAVOURS:
                central = doc["fixed_master_feed"][f]
                hs = doc["helicities"][f]
                self.assertEqual(len({tuple(h["helicity"]) for h in hs}), 16)
                for b in ("s4", "s0"):
                    check_sum(
                        central["total"]["T1_85_plus_86"],
                        [central[k]["T1_85_plus_86"] for k in ("direct", "induced")],
                        b,
                    )
                    for cl, entries in central.items():
                        total = entries["T1_85_plus_86"]
                        self.assertEqual(components(total, b)[:3], [0, 0, 0])
                        self.assertNotEqual(components(total, b)[3], 0)
                        check_sum(total, [entries["T1_85"], entries["T1_86"]], b)
                        check_sum(
                            total, [h["classes"][cl]["projected_Born"] for h in hs], b
                        )
                        for r in ROWS:
                            check_sum(
                                entries[f"T1_{r}"],
                                [
                                    h["classes"][cl]["projected_Born_per_master"][
                                        str(r)
                                    ]
                                    for h in hs
                                ],
                                b,
                            )
                        for name, parts in doc["controls_per_master"][cl].items():
                            check_sum(
                                doc["controls"][cl][name], list(parts.values()), b
                            )
                        curve = doc["controls"][cl]
                        self.assertTrue(
                            all(v == 0 for v in components(curve["cprime_epsilon2"], b))
                        )
                        self.assertNotEqual(D(curve["L78_minus_L68"][b]["raw"][-1]), 0)
                        self.assertEqual(
                            components(curve["packed_linear"], b),
                            components(curve["P_minus_L68"], b),
                        )


if __name__ == "__main__":
    unittest.main()
