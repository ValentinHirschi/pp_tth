"""Physical pins and falsifiers for the 500 GeV mask-215 release."""

import sys
import unittest
from copy import deepcopy
from fractions import Fraction
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import replay as s95
import support


class TestBorn(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = s95.replay()
        cls.packet = s95.data("coefficients")
        cls.roots, cls.masters, cls.links = s95.physics_inputs(cls.packet)
        epsilon = Fraction(23, 71)
        cls.field_point = (
            epsilon.numerator * pow(epsilon.denominator, -1, s95.PRIME) % s95.PRIME
        )

    def test_finite_independent_audit(self):
        # Decimal mt, s4, raw and exp(2 gamma_E eps). The original ten columns
        # were checked by Laurent and complex contour evaluation. The full
        # spin fit was also reconstructed from the packed column alone.
        light = self.result["flavours"]["n_l^1"]["classes"]["native_plus_223"]
        zero = self.result["flavours"]["n_l^0"]
        for report, raw, exp in (
            (light, "5.540530473621346e-4", "3.152048232475464e-4"),
            (
                zero["classes"]["native_plus_223"],
                "-5.373532368453047e-2",
                "-2.803583252435625e-2",
            ),
            (
                zero["spin_fit_variation"]["native_plus_223"][
                    "full_quadratic_minus_L68"
                ],
                "-7.49611115201951e-12",
                "-2.94144037073450e-12",
            ),
        ):
            values = report[s95.DECIMAL]["s4"]
            for actual, expected in [
                (values["raw"][-1], raw),
                (values["finite_with_exp"], exp),
            ]:
                self.assertTrue(
                    mp.almosteq(
                        mp.mpf(actual),
                        mp.mpf(expected),
                        rel_eps=mp.mpf("4e-15"),
                        abs_eps=0,
                    )
                )
        self.assertEqual(self.result["checked_modular_coefficients"], 442)
        self.assertEqual(self.result["checked_real_amplitude_components"], 520)
        depth = self.result["highest_master_weight_by_column"]
        self.assertEqual((len(depth), set(depth.values())), (13, {4}))

    def check_series(self, report, sources):
        """Project the archived lower + six-line amplitudes after combining columns."""
        for mass, mt in s95.MASSES.items():
            phase = 2 / ((16 * mp.pi**2) ** 2 * (mp.mpf(mt.numerator) / mt.denominator))
            for boundary in ("s4", "s0"):
                raw = []
                for power in range(-4, 1):
                    terms = []
                    for column, coefficient, shift in sources:
                        if power - shift >= -4:
                            parts = self.packet["columns"][column]["amplitude_check"][
                                str(power - shift)
                            ][boundary]
                            terms.extend(coefficient * mp.mpf(im) for _, im in parts)
                    raw.append(phase * mp.fsum(terms))
                exp = mp.fsum(
                    value * (2 * mp.euler) ** i / mp.factorial(i)
                    for i, value in enumerate(reversed(raw))
                )
                observed = report[mass][boundary]
                for actual, expected in zip(
                    [*observed["raw"], observed["finite_with_exp"]],
                    [*raw, exp],
                    strict=True,
                ):
                    self.assertTrue(
                        mp.almosteq(
                            mp.mpf(actual),
                            expected,
                            abs_eps=mp.mpf("5e-32"),
                            rel_eps=mp.mpf("1e-28"),
                        ),
                        (mass, boundary, sources, actual, expected),
                    )

    def test_all_class_and_spin_combinations(self):
        for flavour, tag in (("n_l^1", "n_l1"), ("n_l^0", "n_l0")):
            block = self.result["flavours"][flavour]
            for name, parts in (
                ("native_plus_223", [("total", 1)]),
                ("from_223", [("induced", 1)]),
                ("native_direct", [("total", 1), ("induced", -1)]),
            ):
                signed = [(f"{tag}-{part}-16", factor, 0) for part, factor in parts]
                self.check_series(block["classes"][name], signed)
                if flavour == "n_l^1":
                    continue
                fits = block["spin_fit_variation"][name]
                linear = [
                    ("n_l0-total-19" if part == "total" else "col18-induced", factor, 0)
                    for part, factor in parts
                ]
                curvature = [(f"cprime-{part}", factor) for part, factor in parts]
                quadratic = [(column, factor, 2) for column, factor in curvature]
                self.check_series(fits["packed_linear"], linear)
                self.check_series(fits["quadratic_term"], quadratic)
                self.check_series(fits["full_quadratic_minus_L68"], linear + quadratic)
                for fit, coefficients in (
                    ("L67_minus_L68", (0.5, 0.5)),
                    ("L78_minus_L68", (-1, -0.5)),
                ):
                    self.check_series(
                        fits[fit],
                        [
                            (column, factor * c, shift)
                            for column, factor in curvature
                            for shift, c in enumerate(coefficients)
                        ],
                    )
        light = self.result["flavours"]["n_l^1"]
        zero = self.result["flavours"]["n_l^0"]
        self.check_series(
            light["orientation_pair_minus_twice_D0937"], [("n_l1-total-19", 1, 0)]
        )
        self.check_series(
            zero["route_C_minus_A"], [("n_l0-total-17", 1, 0), ("n_l0-total-16", -1, 0)]
        )
        self.check_series(zero["vanishing_colour_fit_noise"], [("n_l0-total-18", 1, 0)])

    def test_missing_curvature_fails_full_shift_check(self):
        fits = self.result["flavours"]["n_l^0"]["spin_fit_variation"]
        for name, alternatives in fits.items():
            with self.subTest(weight_class=name):
                packed_only = alternatives["packed_linear"]
                with self.assertRaisesRegex(ValueError, "Full spin-fit shift"):
                    s95.check_full_shift(packed_only, packed_only)

    def test_opposite_lower_and_six_line_errors_are_detected(self):
        name = "n_l0-total-16"
        column = self.packet["columns"][name]
        weights, root_names = s95.canonical_weights(
            column,
            self.packet["ordinary_directions"],
            self.links,
            s95.PRIME,
            self.field_point,
        )
        for boundary, component in (("s4", 0), ("s0", 1)):
            reference = deepcopy(column["amplitude_check"])
            lower, upper = reference["0"][boundary]
            lower[component] = str(mp.mpf(lower[component]) + 1)
            upper[component] = str(mp.mpf(upper[component]) - 1)
            with self.assertRaisesRegex(ValueError, "Amplitude replay differs"):
                s95.check_amplitudes(
                    weights, root_names, self.roots, self.masters, reference, name
                )

    def test_wrong_sheet_and_field_are_detected(self):
        lower = s95.data("roots")["roots"]
        for row in (78, 79):
            targets = s95.data("primary")["six_line_targets"]
            target = next(t for t in targets if t["master"] == row)
            for coordinate in ("root_re", "root_im"):
                target[coordinate] = str(-mp.mpf(target[coordinate]))
            with self.assertRaisesRegex(ValueError, "Wrong physical sheet"):
                s95.physical_roots(lower, targets)
        column = self.packet["columns"]["cprime-induced"].copy()
        column["fresh_field"] = list(column["fresh_field"])
        column["fresh_field"][-1] = (column["fresh_field"][-1] + 1) % s95.PRIME
        with self.assertRaisesRegex(ValueError, "modular elimination"):
            s95.canonical_weights(
                column,
                self.packet["ordinary_directions"],
                self.links,
                s95.PRIME,
                self.field_point,
            )

    def test_restricted_cumulatives_and_mass_mixing(self):
        ratio = mp.mpf(3048725841497293) / 17592186044416 / (mp.mpf(1733) / 10)
        self.assertTrue(mp.mpf("6.5e-17") < ratio - 1 < mp.mpf("6.6e-17"))
        s151, s126, s94 = (s95.data(key) for key in ("s151", "s126", "s94_158"))
        for flavour, graph, tag in (
            ("n_l^1", "n_l^1_D0937+D0939", "n_l1"),
            ("n_l^0", "n_l^0_D0496", "n_l0"),
        ):
            block = self.result["flavours"][flavour]
            central = block["classes"]["native_plus_223"]
            earlier = s151["flavours"][graph]["boundaries"]
            # Build a binary64 total first and convert the complete selection
            # with one exact ratio. This is independent of the replay's method
            # of converting S151 and picking the S126/S95 mass-specific records.
            for boundary in ("s4", "s0"):
                base = earlier[boundary][
                    "cumulative_previous_plus_87_plus_213_plus_151"
                ]
                extra = s126["flavours"][flavour]["born_route_A"][s95.BINARY][boundary]
                series = []
                for idx, k in enumerate(range(-4, 1)):
                    series.append(
                        mp.mpf(base[s95.RAW][idx])
                        + mp.mpf(extra[s95.RAW][str(k)])
                        + mp.mpf(central[s95.BINARY][boundary]["raw"][idx])
                    )
                exp = (
                    mp.mpf(base[s95.EXP])
                    + mp.mpf(extra[s95.EXP])
                    + mp.mpf(central[s95.BINARY][boundary]["finite_with_exp"])
                )
                for mass, factor in ((s95.BINARY, 1), (s95.DECIMAL, ratio)):
                    cumulative = block["cumulatives"][mass]
                    out = cumulative["prior_87_213_151_plus_222_plus_215"][boundary]
                    for actual, predicted in zip(
                        [*out["raw"], out["finite_with_exp"]],
                        [*series, exp],
                        strict=True,
                    ):
                        self.assertTrue(
                            mp.almosteq(
                                mp.mpf(actual),
                                factor * predicted,
                                rel_eps=mp.mpf("2e-32"),
                                abs_eps=0,
                            )
                        )
                    if boundary == "s4":
                        increment = s94[
                            "increment_94_plus_158_Born_interference_GeV_minus2_s4"
                        ][graph]
                        rounded = cumulative["also_94_158_s4_finite_12_digits"]
                        self.assertEqual(
                            rounded["raw_finite"],
                            mp.nstr(
                                factor * (series[-1] + mp.mpf(increment["raw_finite"])),
                                12,
                            ),
                        )
                        self.assertEqual(
                            rounded["finite_with_exp"],
                            mp.nstr(
                                factor
                                * (exp + mp.mpf(increment["exp_2gammaE_finite"])),
                                12,
                            ),
                        )
            mixed = {**central, s95.BINARY: central[s95.DECIMAL]}
            with self.assertRaisesRegex(ValueError, "Mixed mass normalizations"):
                s95.cumulatives(flavour, tag, mixed, (s151, s126, s94))


class TestSupport(unittest.TestCase):
    def test_reachable_words_and_rejected_same_mask_substitution(self):
        selected = support.run(s95.data)
        for flavour, count222 in (("n_l^1", 532), ("n_l^0", 533)):
            rows = selected[flavour]
            self.assertEqual(
                [
                    rows[k]
                    for k in ("native_only", "from_223_only", "both", "selected_words")
                ],
                [16, 387, 35, 438],
            )
            self.assertEqual(
                [
                    rows[k]
                    for k in (
                        "upper_rows_nonzero_at_fresh_field",
                        "open_247_native",
                        "open_247_active_upper_tails",
                        "open_247_with_weight",
                    )
                ],
                [62, 75, 222, 297],
            )
            self.assertEqual(
                rows["open_255_masters"], [(1,) * 8 + (0, 0, k) for k in (-2, -1, 0)]
            )
            self.assertEqual(rows["overlap_with_selected_priors"], 0)
            self.assertEqual(rows["earlier_mask_222_words"], count222)

        def substituted(key, **kwargs):
            record = s95.data(key, **kwargs)
            if key == "targets":
                record["ordered_targets"][0][-1] -= 100
            return record

        with self.assertRaisesRegex(ValueError, "target selection"):
            support.run(substituted)


if __name__ == "__main__":
    unittest.main()
