"""Focused sign, routing, support, residue and extrapolation controls."""

import copy
import unittest
from fractions import Fraction as Q
from unittest.mock import patch

import mpmath as mp
from basis import check_witness
from common import CORNERS, HERE, TRANSPORTS, read, table_at
from h11 import parts
from identities import build_words, verify
from physics import load_table, roots_at
from refit import fit_group
from scalars import scalar_controls
from signed import MASS_BINARY, MASS_DECIMAL, exponential, physical
from weights import COLUMNS, cancellation, degree, first, support


class Sector220Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mp.mp.dps = 90
        cls.table = table_at("500")
        cls.weights = read(HERE / "weights36.json.gz")
        cls.manifest = read(HERE / "manifest-500.json.gz")
        cls.kernels, _ = load_table(cls.table, cls.manifest)

    def test_paid_edges_and_uncovered_rank(self):
        census = support(self.weights, set(self.kernels))
        self.assertEqual(census["new"], 518)
        with self.assertRaisesRegex(ValueError, "rank or dot"):
            support(self.weights, set(self.kernels) - {CORNERS[1]})
        double = copy.copy(self.weights)
        double["daughters"] = [
            *self.weights["daughters"],
            self.weights["direct_only"][0],
        ]
        with self.assertRaisesRegex(ValueError, "inclusive union"):
            support(double, set(self.kernels))

    def test_only_one_column_pole_is_corrupted(self):
        j = COLUMNS.index("D0496_Born")
        bad = copy.copy(self.weights)
        bad["rows"] = self.weights["rows"].copy()
        for i, row in enumerate(bad["rows"]):
            w = tuple(row[0])
            if w not in self.kernels or 47 not in self.kernels[w]:
                continue
            n, d = self.kernels[w][47]
            num, den = parts(row, self.weights["factors"])[2 * j]
            a = first(num)
            if a is not None and first(n) - first(d) + a - first(den) == -5:
                bad["rows"][i] = copy.deepcopy(row)
                bad["rows"][i][2 + j][0][1][a] += 1
                break
        else:
            self.fail("no row-47 pole witness")
        with self.assertRaisesRegex(ValueError, "D0496_Born"):
            cancellation(bad, self.kernels)

    def test_event_sheet_and_moved_dot(self):
        transport = read(TRANSPORTS["500_GeV"])
        transport["native_routing_witness"]["edges"][2]["sign"] *= -1
        with self.assertRaisesRegex(ValueError, "routing sign"):
            check_witness(transport)
        transport = read(TRANSPORTS["500_GeV"])
        transport["top_crossed_paper_chart"] = transport["native_paper_chart"]
        with self.assertRaisesRegex(ValueError, "outgoing-top crossing"):
            check_witness(transport)
        refs = read(HERE / "scalar-controls.json.gz")["500_GeV"]
        wrong = roots_at(self.manifest["chart"])
        x, root = wrong["sqrtC1"]
        self.assertGreater(mp.im(root), 0)
        wrong["sqrtC1"] = (x, -root)
        with (
            patch("scalars.roots_at", return_value=wrong),
            self.assertRaisesRegex(ValueError, "independent scalar"),
        ):
            scalar_controls("500_GeV", self.table, refs)
        moved = copy.deepcopy(refs)
        moved["words"][0]["entries"] = moved["words"][1]["entries"]
        with self.assertRaisesRegex(ValueError, "independent scalar|weight five"):
            scalar_controls("500_GeV", self.table, moved)

    def test_raw_phase_exponential_convolution_and_mass(self):
        z = [mp.mpc(2, -1), mp.mpc(0, 0), mp.mpc(0, 0), mp.mpc(4, 0), mp.mpc(7, 1)]
        values = physical(z, [mp.mpf(0)] * 5, MASS_DECIMAL)
        factor = mp.mpf(20) / ((16 * mp.pi**2) ** 2 * 1733)
        self.assertLess(abs(mp.mpf(values["raw"][-1]) - factor), mp.mpf("1e-59"))
        self.assertLess(abs(mp.mpf(values["raw"][0]) + factor), mp.mpf("1e-59"))
        self.assertEqual(mp.mpf(values["raw"][-2]), 0)
        want = factor * (1 - (2 * mp.euler) ** 4 / 24)
        self.assertLess(abs(mp.mpf(values["exp"][-1]) - want), mp.mpf("1e-59"))
        alternate = physical(z, [mp.mpf(0)] * 5, MASS_BINARY)
        ratio = Q(MASS_BINARY, MASS_DECIMAL)
        self.assertLess(
            abs(
                mp.mpf(values["raw"][-1]) / mp.mpf(alternate["raw"][-1])
                - mp.mpf(ratio.numerator) / ratio.denominator
            ),
            mp.mpf("1e-53"),
        )
        self.assertNotEqual(values["raw"][-1], alternate["raw"][-1])
        self.assertEqual(exponential([0, 0, 0, 0, 1]), [0, 0, 0, 0, 1])

    def test_heavy_curvature_survives_and_is_added(self):
        b = read(HERE / "born.json")["fit_controls_new_518"]
        for source in ("s4", "s0"):
            for metric in ("raw", "exp"):
                packed, curved, full = [
                    mp.mpf(b[key][source][metric])
                    for key in ("packed_affine", "cprime_epsilon2", "P_minus_L68")
                ]
                self.assertGreater(abs(curved), mp.mpf("1e-14"))
                self.assertLess(abs(full - packed - curved), mp.mpf("1e-62"))

    def test_independent_holdout_rejects_training_coefficient_change(self):
        fn = ([Q(4, 9), Q(-5, 8)], [Q(1), Q(2, 7)])

        def image(v, p):
            return v.numerator * pow(v.denominator, -1, p) % p

        primes = [1009, 1013, 1019, 1021, 1031]
        images = [(p, *[[image(c, p) for c in row] for row in fn]) for p in primes]
        p = 1033
        points = [
            (x, image((fn[0][0] + x * fn[0][1]) / (fn[1][0] + x * fn[1][1]), p))
            for x in (13, 39)
        ]
        self.assertEqual(
            fit_group(images, points, p), tuple([[str(x) for x in row] for row in fn])
        )
        with self.assertRaisesRegex(ValueError, "unused field values"):
            fit_group(images, [(13, (points[0][1] + 1) % p), points[1]], p)

    def test_missing_root_derivative_breaks_canonical_connection(self):
        # The same 13 canonical rows survive when the physical list is reduced to rank zero.
        m = {
            **self.manifest,
            "targets": [w for w in self.manifest["targets"] if degree(w)[1] == 0],
            "class": {**self.manifest["class"], "max_numerator_rank": 0},
        }
        _, ids, op, dw, _, _, t = build_words(m)
        control = read(HERE / "field-control.json.gz")
        table = {
            **self.table,
            "targets": [w for w in self.table["targets"] if degree(w["word"])[1] == 0],
        }
        with self.assertRaisesRegex(ValueError, "not eps-factorized"):
            verify(
                m,
                table,
                control["cut"],
                control["derivative"],
                ids,
                op,
                dw,
                t,
                omit_dlog="sqrtC1",
            )


if __name__ == "__main__":
    unittest.main()
