"""Corruption, orientation and coefficient-level regressions for the portable release."""

import copy
import json
import tempfile
import unittest
from pathlib import Path

import compute
import radii
import verify_components

HERE = Path(__file__).resolve().parent


class ReleaseChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc, _ = compute.load_inputs()
        ref = json.loads((HERE / "fixtures/results.json").read_text())
        cls.heavy = {}
        for name, rows in ref["dhh_cdr"].items():
            cls.heavy[name] = {}
            for ch, entry in rows.items():
                cls.heavy[name][ch] = {
                    "cdr": {
                        s: {t: compute.cser(a) for t, a in d.items()}
                        for s, d in entry["cdr"].items()
                    }
                }
            cls.heavy[name]["gg"]["dV1_components"] = {
                k: complex(*v) for k, v in rows["gg"]["dV1_components"].items()
            }
        cls.rows = []
        for row in ref["quadratic_cdr_nl5_nh1"]:
            ps = row["powers"]
            cls.rows.append(
                {
                    **row,
                    "per_unit": {
                        t: {k: dict(zip(ps, a, strict=True)) for k, a in d.items()}
                        for t, d in row["per_unit"].items()
                    },
                    "weighted_25_5_1": {
                        t: dict(zip(ps, a, strict=True))
                        for t, a in row["weighted_25_5_1"].items()
                    },
                }
            )

    def test_each_gg_class_has_fixed_orientation_at_both_events(self):
        for name, heavy in self.heavy.items():
            for k in heavy["gg"]["dV1_components"]:
                with self.subTest(name=name, cls=k):
                    bad = copy.deepcopy(self.heavy)
                    bad[name]["gg"]["dV1_components"][k] *= -1
                    with self.assertRaisesRegex(ValueError, "oriented gluon currents"):
                        verify_components.verify(self.doc, bad, self.rows)

    def test_two_flavours_with_compensating_error(self):
        # The aggregate I and S, monomial sums and their 25/5/1 total would all still close.
        for ch in ("qqbar", "gg"):
            rows = copy.deepcopy(self.rows)
            r = next(
                v
                for v in rows
                if v["event"] == "archived"
                and v["channel"] == ch
                and v["scheme"] == "bare"
            )
            for k, d in (("nl2", 1e-7), ("nlnh", -5e-7)):
                r["per_unit"]["interference_2M0M2"][k][0] += d
                r["per_unit"]["square_M1"][k][0] -= d
            with self.assertRaisesRegex(ValueError, "I_nl2"):
                verify_components.verify(self.doc, self.heavy, rows)

    def test_gg_pole_radius_detects_parent_numerator_uncertainty(self):
        ctl = copy.deepcopy(self.doc["events"]["authors"]["controls"])
        old = radii.gg_pole_sources(ctl)
        for row in ctl["gg_pole_sources"][0]["numerator_one_ulp"]:
            for i in range(len(row)):
                row[i] *= 20
        new = radii.gg_pole_sources(ctl)
        for source in ("numerator_one_ulp", "holdout_model"):
            self.assertGreater(new[source], old[source])
        self.assertEqual(old["bank_scalar"], new["bank_scalar"])

    def test_open_pole_response_and_nonfinite_commutator(self):
        ev = copy.deepcopy(self.doc["events"]["archived"])
        inputs = ev["controls"]
        baseline = radii.open_pole_radius(ev, inputs)
        inputs["gg_open_W0"]["re"] += 1e-5
        self.assertGreater(radii.open_pole_radius(ev, inputs), 1e4 * baseline)
        inputs["gg_commutator"]["cdr_minus_hv_one_loop_epsilon_one_unit_gs"]["im"] = (
            float("nan")
        )
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            compute.gluon_event("archived", ev)

    def test_future_or_missing_raw_order_is_not_a_finite_state(self):
        e = copy.deepcopy(self.doc["events"]["authors"])
        e["per_helicity_uv"]["gg"][0]["M2_uv_ordered"][0].pop(1)
        with self.assertRaisesRegex(ValueError, "amplitude depth"):
            compute.gluon_event("authors", e)
        e = copy.deepcopy(self.doc["events"]["archived"])
        e["per_helicity_uv"]["qqbar"][1]["helicity"] = e["per_helicity_uv"]["qqbar"][0][
            "helicity"
        ]
        with self.assertRaisesRegex(ValueError, "every helicity"):
            compute.gluon_event("archived", e)

    def test_corrupted_scientific_input_rejected_before_replay(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "inputs.json"
            p.write_bytes((HERE / "fixtures/inputs.json").read_bytes() + b" ")
            with self.assertRaisesRegex(ValueError, "digest mismatch"):
                compute.load_inputs(p)

    def test_both_exact_printed_leading_poles_and_quoted_paper_errors(self):
        d = copy.deepcopy(self.doc)
        row = d["agarwal_primary"][
            "all_transcribed_centres_and_original_quoted_errors_matched"
        ][0]
        row["printed"] = row["printed"].replace("-", "+")
        with self.assertRaisesRegex(ValueError, "printed result"):
            compute.agarwal(d)


if __name__ == "__main__":
    unittest.main()
