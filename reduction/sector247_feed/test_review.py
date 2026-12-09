"""Negative controls for the independent review and historical-file comparator."""

import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import campaign_compare
import review_check as check


class IndependentReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.audit = json.loads((check.feed.HERE / "review.json").read_bytes())
        cls.feed = json.loads((check.feed.HERE / "feed.json").read_bytes())

    def test_independent_records(self):
        check.check_contractions(self.feed, self.audit)
        check.check_controls(self.feed, self.audit)
        check.check_field(self.audit)
        check.check_overlap(self.audit)

    def test_component_errors(self):
        bad = copy.deepcopy(self.feed)
        whole = bad["ordering_dependent_diagnostics"]["k"]["n_l0"]
        whole["direct"]["whole_word_19_rows"]["finite_s4_s0_abs_difference"] = whole[
            "total"
        ]["whole_word_19_rows"]["finite_s4_s0_abs_difference"]
        with self.assertRaisesRegex(ValueError, "direct/whole/finite gap"):
            check.check_contractions(bad, self.audit)

    def test_curvature_and_induced_control(self):
        for c, label in (("total", "quadratic_term"), ("induced", "L78_minus_L68")):
            bad = copy.deepcopy(self.feed)
            bad["controls"]["D0496_spin_fit"][c][label]["fixed_top_rows"]["s4"]["raw"][
                -1
            ] = "0"
            with self.subTest(c=c), self.assertRaisesRegex(ValueError, f"{c}/{label}"):
                check.check_controls(bad, self.audit)

    def test_four_plan_residue_and_open_label(self):
        bad = copy.deepcopy(self.audit)
        cn = bad["four_plan_check"]["top215_invariance_across_full_and_konly_plans"]
        proof = cn["full_alt_vs_k_default"]["nonzero_master_coeffs_n_l1_total_re"]
        proof[next(iter(proof))] += 1
        with self.assertRaisesRegex(ValueError, "fresh-field projection"):
            check.check_field(bad)
        bad["native254_mask246_words"].pop()
        with self.assertRaisesRegex(ValueError, "Shared mask-246"):
            check.check_overlap(bad)

    def test_timing_comparator_preserves_science(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "plan247.json", Path(tmp) / "result.json"

            def put(p, seconds, points=1, passed=True):
                p.write_text(
                    json.dumps(
                        {
                            "seconds": seconds,
                            "engine_receipt": json.dumps(
                                {"points": points, "wall_seconds": seconds}
                            ),
                            "exact_vs_modular_engine": {"passed": passed},
                        }
                    )
                )

            put(a, 2)
            put(b, 3)
            campaign_compare.compare(a, b)
            for points, passed in ((2, True), (1, False)):
                put(b, 3, points, passed)
                with (
                    self.subTest(points=points),
                    self.assertRaisesRegex(ValueError, "differs"),
                ):
                    campaign_compare.compare(a, b)


if __name__ == "__main__":
    unittest.main()
