"""Adversarial changes to the physical sign, column mapping, and freeze provenance."""

import copy
import json
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import recurrence
import replay


class Controls(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.records = replay.read("records.json.gz")
        cls.defs = {
            p: json.loads(cls.records[k])["channels"]
            for p, k in [
                ("archived", "frozen/definitions.json"),
                ("1tev", "frozen/definitions_1tev.json"),
            ]
        }
        cls.freezes = [replay.read("freeze-1.json"), replay.read("freeze-2.json")]

    def test_same_masses_do_not_make_shared_columns(self):
        d = copy.deepcopy(self.defs["archived"])
        m = d["qqbar"]["masters"]
        self.assertEqual(m["31"]["masses"], m["32"]["masses"])
        m["31"], m["32"] = m["32"], m["31"]
        with self.assertRaisesRegex(ValueError, "routing"):
            replay.get_mapping(d)

    def test_reject_opposite_shifted_term(self):
        key = "results/raw/gg-38-archived-rec_2_1e-08_2e+06.json"
        raw = json.loads(self.records[key])
        d = self.defs["archived"]["gg"]
        m = d["masters"]["38"]
        A, H = recurrence.components(raw, m, d["point"], self.records)
        wrong = (-A[2] - H[2]) / 2
        raw["laurent"]["2"] = [wrong.real, wrong.imag]
        with self.assertRaisesRegex(ValueError, "recurrence differs"):
            recurrence.verify(raw, m, d["point"], self.records)

    def test_reject_shifted_column_pinch_weights(self):
        key = "results/raw/gg-38-archived-rec_2_1e-08_2e+06.json"
        raw = json.loads(self.records[key])
        b = raw["info"]["b"]
        b[0], b[1] = b[1], b[0]
        d = self.defs["archived"]["gg"]
        with self.assertRaisesRegex(ValueError, "S b"):
            recurrence.verify(raw, d["masters"]["38"], d["point"], self.records)

    def test_postfreeze_refinement_cannot_replace_frozen_primary(self):
        freezes = copy.deepcopy(self.freezes)
        ref = json.loads(
            self.records[
                "results/postfreeze/gg-72-archived-recp_2_1e-07_2e+07_1.2e+06.json"
            ]
        )
        freezes[0]["masters"]["gg:72:archived"]["laurent"] = ref["laurent"]
        with self.assertRaisesRegex(ValueError, "Primary Laurent"):
            replay.collect(freezes, self.records, self.defs)

    def test_fourth_taylor_coefficient_reaches_eps2(self):
        # Nonzero double pole isolates the fourth Taylor coefficient in the finite order +2.
        L = {p: complex(int(p == -2)) for p in replay.POWERS}
        wrong = replay.wrong_values(L, 2)
        g = 0.5772156649015328606
        z2, z3, z4 = math.pi**2 / 6, 1.2020569031595942854, math.pi**4 / 90
        self.assertAlmostEqual(
            wrong["extra_gamma_1plus"].real,
            g**4 / 24 + g * g * z2 / 4 + g * z3 / 3 + z2 * z2 / 8 + z4 / 4,
        )
        self.assertAlmostEqual(
            wrong["extra_r_gamma"].real,
            g**4 / 24 - g * g * z2 / 4 + 7 * g * z3 / 3 + z2 * z2 / 8 - 13 * z4 / 4,
        )


if __name__ == "__main__":
    unittest.main()
