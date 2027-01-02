"""The comparison of two calculations, the words of an answer, and the events."""
import os
import random
import sys
import tempfile
import unittest
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import collect  # noqa: E402
import events  # noqa: E402


def result(values, errors=1e-20, masters=((1, 0), (1, 1))):
    return {
        "masters": [list(m) for m in masters],
        "I": [[value] for value in values],
        "report": {"relative_errors": [[errors] for _ in values]},
    }


class Comparison(unittest.TestCase):
    def test_hexadecimal_numbers(self):
        for text, value in (("1.8", 1.5), ("-ff.4@1", -4084), ("0", 0), ("a@-2", 10 / 256)):
            n, power = collect.number(text)
            self.assertEqual(Fraction(n) * Fraction(2) ** power, Fraction(value), text)

    def test_a_small_change_is_seen_in_another_order(self):
        one = "1." + "0" * 30
        first = result([(one, "0"), ("-2.5", "3@-5")])
        second = result([("-2.5", "3@-5"), ("1." + "0" * 15 + "1", "0")], masters=((1, 1), (1, 0)))
        worst, over = collect.compare(first, second)
        self.assertAlmostEqual(worst / 16.0**-16, 1, places=6)
        self.assertAlmostEqual(over / (16.0**-16 / 2e-20), 1, places=6)
        self.assertEqual(collect.compare(first, first), (0.0, 0.0))

    def test_zero_against_a_number(self):
        self.assertEqual(collect.difference(("0", "0"), ("0", "0")), 0)
        self.assertEqual(collect.difference(("1", "0"), ("0", "0")), float("inf"))


class Answer(unittest.TestCase):
    def test_without_results_the_table_says_why(self):
        answer = {
            "results": [], "poles": [], "guarded": False, "refused": [{"chart": "a", "why": "b"}],
            "not_met": ["qqbar: 1 chart\ngave no result"], "paths": {"systems": 3, "crossed": 1, "not_tested": 2},
        }  # fmt: skip
        row = collect.of_answer(answer, "qqbar")
        self.assertNotIn("value", row)
        self.assertEqual(row["not_met"], "qqbar: 1 chart gave no result")
        self.assertEqual(row["paths"], "crossed 1, not_tested 2")
        self.assertEqual(row["refused_charts"], 1)


class Expected(unittest.TestCase):
    def test_other_values_are_named(self):
        with tempfile.TemporaryDirectory() as folder:
            self.assertEqual(collect.compare_expected(folder, {}), [])
            with open(os.path.join(folder, "expected.json"), "w", encoding="utf-8") as f:
                f.write('{"a": "1", "b": "2", "c": "3"}')
            sound = {"a": {"values_sha256": "1"}, "b": {"values_sha256": "x"}}
            self.assertEqual(collect.compare_expected(folder, sound), ["b"])


class Events(unittest.TestCase):
    def test_known_pair_masses(self):
        at = events.shape([Fraction(x) for x in ("557/10", "-451/20", "-249/20", "-41/4", "-126/5")])
        self.assertAlmostEqual(at[0], 17.05)
        self.assertAlmostEqual(at[1], 21.90)

    def test_events_are_physical(self):
        draw = random.Random(3)
        for _ in range(200):
            self.assertTrue(events.physical(events.event(draw, 700.0)))
        self.assertFalse(events.physical([Fraction(x) for x in ("12", "-9", "-19/5", "-1/100", "-73/25")]))


if __name__ == "__main__":
    unittest.main()
