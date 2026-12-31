"""The progress block, its data file and its refresh script. Run from dashboard with python -B -m unittest discover -s tests."""
from copy import deepcopy
from html import unescape
from html.parser import HTMLParser
import io
import json
from contextlib import redirect_stdout
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import build
import progress

GLUONS = "# table\ngraph\tclass\thold\n" + "".join(f"D{i}\t{c}\t{h}\n" for i, (c, h) in enumerate([
    ("1a two sources", "-"), ("1b two sources", "HOLD: way"), ("two placements, one per set", "-"),
    ("one source (hold)", "-"), ("second source on one set only", "-"), ("two sets, one placement", "-"),
    ("one set only", "HOLD: y"), ("no value", "HOLD: x"), ("zero", "-")]))


class Folds(HTMLParser):
    """Record for each id and class whether a closed fold hides it."""
    def __init__(self):
        super().__init__()
        self.depth, self.opened, self.hidden = 0, 0, {}

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "details":
            self.depth += 1
            self.opened += "open" in attrs
        for key in ("id", "class"):
            if attrs.get(key):
                self.hidden.setdefault(attrs[key], self.depth > 0)

    def handle_endtag(self, tag):
        self.depth -= tag == "details"


class Progress(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.page = build.read_progress()
        cls.html = build.render(*build.read_inputs())
        cls.block = cls.html.split('<section id="progress">')[1].split("</section>")[0]

    def item(self, name, page=None):
        return next(i for i in (page or self.page)["items"] if i["id"] == name)

    def test_built_page_is_current(self):
        self.assertEqual((build.ROOT / "index.html").read_text(encoding="utf-8"), self.html)

    def test_block_comes_first_and_old_text_is_folded(self):
        places = [self.html.index(x) for x in ("<h1>", '<section id="progress">', '<section id="results">',
                                               '<aside>', '<section id="works">', '<section id="underway">')]
        self.assertEqual(places, sorted(places))
        self.assertNotIn("<p", self.html.split("<h1>")[1].split('<section id="progress">')[0])
        folds = Folds()
        folds.feed(self.html)
        self.assertEqual((folds.depth, folds.opened), (0, 0))
        for name in ("works", "underway", "gg", "blind-verdict", "start-errors", "log"):
            self.assertTrue(folds.hidden[name], name)
        for name in ("progress", "results", "details"):
            self.assertFalse(folds.hidden[name], name)

    def test_bars_say_the_same_in_numbers_and_to_readers(self):
        bars = [i for i in self.page["items"] if "steps" not in i and i["state"] != "done"]
        self.assertEqual(self.block.count('role="progressbar"'), len(bars) + 3)
        for i in bars:
            row = self.block.split(f'id="p-{i["id"]}"')[1].split("</div>\n      <p>")[0]
            text = f'{i["done"]:,} of {i["total"]:,} {i["unit"]}'
            for part in (f'<span class="num">{text}</span>', f'<strong>{100*i["done"]//i["total"]}%</strong>',
                         f'aria-valuenow="{i["done"]}"', f'aria-valuemax="{i["total"]}"', 'aria-valuemin="0"',
                         f'aria-valuetext="{text} done'):
                self.assertIn(part, row)
            self.assertEqual("being checked" in row, i["running"] > 0)
            shown = self.block.split(f'id="p-{i["id"]}"')[1]
            for key in ("missing_text", "expected_text"):
                self.assertIn(build.words(i[key]), shown)

    def test_steps_open_points_and_accuracy(self):
        for i in self.page["items"]:
            for step in i.get("steps", ()):
                self.assertIn(f'<span class="label">{build.STEP_WORDS[step["state"]]}</span><span>{build.words(step["text"])}', self.block)
        blind = self.item("gluon-light")["missing_text"]
        for word in ("first blind test (24 December) FAILED", "second is INCOMPLETE"):
            self.assertIn(word, blind)
        self.assertIn(build.ACCURACY, self.block)
        for name in self.page["finished"]:
            self.assertIn(f"<li>{build.words(name)}</li>", self.block)

    def test_highest_power_pole_test_is_shown_with_its_limits(self):
        poles = self.item("gluon-poles")
        self.assertIn(dict(text="No closed top loop, highest power: PASS on 30 December, all four poles", state="done"), poles["steps"])
        for term in ("500 and 693 GeV", "poles only", "nothing about the finite part", "no blind test", "blind tests concern one light-quark loop", "64 of the 154 were compared", "calculated in the same way", "not independent of each other", "same input values",
                     "errors that cancel in the sum are not seen", "283 of 350", "154 of 338", "widened the limits",
                     "after the sizes of the errors were known", "before the new differences"):
            self.assertIn(term, poles["missing_text"])
        self.assertLessEqual(poles["missing_text"].count(". ") + 1, 4)
        self.assertTrue(any("693" in g["title"] and g["id"] == "gluon-693" for g in self.page["groups"]))
        self.assertIn(dict(text="Pole test without a closed top loop, highest colour power: PASS on 30 December, all four poles", state="done"), self.item("gluon-693")["steps"])
        self.assertIn("poles only", self.item("gluon-693")["missing_text"])
        for name, key in (("gluon-693", "missing_text"), ("gluon-poles", "note")):
            for term in ("o line of the pole test at the highest colour power takes a value from one of the less exact files. For 58 of its lines two files differ slightly and we do not know which one is less exact; the next table takes the difference as their error.", "The PASS stays", "covers the poles only"):
                self.assertIn(term, self.item(name)[key])
        files = self.item("gluon-files")["steps"][0]["below"]
        for term in ("to better than {9e-19} of the integral", "48 of the 340 files are less exact than others, by at most {1.8e-19} of an integral", "For 67 more there is a difference of at most {5e-22}, and we do not know which side is less exact", "For 225 no difference above {1e-27} was found", "None of these numbers reaches the limit of the old test, {9e-19}", "calculating what this means for the graphs"):
            self.assertIn(term, files)
        self.assertEqual(48 + 67 + 225, 340)
        # The old sentence was wrong. It is named as a correction and stands nowhere as a fact.
        self.assertNotIn("The 340 files at 693 GeV are those behind", self.block)
        self.assertNotRegex(self.block, "174 of its 1,214|55 less exact files|line by line\\. ?For")
        fold = " ".join(self.item("gluon-files")["fold"])
        for term in ("No line of the pole test at the highest colour power takes a value from one of the less exact files. For 58 of its lines two files differ slightly and we do not know which one is less exact; the next table takes the difference as their error.", "The PASS of the test stays; it covers the poles only.", "Correction, 31 December: until now this page said here that the 340 files are those behind this test. That was wrong."):
            self.assertIn(term, fold)

    def test_first_number_stands_with_its_limits_and_without_its_value(self):
        card = self.block.split('id="first-number"')[1].split("</article>")[0]
        visible, fold = card.split("<details", 1)
        for name, where in (("text", visible), ("short", visible), ("agreed", fold), ("weak", fold), ("more", fold)):
            for text in self.page["result"][name]:
                self.assertIn(build.words(text), where)
            for term in build.RESULT[name]:
                page = deepcopy(self.page)
                page["result"][name] = [text.replace(term, "") for text in page["result"][name]]
                with self.subTest(term=term), self.assertRaises(ValueError):
                    build.validate_items(page)
        self.assertNotRegex(card, "have no second value|none that is usable|[Tt]wo independent tables|364 of the 630|135 |77 of the 630|553 of the 630|541|under way")
        self.assertNotIn("estimated error", " ".join(self.page["result"]["agreed"]))
        self.assertEqual((248 + 382, 229 + 64 + 69 + 20), (630, 382))
        self.assertEqual((288 + 137 + 75 + 130, 137 + 75), (630, 212))
        self.assertEqual((51 + 18, 69 + 20), (69, 89))
        # A full bar does not finish the number: it stays provisional, and its limits stay visible.
        self.assertNotRegex(card, "610|too weak to count, 22|A better one is being calculated")
        self.assertEqual((self.item("quark-steps")["state"], self.page["overview"]["rows"][0]["state"]), ("done", "provisional"))
        self.assertNotRegex(self.block, "630 of the 630|150 of its 256|under tests fixed before(?! the comparison)")
        self.assertEqual((343 + 75, 418 + 212), (418, 630))
        direct = self.item("quark-direct")
        self.assertEqual((1 + 11 + 1, direct["state"], direct["group"]), (13, "done", "quark-500"))
        for term in ("by another person with another program", "without the differential equations and without knowing our values", "all thirteen agree"):
            self.assertIn(term, direct["steps"][0]["text"])
        for term in ("one agrees to 18 digits, eleven to between 7 and 10 digits, and one to 5 digits", "the next order was compared too, to 4 digits", "For the last twelve the direct calculation itself claimed only 3 to 5 digits, and the limits of the test followed from that.", "rules were written before the comparison", "deliberately wrong candidates were refused each time", "188 of the 418 lines", "63 of the 114 lines", "22 of the 29 families"):
            self.assertIn(term, direct["missing_text"])
        for term in ("for these integrals only", "does not test the reduction, the numerators, the fit in ε or the other integrals of a line", "About 50 of the 114 weakest lines cannot be reached"):
            self.assertIn(term, direct["note"])
        # The limit stands beside the result, in the same size and outside every fold.
        shown = self.block.split('id="p-quark-direct"')[1].split("</div>")[0]
        self.assertIn(f'<p>{build.words(direct["missing_text"])}</p><p>{build.words(direct["note"])}</p>', shown)
        self.assertNotIn("<details", shown)
        reduction = self.item("quark-reduction")
        self.assertEqual((reduction["state"], reduction["group"]), ("done", "quark-500"))
        for term in ("All 418 entries that were calculated with differential equations", "the same reduced coefficients, at five samples modulo a prime number"):
            self.assertIn(term, reduction["steps"][0]["text"])
        self.assertEqual(reduction["missing_text"], "Not covered by this: the decimal coefficients, the projector, the colour factors and the integrals.")
        shown = self.block.split('id="p-quark-reduction"')[1].split("</div>")[0]
        self.assertIn(f'<p>{reduction["missing_text"]}</p>', shown)
        self.assertNotIn("<details", shown)
        # What both numbers mean stands in both cards.
        self.assertIn("not yet the physical result", visible)
        for term in ("no light-quark loops, closed top loops included, top and Higgs widths zero, the same scheme and scale", "not yet the physical result"):
            self.assertIn(term, self.item("gluon-number")["missing_text"])
        self.assertEqual(630 + 48, 678)
        self.assertIn(dict(text="Table of the first values put together twice, separately: the same in all 678 lines (630 nonzero and 48 zero; the 205 lines with a closed top loop are not in this table)", state="done"),
                      self.item("quark-steps")["steps"])
        self.assertEqual(self.item("quark-steps")["steps"][-1],
                         dict(text="Better second values for the last 20 lines, where the earlier ones were too weak to count: all agree (since 31 December, 00:00 UTC; 69 others got one on 30 December)", state="done"))
        self.assertLess(self.block.index("not a cross section"), self.block.index('class="cards"'))
        # Numbers in powers of ten: the working goal is the only one, so no value or size of the sum is given.
        self.assertEqual(re.findall(r"\{[^{}]*\d[^{}]*\}", json.dumps(self.page["result"])), ["{6e-10}"])
        for word in ("sign", "positive", "negative", "Re ", "Im "):
            self.assertNotRegex(json.dumps(self.page["result"]).replace("no sign of an error", ""), rf"\b{word}")

    def test_published_numbers_say_what_differs_and_what_is_not_secured(self):
        item = self.item("published")
        card = self.block.split('id="g-published"')[1].split("</article>")[0]
        for term in ("One of nine finite parts does not agree.", "three colour structures at three events: {CF}, the part with the colour factor of a quark; {CA}, the part with the colour factor of a gluon; and {d33}", "The {d33} part at the first event",
                     "3.1 times the sum of both errors as stated on 24 December (limit 3)", "With our present, very cautious bound this test would be open; we keep it as a difference, because a second calculation with another program gives the same value.",
                     "share the event, the list of graphs and the formulas", "We do not know the cause", "comparison of 24 December", "in six of the nine parts ({CA} and {d33} at each event)",
                     "not the published error, limits what the agreement can show"):
            self.assertIn(term, item["missing_text"])
        for term in ("a prediction made from one-loop amplitudes", "for all poles at all three events", "in five of nine cases ({d33} at each event, {CA} at the first two)", "seen but not secured",
                     "{d33} at {eps2} at the second event, misses the prediction by 7 times its quoted error", "2 per cent of our general tolerance", "more than 2.7 quoted errors", "For the {CF} and {CA} poles this prediction uses constants from the same paper"):
            self.assertIn(term, item["note"])
        self.assertLess(card.index(build.words(item["missing_text"])), card.index(build.words(item["note"])))
        self.assertIn('<span class="tag">Corrected on 30 December</span>', card)
        for old in ("does not come from our integrals", "M9290afcf03"):
            self.assertNotIn(old, self.html)
        for new in ("So a second program gives the same value. Both calculations share the event, the list of graphs and the formulas.", "error bound is too large in five of nine cases to secure this agreement"):
            self.assertIn(new, self.html)
        # The two wrong statements of the page before stand only in the correction in the log.
        log = self.html.index('id="log"')
        for wrong in ("six of nine", "Six of nine", "three are open", "three open", "unexplained differences at"):
            self.assertNotIn(wrong, self.html[:log])
        self.assertEqual(self.html.count("six of nine"), 1)

    def test_overview_stands_before_every_text_and_is_short(self):
        view = self.page["overview"]
        before, rest = self.block.split('<div class="overview">')
        self.assertNotIn("<p>", before)
        self.assertNotIn("<details", before)
        self.assertLess(self.block.index('class="overview"'), self.block.index('class="lead"'))
        piece = rest.split('id="still-running"')[0]
        self.assertNotIn("<details", piece)
        self.assertLessEqual(len(unescape(re.sub(r"<[^>]*>", " ", piece)).split()), 255)
        self.assertIn('<a href="#finished">Finished</a>: tree level,', piece)
        self.assertEqual(self.html.count('id="finished"'), 1)
        self.assertEqual([row["state"] for row in view["rows"]], ["provisional", "running", "running", "running", "problem", "problem", "none"])
        lines = piece.split("<li ")[1:]
        self.assertEqual(len(lines), 7)
        for row, line in zip(view["rows"], lines):
            self.assertIn(f'<a href="#{row["link"]}">{row["name"]}</a><b>{build.OVERVIEW[row["state"]]}</b>', line)
            self.assertEqual(self.html.count(f'id="{row["link"]}"'), 1)
            self.assertIn(build.words(row["next"]), line)
            self.assertEqual("progressbar" in line, row["bar"] is not None)
            self.assertEqual("%</strong>" in line, row["bar"] is not None)
        steps = self.item("gluon-number")["steps"]
        values = self.item("gluon-values")
        for line, done, total in ((lines[0], 630, 630), (lines[1], values["done"], values["total"]),
                                  (lines[2], sum(s["state"] == "done" for s in steps), len(steps))):
            self.assertIn(f"{done:,} of {total:,} ", line)
            self.assertIn(f'aria-valuenow="{done}"', line)
            self.assertIn(f'width:{100 * done / total:.2f}%', line)
        second = self.item("gluon-second")
        self.assertIn(f'<p class="also">{second["done"]:,} of {second["total"]:,} nonzero values have a second value (table 188, 04:13 UTC)</p>', lines[1])
        self.assertIn("steps of different size", lines[2])
        self.assertIn("Highest colour power: pole test PASS (poles only). 481 graphs set aside", lines[3])
        self.assertIn("First blind test FAILED, second INCOMPLETE. All 407 graphs computed", lines[4])
        self.assertIn("Waits for a decision on a third blind test", lines[4])
        self.assertIn("One of nine finite parts differs from the published value", lines[5])
        for line in lines[4:]:
            self.assertNotIn("meter", line)
        self.assertEqual([s["state"] for s in self.item("published")["steps"]], ["done", "open", "open"])
        self.assertIn("not the way to a cross section", piece)
        for k, changes in ((0, dict(bar=dict(done=553, total=630))), (0, dict(state="done")), (1, dict(link="nowhere")), (1, dict(state="good")),
                           (1, dict(next="")), (4, dict(bar=dict(steps="gluon-light"))), (4, dict(state="running")), (4, dict(text="All computed")), (5, dict(state="running")), (5, dict(bar=dict(done=6, total=9))), (6, dict(bar=dict(done=0, total=1))), (1, dict(also=dict(item="gluon-second", text=""))), (4, dict(also=dict(item="gluon-second", text="x")))):
            page = deepcopy(self.page)
            page["overview"]["rows"][k].update(changes)
            with self.subTest(row=k, changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_second_calculations_at_the_finite_order_keep_their_limits(self):
        item = self.item("gluon-finite-second")
        self.assertEqual(319 + 44, 363)
        for term in ("363 graphs where poles test little (319 without a pole, 44 with two closed top loops)", "The 44 are not among the 3,077"):
            self.assertIn(term, item["missing_text"])
        self.assertEqual([n for _, n in item["parts"]["rows"]], [52, 161, 141, 2, 3, 4])
        self.assertEqual(sum(n for _, n in item["parts"]["rows"]), item["parts"]["total"])
        shown = self.block.split('id="p-gluon-finite-second"')[1].split('id="p-gluon-poles"')[0]
        for name, n in item["parts"]["rows"]:
            self.assertIn(f'<th scope="row">{name}</th><td>{n}</td>', shown)
        self.assertLess(shown.index("</table>"), shown.index("No comparison of those made disagrees"))
        for term in ("Every integral that can matter by the rule above has a second calculation", "for 68 of these graphs some integrals only by a weaker comparison", "36,001 of 39,875", "In 4 of these graphs an integral with a large contribution was calculated once", "32 of 2,177 two-loop graphs", "counted with the new rule"):
            self.assertIn(term, shown)
        self.assertEqual({s["state"] for s in item["steps"]}, {"done"})
        self.assertNotRegex(json.dumps(item), r"(?<![,\d])(?:105|92|158|124|64|62|157|155|97|176|60|70|90)\b|calculated twice|In 12 graphs|four graphs")
        for changes in (dict(total=362), dict(rows=[]), dict(note=""), dict(extra=1)):
            page = deepcopy(self.page)
            self.item("gluon-finite-second", page)["parts"].update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)
        self.assertIn(dict(text="A second calculation named for each of the 319 graphs without a pole: list made, gaps named; the graphs still without a value follow with the last graphs", state="running"),
                      self.item("gluon-number")["steps"])

    def test_second_reduction_and_stored_values_keep_their_limits(self):
        item = self.item("gluon-reduction")
        self.assertEqual((item["done"], item["total"], item["done"] + 64), (2113, 2177, 2177))
        self.assertLessEqual(item["total"], self.item("gluon-values")["done"])
        for term in ("none disagrees", "64 are not compared yet", "Count of 31 December, 04:15 UTC, for the 2,177 nonzero two-loop graphs that have a value.", "The second person has not read this newest count yet.", "modulo large prime numbers", "three values of ε", "one event", "neither the integrals nor the expressions before the reduction"):
            self.assertIn(term, item["missing_text"])
        stored = self.item("gluon-stored")
        self.assertIn('all 2,860 nonzero values that existed at 500 GeV at 07:16 UTC', stored["steps"][0]["text"])
        self.assertIn("not that the integrals are right", stored["missing_text"])
        self.assertNotRegex(self.block, "being listed|has changed nothing so far")
        self.assertIn("for all quark and gluon runs that the faulty search had cleared", self.block)

    def test_running_calculations_come_from_one_table(self):
        r = self.page["running"]
        piece = self.block.split('id="still-running"')[1].split("</article>")[0]
        self.assertLess(self.block.index('class="overview"'), self.block.index('id="still-running"'))
        self.assertLess(self.block.index('id="still-running"'), self.block.index('class="lead"'))
        self.assertNotIn("<details", piece)
        shown = rest = piece
        fold = piece.split("<h4>The calculations that are still running")[1].split("</p><p>Finished since")[0]
        self.assertLess(piece.index('class="split"'), piece.index("<h4>The calculations that are still running"))
        self.assertLess(piece.index("<h4>The calculations that are still running"), piece.index("Quark lines: arrived"))
        values = self.item("gluon-values")
        waiting = sum(row["graphs"] for row in r["rows"])
        here = r["total"] - waiting
        late = values["total"] - values["done"] - waiting
        self.assertGreaterEqual(late, 0)
        self.assertEqual(f"{late} of the graphs that have arrived are not in it yet" in shown, late > 0)
        self.assertEqual((r["total"], r["quarks"]["lines"], r["finished"]["graphs"]), (134, 20, here))
        self.assertGreaterEqual(here, 26)
        # The bar on top: three parts that add up, each number in words too, no colour for a part that is empty.
        checks = sum(row["graphs"] for row in r["rows"] if row["phase"] == "checks")
        q = r["quarks"]
        self.assertIn(f"Arrived {here} of 134, {134 - here} still missing", shown)
        self.assertIn(f"Quark lines: arrived {q['arrived']} of 20, {20 - q['arrived']} still missing", shown)
        self.assertLess(shown.index('class="split"'), shown.index("<table>"))
        bars = shown.split('<div class="split" ')[1:]
        self.assertEqual(len(bars), 2)
        for bar, parts in zip(bars, ((here, checks, waiting - checks), (q["arrived"], q["checks"], 20 - q["arrived"] - q["checks"]))):
            bar, keys = bar.split("</ul>")[0].split("</div>")
            self.assertEqual(sum(parts), 134 if "gluon graphs" in bar else 20)
            self.assertEqual([int(n) for n in re.findall(r'style="flex:(\d+)"', bar)], [n for n in parts if n])
            self.assertEqual([int(n) for n in re.findall(r"<strong>(\d+)</strong>", keys)], list(parts))
            for n, text in zip(parts, ("arrived", "in the last step and final checks", "still being calculated")):
                self.assertIn(f"<strong>{n}</strong> {text}", keys)
                self.assertIn(f"{n} {text}", bar.split("aria-label=")[1].split(">")[0])
        self.assertIn(f"<p>{build.quark_text(q, r['now'])}</p>", shown)
        for changes, term in ((dict(arrived=0, checks=0, early="2027-01-01T05:00:00Z", full="2027-01-01T05:30:00Z"), f"Both calculations were in stage {q['stage']} of at most {q['stages']} at "),
                              (dict(arrived=0, checks=20, early=None, full=None), "are being compared with the first ones; until then they do not count."), (dict(arrived=20, checks=0, early=None, full=None), "All 20 lines now have a better second value")):
            self.assertIn(term, build.quark_text(dict(q, **changes), r["now"]))
        page = deepcopy(self.page)
        page["running"]["quarks"].update(arrived=0, checks=20, early=None, full=None)
        build.validate_items(page)
        page["running"]["quarks"].update(checks=19)
        with self.assertRaises(ValueError):
            build.validate_items(page)
        n = r["finished"]["calculations"]
        self.assertIn(f"Finished since {build.hour_of(r['finished']['since'], r['now'])}: {n} calculations, {here} graphs arrived.</p>", shown)
        # An hour of another day never stands without its day.
        self.assertEqual([build.hour_of("2026-12-30T11:00:00Z", now) for now in ("2026-12-30T22:58:00Z", "2026-12-31T00:15:00Z")], ["11:00", "30 December, 11:00"])
        # The sentence on the early tests is counted from the rows.
        tests = [x["test"] for x in r["rows"] if x["phase"] != "checks"]
        self.assertEqual((len(tests), sum("said no" in x for x in tests)), (2, 2))
        self.assertIn("<caption>Gluon graphs that are expected to have arrived, of 134</caption>", shown)
        table = shown.split("<tbody>")[1].split("</tbody>")[0].split("</tr>")[:-1]
        self.assertEqual(len(table), len(r["times"]) + 1)
        self.assertTrue(table[0].endswith(f'<div class="meter"><span class="did" style="width:{100 * here / 134:.1f}%"></span></div></td><td>{here}</td><td>{here}</td><td>{here}</td>'))
        for when, row in zip(r["times"], table[1:]):
            full, early = (here + sum(x["graphs"] for x in r["rows"] if x[case] <= when) for case in ("full", "early"))
            late = here + sum(x["graphs"] for x in r["rows"] if x["late"] <= when)
            self.assertTrue(row.endswith(f"<td>{early}</td><td>{full}</td><td>{late}</td>"))
            # Only graphs that have arrived get the colour for finished work.
            widths = {name: float(width) for name, width in re.findall(r'<span class="(\w+)" style="width:([\d.]+)%">', row)}
            self.assertEqual(widths, {name: float(f"{100 * k / 134:.1f}") for name, k in (("did", here), ("late", late - here), ("full", full - late), ("early", early - full)) if k})
        self.assertTrue(table[-1].endswith("<td>134</td><td>134</td><td>134</td>"))
        # The faster case comes first, because the text calls it the first one.
        fast, middle, slow = (f"<strong>{c['short']}</strong>: {c['name']}. All there by {build.day_time(max(build.instant(row[k]) for row in r['rows']))}." for k, c in ((k, r["cases"][k]) for k in ("early", "full", "late")))
        self.assertLess(shown.index(fast), shown.index(middle))
        self.assertLess(shown.index(middle), shown.index(slow))
        self.assertEqual([(c["short"], c["name"]) for c in (r["cases"][k] for k in ("early", "full", "late"))],
                         [('Fast case', 'every next early test says yes'), ('Middle case', 'no early test says yes, at the mean speed since 02:00'), ('Slow case', 'no early test says yes, and the machine is fuller (500 seconds per point, set by hand, not measured)')])
        self.assertLess(shown.index(f">{r['cases']['early']['short']}</th>"), shown.index(f">{r['cases']['full']['short']}</th>"))
        self.assertLess(shown.index(f">{r['cases']['full']['short']}</th>"), shown.index(f">{r['cases']['late']['short']}</th>"))
        # The three parts as the picture must show them at one glance, and the quark side full.
        self.assertEqual((here, checks, waiting - checks, q["arrived"], q["lines"]), (114, 0, 20, 20, 20))
        for term in ('“Arrived” means that a value exists after its final checks. It does not mean a separate check: none of these 114 graphs has a second value yet.', 'In short: the last graph is expected between about 06:15 and 12:00 on 31 December, more likely around 10:00 (state of 04:17).', 'Since the last page eight graphs arrived: five at 03:40 and three at 04:13. The two calculations that are left have said no at every early test so far, nine times each.', 'In the middle case the 12 graphs come about 08:45 and the last 8 about 10:00. The hours include about two hours for the last step, the tests and the reading by a second person (one and a quarter hours in the fast case).', 'The last page gave about 11:15, and 12:45 on a fuller machine. It is earlier now because the points took less time than that forecast assumed.'):
            self.assertIn(term, shown)
        self.assertNotRegex(piece, "truth|this morning|overloaded|freeze|opening|Bad case|Good case")
        for term in ("First complete gluon number at the earliest one day after the last graph: 1 January at the very earliest, more likely 2 January or later.", "A pole test that fails would delay it further.", "the tables are fixed", "looked at for the first time", "Forecasts, not promises. Delays are not included."):
            self.assertIn(term, rest)
        # The overview names the realistic range beside the fastest case.
        for text in (self.page["overview"]["rows"][1]["next"], values["expected_text"]):
            self.assertRegex(text, r"[Ll]ast graph between (about )?06:15 and 12:00(,| on) 31 December \(UTC, forecast of 04:17")
            self.assertIn("more likely around 10:00", text)
        self.assertEqual("Also running: direct values for" in rest, r["direct"] is not None)
        # Calculations in the final checks have a list of their own, with no bar.
        ended = [row for row in r["rows"] if row["phase"] == "checks"]
        self.assertEqual("<h4>In the last step and final checks</h4>" in shown, bool(ended))
        if ended:
            short = shown.split("<h4>In the last step and final checks</h4>")[1]
            self.assertEqual(sorted(int(n) for n in re.findall(r"<strong>(\d+) graphs?</strong>", short)), sorted(row["graphs"] for row in ended))
            self.assertEqual(short.count("<span>expected "), len(ended))
            self.assertNotIn("meter", short)
        going = [row for row in r["rows"] if row["phase"] != "checks"]
        self.assertTrue(fold.startswith(f" ({len(going)})</h4>"))
        rows = fold.split("<li>")[1:]
        self.assertEqual(len(rows), len(going))
        ordered = sorted(going, key=lambda row: (-row["graphs"], row["full"], row["early"]))
        for k, (line, row) in enumerate(zip(rows, ordered), 1):
            self.assertIn(f"<strong>Calculation {k}</strong><span>{build.waiting(row)}</span>", line)
            self.assertIn(f"at most {row['stages']}", line)
            self.assertIn("Ready ", line)
            self.assertIn(f'<p class="at">{build.words(row["test"])}</p>', line)
            # Never an empty bar, and a thin one for work before the first stage.
            way = row["phase"] == "way"
            self.assertEqual("On the way to the first stage" in line, way)
            self.assertEqual("no step count" in line, way and row["steps"] is None)
            self.assertEqual('class="meter before"' in line, way and row["steps"] is not None)
            self.assertEqual('class="meter staged"' in line, row["phase"] == "stages")
            self.assertNotIn("final checks", line)
            self.assertNotIn("width:0", line)
            at, of = row["points"]
            self.assertIn(f"Stage {row['stage'] + 1} of at most {row['stages']} is running, {at} of {of} points done", line)
            self.assertIn(f'<span class="did" style="width:{100 * at / of:.2f}%">', line)
        self.assertEqual([(row["graphs"], row["points"]) for row in ordered], [(12, [204, 240]), (8, [199, 240])])
        self.assertIn("The bar shows the share of the points, not of the time to the last graph.", fold)
        # More than three calculations go into a fold, as before.
        page = deepcopy(self.page)
        page["running"]["rows"] = [dict(row, graphs=1) for row in going for _ in range(2)]
        self.assertIn("<summary>The calculations that are still running (4)</summary>", build.running_block(page))
        self.assertIn("may stop early after stage 4 or later", fold)
        self.assertEqual(fold.count("A stage is one full round of the calculation around the point of zero auxiliary mass."), 1)
        self.assertNotRegex(piece, r"\bturns?\b")
        page = deepcopy(self.page)
        page["running"]["rows"].reverse()
        self.assertEqual(sorted(build.running_block(page)), sorted(build.running_block(self.page)))

    def test_every_part_of_the_bar_has_its_number_and_an_empty_one_is_left_out(self):
        bar, keys = build.left_bar("gluon graphs", (130, 2, 2)).split("</div>")
        self.assertIn(">130</span>", bar)
        self.assertEqual(re.findall(r">(\d*)</span>", bar), ["130", "2", "2"])
        self.assertEqual(re.findall(r">(\d*)</span>", build.left_bar("gluon graphs", (114, 0, 20)).split("</div>")[0]), ["114", "20"])
        self.assertIn("min-width:1.6em", (build.ROOT / "dashboard.css").read_text().split(".split span{")[1].split("}")[0])
        self.assertIn("<strong>2</strong> in the last step and final checks", keys)

    def test_direct_values_and_a_newer_table_are_shown_apart(self):
        page = deepcopy(self.page)
        last = max(row["full"] for row in page["running"]["rows"])
        page["running"]["direct"] = dict(graphs=4, early=last, full=last)
        build.validate_items(page)
        self.assertIn("Also running: direct values for four graphs that already have a value from interpolated integrals, all ready about", build.running_block(page))
        for bad in (dict(graphs=0, early=last, full=last), dict(graphs=4, early=last, full=page["running"]["now"]), dict(graphs=4)):
            page["running"]["direct"] = bad
            with self.subTest(direct=bad), self.assertRaises(ValueError):
                build.validate_items(page)
        page = deepcopy(self.page)
        row = next(x for x in page["running"]["rows"] if x["phase"] == "stages")
        row.update(phase="checks", stage=row["stages"], test=None, points=None)
        build.validate_items(page)
        self.assertIn(f'<strong>{row["graphs"]} graphs</strong></span><span>expected ', build.running_block(page))
        page = deepcopy(self.page)
        r = page["running"]
        gone = min(r["rows"], key=lambda row: (row["full"], row["early"]))
        r["rows"].remove(gone)
        with self.assertRaises(ValueError):
            build.validate_items(page)
        r["finished"].update(calculations=r["finished"]["calculations"] + 1, graphs=r["finished"]["graphs"] + gone["graphs"])
        build.validate_items(page)
        build.validate_open_work(page)
        values = self.item("gluon-values")
        late = values["total"] - values["done"] - sum(row["graphs"] for row in r["rows"])
        self.assertIn(f"{late} of the graphs that have arrived are not in it yet", build.running_block(page))

    def test_bad_running_calculations_are_refused(self):
        def check(page):
            build.validate_items(page)
            build.validate_open_work(page)
        check(self.page)
        at = next(k for k, row in enumerate(self.page["running"]["rows"]) if row["phase"] == "stages")
        row = self.page["running"]["rows"][at]
        for changes in (dict(graphs=row["graphs"] + 1), dict(graphs=0), dict(stage=row["stages"]), dict(phase="turns"), dict(steps=[1, 2]), dict(points=[191, 240]), dict(points=[209, 240]), dict(points=[204, 239]), dict(points=[204]), dict(name="x"), dict(test=None), dict(test=" "),
                        dict(early="2027-01-02T23:00:00Z"), dict(full="2027-01-02T20:00:00Z"), dict(late="2026-12-31T00:30:00Z"), dict(state_utc="2027-01-02T11:11:00Z")):
            page = deepcopy(self.page)
            page["running"]["rows"][at].update(changes)
            with self.subTest(row=changes), self.assertRaises(ValueError):
                check(page)
        for changes in (dict(total=133), dict(times=self.page["running"]["times"][:-1]), dict(limit="Forecasts."), dict(after="Soon."), dict(rows=[]), dict(extra=1), dict(finished=dict(self.page["running"]["finished"], graphs=0)),
                        dict(quarks=dict(self.page["running"]["quarks"], lines=19)), dict(quarks=dict(self.page["running"]["quarks"], arrived=1)), dict(quarks=dict(self.page["running"]["quarks"], checks=21)),
                        dict(cases=dict(full=self.page["running"]["cases"]["full"])), dict(cases={k: c for k, c in self.page["running"]["cases"].items() if k != "late"}), dict(cases=dict(self.page["running"]["cases"], early=dict(name="x", short="")))):
            page = deepcopy(self.page)
            page["running"].update(changes)
            with self.subTest(block=changes), self.assertRaises(ValueError):
                check(page)
        page = deepcopy(self.page)
        page["overview"]["rows"][1]["next"] = "Next: last graph 31 December about 17:00 UTC (forecast)"
        with self.assertRaises(ValueError):
            check(page)

    def test_new_checks_of_the_gluon_values_keep_their_limits(self):
        numerators, gap, labels = (self.item(x) for x in ("gluon-numerators", "gluon-gap", "gluon-labels"))
        self.assertIn("2,199 of the 3,313 graphs", numerators["steps"][0]["text"])
        self.assertIn("modulo two large prime numbers, at the 500 GeV event", numerators["steps"][0]["text"])
        nonzero = self.item("gluon-second")["total"]
        for term in ("A second person formed the numerators and the colour factors, sign included, again with their own rules for all 2,169 two-loop graphs that had a value at 02:31 UTC, 31 December. All agree.", "further 873 graphs", "No pole test sees", "says nothing about the integrals", "must not be added", "3,313 entries", "44 graphs with two closed top loops", f"{nonzero + 51:,} graphs have a value", f"{nonzero + 44:,} have a value that is not zero; the 44 are among them"):
            self.assertIn(term, numerators["missing_text"])
        self.assertEqual(nonzero + 51, self.item("gluon-values")["done"])
        self.assertEqual(873 + 2177, nonzero + 44)
        self.assertEqual((3313 - 236, 2059 + 829 + 44, 829 + 44), (self.item("gluon-values")["total"], 2932, 873))
        self.assertEqual(gap["steps"][0]["state"], "done")
        lengths = self.item("gluon-steps")
        self.assertIn("28 calculations whose path had been changed on the way", lengths["steps"][0]["text"])
        self.assertIn("tests the length of the steps only", lengths["missing_text"])
        self.assertIn("measured against the points where the integrals can be singular", lengths["steps"][0]["text"])
        self.assertIn("In 16 of the 28, at least one step goes past a point where only the equations are singular", lengths["missing_text"])
        self.assertIn("93 older result files of gluon graphs got the full test of today", self.item("gluon-files")["steps"][-1]["text"])
        for term in ("369 interpolated entries more (count of 30 December, 03:52 UTC; no value uses these interpolated files any more)", "In nine of the 93 older files less than 85 per cent"):
            self.assertIn(term, self.item("gluon-files")["missing_text"])
        for term in ("same rebuilt file twice", "would not have seen a mistake there", "All 315 carried sets at 500 GeV", "calculated again separately and agree", "before their values count", "693 GeV has not been searched yet"):
            self.assertIn(term, gap["steps"][0]["text"])
        self.assertIn("all 2,932 graphs", labels["steps"][0]["text"])
        new, today, stated, count, weaker, correction = self.item("gluon-second")["note"]
        here = self.page["running"]["finished"]["graphs"]
        self.assertIn(f"The {here} new values from the last 134 graphs, of 30 December and the first hours of 31 December,", new)
        for term in ("For the 8 that came since the last page the errors are estimated.", "For four of them the errors rest on an assumption about the start values of 41 integrals, which is named in our table.", "142 have one set of sample points only.",):
            self.assertIn(term, new)
        self.assertIn(f"among the {self.item('gluon-second')['total'] - self.item('gluon-second')['done']} graphs without a second value. Each rests on one set of sample points.", new)
        for term in ("04:12 UTC", "all 2,177 nonzero two-loop graphs with a value were looked at integral by integral", "In 32 an integral with a large contribution", "In 380 some of these integrals", "In 1,765 every integral that can matter by the rule below was calculated twice"):
            self.assertIn(term, count)
        self.assertEqual((32 + 380 + 1765, 51 + 281 + 2725), (2177, 3057))
        for term in ("includes weaker comparisons", "in 640 of the 1,765", "count for the table of 02:31 UTC", "other values of ε", "auxiliary mass on other lines", "In 48 of the 1,765 graphs", "exact relation to other finished calculations", "relation inside one and the same calculation"):
            self.assertIn(term, weaker)
        for term in ("Correction, 30 December", "1,727 of 2,063", "in 290", "in 46", "too high", "rule was too narrow", "cancel strongly", "above a millionth of the finished finite part", "wider search", "A count was corrected, no value and no error.",
                     "For one and the same state of 2,069 graphs, the old rule gave 1,731 and the new one 1,688."):
            self.assertIn(term, correction)
        for term in ("four groups of related graphs (20, 2, 8 and 4 graphs)", "both sets of sample points now exist and agree", "the second person has read them", "about 85 per cent of the estimated error of the graphs with one set only"):
            self.assertIn(term, today)
        for term in ("269 graphs without a pole", "the fit in ε", "poles held at zero", "no graph moved by more than three times its stated error", "11 by about as much", "stated errors are much too large", "does not test start values, path, reduction or numerators"):
            self.assertIn(term, stated)
        # The old counts stand only in the two corrections.
        self.assertEqual((self.html.count("1,727"), self.html.count("2,067")), (2, 0))
        outside, sign = self.item("gluon-outside"), self.item("gluon-sign")
        for term in ("380 one-loop integrals of six graphs", "COLLIER", "within one in a million", "the sixth was not finished"):
            self.assertIn(term, outside["steps"][0]["text"])
        self.assertIn("does not test numerators, colour or the reduction", outside["missing_text"])
        for term in ("only one-loop integrals (products and insertions), so no two-loop integral was tested", "covers only the orders {eps2}, {eps1} and ε⁰"):
            self.assertIn(term, outside["missing_text"])
        self.assertIn("No pole test can see its sign", sign["steps"][0]["text"])
        self.assertIn("checked the formula and its sign in both programs, not the numbers put into it", sign["missing_text"])
        self.assertIn("have a common ancestor in the first and the second calculation. A fault there could be in both.", next(x for x in self.page["result"]["agreed"] if "For all 630 nonzero lines" in x))
        self.assertNotIn("not looked at yet", self.block)
        for text in (new, today, stated, count, weaker, correction):
            self.assertIn(f"<p>{build.words(text)}</p>", self.block)
        page = deepcopy(self.page)
        for bad in ("", [], ["x", ""]):
            self.item("gluon-second", page)["note"] = bad
            with self.subTest(note=bad), self.assertRaises(ValueError):
                build.validate_items(page)
        number = self.item("gluon-number")
        # No value rests on interpolated integrals any more. The ten graphs that did stand in the past.
        ten = next(x for x in self.item("gluon-values")["fold"] if x.startswith("Ten graphs had a value"))
        self.assertIn("no value rests on interpolated integrals any more", ten)
        self.assertIn("All ten have direct values now", ten)
        direct = next(s for s in number["steps"] if s["text"].startswith("Direct values for the ten graphs"))
        self.assertEqual(direct["state"], "done")
        self.assertIsNone(self.page["running"]["direct"])
        self.assertNotRegex(self.block, "the other two are|those with interpolated integrals|graphs now have direct values")
        self.assertNotIn("have read the names and tables", self.block)
        self.assertEqual(45 + 14 + 13, 72)
        self.assertIn("45 were stopped by both programs, 14 by one of them only, 13 by neither.", " ".join(s["text"] for s in number["steps"]))
        accept = next(s for s in number["steps"] if "below" in s)
        self.assertEqual((accept["text"], accept["state"]), ("Both programs accept the names and tables of the real list", "done"))
        self.assertIn("Correction, 30 December: one of the two programs would have refused", accept["below"])
        self.assertIn(f'{accept["text"]}<span class="below">{accept["below"]}</span>', self.block)
        for term in ("another check stops every one of them", "21 graphs with a value are not covered"):
            self.assertIn(term, number["missing_text"])

    def test_errors_and_start_values_keep_their_limits(self):
        errors, gluons, quarks = (self.item(x) for x in ("pole-errors", "gluon-starts", "quark-starts"))
        for term in ("error used for the test", "0.09 per cent", "0.0065 per cent", "older, much wider error tables", "4 of 128 sums of errors at 500 GeV are above the tolerance", "it was 4 on the last page too", "would test little", "These are sums of stated errors, not failed pole tests.", "All 4 are without a closed top loop and at the pole {eps1}: at {N3} and at {N1}, each for both colour orders at tree level", "The largest is 5.6 times the tolerance; on the last page it was about 3 times. It rose because two of the new graphs have large stated errors.", "None of the four has a test yet",
                     "counts three times in every graph that has one set of sample points", "210 times", "PASS results do not change"):
            self.assertIn(term, errors["missing_text"])
        self.assertNotRegex(self.block, "12 of 128|being calculated again\\.")
        total = self.item("gluon-error")
        self.assertEqual((total["state"], [s["state"] for s in total["steps"]]), ("running", ["done", "waiting"]))
        self.assertIn(f"{self.item('gluon-values')['done']:,} graphs that have a value", total["steps"][0]["text"])
        for term in ("is about {6.4e-11} GeV⁻² (all errors added linearly over all 3,057 graphs that have a value", "The 20 missing graphs are not in it.", "the whole part without light-quark loops", "only {1.6e-14} GeV⁻²", "The largest contributions are errors of the fit in ε in graphs with one set of sample points.", "an assumption about the start values of 41 integrals", "On the last page the error was {5e-11} GeV⁻²", "{7.9e-9} GeV⁻²", "because ten graphs counted the error of the fit in ε less strictly than the others", "by the same, stricter rule. No value got worse.", "{1.5e-10} GeV⁻²", "its rounding error had been assumed and has now been measured; no value changed", "Nearly all of the rest comes from graphs with one set of sample points", "A second calculation of that graph from another start agrees in every order", "estimates without proof, not bounds", "an error common to both calculations of a graph would not be seen", "working goal is {6e-10} GeV⁻²", "the project owner has not said yet whether this is the right goal"):
            self.assertIn(term, total["missing_text"])
        self.assertIn("not in the sum yet", total["steps"][1]["text"])
        self.assertNotIn("for the part without a closed top loop", total["missing_text"])
        self.assertIn("Estimated error without the 20 missing graphs: about {6.4e-11} GeV⁻²", self.page["overview"]["rows"][1]["next"])
        for term in ("only that of the fit", "common to both sets", "less complete", "larger number"):
            self.assertIn(term, " ".join(errors["fold"]))
        self.assertEqual(errors["steps"][-1], dict(text="693 GeV: added up by the second person", state="done"))
        for term in ("all in the test at the highest colour power without a closed top loop", "6 of 72 sums are above the limit"):
            self.assertIn(term, errors["missing_text"])
        for term in ("same verdict in all 72 sums", "By mistake", "24 of the other person's 72 results", "479 of 1,160", "620 of 1,160"):
            self.assertIn(term, " ".join(errors["fold"]))
        for term in ("87 per cent", "at most 15 in a file"):
            self.assertIn(term, gluons["missing_text"])
        self.assertEqual((quarks["state"], len(quarks["steps"]), 56 + 33, 69 + 20), ("done", 1, 89, 89))
        for term in ("89 lines had no second value that counts", "all 89 have one now", "fully for 56 lines", "43 of 51"):
            self.assertIn(term, quarks["steps"][0]["text"])
        for term in ("which version of our program made the path", "Of 111 calculations", "known source for 108, the final stage (or all stages) for 17, the way from the start for 8.", "At least 48 of the 111 also serve gluon graphs.", "the limit stays open", "gave the same result in every case that ran to its end; one repeat was stopped by its time limit and says nothing.", "This says nothing against a value", "all 630 quark entries have an agreeing second value", "From now on every calculation stores"):
            self.assertIn(term, quarks["note"])
        self.assertIn(f"<p>{build.words(quarks['note'])}</p>", self.block)
        self.assertEqual((875 + 199 + 190 + 722 + 33, 215 + 43 + 33), (2019, 291))
        self.assertIn("seen by no pole test", self.item("gluon-number")["missing_text"])

    def test_gluon_comparisons_keep_their_limits(self):
        for name, shown, folded in (
                ("gluon-released", ("1,257 of the 2,866", "single graphs, not a sum", "not a result for the process"),
                 ("266 graphs", "98 belong", "540", "353", "only the sum of both colour orders", "2,875 graphs", "colour factors only", "separate colour parts for 38 graphs",
                  "seen in 22 of these 38", "not in the other 16", "None of the 38", "coarse for 22 graphs", "127 graphs", "693 GeV point is not tested", "1,609")),
                ("gluon-files", ("Not every integral can be reached", "4,346", "3,242"), ("369", "four of the 340 files, with 162 integrals each", "tested since", "108 other files", "highest colour power", "common to all files"))):
            item = self.item(name)
            for term in shown:
                self.assertIn(term, item["missing_text"])
            for term in folded:
                self.assertIn(term, " ".join(item["fold"]))
            piece = self.block.split(f'id="p-{name}"')[1]
            for text in item["fold"]:
                self.assertIn(build.words(text), piece.split("<details")[1].split("</details>")[0])
        page = deepcopy(self.page)
        self.item("gluon-files", page)["fold"] = []
        with self.assertRaises(ValueError):
            build.validate_items(page)

    def test_public_language(self):
        text = unescape(re.sub(r"<[^>]*>", " ", self.block))
        self.assertIsNone(build.INTERNAL.search(text))
        self.assertNotRegex(self.block, r"https?:|<script|<img|animation")
        for bad in ("On HOLD now", "Family M0123abcdef", "Graph D0000", "Rule 12-add3", "in /home/x", "token = 1", "This is proven."):
            page = deepcopy(self.page)
            page["overall"] = bad
            with self.subTest(text=bad), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_bad_items_are_refused(self):
        good = dict(total=418, done=338, running=36, state="running", expected_text="later")
        page = deepcopy(self.page)
        self.item("quark-entries", page).update(good)
        build.validate_items(page)
        for changes in (dict(running=81), dict(done=-1), dict(done=True), dict(total=0), dict(state="done"), dict(state="open"),
                        dict(unit=""), dict(missing_text=""), dict(expected_text=""), dict(group="other"),
                        dict(source=""), dict(updated_utc="2999-01-01T00:00:00Z"), dict(extra=1)):
            page = deepcopy(self.page)
            item = self.item("quark-entries", page)
            item.update(good, **changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)
        for changes in (dict(done=1), dict(steps=[]), dict(steps=[dict(text="x", state="failed")])):
            page = deepcopy(self.page)
            self.item("code", page).update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_full_bar_becomes_a_tick(self):
        page = deepcopy(self.page)
        item = self.item("quark-entries", page)
        item.update(done=item["total"], running=0, state="done")
        block = build.progress_block(page)
        self.assertNotIn('id="p-quark-entries"', block)
        self.assertIn(f'<li>{item["name"]}</li>', block.split('class="ticks"')[1])

    def test_script_refuses_impossible_and_falling_counts(self):
        now = self.page["updated_utc"]
        old = self.item("gluon-values")
        same = dict(total=old["total"], done=old["done"], running=0)
        with self.assertRaisesRegex(ValueError, "exceed"):
            progress.refresh(self.page, {"gluon-values": dict(same, running=old["total"])}, now)
        for key in ("done", "total"):
            fall = dict(same, **{key: old[key] - 1})
            with self.assertRaisesRegex(ValueError, "--allow-lower"):
                progress.refresh(self.page, {"gluon-values": fall}, now)
            new = progress.refresh(self.page, {"gluon-values": fall}, now, allow_lower=True)
            self.assertEqual(self.item("gluon-values", new)[key], old[key] - 1)
        self.assertEqual(self.item("gluon-values")["done"], old["done"])

    def test_script_counts_tables_and_writes_only_good_pages(self):
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            (d / "CLASS9-x.tsv").write_text("wrong\n")
            (d / "CLASS10-x.tsv").write_text(GLUONS)
            states = ("value", "value", "value exists, seal pending", "value exists, seal pending", "older carried value only")
            quarks = "graph\tpower\tstate\n" + "".join(f"A\t{k}\t{state}\n" for k, state in enumerate(states))
            (d / "Q-500-v9.tsv").write_text("wrong\n")
            (d / "Q-500-v10.tsv").write_text(quarks)
            sources = dict(gluons=str(d / "CLASS*-x.tsv"), completable=1, quarks=str(d / "Q-500-v*.tsv"), finished_since=1)
            g = progress.gluons(sources)
            self.assertEqual([(g[k]["done"], g[k]["total"]) for k in ("gluon-values", "gluon-second")], [(8, 9), (3, 7)])
            self.assertIn("no value yet; 1 of them", g["gluon-values"]["missing_text"])
            self.assertIn("Of these, 1 is set aside", g["gluon-values"]["missing_text"])
            self.assertIn("In 2 others", g["gluon-values"]["missing_text"])
            aside = "No graph with a value is set aside because the value may be wrong."
            self.assertNotIn(aside, g["gluon-values"]["missing_text"])
            self.assertIn("only repeat the first with more digits. For the count see “Method and limits”.", g["gluon-second"]["missing_text"])
            self.assertIn("3 graphs still rest on one calculation, and 1 more is set aside.", g["gluon-second"]["missing_text"])
            (d / "CLASS10-x.tsv").write_text(re.sub("HOLD: [wy].*", "-", GLUONS))
            free = progress.gluons(sources)
            self.assertIn(aside, free["gluon-values"]["missing_text"])
            self.assertIn("4 graphs still rest on one calculation. ", free["gluon-second"]["missing_text"])
            (d / "CLASS10-x.tsv").write_text(GLUONS.replace("one source (hold)", "one source"))
            self.assertEqual(progress.gluons(sources), g)
            (d / "CLASS10-x.tsv").write_text(GLUONS.replace("one source (hold)", "one new source"))
            with self.assertRaisesRegex(ValueError, "Unknown graph class"):
                progress.gluons(sources)
            (d / "CLASS10-x.tsv").write_text(GLUONS)
            self.assertNotIn("of them", progress.gluons(dict(sources, completable=0))["gluon-values"]["missing_text"])
            with self.assertRaises(ValueError):
                progress.gluons(dict(sources, completable=2))
            self.assertIn("version 10", g["gluon-values"]["source"])
            q = progress.quarks(sources)["quark-entries"]
            self.assertEqual((q["done"], q["running"], q["total"]), (3, 2, 5))
            self.assertEqual(q["missing_text"], "Every entry has a value. 1 are being calculated again with a better method, "
                                                "1 are in the last check.")
            self.assertEqual(progress.quarks(dict(sources, finished_since=2))["quark-entries"]["missing_text"],
                             "Every entry has a value. 1 are being calculated again with a better method.")
            with self.assertRaises(ValueError):
                progress.quarks(dict(sources, finished_since=3))
            (d / "Q-500-v11.tsv").write_text(quarks + "B\t0\tnothing\n")
            q = progress.quarks(sources)["quark-entries"]
            self.assertEqual((q["done"], q["running"], q["total"]), (3, 2, 6))
            self.assertIn("1 entries have no value yet.", q["missing_text"])
            (d / "CLASS11-x.tsv").write_text(GLUONS.replace("1a two", "2z two"))
            with self.assertRaisesRegex(ValueError, "Unknown graph class"):
                progress.gluons(sources)
            (d / "CLASS11-x.tsv").write_text(GLUONS)
            (d / "s.json").write_text(json.dumps(sources))
            target = d / "progress.json"
            start = deepcopy(self.page)
            self.item("quark-entries", start)["expected_text"] = "later"
            before = json.dumps(start)
            target.write_text(before)
            with mock.patch.object(progress, "FILE", target), redirect_stdout(io.StringIO()):
                with mock.patch.object(sys, "argv", ["progress.py", "--sources", str(d / "s.json")]), self.assertRaises(SystemExit):
                    progress.main()
                self.assertEqual(target.read_text(), before)
                with mock.patch.object(sys, "argv", ["progress.py", "--sources", str(d / "s.json"), "--allow-lower"]):
                    progress.main()
            build.validate_items(json.loads(target.read_text()))


if __name__ == "__main__":
    unittest.main()
