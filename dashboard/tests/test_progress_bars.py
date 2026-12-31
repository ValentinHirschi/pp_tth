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
        bars = [i for i in self.page["items"] if "steps" not in i and (i["state"] != "done" or {"fold", "note"} & set(i))]
        # The full bar of the gluon graphs stays in its card, because limits stand beside it.
        self.assertIn("gluon-values", [i["id"] for i in bars])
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
        # The passage on the less exact files stands once in full, with two references to it.
        for name, key in (("gluon-693", "missing_text"), ("gluon-poles", "note")):
            for term in ("On integral files at this energy that are less exact than others see “Test of the integral files”; the PASS stays.", "covers the poles only"):
                self.assertIn(term, self.item(name)[key])
        self.assertEqual(self.block.count("For 58 of its lines two files differ slightly"), 1)
        files = self.item("gluon-files")["steps"][0]["below"]
        for term in ("to better than {9e-19} of the integral", "48 of the 340 files are less exact than others, by at most {1.8e-19} of an integral", "For 67 more there is a difference of at most {5e-22}, and we do not know which side is less exact", "For 225 no difference above {1e-27} was found", "None of these numbers reaches the limit of the old test, {9e-19}", "calculating what this means for the graphs"):
            self.assertIn(term, files)
        self.assertEqual(48 + 67 + 225, 340)
        # The old sentence was wrong. It is named as a correction and stands nowhere as a fact.
        self.assertNotIn("The 340 files at 693 GeV are those behind", self.block)
        self.assertNotRegex(self.block, "174 of its 1,214|55 less exact files|line by line\\. ?For")
        fold = " ".join(self.item("gluon-files")["fold"])
        for term in ("No line of the pole test at the highest colour power takes a value from one of the less exact files. For 58 of its lines two files differ slightly and we do not know which one is less exact; the next version of our error table takes the difference as their error.", "The PASS of the test stays; it covers the poles only.", "Correction, 31 December: until now this page said here that the 340 files are those behind this test. That was wrong."):
            self.assertIn(term, fold)
        self.assertNotIn("the next table takes", self.block)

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
        for term in ("by another AI session with another program", "without the differential equations and without knowing our values", "all thirteen agree"):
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
        self.assertNotIn('"steps"', json.dumps(view))
        self.assertNotIn("<p>", before)
        self.assertNotIn("<details", before)
        self.assertLess(self.block.index('class="overview"'), self.block.index('class="lead"'))
        piece = rest.split('id="what-is-left"')[0]
        self.assertNotIn("<details", piece)
        self.assertLessEqual(len(unescape(re.sub(r"<[^>]*>", " ", piece)).split()), 255 + len(view["made"].split()) + len(view["headline"].split()))
        self.assertIn('<a href="#finished">Finished</a>: tree level,', piece)
        self.assertEqual(self.html.count('id="finished"'), 1)
        self.assertEqual([row["state"] for row in view["rows"]], ["provisional", "provisional", "done", "running", "problem", "problem", "none"])
        lines = piece.split("<li ")[1:]
        self.assertEqual(len(lines), 7)
        for row, line in zip(view["rows"], lines):
            self.assertIn(f'<a href="#{row["link"]}">{row["name"]}</a><b>{build.OVERVIEW[row["state"]]}</b>', line)
            self.assertEqual(self.html.count(f'id="{row["link"]}"'), 1)
            self.assertIn(build.words(row["next"]), line)
            self.assertEqual("progressbar" in line, row["bar"] is not None)
            self.assertEqual("%</strong>" in line, row["bar"] is not None)
        pieces = self.page["left"]["number"]["pieces"]
        values = self.item("gluon-values")
        for line, done, total in ((lines[0], 630, 630), (lines[1], values["done"], values["total"]),
                                  (lines[2], sum(x["state"] == "done" for x in pieces), 8)):
            self.assertIn(f"{done:,} of {total:,} ", line)
            self.assertIn(f'aria-valuenow="{done}"', line)
            self.assertIn(f'width:{100 * done / total:.2f}%', line)
        second = self.item("gluon-second")
        self.assertIn(f'<p class="also">{second["done"]:,} of {second["total"]:,} nonzero values have a second value (table 190, 06:00 UTC)</p>', lines[1])
        self.assertIn("pieces of different length", lines[2])
        self.assertIn('<a href="#what-is-left">', lines[2])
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
        self.assertEqual([n for _, n in item["parts"]["rows"]], [52, 162, 144, 2, 3])
        self.assertEqual(sum(n for _, n in item["parts"]["rows"]), item["parts"]["total"])
        shown = self.block.split('id="p-gluon-finite-second"')[1].split('id="p-gluon-poles"')[0]
        for name, n in item["parts"]["rows"]:
            self.assertIn(f'<th scope="row">{name}</th><td>{n}</td>', shown)
        self.assertLess(shown.index("</table>"), shown.index("No comparison of those made disagrees"))
        for term in ("Every integral that can matter by the rule above has a second calculation", "for 69 of these graphs some integrals only by a weaker comparison", "36,321 of 40,199", "In 5 of these graphs an integral with a large contribution was calculated once", "33 of 2,197 two-loop graphs", "counted with the new rule"):
            self.assertIn(term, shown)
        self.assertEqual({s["state"] for s in item["steps"]}, {"done"})
        self.assertNotRegex(json.dumps(item), r"(?<![,\d])(?:105|92|158|124|64|62|157|155|97|176|60|70|90)\b|calculated twice|In 12 graphs|four graphs")
        for changes in (dict(total=362), dict(rows=[]), dict(note=""), dict(extra=1)):
            page = deepcopy(self.page)
            self.item("gluon-finite-second", page)["parts"].update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)
        self.assertIn(dict(text="A second calculation named for each of the 319 graphs without a pole where one exists, and the gaps named", state="done"),
                      self.item("gluon-number")["steps"])

    def test_second_reduction_and_stored_values_keep_their_limits(self):
        item = self.item("gluon-reduction")
        self.assertEqual((item["done"], item["total"], item["done"] + 70), (2127, 2197, 2197))
        self.assertLessEqual(item["total"], self.item("gluon-values")["done"])
        for term in ("none disagrees", "70 are not compared yet", "Count of 31 December, 06:00 UTC, for the 2,197 nonzero two-loop graphs that have a value.", "modulo large prime numbers", "three values of ε", "one event", "neither the integrals nor the expressions before the reduction"):
            self.assertIn(term, item["missing_text"])
        stored = self.item("gluon-stored")
        self.assertIn('all 2,860 nonzero values that existed at 500 GeV at 07:16 UTC', stored["steps"][0]["text"])
        self.assertIn("not that the integrals are right", stored["missing_text"])
        self.assertNotRegex(self.block, "being listed|has changed nothing so far")
        self.assertIn("for all quark and gluon runs that the faulty search had cleared", self.block)

    def test_what_is_left_stands_first_and_says_every_state_in_words(self):
        r = self.page["left"]
        piece = self.block.split('id="what-is-left"')[1].split("</article>")[0]
        self.assertLess(self.block.index('class="overview"'), self.block.index('id="what-is-left"'))
        self.assertLess(self.block.index('id="what-is-left"'), self.block.index('class="lead"'))
        self.assertNotIn("<details", piece)
        self.assertNotIn("Still running", self.block)
        heads = ["<h3>What is left</h3>", "of the last", "The last 20 quark lines are done too", "<h4>To the first complete gluon number, 500 GeV</h4>",
                 "<h4>Second calculations that make the error smaller</h4>", "<h4>After the first gluon number</h4>"]
        places = [piece.index(x) for x in heads]
        self.assertEqual(places, sorted(places))
        self.assertIn(f"State of {build.day_time(build.instant(r['now']))}. All times are UTC.", piece)
        # The last graphs: one line, one bar.
        g, values = r["graphs"], self.item("gluon-values")
        self.assertEqual((g["total"], values["total"] - values["done"]), (134, 134 - g["done"]))
        self.assertIn(f"All 134 of the last gluon graphs have arrived</span><span>({build.day_time(build.instant(g['at']))} UTC)</span>", piece)
        self.assertIn('aria-label="134 of 134 graphs have arrived"><span class="did" style="width:100.00%"></span></div>', piece)
        self.assertIn("It does not mean a separate check: none of these graphs has a second value yet.", piece)
        self.assertIn("23 missing", build.last_graphs(dict(g, done=111)))
        self.assertIn('style="width:82.84%"', build.last_graphs(dict(g, done=111)))
        # What only explained the forecast is gone.
        self.assertNotRegex(piece, "Fast case|Middle case|Slow case|still being calculated|<table|early test")
        self.assertIn('Their limits stand in <a href="#first-number">the card of the first quark number</a>.', piece)

    def test_eight_pieces_to_the_number(self):
        n = self.page["left"]["number"]
        shown = self.block.split('class="road">')[1].split("</ol>")[0].split("<li ")[1:]
        self.assertEqual((len(n["pieces"]), len(shown)), (8, 8))
        for k, (x, line) in enumerate(zip(n["pieces"], shown), 1):
            self.assertTrue(line.startswith(f'class="{x["state"]}"><b aria-hidden="true"><i>{k}</i></b><div><strong>{build.words(x["text"])}</strong><span class="state-word">{build.PIECES[x["state"]]}</span>'))
            self.assertEqual(x["when"] is not None and f"<span>{build.words(x['when'])}</span>" in line, x["when"] is not None)
        done = sum(x["state"] == "done" for x in n["pieces"])
        self.assertEqual(done, 8)
        self.assertEqual([x["when"] for x in n["pieces"]], ["05:40", None, "06:06", "06:13", "06:13", None, "06:27", "06:27"])
        self.assertEqual(n["times"], [])
        self.assertIn(f"{done} of 8 pieces done", self.block)
        self.assertEqual(build.overview_count(self.page, dict(pieces="number")), (done, 8))
        for text in ("The pieces are steps of different length.", "The rule was: a failed pole test stops the work here, nothing is patched, and the number is not opened. None failed."):
            self.assertIn(text, " ".join(n["text"]))
            self.assertIn(text, self.block)
        for start, term in zip(n["pieces"], ("a value", "separate AI session", "inputs", "first program", "second program", "Both reports", "first program adds the finite part", "second program adds it too")):
            self.assertIn(term, start["text"])
        # Nothing has failed, but the look of a failure exists: a sign, a word and a colour of its own.
        self.assertNotIn('class="failed"', self.block)
        page = deepcopy(self.page)
        for x, state in zip(page["left"]["number"]["pieces"], ("done", "done", "done", "failed", "now", "waiting", "waiting", "waiting")):
            x["state"] = state
        next(x for x in page["overview"]["rows"] if x["link"] == "what-is-left")["state"] = "running"
        next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith("The tables are fixed"))["state"] = "done"
        next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith("Pole tests at every power"))["state"] = "waiting"
        next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith("The number is looked at"))["state"] = "waiting"
        build.validate_items(page)
        build.validate_open_work(page)
        failed = build.left_block(page).split('<li class="failed">')[1].split("</li>")[0]
        self.assertIn('<b aria-hidden="true"><i>✕</i></b>', failed)
        self.assertIn('<span class="state-word">Failed</span>', failed)
        css = (build.ROOT / "dashboard.css").read_text()
        self.assertIn(".road .failed b{background:var(--warm)", css)
        for states in (("waiting",) + ("waiting",) * 7, ("done", "done", "now", "now") + ("waiting",) * 4, ("done", "done", "done", "failed", "done", "done", "now", "waiting"),
                       ("done",) * 5 + ("now", "now", "waiting"), ("done",) * 6 + ("now", "now"), ("done", "stopped") + ("waiting",) * 6, ("done",) * 7):
            page = deepcopy(self.page)
            page["left"]["number"]["pieces"] = [dict(x, state=s) for x, s in zip(n["pieces"], states)]
            with self.subTest(states=states), self.assertRaises(ValueError):
                build.validate_items(page)
        # The list of steps in the card cannot tell another story.
        for start in ("A value for every graph", "The tables are fixed", "Pole tests at every power", "The number is looked at"):
            page = deepcopy(self.page)
            x = next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith(start))
            x["state"] = "waiting" if x["state"] == "done" else "done"
            with self.subTest(step=start), self.assertRaises(ValueError):
                build.validate_open_work(page)

    def test_second_calculations_show_points_and_only_the_samples_that_occur(self):
        s = self.page["left"]["second"]
        self.assertEqual((s["stages"], s["points"], len(s["rows"])), (15, 16, 7))
        self.assertEqual([(r["points"], r["state"]) for r in s["rows"]], [(59, "running"), (128, "between"), (91, "running"), (0, "start"), (1, "running"), (0, "start"), (0, "start")])
        for text in s["text"]:
            self.assertIn(f"<p>{build.words(text)}</p>", self.block)
        at = "2026-12-31T05:00:00Z"
        def show(*rows):
            return build.second_calculations(dict(s, rows=[dict(points=n, state=state, at=at, note=note) for n, state, note in rows]))
        for k, row in enumerate(s["rows"], 1):
            line = self.block.split(f"<strong>Calculation {k}</strong>")[1].split("</li>")[0]
            self.assertIn(build.day_time(build.instant(row["at"])), line)
            self.assertIn(f'<p class="at">{row["note"]}</p>', line)
            if row["state"] == "between":
                self.assertIn("Stage 8 of at most 15 has just ended, 128 of 240 points done", line)
            if row["state"] == "start":
                self.assertIn("Before the first stage (start values, or the way to that stage), 0 of 240 points done", line)
                self.assertNotIn("Not started", line)
            if row["state"] == "running":
                self.assertIn(f"Stage {row['points'] // 16 + 1} of at most 15 is running, {row['points']} of 240 points done", line)
        one = show((204, "running", None))
        self.assertIn('<span class="did" style="width:85.00%"></span><span class="now" style="width:1.67%"></span>', one)
        for text, there in (("Done", True), ("Stage running", True), ("Stages not started", True), ("In the final checks", False)):
            self.assertEqual(f"</b>{text}</span>" in one, there)
        last = show((230, "running", None))
        self.assertNotIn("Stages not started", last)
        waiting = show((0, "waiting", None))
        self.assertNotIn('class="did"', waiting)
        self.assertNotIn("Stage running", waiting)
        self.assertIn("Stages not started", waiting)
        ended = show((208, "checks", None), (240, "done", None))
        for term in ("Ended after stage 13 of at most 15, in the final checks", '<span class="check" style="width:100.00%">', "All 15 stages done, checks done", '<b class="check"></b>In the final checks'):
            self.assertIn(term, ended)
        self.assertNotIn("staged", ended)
        self.assertIn("Failed, 100 of 240 points done", show((100, "failed", "Why it failed.")))
        for changes in (dict(points=241), dict(points=240, state="running"), dict(points=3, state="waiting"), dict(points=0, state="done"), dict(points=100, state="checks"), dict(points=100, state="between"), dict(points=0, state="between"), dict(points=240, state="between"), dict(points=3, state="start"), dict(points=5, state="failed", note=None),
                        dict(state="x"), dict(at="2027-01-02T00:00:00Z"), dict(name="x"), dict(note=" ")):
            page = deepcopy(self.page)
            page["left"]["second"]["rows"][0].update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_first_gluon_number_stands_first_with_its_limits_and_without_its_value(self):
        r, view = self.page["gluon_result"], self.page["overview"]
        head = "For gluons at 500 GeV, the two-loop part without a light-quark loop has its first complete number (31 December, 06:27 UTC). It is provisional and holds for one event."
        self.assertEqual(view["headline"], head)
        self.assertIn(f'<div class="overview"><p class="headline"><a href="#first-gluon-number">{head}</a></p>', self.block)
        entry = json.loads((build.ROOT / "status.json").read_text())["log"][0]
        self.assertEqual(entry["highlight"], head)
        self.assertIn(f'<li><a href="#first-gluon-number">{head}</a>', self.html)
        card = self.block.split('id="first-gluon-number"')[1].split("</article>")[0]
        self.assertNotIn("<details", card)
        # The weak points word for word.
        weak = ("The start values were tested together for 24 graphs of three families. There the poles do not limit the start error. If their open start integrals are as good as the confirmed ones, the effect on the finite part is below {1.7e-15} GeV⁻². The other graphs were not tested in this way.",
                "Some integrals enter the finite part but not the poles and are calculated one way only. This was counted for 36 graphs so far: 24 of them have 2 to 16 such integrals, and in 14 some have no test of their end value. At least four more graphs have such integrals. The count over all graphs is being made. Twelve integrals were calculated again by direct integration, a different method, without knowing our values. All twelve agree, to 5.7 to 13.9 digits (31 December, 06:41 UTC). This excludes gross errors in these twelve only.",
                "At 6 of 128 pole places our stated errors add up to more than the limit; the poles agree there within the limit as well.",
                "162 graphs with one set of sample points: their errors are estimated, not proven.", "301 values have no second value.", "Most of the programs and checks come from sessions of one AI model.")
        self.assertEqual(tuple(r["weak"]), weak)
        for text in weak:
            self.assertIn(f"<li>{build.words(text)}</li>", card)
        # The only size in the card is that of the error. Nothing about value, size or sign.
        plain = " ".join([r["title"], *r["text"], *r["agreed"]])
        self.assertEqual(re.findall(r"\{[^}]*\}", plain), ["{gluon_process}", "{6.9e-11}"])
        self.assertNotRegex(plain, r"\d\.\d+(?!e-11\})|per cent|%|positive|negative|GeV⁻²(?!\. It is an estimate and no bound)")
        self.assertIn("The value is not shown here, nor its size or its sign.", card)
        # The two strong words of the weak points are allowed in these two sentences only.
        for text in ("The number is confirmed.", "The errors are proven.", weak[0] + " The rest is confirmed.", weak[3] + " " + weak[3]):
            page = deepcopy(self.page)
            page["gluon_result"]["weak"].append(text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                build.validate_items(page)
        for name, terms in build.GLUON_RESULT.items():
            for term in terms:
                page = deepcopy(self.page)
                page["gluon_result"][name] = [x.replace(term, "") for x in r[name] if x != term]
                with self.subTest(term=term), self.assertRaises(ValueError):
                    build.validate_items(page)
        page = deepcopy(self.page)
        next(x for x in page["overview"]["rows"] if x["link"] == "first-gluon-number")["state"] = "done"
        with self.assertRaises(ValueError):
            build.validate_items(page)
        page = deepcopy(self.page)
        page["overview"]["headline"] = "The gluon number is finished."
        with self.assertRaises(ValueError):
            build.validate_items(page)
        for old in ("still missing", "comes next", "Next result", "earliest 1 January", "2 January", "None of the four has"):
            self.assertNotIn(old, self.block)

    def test_later_work_has_a_word_and_no_date(self):
        a = self.page["left"]["after"]
        self.assertEqual([(x["text"], x["state"]) for x in a["rows"]],
                         [("A second event near 500 GeV", "prepared"), ("Some gluon integrals calculated directly with another method", "preparation"), ("Gluons with one light-quark loop", "problem"),
                          ("The 693 GeV event", "running"), ("One published number that differs from ours", "problem"), ("More events, and the integration for a cross section", "none")])
        shown = self.block.split('class="later">')[1].split("</article>")[0]
        for x, line in zip(a["rows"], shown.split("<li>")[1:]):
            self.assertIn(f'<b class="chip {x["state"]}">{build.CHIPS[x["state"]]}</b>', line)
            self.assertIn(x["text"], line)
        self.assertNotRegex(shown.split("</ul>")[0], r"%|per cent|December|January|\d:\d\d")
        self.assertIn("The order of this work is decided: first a short trial of a second event, then more second calculations, then direct integrals, then gluons with one light-quark loop.", shown)
        self.assertIn("No reliable count of its graphs yet", shown)
        for changes in (dict(more="20 % done"), dict(more="from 3 January"), dict(state="soon"), dict(link="nowhere"), dict(text="")):
            page = deepcopy(self.page)
            page["left"]["after"]["rows"][0].update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_bad_blocks_on_what_is_left_are_refused(self):
        left = self.page["left"]
        for changes in (dict(extra=1), dict(quarks=""), dict(now="2027-01-02T00:00:00Z"), dict(graphs=dict(left["graphs"], done=133)), dict(graphs=dict(left["graphs"], done=135)), dict(graphs=dict(left["graphs"], text=["Arrived."])),
                        dict(number=dict(left["number"], text=["Eight pieces."])), dict(number=dict(left["number"], times=[["x"]])), dict(second=dict(left["second"], text=["Five sets."])), dict(second=dict(left["second"], rows=[])),
                        dict(after=dict(left["after"], text=["Later."]))):
            page = deepcopy(self.page)
            page["left"].update(changes)
            with self.subTest(block=changes), self.assertRaises(ValueError):
                build.validate_items(page)
        page = deepcopy(self.page)
        self.item("gluon-values", page).update(done=3076, state="running", expected_text="later")
        build.validate_items(page)
        with self.assertRaises(ValueError):
            build.validate_open_work(page)

    def test_the_page_says_who_did_the_work(self):
        made = self.page["overview"]["made"]
        self.assertEqual(made, "The programs, calculations and checks on this page were made by sessions of an AI model, directed by the project owner. "
                               "A separate check means another session, nearly always of the same model, so both can share its mistakes.")
        self.assertEqual(self.html.count(made), 1)
        self.assertIn(f'</a></p><p class="made">{made}</p><ul>', self.block)
        for bad in ("", made.replace("nearly always of the same model, ", ""), made.replace("an AI model", "a team")):
            page = deepcopy(self.page)
            page["overview"]["made"] = bad
            with self.subTest(made=bad), self.assertRaises(ValueError):
                build.validate_items(page)
        # The wrong words stand once, in the correction in the log.
        person = r"\b(?:persons?|people|someone|somebody|colleagues?)\b"
        entry = json.loads((build.ROOT / "status.json").read_text())["log"][0]["text"]
        wrong = "this page called separate sessions of an AI model “a second person”, “another person” or “two people”. That was wrong."
        self.assertIn(wrong, entry)
        note = "mean sessions of an AI model, not people."
        self.assertEqual((self.html.count(wrong), self.html.count(note)), (1, 1))
        self.assertNotRegex(self.html.replace(wrong, "").replace(note, ""), person)
        for name in ("progress.json", "status.json", "DATA.md"):
            text = (build.ROOT / name).read_text().replace(wrong, "").replace("separate work, not another person", "")
            self.assertNotRegex(text, person)
        self.assertNotRegex(self.block, "independent colour calculation")
        # The frozen card keeps its words; the sentence about them stands under it.
        self.assertLess(self.html.index('<article class="work" id="gg">'), self.html.index(note))

    def test_new_checks_of_the_gluon_values_keep_their_limits(self):
        numerators, gap, labels = (self.item(x) for x in ("gluon-numerators", "gluon-gap", "gluon-labels"))
        self.assertIn("2,199 of the 3,313 graphs", numerators["steps"][0]["text"])
        self.assertIn("modulo two large prime numbers, at the 500 GeV event", numerators["steps"][0]["text"])
        nonzero = self.item("gluon-second")["total"]
        for term in ("A separate AI session formed the numerators and the colour factors, sign included, again with its own rules for all 2,169 two-loop graphs that had a value at 02:31 UTC, 31 December. All agree.", "further 873 graphs", "No pole test sees", "says nothing about the integrals", "must not be added", "3,313 entries", "44 graphs with two closed top loops", f"{nonzero + 51:,} graphs have a value", f"{nonzero + 44:,} have a value that is not zero; the 44 are among them"):
            self.assertIn(term, numerators["missing_text"])
        self.assertEqual(nonzero + 51, self.item("gluon-values")["done"])
        self.assertEqual(873 + 2197, nonzero + 44)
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
        here = self.page["left"]["graphs"]["done"]
        self.assertIn(f"The {here} new values from the last 134 graphs, of 30 and 31 December,", new)
        for term in ("For the 20 that came since the last page the errors are estimated.", "For eight graphs the errors rest on an assumption: that the start values of some integrals, for which there is no other calculation, are as exact as their own program states.", "as exact as their own program states", "162 have one set of sample points only.",):
            self.assertIn(term, new)
        self.assertIn(f"among the {self.item('gluon-second')['total'] - self.item('gluon-second')['done']} graphs without a second value. Each rests on one set of sample points.", new)
        for term in ("06:00 UTC", "all 2,197 nonzero two-loop graphs with a value were looked at integral by integral", "In 33 an integral with a large contribution", "In 396 some of these integrals", "In 1,768 every integral that can matter by the rule below was calculated twice"):
            self.assertIn(term, count)
        self.assertEqual((33 + 396 + 1768, 51 + 301 + 2725), (2197, 3077))
        for term in ("includes weaker comparisons", "in 643 of the 1,768 graphs some integral has only such a one.", "other values of ε", "auxiliary mass on other lines", "In 48 of the 1,768 graphs", "exact relation to other finished calculations", "relation inside one and the same calculation"):
            self.assertIn(term, weaker)
        for term in ("Correction, 30 December", "1,727 of 2,063", "in 290", "in 46", "too high", "rule was too narrow", "cancel strongly", "above a millionth of the finished finite part", "wider search", "A count was corrected, no value and no error.",
                     "For one and the same state of 2,069 graphs, the old rule gave 1,731 and the new one 1,688."):
            self.assertIn(term, correction)
        for term in ("four groups of related graphs (20, 2, 8 and 4 graphs)", "both sets of sample points now exist and agree", "a second reader (a separate AI session) has read them", "about 85 per cent of the estimated error of the graphs with one set only"):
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
        for term in ("error used for the test", "0.09 per cent", "0.0065 per cent", "older, much wider error tables", "4 of 128 sums of errors at 500 GeV are above the tolerance", "it was 4 on the last page too", "would test little", "These are sums of stated errors, not failed pole tests.", "All 4 are without a closed top loop and at the pole {eps1}: at {N3} and at {N1}, each for both colour orders at tree level", "The largest is 5.8 times the tolerance, on the last page it was 5.6 times.", "The pole tests of 31 December, 06:13 UTC, agree within their limit there too.", "A pole test that misses its limit counts as failed at these places as well.", "The limit is one third of the tolerance; 6 of the 128 sums of stated errors are above it.",
                     "counts three times in every graph that has one set of sample points", "210 times", "PASS results do not change"):
            self.assertIn(term, errors["missing_text"])
        self.assertNotRegex(self.block, "12 of 128|being calculated again\\.")
        total = self.item("gluon-error")
        self.assertEqual((total["state"], [s["state"] for s in total["steps"]]), ("done", ["done"]))
        self.assertIn(f"over the larger list ({self.item('gluon-values')['done'] + 44:,} graphs)", total["steps"][0]["text"])
        for term in ("is about {6.9e-11} GeV⁻² (state of 31 December, 06:00 UTC)", "a linear sum over the stated errors of all entries of the larger list", "The 44 graphs with two closed top loops are in the sum too; their part is {7.3e-27} GeV⁻², far below everything else.", "the whole part without light-quark loops", "{1.6e-14} GeV⁻²", "The largest contributions are errors of the fit in ε in graphs with one set of sample points.", "For eight graphs the errors rest on an assumption: that the start values of some integrals, for which there is no other calculation, are as exact as their own program states.", "For the last 20 graphs the program's own bound on the start values is far too large to be of use. Two measured changes, the comparison with other calculations and the poles speak for these start values, but none of these bounds the finite part.", "On the last page the error was {6.4e-11} GeV⁻²; that sum left out the 20 graphs that were missing then.", "{7.9e-9} GeV⁻²", "because ten graphs counted the error of the fit in ε less strictly than the others", "by the same, stricter rule. No value got worse.", "{1.5e-10} GeV⁻²", "its rounding error had been assumed and has now been measured; no value changed", "Nearly all of the rest comes from graphs with one set of sample points", "A second calculation of that graph from another start agrees in every order", "estimates without proof, not bounds", "an error common to both calculations of a graph would not be seen", "working goal is {6e-10} GeV⁻²", "the project owner has not said yet whether this is the right goal"):
            self.assertIn(term, total["missing_text"])
        self.assertNotRegex(self.block, "named in our table|missing graphs")
        self.assertNotIn("for the part without a closed top loop", total["missing_text"])
        self.assertIn("about {6.9e-11} GeV⁻²", self.page["overview"]["rows"][1]["next"])
        for term in ("only that of the fit", "common to both sets", "less complete", "larger number"):
            self.assertIn(term, " ".join(errors["fold"]))
        self.assertEqual(errors["steps"][-1], dict(text="693 GeV: added up by the second AI session", state="done"))
        for term in ("all in the test at the highest colour power without a closed top loop", "6 of 72 sums are above the limit"):
            self.assertIn(term, errors["missing_text"])
        for term in ("same verdict in all 72 sums", "By mistake", "24 of the other session's 72 results", "479 of 1,160", "620 of 1,160"):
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
        # A full bar needs no date; a count that falls again does.
        page = deepcopy(self.page)
        old = self.item("gluon-values", page)
        old.update(done=old["total"] - 5, state="running", expected_text="later")
        same = dict(total=old["total"], done=old["done"], running=0)
        with self.assertRaisesRegex(ValueError, "exceed"):
            progress.refresh(page, {"gluon-values": dict(same, running=old["total"])}, now)
        for key in ("done", "total"):
            fall = dict(same, **{key: old[key] - 1})
            with self.assertRaisesRegex(ValueError, "--allow-lower"):
                progress.refresh(page, {"gluon-values": fall}, now)
            new = progress.refresh(page, {"gluon-values": fall}, now, allow_lower=True)
            self.assertEqual(self.item("gluon-values", new)[key], old[key] - 1)
        self.assertEqual(self.item("gluon-values", page)["done"], old["total"] - 5)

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
            self.item("quark-entries", start)["expected_text"] = self.item("gluon-values", start)["expected_text"] = "later"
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
