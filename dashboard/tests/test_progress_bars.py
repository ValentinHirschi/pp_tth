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
        self.assertNotRegex(card, "have no second value|none that is usable|[Tt]wo independent tables|364 of the 630|135 |77 of the 630|553 of the 630|under way")
        self.assertNotIn("estimated error", " ".join(self.page["result"]["agreed"]))
        self.assertEqual(248 + 229 + 64, 541)
        self.assertEqual(110 + 75 + 137 + 219, 541)
        self.assertEqual(541 - 6 + 18, 553)
        self.assertEqual(541 + 20 + 51 + 18, 630)
        self.assertEqual(630 + 48, 678)
        self.assertIn(dict(text="Table of the first values put together twice, separately: the same in all 678 lines (630 nonzero and 48 zero; the 205 lines with a closed top loop are not in this table)", state="done"),
                      self.item("quark-steps")["steps"])
        self.assertEqual(self.item("quark-steps")["steps"][-1],
                         dict(text="Better second values for the 89 lines where the present ones do not count", state="running"))
        self.assertLess(self.block.index("not a cross section"), self.block.index('class="cards"'))
        # Numbers in powers of ten: the working goal is the only one, so no value or size of the sum is given.
        self.assertEqual(re.findall(r"\{[^{}]*\d[^{}]*\}", json.dumps(self.page["result"])), ["{6e-10}"])
        for word in ("sign", "positive", "negative", "Re ", "Im "):
            self.assertNotRegex(json.dumps(self.page["result"]).replace("no sign of an error", ""), rf"\b{word}")

    def test_overview_stands_before_every_text_and_is_short(self):
        view = self.page["overview"]
        before, rest = self.block.split('<div class="overview">')
        self.assertNotIn("<p>", before)
        self.assertNotIn("<details", before)
        self.assertLess(self.block.index('class="overview"'), self.block.index('class="lead"'))
        piece = rest.split('<p class="lead">')[0]
        self.assertNotIn("<details", piece)
        self.assertLessEqual(len(unescape(re.sub(r"<[^>]*>", " ", piece)).split()), 210)
        self.assertEqual([row["state"] for row in view["rows"]], ["provisional", "running", "running", "running", "problem", "problem", "none"])
        lines = piece.split("<li ")[1:]
        self.assertEqual(len(lines), 7)
        for row, line in zip(view["rows"], lines):
            self.assertIn(f'<a href="#{row["link"]}">{row["name"]}</a><b>{build.OVERVIEW[row["state"]]}</b>', line)
            self.assertEqual(self.html.count(f'id="{row["link"]}"'), 1)
            self.assertIn(row["next"], line)
            self.assertEqual("progressbar" in line, row["bar"] is not None)
            self.assertEqual("%</strong>" in line, row["bar"] is not None)
        steps = self.item("gluon-number")["steps"]
        values = self.item("gluon-values")
        for line, done, total in ((lines[0], 541, 630), (lines[1], values["done"], values["total"]),
                                  (lines[2], sum(s["state"] == "done" for s in steps), len(steps))):
            self.assertIn(f"{done:,} of {total:,} ", line)
            self.assertIn(f'aria-valuenow="{done}"', line)
            self.assertIn(f'width:{100 * done / total:.2f}%', line)
        second = self.item("gluon-second")
        self.assertIn(f'<p class="also">{second["done"]:,} of {second["total"]:,} nonzero values have a second value</p>', lines[1])
        self.assertIn("steps of different size", lines[2])
        self.assertIn("Highest colour power: pole test PASS. 481 graphs set aside", lines[3])
        self.assertIn("First blind test FAILED, second INCOMPLETE. All 407 graphs computed", lines[4])
        self.assertIn("Waits for a decision on a third blind test", lines[4])
        self.assertIn("three open; unexplained", lines[5])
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
        self.assertEqual([n for _, n in item["parts"]["rows"]], [52, 157, 59, 5, 90])
        self.assertEqual(sum(n for _, n in item["parts"]["rows"]), item["parts"]["total"])
        shown = self.block.split('id="p-gluon-finite-second"')[1].split('id="p-gluon-poles"')[0]
        for name, n in item["parts"]["rows"]:
            self.assertIn(f'<th scope="row">{name}</th><td>{n}</td>', shown)
        self.assertLess(shown.index("</table>"), shown.index("No comparison of those made disagrees"))
        for term in ("for 48 of these graphs some integrals only by a weaker comparison", "6,609 of 6,928", "In 12 graphs a large contribution has no second calculation", "For the other eight"):
            self.assertIn(term, shown)
        self.assertEqual({s["state"] for s in item["steps"]}, {"done"})
        self.assertNotRegex(json.dumps(item), r"\b(?:105|92|158|124|34|62)\b|calculated twice")
        for changes in (dict(total=362), dict(rows=[]), dict(note=""), dict(extra=1)):
            page = deepcopy(self.page)
            self.item("gluon-finite-second", page)["parts"].update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)
        self.assertIn(dict(text="A second calculation named for each of the 319 graphs without a pole: list made, gaps named; the graphs still without a value follow after 31 December", state="running"),
                      self.item("gluon-number")["steps"])

    def test_second_reduction_and_stored_values_keep_their_limits(self):
        item = self.item("gluon-reduction")
        self.assertEqual((item["done"], item["total"], item["done"] + 237), (1804, 2041, 2041))
        self.assertLessEqual(item["total"], self.item("gluon-values")["done"])
        for term in ("none disagrees", "237 are not compared yet", "modulo large prime numbers", "three values of ε", "one event", "neither the integrals nor the expressions before the reduction"):
            self.assertIn(term, item["missing_text"])
        stored = self.item("gluon-stored")
        self.assertIn(f'all {self.item("gluon-second")["total"]:,} nonzero values', stored["steps"][0]["text"])
        self.assertIn("not that the integrals are right", stored["missing_text"])
        self.assertNotRegex(self.block, "being listed|has changed nothing so far")
        self.assertIn("for all quark and gluon runs that the faulty search had cleared", self.block)

    def test_forecast_is_marked_and_adds_up(self):
        item = self.item("gluon-values")
        piece = self.block.split('id="p-gluon-values"')[1].split('id="p-gluon-second"')[0]
        self.assertIn(f'<caption>{build.words(item["forecast"]["title"])}</caption>', piece)
        for when, n in [item["forecast"]["now"], *item["forecast"]["rows"]]:
            self.assertIn(f'<th scope="row">{when}</th><td>{n} of 174</td>', piece)
        self.assertEqual(item["forecast"]["now"][1], 174 - (item["total"] - item["done"]))
        self.assertIn("(forecast)", item["expected_text"])
        self.assertIn("1 or 2 January at the earliest", item["expected_text"])
        for changes in (dict(title="When"), dict(total=175), dict(rows=[]), dict(now=["a", 37]), dict(rows=[["a", 5], ["b", 4], ["c", 174]]), dict(note="later"), dict(extra=1)):
            page = deepcopy(self.page)
            self.item("gluon-values", page)["forecast"].update(changes)
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_errors_and_start_values_keep_their_limits(self):
        errors, gluons, quarks = (self.item(x) for x in ("pole-errors", "gluon-starts", "quark-starts"))
        for term in ("error used for the test", "0.09 per cent", "0.0065 per cent", "older, much wider error tables", "5 of 108 sums", "1,100 times",
                     "nearly all from one graph", "210 times", "PASS results do not change"):
            self.assertIn(term, errors["missing_text"])
        for term in ("only that of the fit", "common to both sets", "less complete", "larger number"):
            self.assertIn(term, " ".join(errors["fold"]))
        self.assertEqual(errors["steps"][-1], dict(text="693 GeV: added up by the second person", state="done"))
        for term in ("All five belong to the test at the highest colour power without a closed top loop", "6 of 72 sums are above the limit"):
            self.assertIn(term, errors["missing_text"])
        for term in ("same verdict in all 72 sums", "By mistake", "24 of the other person's 72 results", "479 of 1,160", "620 of 1,160"):
            self.assertIn(term, " ".join(errors["fold"]))
        for term in ("87 per cent", "at most 15 in a file"):
            self.assertIn(term, gluons["missing_text"])
        self.assertEqual((quarks["done"], quarks["total"], 56 + 33), (56, 89, 89))
        for term in ("repeats of the starts", "not the numbers the old runs began with", "541 of 630", "43 of 51"):
            self.assertIn(term, quarks["missing_text"])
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
