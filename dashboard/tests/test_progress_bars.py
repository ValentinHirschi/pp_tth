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
        self.assertEqual(self.block.count('role="progressbar"'), len(bars))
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
                self.assertIn(f'<span class="label">{build.STEPS[step["state"]]}</span><span>{build.words(step["text"])}', self.block)
        blind = self.item("gluon-light")["missing_text"]
        for word in ("first blind test (24 December) FAILED", "second is INCOMPLETE"):
            self.assertIn(word, blind)
        self.assertIn(build.ACCURACY, self.block)
        for name in self.page["finished"]:
            self.assertIn(f"<li>{build.words(name)}</li>", self.block)

    def test_highest_power_pole_test_is_shown_with_its_limits(self):
        poles = self.item("gluon-poles")
        self.assertIn(dict(text="No closed top loop, highest power: PASS on 30 December, all four poles", state="done"), poles["steps"])
        for term in ("500 and 693 GeV", "poles only", "nothing about the finite part", "no blind test", "not independent of each other", "same input values",
                     "errors that cancel in the sum are not seen", "283 of 350", "154 of 338", "widened the limits",
                     "after the sizes of the errors were known", "before the new differences"):
            self.assertIn(term, poles["missing_text"])
        self.assertLessEqual(poles["missing_text"].count(". ") + 1, 4)
        self.assertTrue(any("693" in g["title"] and g["id"] == "gluon-693" for g in self.page["groups"]))
        self.assertIn(dict(text="Pole test without a closed top loop, highest colour power: PASS on 30 December, all four poles", state="done"), self.item("gluon-693")["steps"])
        self.assertIn("poles only", self.item("gluon-693")["missing_text"])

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
        for changes in (dict(running=81), dict(done=-1), dict(done=True), dict(total=0), dict(state="done"), dict(state="open"),
                        dict(unit=""), dict(missing_text=""), dict(expected_text=""), dict(group="other"),
                        dict(source=""), dict(updated_utc="2999-01-01T00:00:00Z"), dict(extra=1)):
            page = deepcopy(self.page)
            item = self.item("quark-entries", page)
            item.update(dict(total=418, done=338, running=36), **changes)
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
            self.assertIn("In 2 others", g["gluon-values"]["missing_text"])
            self.assertIn("4 graphs still rest on one calculation", g["gluon-second"]["missing_text"])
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
            before = json.dumps(self.page)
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
