"""The progress block, its data file and its refresh script. Run from dashboard with python -B -m unittest discover -s tests."""
from copy import deepcopy
from html import escape, unescape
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


# Today nothing waits. This row stands for one that does.
# No new event is counted in steps today; the form stays and is tested with these rows.
STEPPED = dict(id="stepped", name="New event", state="running", done=2, total=5, unit="steps", at="2027-01-01T05:26:00Z", end=None, note="A short test comes first.",
               steps=[dict(name="integrals", state="done"), dict(name="read and closed", state="running", word="in part"), dict(name="gluon pole sums", state="open"), dict(name="quark pole sums", state="done"), dict(name="finite parts", state="running", word="quarks only")])
FULL = dict(STEPPED, id="full", done=5, note="Finite parts only in part; the others are being calculated.", steps=[dict(name=x["name"], state="done") for x in STEPPED["steps"]])
BARE = dict(id="bare", name="A piece without a count", state="running", done=None, total=None, unit=None, at=None, end=None, note="There is no fair count.")
# A count below its total, and a row with a second count: no row of the page has one today.
COUNTED = dict(id="counted", name="Pieces with a count", state="running", done=9, total=10, unit="groups", at="2027-01-01T05:00:00Z", end=None, note="One is left.")
TWO = dict(COUNTED, id="two", name="Two counts", done=350, total=360, unit="gluon groups", also=dict(done=74, total=77, unit="quark groups"))
WAITS = dict(id="later-sum", name="A later sum", state="waiting", done=None, total=None, unit=None, at=None, end="the pole sums", note=None)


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
        cls.left = build.read_left()
        cls.html = build.render(*build.read_inputs())
        cls.block = cls.html.split('<section id="progress">')[1].split("</section>")[0]

    def item(self, name, page=None):
        return next(i for i in (page or self.page)["items"] if i["id"] == name)

    def test_built_page_is_current(self):
        self.assertEqual((build.ROOT / "index.html").read_text(encoding="utf-8"), self.html)

    def test_block_comes_first_and_old_text_is_folded(self):
        places = [self.html.index(x) for x in ("<h1>", '<section id="news">', '<p class="first">', '<section id="speed">', '<section id="python">', '<section id="tests">', '<section id="mended">', '<section id="above">', '<section id="goal">', 'id="correction"', '<section id="point">', '<section id="today">', '<section id="five">', 'id="record"', '<section id="progress">', '<section id="results">',
                                               '<aside>', '<section id="works">', '<section id="underway">')]
        self.assertEqual(places, sorted(places))
        # The run time comes first, its conditions in the same section, and the status of the new point before its numbers.
        news = self.html.split('<section id="news">')[1].split("</section>")[0]
        for text in ("about 3 CPU hours", "normal settings", "limit of 1 in 100,000", "Conditions:", "separate calls", "quarks at 640 and gluons at 600 GeV", "with that limit switched off", "busy", "not all cleared", "Not released yet"):
            self.assertIn(text, news)
        point = self.html.split('<section id="point">')[1]
        for text in ("PRELIMINARY:", "one start point", "not all paths are cleared", "no second calculation"):
            self.assertIn(text, point.split("<table")[0])
        self.assertIn("The COMPLETE two-loop part is not in a release yet", self.front())
        folds = Folds()
        folds.feed(self.html)
        self.assertEqual((folds.depth, folds.opened), (0, 0))
        for name in ("works", "underway", "gg", "blind-verdict", "start-errors", "log"):
            self.assertTrue(folds.hidden[name], name)
        # Since 2 January all of the earlier page stands in one closed record.
        for name in ("progress", "results", "details", "finished"):
            self.assertTrue(folds.hidden[name], name)
        for name in ("news", "speed", "python", "tests", "mended", "above", "goal", "correction", "point", "today", "five"):
            self.assertFalse(folds.hidden[name], name)

    def front(self):
        return self.html.split("<main>")[1].split('id="record"')[0]

    def changed(self, **new):
        """The page with one of its data files changed."""
        data, perf = build.read_inputs()
        return build.render(data, new.pop("perf", perf), **new)

    def test_first_table_follows_the_measurements(self):
        perf = build.read_inputs()[1]
        table = self.front().split('<table class="today">')[1].split("</table>")[0]
        lines = table.split("<tbody>")[1].split("</tr>")[:-1]
        self.assertEqual(len(lines), 9)
        for entry, rows, line in zip(perf["today"]["rows"], build.today_rows(perf), lines):
            self.assertIn(build.time_span([r["cpu_s"]["median"] for r in rows]), line)
            self.assertIn(">yes<", line)
        self.assertIn("1.6 s", lines[2])
        for part in (">no<", "about 3 h", "11,084 s in separate calls", "10,852 s in one call at 600 GeV, without a limit on the error", "older programs about 37 h, forecast", "17 min, 17 cores", "95 min, 40 cores", "five published", "one preliminary"):
            self.assertIn(part, lines[8])
        faster = deepcopy(perf)
        row = next(r for r in faster["rows"] if (r["id"], r["channel"], r["setting"], r["call"]) == ("one_loop", "gg", "default", "loaded library"))
        row["cpu_s"] = dict(median=.5, p95=.6, max=.7)
        self.assertIn("0.50 s", self.changed(perf=faster).split('<table class="today">')[1].split("</tr>")[3])

    def refused(self, change, message):
        wrong = deepcopy(build.read_inputs()[1])
        change(wrong)
        with self.assertRaisesRegex(ValueError, message):
            self.changed(perf=wrong)

    def test_what_one_call_costs(self):
        calls = build.read_inputs()[1]["calls"]
        part = self.front().split('<section id="news">')[1].split("</section>")[0]
        groups = part.split("<tbody>")[1].split('<tr class="group')[1:]
        self.assertEqual(len(groups), 4)
        self.assertIn("11,084 s", groups[2])
        self.assertIn("separate calls", groups[2])
        for text in ("with AVX-512", "about eleven times more"):
            self.assertIn(text, part)
        rows = [row for group in (*groups[:2], groups[3]) for row in group.split("</tr>")[1:-1]]
        self.assertIn("Not accurate enough yet", groups[3])
        self.assertIn("−23.69 <small>± 0.50", groups[3])
        self.assertEqual(len(rows), len(calls["rows"]))
        for c, row in zip(sorted(calls["rows"], key=lambda c: ("short_of" in c, c["carried"])), rows):
            for text in (f'{c["cpu_s"]:,} s', f'{c["memory_GiB"]} GiB', f'{c["threads"]} threads', f'{c["poles"][0]} of {c["poles"][1]}', f'{c["energy"]:,} GeV'):
                self.assertIn(text, row)
        for text in ("3.112254 <small>± 0.000020", "−50.763162 <small>± 0.000063", "−71.33201 <small>± 0.00013", "+ 6,517 s before"):
            self.assertIn(text, part)
        self.assertIn("no independent value", next(row for row in rows if "1,004 GeV" in row))
        for change, message in ((lambda p: p["calls"]["rows"][1].update(cpu_s=1000), "do not give the sum"), (lambda p: p["calls"].update(conditions="None."), "with its conditions"),
                                (lambda p: p["calls"]["rows"][0].update(F="-5.1e-7"), "does not agree"), (lambda p: p["calls"]["rows"][0].update(poles=[23, 24]), "wrong pole"),
                                (lambda p: p["calls"]["rows"][3].update(error="1e-11"), "misses the limit"), (lambda p: p["calls"]["rows"][-1].pop("short_of"), "do not give the sum|misses the limit")):
            self.refused(change, message)

    def test_finite_part_tests_say_what_they_cannot_see(self):
        goal = build.read_goal()
        part = self.front().split('<section id="tests">')[1].split("</section>")[0]
        self.assertEqual(part.split("<tbody>")[1].count("<tr>"), len(goal["tests"]["rows"]))
        self.assertEqual(part.count('data-head="What it cannot see"'), len(goal["tests"]["rows"]))
        for text in ("no complete second calculation exists", "14 digits", "37 of 515", "same mistake in both partners", "all 29 rows", "one-loop amplitudes are shared", "Shared: reduction, coefficients", "32.47", "32.52", "Graphs without poles"):
            self.assertIn(text, part)
        # The word of the rule comes first and is never left out.
        blind = next(row["result"] for row in goal["tests"]["rows"] if "Feynman rules" in row["test"])
        self.assertIn("The first comparison FAILED by the rule written before: one of 25 numbers", blind)
        self.assertIn("The finite parts agree to", blind)
        self.assertLess(blind.index("FAILED"), blind.index("With its error corrected, the second comparison PASSED."))
        self.assertLess(part.index("FAILED"), part.index("None of these tests has found a wrong number"))
        for change in (lambda g: g["tests"]["rows"][0].pop("blind"), lambda g: g["tests"]["rows"][0].update(blind=""), lambda g: g["tests"].update(sum="All is well."),
                       lambda g: g["tests"]["rows"][4].update(result=g["tests"]["rows"][4]["result"].replace("FAILED", "ended"))):
            wrong = deepcopy(goal)
            change(wrong)
            with self.assertRaisesRegex(ValueError, "cannot see|not a second calculation|Both words"):
                self.changed(goal=wrong)
        above = self.front().split('<section id="above">')[1].split("</section>")[0]
        for text in ("24 of 24 poles", "no independent value", "20,863 CPU s", "an estimate, not run", "not finished", "Gluons are not calculated above the threshold", "not part of the first release", "Correction: the 3,734 CPU s", "103 of the 177"):
            self.assertIn(text, above)
        mended = self.front().split('<section id="mended">')[1].split("</section>")[0]
        for text in ("145, 167 and 126 of 460", "9 more in each step", "strong evidence and no proof", "not yet merged", "about 3.2 times a normal event", "no independent source", "put together by hand", "1.7 parts in 10,000", "still not met", "not the values at 500 GeV"):
            self.assertIn(text, mended)

    def test_python_call_is_the_measured_one(self):
        part = self.front().split('<section id="python">')[1].split("</section>")[0]
        quark = build.read_inputs()[1]["calls"]["rows"][1]
        shown = re.search(r"# (\d\.\d+e-\d+) \+- (\S+),", part)
        self.assertAlmostEqual(float(shown[1]) * 1e8, float(quark["F"]) * 1e8, places=6)
        self.assertEqual(float(shown[2]), float(quark["error"]))
        self.assertIn("not published yet", part)
        self.assertIn("No complete gluon call at a point that is not stored has been made through Python yet", part)

    def test_new_point(self):
        point = build.read_inputs()[1]["new_point"]
        part = self.front().split('<section id="point">')[1].split("</section>")[0]
        for text in ("−71.33201", "± 0.00013", "3.6% of F", "would not see a mistake", "2.536216", "± 0.000012", "s12 = 509/20", "3 the top, 4 the antitop"):
            self.assertIn(text, part)
        for change, message in ((lambda p: p["new_point"].update(state="final"), "is preliminary"), (lambda p: p["new_point"]["channels"]["gg"].update(F0="-7.7e-7"), "do not give its sum")):
            self.refused(change, message)
        self.assertEqual(point["invariants"], dict(s12="509/20", t13="-15031/1740", t14="-271/29", t23="-172/15", t24="-97683/13340"))

    def test_before_and_measured(self):
        whole = build.read_inputs()[1]["today"]["complete"]
        self.assertEqual([[p[k] for p in whole["parts"]] for k in ("cpu_s", "measured_cpu_s", "one_call_cpu_s")], [[53400, 33600, 30200, 15800], [0, 4510, 21300, 1340], [0, 3599, 6657, 596]])
        part = self.front().split('<section id="speed">')[1].split("</section>")[0]
        rows = part.split('<table class="speed">')[1].split("<tbody>")[1].split("</tr>")[:-1]
        self.assertEqual(len(rows), 5)
        self.assertEqual(rows[0].count("not done"), 2)
        for p, row in zip(whole["parts"], rows):
            for text in (f'{p["cpu_s"]:,} s', build.words(p["kind"]), *(f"{p[k]:,} s <small>measured</small>" for k in ("measured_cpu_s", "one_call_cpu_s") if p[k])):
                self.assertIn(text, row)
        for text in ("133,000 s, 37 h <small>forecast", "27,150 s, 7.5 h <small>measured</small>", "10,852 s, 3.0 h <small>measured</small>"):
            self.assertIn(text, rows[4])
        for text in ("without the search for safe paths 22 h, also a forecast", "Not all of the gain is speed", "do not search for safe paths", "two sets of ε values", "no limit on the stated error"):
            self.assertIn(text, part)
        for change, message in ((lambda p: p["today"]["complete"]["parts"][0].update(cpu_s=53401), "do not give the total"),
                                (lambda p: p["today"]["complete"]["parts"][1].update(one_call_cpu_s=2000), "do not give its run time"),
                                (lambda p: p["today"]["complete"]["parts"][2].update(measured_cpu_s=2000), "do not give the measured total")):
            self.refused(change, message)

    def test_correction_on_693_GeV(self):
        fix = self.front().split('id="correction"')[1].split("</section>")[0]
        for text in ("693 GeV is not the limit", "That was wrong:", "520 GeV", "lies below it"):
            self.assertIn(text, fix)
        region = self.front().split('id="region"')[1].split("</div>")[0]
        for text in ("below 520 GeV", "is refused", "not the share of events at the LHC", "69% at 750 GeV, 43% at 800 GeV, 23% at 874 GeV, 9% at 1,000 GeV", "top 173.3 GeV, Higgs 125 GeV"):
            self.assertIn(text, region)
        self.assertNotIn("groups of integrals with a way around", self.front())

    def test_five_results_come_from_the_results_folder(self):
        five = build.read_five()
        table = self.front().split('<table class="five">')[1].split("</table>")[0]
        rows = table.split("<tbody>")[1].split("</tr>")[:-1]
        self.assertEqual(len(rows), 5)
        for p, row in zip(five["points"], rows):
            for channel in ("gg", "qqbar"):
                shown = [float(x.replace("−", "-")) for x in re.findall(r"<td>(−?\d+\.\d+) <small>", row)][channel == "qqbar"]
                self.assertAlmostEqual(shown, float(p[channel]["averaged"]["F"]["value"]) * 1e8, delta=float(p[channel]["averaged"]["F"]["error"]) * 1e8)
        self.assertIn(build.RESULTS, self.front())
        self.assertIn("provisional", self.front())
        for text in ("held back as a blind test", "FAILED", "INCOMPLETE", "not strict bounds"):
            self.assertIn(text, self.front())
        more = deepcopy(five)
        more["points"].append(dict(more["points"][0], point=6, sqrt_s_GeV_nominal=693))
        with self.assertRaisesRegex(ValueError, "five results"):
            self.changed(five=more)

    def test_results_folder_is_consistent(self):
        from decimal import Decimal
        folder = build.ROOT.parent / "results" / "two-loop-500-600"
        rows = {tuple(line.split("\t")[i] for i in (0, 3, 4, 5)): line.split("\t")[6:] for line in (folder / "results.tsv").read_text().splitlines()[1:]}
        self.assertEqual(len(rows), 80)
        for p in build.read_five()["points"]:
            for channel, average in (("gg", 256), ("qqbar", 36)):
                for name, n in (("summed", 1), ("averaged", average)):
                    v = {q: Decimal(p[channel][name][q]["value"]) for q in ("F0", "F1", "F2", "F")}
                    e = {q: Decimal(p[channel][name][q]["error"]) for q in v}
                    self.assertLess(abs(v["F0"] + 5 * v["F1"] + 25 * v["F2"] - v["F"]), e["F"] / 10)
                    self.assertLess(abs(v["F"] * n - Decimal(p[channel]["summed"]["F"]["value"])), e["F"] * n / 10)
                    for q in v:
                        self.assertEqual(rows[str(p["point"]), channel, "1" if n == 1 else f"1/{n}", q], [p[channel][name][q]["value"], p[channel][name][q]["error"]])
        library = json.loads((folder / "library.json").read_text())
        self.assertEqual(len(library["comparison_with_results_json"]), 15)
        self.assertTrue(all(c["within_errors"] for c in library["comparison_with_results_json"]))

    def test_goal_bars_and_their_checks(self):
        goal = build.read_goal()
        part = self.front().split('<section id="goal">')[1]
        self.assertEqual(part.count('role="progressbar"'), len(goal["bars"]))
        self.assertIn("Cross sections are not a goal", part)
        self.assertEqual(self.front().count('role="progressbar"'), len(goal["bars"]) + len(goal["tests"]["bars"]))
        for b in goal["bars"]:
            self.assertIn(f'{b["done"]} of {b["total"]}</span>', part)
        self.assertIn("not in a release yet", part)
        for change in (lambda g: g["bars"][0].update(done=461, total=460), lambda g: g["unknown"].extend(["One more."] * 3), lambda g: g.update(goal="This is proven."),
                       lambda g: g.update(updated_utc="2099-01-01T00:00:00Z")):
            wrong = deepcopy(goal)
            change(wrong)
            with self.assertRaises(ValueError):
                self.changed(goal=wrong)

    def test_bars_say_the_same_in_numbers_and_to_readers(self):
        bars = [i for i in self.page["items"] if "steps" not in i and (i["state"] != "done" or {"fold", "note"} & set(i))]
        # The full bar of the gluon graphs stays in its card, because limits stand beside it.
        self.assertIn("gluon-values", [i["id"] for i in bars])
        rows = [x for part in ("running", "waiting") for r in self.left[part] if r["total"] for x in (r, *([r["also"]] if "also" in r else []))]
        used = json.dumps(self.page["left"]).count('"row": ')
        self.assertEqual(self.block.count('role="progressbar"'), len(bars) + 2 + len(rows) + used - sum(json.dumps(self.page["left"]).count(f'"row": "{r["id"]}"') for part in ("running", "waiting") for r in self.left[part] if not r["total"]))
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
        # The third test stands beside the first two, with its limits, and does not touch their sentence.
        self.assertEqual(blind, "Open point: the first blind test (24 December) FAILED and the second is INCOMPLETE.")
        light = self.item("gluon-light")
        self.assertEqual([x["state"] for x in light["steps"]], ["done", "done", "done", "waiting"])
        card = unescape(re.sub(r"<[^>]*>", " ", self.block.split('id="p-gluon-light"')[1].split("</article>")[0]))
        for term in (blind, *light["note"], "Other events and single graphs, tested in the same way", "After renormalisation and infrared subtraction, at the same event, blind: all 14 finite results agree (1 January, 03:59 UTC)", "Counterterms and infrared subtraction agree to 15 digits, the 14 finite results to 3.5 in 10,000 or better", "All 14 finite sums agree, to about four digits (largest relative difference 1.1 in 10,000), and all 56 pole sums agree, 28 of them zero.", "renormalisation and infrared subtraction were not in the test", "It was one event, and sums were compared, not single graphs.", "Nothing follows for the graphs without a light-quark loop.", "sessions of the same model, which can share mistakes", "The value does not stand on this page."):
            self.assertIn(term, card)
        for old in (" It was one event, and sums were compared, not single graphs.", "renormalisation and infrared subtraction were not in the test", "both stay on record", build.THIRD_TEST, "so it is no second test of the integrals", " One event, sums and not single graphs, the same definitions on both sides, sessions of the same model."):
            page = deepcopy(self.page)
            next(x for x in page["items"] if x["id"] == "gluon-light")["note"] = [x.replace(old, "") for x in light["note"]]
            with self.subTest(without=old), self.assertRaises(ValueError):
                build.validate_items(page)
        # Every sentence that says the third test passed names the bare sum and the one event.
        for told in re.findall(r"blind test[^.;]*?\bpassed\b[^.;]*", unescape(build.SIX_PASS.sub("", build.EIGHT_PASS.sub("", build.RARE_PASS.sub("", build.SAMPLE_PASS.sub("", build.FACTOR_PASS.sub("", re.sub(r"<[^>]*>", "", self.html))))))), re.I):
            self.assertRegex(told, r"blind test passed for the bare sum at one event")
        self.assertNotRegex(self.block, r"[Tt]hird blind test is running|third running")
        # The sentence on the estimate stands once beside each of the two numbers, in the log entry of the third number and nowhere else.
        self.assertEqual((self.block.count(build.ESTIMATE), self.html.count(build.ESTIMATE)), (2, 3))
        for name in ("first-number", "first-gluon-number"):
            self.assertIn(build.ESTIMATE, self.block.split(f'id="{name}"')[1].split("</article>")[0].split("<details")[0])
        self.assertNotRegex(self.block, "strict bound(?!; it may)|No error on this page is proven|assumed, not measured")
        for name in self.page["finished"]:
            self.assertIn(f"<li>{build.words(name)}</li>", self.block)

    def test_the_complete_result_stands_with_its_limits_and_without_its_value(self):
        whole = self.item("complete-event")
        self.assertEqual((whole["note"], whole["missing_text"]), build.COMPLETE)
        card = self.block.split('id="p-complete-event"')[1].split('id="p-cross-section"')[0]
        for term in ("renormalised and with the infrared poles subtracted, for three colours and five light flavours",
                     "Both programs add the same input files.",
                     "Not in it are the squared one-loop amplitude, which is there as a separate result, and real radiation.",
                     "It is not a cross section. It is provisional, and its values are not published.",
                     "At the three new random events the finite parts were calculated only once; there is no direct check and no second way by another event, and only a few groups were carried a second time (three, three and twelve).",
                     "At 693 GeV the finite gluon part was calculated only once, with a blind test of eight chosen single graphs, which agree (limits under “Finished”); directly checked there are only two groups of integrals with a closed top loop",
                     "nine, one of them among the twelve, were carried a second time; all agree",
                     "On the finite quark parts there see “Finished”.",
                     "At 600 GeV the finite parts without a light-quark loop were calculated only once, in both channels. Six single graphs checked blind there agree (limits under “Finished”); no group of integrals was calculated directly",
                     "This event was chosen, not drawn, and its point was moved a little before any value was there",
                     "start from the same values at the first event at 500 GeV, so an error common to all would not be seen.",
                     "Random samples of single graphs in both channels agree there, for the quarks after a first run that failed; this is no second calculation of the sum.",
                     "in 6 at 693 GeV and in 13 at 600 GeV; of the quark sums one tests little at 693 GeV and none at 600 GeV. 623 of the 2,280 stored gluon results at the six events have lines above their own error limit, a third of the allowed pole difference. All were named and read when they were accepted. For one of them, at 693 GeV, the reason had never been written down; it was allowed on 2 January, after the sum had been formed, because two separate calculations of the same integrals agree there."):
            self.assertIn(term, unescape(card))
        # Nothing about its value, size or sign. Its relative errors stand in one sentence for all events, not in a table.
        # The blind quark test has its own card: both runs in one sentence, the slip and the limits beside it.
        rules = self.item("quark-rules")
        own = unescape(self.block.split('id="p-quark-rules"')[1].split('id="p-complete-event"')[0])
        for term in (rules["missing_text"], rules["note"], *(x["text"] for x in rules["steps"])):
            self.assertIn(term, own)
        for key, old, new in (("missing_text", "failed on the first run, because the other session had written its numbers with too few digits; ", ""), ("missing_text", " Against the rule of the test, a session had told the other side beforehand how accurate its numbers needed to be and that they were accurate enough; it named no value and nothing about agreement.", ""), ("note", " It is no proof for the sum;", " For the sum:"), ("note", "this test explains none of them", "this test is good"), ("missing_text", "Every number that failed was off by less than half a unit of its last written digit, so too few written digits are very likely the reason. In the undecided graph its own error is too large. ", "")):
            page = deepcopy(self.page)
            item = next(x for x in page["items"] if x["id"] == "quark-rules")
            self.assertIn(old, item[key])
            item[key] = item[key].replace(old, new)
            with self.subTest(without=old), self.assertRaises(ValueError):
                build.screen(page)
                build.validate_items(page)
        for told in re.findall(r"[^.]*per cent[^.]*faulty[^.]*", unescape(re.sub(r"<[^>]*>", "", self.html))):
            if "about 10 per cent for faulty quark graphs that pages 189 and 190 and post #445 stated is withdrawn" in told:
                continue
            self.assertIn("more than about 7 per cent of faulty graphs", told.replace("More than", "more than"))
            self.assertNotIn("quark graphs", told)
        # Nowhere on the page is the second run told without the first.
        plain = " ".join(unescape(re.sub(r"<[^>]*>", "", self.html)).split())
        self.assertEqual(plain.count("passed on the second run"), len(build.QUARK_PASS.findall(plain)))
        about = "The estimated relative errors are about 1 in 60,000 or smaller at all six events."
        self.assertEqual(unescape(card).count(about), 1)
        for text in build.COMPLETE:
            self.assertEqual(self.html.count(build.words(text)), 1)
            self.assertIn(build.words(text), card)
        self.assertEqual(self.html.count(build.words(build.COMPLETE_CARD)), 3)
        self.assertNotIn("<table", card)
        self.assertNotRegex(unescape(card).replace(about, ""), r"GeV⁻²|per cent|%|positive|negative|×|relative")
        self.assertEqual([x["state"] for x in whole["steps"]], ["done", "done", "done", "done", "done", "done", "done"])
        for key, old in (("missing_text", " It is not a cross section."), ("missing_text", ", so an error common to all would not be seen"), ("missing_text", "the finite parts were calculated only once"), ("note", "Both programs add the same input files. "), ("note", ", renormalised and with the infrared poles subtracted")):
            page = deepcopy(self.page)
            item = next(x for x in page["items"] if x["id"] == "complete-event")
            self.assertIn(old, item[key])
            item[key] = item[key].replace(old, "")
            with self.subTest(without=old), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_highest_power_pole_test_is_shown_with_its_limits(self):
        poles = self.item("gluon-poles")
        self.assertIn(dict(text="No closed top loop, highest power: PASS on 30 December, all four poles", state="done"), poles["steps"])
        for term in ("500 and 693 GeV", "poles only", "nothing about the finite part", "no blind test", "blind tests then concerned one light-quark loop", "not independent of each other", "same input values",
                     "errors that cancel in the sum are not seen", "widened the limits",
                     "after the sizes of the errors were known", "before the new differences"):
            self.assertIn(term, poles["fold"][0])
        self.assertLessEqual(poles["fold"][0].count(". ") + 1, 4)
        self.assertEqual(poles["missing_text"], "Poles only, and no blind test. The full limits of the two PASS results of 30 December are in the fold.")
        self.assertTrue(any("693" in g["title"] and g["id"] == "gluon-693" for g in self.page["groups"]))
        self.assertIn(dict(text="Pole test without a closed top loop, highest colour power: PASS on 30 December, all four poles", state="done"), self.item("gluon-693")["steps"])
        self.assertIn("poles only", self.item("gluon-693")["missing_text"])
        # The passage on the less exact files stands once in full, with two references to it.
        for name, key in (("gluon-693", "missing_text"), ("gluon-poles", "note")):
            for term in ("On integral files at this energy that are less exact than others see “Test of the integral files”; the PASS stays.", "covers the poles only"):
                self.assertIn(term, self.item(name)[key])
        self.assertEqual(self.block.count("For 58 of its lines two files differ slightly"), 1)
        files = self.item("gluon-files")["steps"][0]["below"]
        for term in ("to better than {9e-19} of the integral", "48 of the 340 files are less exact than others, by at most {1.8e-19} of an integral", "None of these numbers reaches the limit of the old test, {9e-19}"):
            self.assertIn(term, files)
        self.assertEqual(48 + 67 + 225, 340)
        # The old sentence was wrong. It is named as a correction and stands nowhere as a fact.
        self.assertNotIn("The 340 files at 693 GeV are those behind", self.block)
        self.assertNotRegex(self.block, "174 of its 1,214|55 less exact files|line by line\\. ?For")
        fold = " ".join(self.item("gluon-files")["fold"])
        for term in ("No line of the pole test at the highest colour power takes a value from one of the less exact files. For 58 of its lines two files differ slightly and we do not know which one is less exact; the next version of our error table takes the difference as their error.", "The PASS of the test stays; it covers the poles only."):
            self.assertIn(term, fold)
        self.assertNotIn("the next table takes", self.block)

    def test_first_number_stands_with_its_limits_and_without_its_value(self):
        card = self.block.split('id="first-number"')[1].split("</article>")[0]
        visible, second, more, fold = card.split("<details")
        # Two limits for specialists have a fold of their own; its title names both.
        self.assertTrue(second.startswith("><summary>Limits of the 630 second values, and what “two values” means</summary>"))
        self.assertTrue(more.startswith("><summary>Two more weak points: a common factor, and coarser settings</summary>"))
        self.assertEqual([[text.startswith(x) for text in self.page["result"]["short"]] for x in (build.SECOND_LIMITS, build.MORE_LIMITS)], [[False, True, True, False, False, False], [False, False, False, False, True, True]])
        for name, where in (("text", visible), ("short", visible), ("agreed", fold), ("weak", fold), ("more", fold)):
            for text in self.page["result"][name]:
                self.assertIn(build.words(text), second if text.startswith(build.SECOND_LIMITS) else more if text.startswith(build.MORE_LIMITS) else where)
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
        for term in ("one agrees to 18 digits, eleven to between 7 and 10 digits, and one to 5 digits", "the next order was compared too, to 4 digits", "For the last twelve the direct calculation itself claimed only 3 to 5 digits, and the limits of the test followed from that.", "rules were written before the comparison", "deliberately wrong candidates were refused each time"):
            self.assertIn(term, direct["missing_text"])
        for term in ("for these integrals only", "does not test the reduction, the numerators, the fit in ε or the other integrals of a line", "About 50 of the 114 weakest lines cannot be reached"):
            self.assertIn(term, direct["fold"][0])
        # One short sentence stands beside the result and names the fold with the limits.
        self.assertEqual(direct["note"], "This is a test of these integrals only. Its limits are in the fold.")
        shown, folded = self.block.split('id="p-quark-direct"')[1].split("</details>")[0].split("<details>")
        self.assertIn(f'<p>{build.words(direct["missing_text"])}</p><p>{build.words(direct["note"])}</p>', shown)
        self.assertIn(f'<p>{build.words(direct["fold"][0])}</p>', folded)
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
        for term in ("It is the bare amplitude, not renormalised; the quark number is given after renormalisation and infrared subtraction. No light-quark loops, closed top loops included, top and Higgs widths zero", "not yet the physical result"):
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

    def test_both_published_numbers_that_differ_stand_together(self):
        both = ("one of nine finite parts", "one of 15")
        text = lambda part: unescape(re.sub(r"<[^>]*>", "", part)).lower()
        rows = [x for x in self.left["open"] if x["link"] == "g-published"]
        self.assertEqual([(x["name"], x["more"]) for x in rows], [("One published number that differs, cause unknown", "quarks with one closed top loop (arXiv:2402.03301): one of nine finite parts, 3.1 summed errors away. Our 16 graph values were calculated twice, none of them blind; a mistake of ours is not excluded. For the second number that differs (one of 15 with one light-quark loop) a blind calculation agrees with ours; its test against the printed number stays FAILED")])
        table = next(x for x in self.page["overview"]["rows"] if x["link"] == "g-published")
        self.assertEqual(table["text"], "Three of 27 beyond three quoted errors: one has an exact formula on our side; one recalculated blind, agrees with ours; one unexplained (closed top loop)")
        self.assertEqual(self.item("published")["steps"][0]["text"], "All 27 finite numbers compared (about 25 independent): three lie beyond three quoted errors, all at the same event. One, with two light-quark loops (3.3), has an exact formula, which ours follows, so there the paper's error is probably too small")
        self.assertEqual(self.item("published")["note"][1], "Before renormalisation the printed number with one light-quark loop that differs lies 2.7 quoted errors from the blind one and from ours, after it 3.6, where our own terms stand on both sides. So the error quoted there is probably too small; why, we do not know. Limits stand under “Finished”.")
        self.assertIn("misses the prediction by 7.0 times its quoted error. This shows that this number is off by more than its quoted error; it does not say how that error was made.", self.item("published")["note"][0])
        self.assertIn("none of them blind; a mistake of ours is not excluded", self.item("published")["missing_text"])
        for part in (rows[0]["more"], " ".join(self.page["result"]["short"]), " ".join(x["text"] for x in self.item("published")["steps"]).replace("14 of 15", "one of 15") + self.item("published")["missing_text"]):
            for term in both:
                self.assertIn(term, text(part))
        self.assertIn("The published numbers that differ from ours belong to other events; this test explains none of them.", self.item("quark-rules")["note"])
        for bad in (dict(rows[0], name="All published numbers agree with ours"), dict(rows[0], more=rows[0]["more"].split(";")[0])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                build.validate_open(dict(self.left, open=[bad if x is rows[0] else x for x in self.left["open"]]), build.instant(build.updated(self.page, self.left)))
        page = deepcopy(self.page)
        next(x for x in page["overview"]["rows"] if x["link"] == "g-published")["text"] = "One of nine finite parts with one closed top loop differs"
        with self.assertRaises(ValueError):
            build.validate_overview(page)
        # The form for other groups is ready; nothing is given away by it.
        form = next(x for x in self.left["finished"] if x.startswith("Form for giving"))
        self.assertEqual(form, "Form for giving the numbers of the six events to other groups (1 January), with an example with invented numbers. A second reader read the words and formulas, not the numbers, and found nothing wrong. Still open: contact, licence, date, and the word of the project owner. Nothing was given away. No value is published")

    def test_published_numbers_say_what_differs_and_what_is_not_secured(self):
        item = self.item("published")
        card = self.block.split('id="g-published"')[1].split("</article>")[0]
        for term in ("One of nine finite parts does not agree.", "three colour structures at three events: {CF}, the part with the colour factor of a quark; {CA}, the part with the colour factor of a gluon; and {d33}", "The {d33} part at the first event",
                     "3.1 times the sum of both errors as stated on 24 December (limit 3)", "We keep it as a difference, because a second calculation with another program gives the same value.",
                     "share the event, the list of graphs and the formulas", "We do not know the cause", "comparison of 24 December", "in six of the nine parts ({CA} and {d33} at each event)"):
            self.assertIn(term, item["missing_text"])
        for term in ("a prediction made from one-loop amplitudes", "for all poles at all three events", "in five of nine cases ({d33} at each event, {CA} at the first two)", "seen but not secured",
                     "{d33} at {eps2} at the second event, misses the prediction by 7.0 times its quoted error", "more than 2.7 quoted errors", "For the {CF} and {CA} poles this prediction uses constants from the same paper"):
            self.assertIn(term, " ".join(item["note"]))
        self.assertLess(card.index(build.words(item["missing_text"])), card.index(build.words(item["note"][0])))
        self.assertLess(card.index(build.words(item["note"][0])), card.index(build.words(item["note"][1])))
        gluon = self.item("published-gluon")
        self.assertEqual([s["state"] for s in gluon["steps"]], ["done", "done", "done", "done"])
        self.assertIn("its poles match a prediction made before, in 8 of 8 rows", gluon["steps"][1]["text"])
        self.assertIn("agree with ours in all printed digits (six)", gluon["steps"][0]["text"])
        for term in ("arXiv:2612.27112, Table 7, two-loop row, the fourth of its points", "agrees with a published one in all six printed digits", "the first agreement of our gluon part without a closed top loop with a value made by others", "were fixed before the comparison, and the comparison was run once. No session that calculated knew the published number; the coordinating session, which did not calculate, did."):
            self.assertIn(term, gluon["missing_text"])
            self.assertIn(term, card)
        # What the comparison does not test stands open beside it, and no number.
        for term in ("the leading power of N (the number of colours) only, with five light flavours and no closed top loop", "so the carrying between events is not tested", "The other powers of N, closed top loops and quarks are not tested.", "Two mistakes that cancel would not be seen.", "Six digits are tested, no more.", "Neither number stands on this page.", "its other powers were not"):
            self.assertIn(term, " ".join(gluon["note"]))
            self.assertIn(term, card.split('id="p-published-gluon"')[1].split("<details")[0])
        for entry in json.loads((build.ROOT / "status.json").read_text())["log"]:
            if "agrees with a published one" in entry["text"]:
                self.assertIn(entry["limits"], entry["text"])
        for told in re.findall(r"[^.]*published one[^.]*", unescape(re.sub(r"<[^>]*>", " ", self.html))):
            self.assertNotRegex(told.replace("2612.27112", ""), r"\d[.,]\d{3}|×|half a unit|first comparison of a finite part")
        self.assertNotRegex(self.block, r"No two-loop comparison exists|kept from everybody|being calculated</p>")
        self.assertIn('<span class="tag">Corrected on 30 December</span>', card)
        for old in ("does not come from our integrals", "M9290afcf03"):
            self.assertNotIn(old, self.html)
        for new in ("a second calculation with another program gives the same value. Both calculations share the event, the list of graphs and the formulas.", "our cautious error bound is above the limit of the test in five of nine cases"):
            self.assertIn(new, self.html)
        # The two wrong statements of the page before stand only in the correction in the log.
        log = self.html.index('id="log"')
        for wrong in ("six of nine", "Six of nine", "three are open", "three open", "unexplained differences at"):
            self.assertNotRegex(self.html[:log], wrong)
        self.assertEqual(self.html.count("six of nine"), 1)

    def test_overview_follows_what_is_left_and_is_short(self):
        view = self.page["overview"]
        before, rest = self.block.split('<div class="overview">')
        self.assertNotIn('"steps"', json.dumps(view))
        # One closed fold only stands before the overview: the rest of what is finished.
        self.assertEqual((before.count("<details>"), before.count("<details")), (1, 1))
        self.assertIn('id="what-is-left"', before)
        self.assertLess(self.block.index('class="overview"'), self.block.index('class="lead"'))
        piece = rest.split('id="left-details"')[0]
        self.assertNotIn("<details", piece)
        self.assertLessEqual(len(unescape(re.sub(r"<[^>]*>", " ", piece)).split()), 375 + len(view["made"].split()) + len(unescape(re.sub(r"<[^>]*>", " ", build.news_lines(view["news"]))).split()))
        # The good comparison stands with its limits, the failed blind checks as openly. At most 170 words, no value, no size and no sign of a change.
        self.assertEqual(view["news"], [
            "Three of 27 published quark numbers lie beyond three quoted errors: one known exactly, one recalculated blind, both matching ours; one unexplained.",
            "Blind test of six gluon graphs passed at 600 GeV; eight chosen agreed at 693 GeV.",
            "Blind test of forty gluon graphs passed at one event, excluding more than about 7 per cent of faulty graphs (95 per cent confidence), for faults visible there at this accuracy.",
            "Blind test of 117 quark graphs at one event: failed on the first run, because the other session had written its numbers with too few digits; passed on the second run with the same numbers written out in full (8 failed at first; one undecided). All these blind tests: bare graphs, no proof for sums.",
            "Complete two-loop result at six events, provisional: no cross section. Most finite parts without light-quark loops calculated once; no integral group calculated directly at 600 GeV. All share start values: a common error stays hidden.",
            "Near event: blind checks FAILED in 3 of 12 gluon, 3 of 6 quark groups (details)."])
        self.assertLessEqual(sum(len(text.split()) for text in view["news"]), 175)
        self.assertIn(f'<h3>Overview</h3>{build.news_lines(view["news"])}<p class="made">', self.block)
        self.assertIn('3 of 12 gluon, 3 of 6 quark groups (<a href="#left-details">details</a>).', self.block)
        self.assertNotIn("All checks passed", self.block)
        self.assertNotRegex(self.block, "is withdrawn and formed again|cause is (?:known|found)|strongest single test")
        # The page names no number for the limit of a blind check and no size of a change.
        told = [x for x in re.split(r"(?<=[.!?:;]) ", unescape(re.sub(r"<[^>]*>", " ", self.html))) if re.search(r"blind check|small change|stayed within", x)]
        self.assertTrue(told)
        for sentence in told:
            self.assertNotRegex(sentence, r"\d\s*(?:per cent|%|parts in)|GeV⁻²|times (?:larger|smaller)")
        cut = lambda k, old, new: [text.replace(old, new) if n == k else text for n, text in enumerate(view["news"])]
        for bad in ([], *([x for k, x in enumerate(view["news"]) if k != n] for n in range(6)), cut(0, "one unexplained", "none open"), cut(0, "Three of 27", "Two of 27"), cut(1, " at 600 GeV", ""), cut(1, "eight chosen", "eight"), cut(2, " at one event", ""), cut(2, " (95 per cent confidence)", ""), cut(2, ", for faults visible there at this accuracy", ""), cut(3, "failed on the first run, because the other session had written its numbers with too few digits; ", ""), cut(3, ", because the other session had written its numbers with too few digits", ""), cut(3, " at one event", ""), cut(3, "8 failed at first; ", ""), cut(3, "; one undecided", ""), cut(3, ", no proof for sums", ""), cut(4, " at six events", ""), cut(4, " Most finite parts without light-quark loops calculated once;", ""), cut(4, "no integral group calculated directly at 600 GeV", "checked"), cut(4, ": a common error stays hidden", ""), cut(4, "no cross section", "done"), cut(4, ", provisional", ""),
                    cut(5, "FAILED in 3 of 12 gluon, 3 of 6 quark groups", "agreed"), [*view["news"], "All checks passed."]):
            self.assertNotEqual(bad, view["news"])
            page = deepcopy(self.page)
            page["overview"]["news"] = bad
            with self.subTest(news=bad), self.assertRaises(ValueError):
                build.validate_items(page)
        # The long text on the third number stands in its card only.
        for text in (*build.NUMBER[1:], build.COARSE):
            self.assertEqual(self.block.count(build.words(text)), 1)
        self.assertIn('<a href="#finished">Finished</a>: tree level,', piece)
        self.assertEqual(self.html.count('id="finished"'), 1)
        self.assertEqual([row["state"] for row in view["rows"]], ["provisional", "provisional", "open", "open", "compared", "problem", "blind", "none"])
        self.assertNotIn("way to the first number", self.block)
        lines = piece.split("<li ")[1:]
        self.assertEqual(len(lines), 8)
        # The one comparison stands with what it does not test.
        self.assertIn("<b>Compared once</b>", lines[4])
        for term in ("All six printed digits agree, at one event", "Not tested: other powers of N, closed top loops, quarks, the carrying between events"):
            self.assertIn(term, lines[4])
        # The failed blind checks of the near event have their own row, without a bar.
        self.assertIn("<b>Blind checks failed</b>", lines[6])
        self.assertIn("FAILED in 3 of 12 gluon groups and 3 of 6 quark groups", lines[6])
        self.assertIn("an error common to these events would not be seen", lines[6])
        self.assertIn(".overview :is(.problem,.blind) .what b", (build.ROOT / "dashboard.css").read_text())
        for row, line in zip(view["rows"], lines):
            self.assertIn(f'<a href="#{row["link"]}">{row["name"]}</a><b>{build.OVERVIEW[row["state"]]}</b>', line)
            self.assertEqual(self.html.count(f'id="{row["link"]}"'), 1)
            self.assertIn(build.words(row["next"]), line)
            self.assertEqual("progressbar" in line, row["bar"] is not None)
            self.assertEqual("%</strong>" in line, row["bar"] is not None)
        values = self.item("gluon-values")
        for line, done, total in ((lines[0], 630, 630), (lines[1], values["done"], values["total"])):
            self.assertIn(f"{done:,} of {total:,} ", line)
            self.assertIn(f'aria-valuenow="{done}"', line)
            self.assertIn(f'width:{100 * done / total:.2f}%', line)
        second = self.item("gluon-second")
        self.assertIn(f'<p class="also">{second["done"]:,} of {second["total"]:,} nonzero values have a second value (table 194, 1 January)</p>', lines[1])
        self.assertIn("Highest colour power: pole test PASS (poles only). 481 graphs set aside", lines[2])
        self.assertIn("Bare and renormalised sums passed a blind test at one event. First blind test FAILED, second INCOMPLETE; both stay on record", lines[3])
        self.assertIn("Other events and single graphs: not tested this way", lines[3])
        self.assertIn("Three of 27 beyond three quoted errors: one has an exact formula on our side; one recalculated blind, agrees with ours; one unexplained (closed top loop)", lines[5])
        self.assertIn("Quarks, against published numbers", lines[5])
        for line in lines[2:]:
            self.assertNotIn("meter", line)
        # One word for the state of 693 GeV: open in the table and in the block, nothing running in the card.
        self.assertEqual([r["state"] for r in self.left["open"] if r["link"] == "g-gluon-693"], [])
        self.assertNotIn("running", [self.item("gluon-693")["state"], *(x["state"] for x in self.item("gluon-693")["steps"])])
        self.assertIn("Every estimated error on this page is an estimate that may be too small, not a hard limit. A real error may be about three times larger; that is accepted where the estimate is far below what the result needs.", piece)
        self.assertEqual([s["state"] for s in self.item("published")["steps"]], ["done", "open", "open", "done", "open"])
        self.assertEqual(self.item("published")["steps"][3]["text"], "All 85 graphs with one light-quark loop again at this event, blind (1 January): 220 of 220 numbers agree with ours, not with the printed number")
        self.assertEqual(self.item("published")["steps"][2]["text"], "One light-quark loop, at another Higgs mass: 14 of 15 numbers agree; one FAILED the test of 24 December, by 3.6 summed errors, and stays recorded so (same paper, arXiv:2402.03301)")
        self.assertIn("not the way to a cross section", piece)
        for k, changes in ((0, dict(bar=dict(done=553, total=630))), (0, dict(state="done")), (1, dict(link="nowhere")), (1, dict(state="good")),
                           (1, dict(next="")), (3, dict(bar=dict(steps="gluon-light"))), (3, dict(state="running")), (3, dict(state="done")), (3, dict(next="No date")), (3, dict(text="Bare and renormalised sums passed a blind test at one event")), (3, dict(text="All computed")), (4, dict(state="done")), (4, dict(next="No date")), (4, dict(text="Agrees")), (4, dict(bar=dict(done=6, total=6))), (5, dict(state="running")), (5, dict(bar=dict(done=6, total=9))), (6, dict(text="Good")), (6, dict(state="provisional")), (6, dict(bar=dict(done=12, total=18))), (7, dict(bar=dict(done=0, total=1))), (1, dict(also=dict(item="gluon-second", text=""))), (3, dict(also=dict(item="gluon-second", text="x")))):
            page = deepcopy(self.page)
            page["overview"]["rows"][k].update(changes)
            with self.subTest(row=k, changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_second_calculations_at_the_finite_order_keep_their_limits(self):
        item = self.item("gluon-finite-second")
        self.assertEqual(319 + 44, 363)
        for term in ("363 graphs where poles test little (319 without a pole, 44 with two closed top loops)", "The 44 are not among the 3,077"):
            self.assertIn(term, item["missing_text"])
        self.assertEqual([n for _, n in item["parts"]["rows"]], [52, 160, 146, 2, 3])
        self.assertEqual(sum(n for _, n in item["parts"]["rows"]), item["parts"]["total"])
        shown = self.block.split('id="p-gluon-finite-second"')[1].split('id="p-gluon-poles"')[0]
        for name, n in item["parts"]["rows"]:
            self.assertIn(f'<th scope="row">{name}</th><td>{n}</td>', shown)
        self.assertLess(shown.index("</table>"), shown.index("No comparison of those made disagrees"))
        for term in ("Every integral that can matter by the rule above has a second calculation", "for 67 of these graphs some integrals only by a weaker comparison", "36,505 of 40,385", "In 5 of these graphs an integral with a large contribution was calculated once", "State of 31 December, 08:03 UTC", "counted with the new rule"):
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
        self.assertEqual((item["done"], item["total"], item["state"]), (2197, 2197, "done"))
        self.assertLessEqual(item["total"], self.item("gluon-values")["done"])
        for term in ("none disagrees", "For all of them the reduction was compared", "Count of 31 December, 15:37 UTC, for the 2,197 nonzero two-loop graphs that have a value."):
            self.assertIn(term, item["missing_text"])
        # The bar is full. Its limits stay beside it, so it stays in its card.
        self.assertIn(f"<p>{build.words(item['note'])}</p>", self.block.split('id="p-gluon-reduction"')[1])
        for term in ("modulo large prime numbers", "three values of ε", "one event", "neither the integrals nor the expressions before the reduction"):
            self.assertIn(term, item["note"])
        stored = self.item("gluon-stored")
        self.assertIn('all 2,860 nonzero values that existed at 500 GeV at 07:16 UTC', stored["steps"][0]["text"])
        self.assertIn("not that the integrals are right", stored["missing_text"])
        self.assertNotRegex(self.block, "being listed|has changed nothing so far")

    def test_what_is_left_stands_first_and_shows_only_unfinished_work(self):
        t = self.left
        piece = self.block.split('id="what-is-left"')[1].split("</article>")[0]
        head = self.block.split('id="what-is-left"')[0]
        # Directly under the headline: no table, no list, no fold and the two pieces of news only before it.
        self.assertNotRegex(head, "<table|<ul|<details|class=\"meter|<li")
        self.assertEqual(head.count('class="headline"'), 2)
        self.assertLess(len(unescape(re.sub(r"<[^>]*>", " ", head)).split()), 75)
        self.assertLess(self.block.index('id="what-is-left"'), self.block.index('class="overview"'))
        self.assertEqual((piece.count("<details>"), piece.count("<details")), (1, 1))
        # The first line counts the rows; the bars follow at once. The line on the names of the events stands below all rows.
        self.assertIn(f'<strong>{len(t["running"])} running, {len(t["waiting"])} waiting, {len(t["open"])} open.</strong> State of ', piece)
        self.assertRegex(piece, r'End times are forecasts\.</p>\n    <p class="how">.*</p>\n    <h4>Running</h4>')
        # Above everything the way to a cross section: four stages in words, and the last one has not begun.
        way = piece.split('<ol class="way">')[1].split("</ol>")[0].split("<li ")[1:]
        self.assertLess(piece.index('<ol class="way">'), piece.index("running, "))
        self.assertEqual([x.split('class="')[1].split('"')[0] for x in way], ["provisional", "provisional", "provisional", "none"])
        for x, line, name, text in zip(t["way"], way, ("Two-loop numbers at one event, quarks and gluons", "All two-loop parts together at six events", "A routine for new events", "Integration over many events"), ("There, provisional", "There since 1 January, 08:30 UTC, provisional", "There, provisional, with many steps by hand: five new events from start to end, two at other energies; two of five drawn events were left out", "NOT STARTED. It is not known yet how many events are needed; the segments do not show the amount of work")):
            self.assertEqual((x["name"], x["text"]), (name, text))
            self.assertIn(f"{name}</strong><span>{text}</span>", line)
        self.assertIn(f'</ul>\n    <p class="about">{build.EVENTS}</p>\n    <div class="ready">', piece)
        for name in ("first (500 GeV)", "second (500 GeV, the Higgs boson turned by one degree)", "near (", "half way (", "random (", "new random (", "two more at 693 and 600 GeV", "The first event is the start of all others; the third gluon number belongs to it, and it has no complete result.", "Group: integrals that are calculated together.", "Way: the path from an event with known values to a new one"):
            self.assertIn(name, build.EVENTS)
        places = [piece.index(x) for x in ("<h4>Running</h4>", "<h4>Waiting</h4>", "<h4>Open or not started</h4>", "<b>Finished:</b>") if x in piece]
        self.assertEqual(places, sorted(places))
        self.assertEqual(len(places), 3 + bool(t["waiting"]))
        self.assertIn(f"State of {build.day_time(build.instant(t['now']))}. All times are UTC. End times are forecasts.", piece)
        lines = piece.split('<ul class="later">')[0].split("</ol>", 1)[1].split("<li ")[1:]
        rows = [*t["running"], *t["waiting"]]
        self.assertEqual(len(lines), len(rows))
        for row, line in zip([*rows, STEPPED, FULL, COUNTED, TWO], [*lines, *(build.open_row(x, build.instant(t["now"])) for x in (STEPPED, FULL, COUNTED, TWO))]):
            self.assertIn(f'<strong>{build.words(row["name"])}</strong>', line)
            # A second count has its own bar, number and share.
            self.assertEqual(line.count('class="meter"'), 0 if row["total"] is None or "steps" in row else 1 + ("also" in row))
            if "also" in row:
                more = row["also"]
                self.assertLess(more["done"], more["total"])
                self.assertIn(f'aria-valuetext="{more["done"]:,} of {more["total"]:,} {more["unit"]}, running"><span class="run" style="width:{100 * more["done"] / more["total"]:.2f}%">', line)
                self.assertIn(f'<b>{more["done"]:,} of {more["total"]:,}</b> {more["unit"]}</span><span>{100 * more["done"] // more["total"]}% · {build.open_time(row, build.instant(t["now"]))}</span>', line)
            self.assertIn(f'<b class="chip {"problem" if "word" in row else row["state"]}">{row.get("word", build.CHIPS[row["state"]])}</b>', line)
            # No bar of unfinished work is full, except that of steps which are all done; its note says what is being calculated.
            self.assertNotRegex(line, r"[{}]|100%|width:100")
            self.assertEqual(("meter" in line, "parted" in line), (row["total"] is not None and "steps" not in row, "steps" in row))
            if row["total"]:
                self.assertLessEqual(row["done"], row["total"])
                if row["done"] == row["total"]:
                    self.assertIn("steps", row)
                    self.assertIn("the others are being calculated", row["note"])
            if "steps" in row:
                # One part of the bar for each step, with its name and its state in words, for the eye and for a screen reader.
                self.assertEqual(re.findall(r'<span class="(\w+)"><b></b><i>([^<]*)</i><em>([^<]*)</em></span>', line), [(x["state"], x["name"], x.get("word", build.STEP_STATES[x["state"]])) for x in row["steps"]])
                self.assertIn(f'aria-valuetext="{row["done"]} of {row["total"]} steps done: ' + ", ".join(f'{x["name"]}: {x.get("word", build.STEP_STATES[x["state"]])}' for x in row["steps"]) + '"', line)
                self.assertIn(f'<b>{row["done"]:,} of {row["total"]:,}</b> steps</span><span>{build.open_time(row, build.instant(t["now"]))}</span>', line)
            elif row["total"]:
                kind = "run" if row["state"] == "running" else "wait"
                # Steps have different lengths: a count of steps has no share.
                share = "" if "steps" in row["unit"] else f'{100 * row["done"] // row["total"]}% · '
                self.assertIn(f'<span class="{kind}" style="width:{100 * row["done"] / row["total"]:.2f}%">', line)
                # No share without its count and the time of the count.
                self.assertIn(f'<b>{row["done"]:,} of {row["total"]:,}</b> {row["unit"]}</span><span>{share}{build.open_time(row, build.instant(t["now"]))}</span>', line)
        for row, line in zip(t["open"], piece.split('<ul class="later">')[1].split("<li>")[1:]):
            self.assertIn(f'<a href="#{row["link"]}">{row["name"]}</a>', line)
            self.assertIn(f'<b class="chip {row["state"]}">{build.CHIPS[row["state"]]}</b>', line)
            self.assertNotRegex(line.split("</ul>")[0], r"meter|%|per cent|December|January|\d:\d\d")
        css = (build.ROOT / "dashboard.css").read_text()
        self.assertIn(":is(.meter,.how) .run{background:repeating-linear-gradient(", css)
        self.assertIn('<b class="did" aria-hidden="true"></b><span>Full: there</span><b class="run" aria-hidden="true"></b><span>Striped: running</span><b aria-hidden="true"></b><span>Empty: not yet</span>', piece)
        for rule in (".parted .done b,.way .provisional b{background:var(--did)}", ".parted .running b,.way .running b{background:repeating-linear-gradient(", "0/50% 100% no-repeat,var(--grid)}", ".way .none b{background:none;"):
            self.assertIn(rule, css)
        self.assertIn("They make version 3. Then the same faults are planted again.", piece)
        self.assertIn("None so far. 67 of 76 kinds of step have a program, and one case of nearly every kind was tested. At eight others it stops for a decision by hand, at six of them before a result is opened; one, for a vanishing denominator, has none.", piece)
        self.assertIn('<b>0 of 1</b> events run in full</span><span>0% · 00:14</span>', piece)
        self.assertNotIn("90%", piece)
        self.assertIn("None of the six events with a complete result stands for a sample: one drawn point at the edge was skipped for the next (whether it is one of the two edge events left out, we cannot tell here), and the 600 GeV point was moved because three denominators vanished. For a cross section neither would be allowed.", build.EVENTS)
        self.assertIn("the last of the 143 weakest integrals of the gluons at 500 GeV; nobody works on them; “no second value” does not mean wrong", piece)
        self.assertNotIn("316 integrals", piece)
        self.assertNotIn("quark numbers", piece.split("Finished")[0])
        self.assertIn("The next event has not started: it waits for the choice of a cross section (observable, scales, parton densities); a proposal is with the project owner.", piece)
        self.assertIn(build.LIGHT_OPEN, piece)
        self.assertEqual(build.LIGHT_OPEN, "bare and renormalised sums passed a blind test at one event; first test FAILED, second INCOMPLETE stay on record; other events and single graphs not tested this way")
        self.assertIn("How many events a cross section needs is not known yet.", piece)
        # A blind check that failed would wait in its own words and in the colour of an open problem. Today none waits; the failed ones stand in the overview and in its table.
        self.assertEqual([r["id"] for r in t["waiting"]], ["first-full-event"])
        self.assertIn("<i>Waits for:</i> the repairs, the same faults planted again, and the word of the project owner</span>", piece)
        self.assertNotIn("<h4>Waiting</h4>", build.left_block(dict(t, waiting=[])))
        near = dict(WAITS, id="near-finite", word="Blind check failed in 3 of 6 groups")
        self.assertIn('<p class="end long"><b class="chip problem">Blind check failed in 3 of 6 groups</b><span><i>Waits for:</i>', build.left_block(dict(t, waiting=[near])))
        # What is finished is a list: four entries stand open, with the failed checks and the limits, the others in a closed fold.
        shown, fold = piece.split("<b>Finished:</b>")[1].split("<details>")
        self.assertEqual((shown.count("<li>"), fold.count("<li>")), (4, len(t["finished"]) - 4))
        for term in ("Blind calculation of all 85 quark graphs with one light-quark loop at the first event of arXiv:2402.03301 (1 January, 14:10 UTC), again from the Feynman rules, by a session that did not know our numbers; the rule was fixed before. 220 of 220 numbers agree with ours, both sums and all eight groups of graphs, also the group that only one program had calculated. Every planted fault was seen. The blind number does not fit the printed one, 3.6 quoted errors away; our test of 24 December against the printed number stays FAILED. Limits: our renormalisation and infrared terms and the step between two schemes stand on both sides; definitions are shared; one event; the same AI model on both sides",
                     "One program has steps for a whole event, up to the points where a result would be opened; tested on parts of two stored events (1 January, 23:34 UTC). First test: 152 of 157 compared results are the same; two differ by rounding, two because a direct calculation began at another point, and one table has a column more. Then another session ran one case of nearly every kind of step again, from the guide alone, the old answers hidden. All results are the same as the stored ones, also those of the step for the light-quark loop of the gluons, which had never run: its sums byte for byte. This session also planted 31 faults, listed before it had read any program. Several were not noticed. The two worst went through every step as good: limits taken from another event, and a number cut short in a file of the gluons. After a hard stop two steps hang. So the program may be used for a full event only after seven repairs. Limits: no event has run in full; an event with a vanishing denominator stops the program; some decisions and checks are still made by hand. This is no new test of the physics. Forecast of computing time, without the work by hand: 37 to 47 CPU hours an event; 32 events, as an example, take 30 to 38 hours on 40 busy cores, 74 to 90 one after another",
                     "Blind test of 117 quark graphs at one 500 GeV event, failed at first (1 January, 09:22 and 09:26 UTC). It failed on the first run, because the other session had written its numbers with too few digits; passed on the second run with the same numbers written out in full. All 85 graphs with one light-quark loop agree in both runs; of thirty others, drawn by lot, first 21 agree and 8 fail, then 29 agree and none fails; one is undecided. Bare graphs only; no proof for the sum",
                     "Blind checks FAILED in 3 of 12 and 3 of 6 groups, explained by predictions made afterwards; an error common to these events would not be seen",
                     "nobody had read them at 22:52 UTC, 31 December"):
            self.assertIn(term, shown)
        for term in ("Blind test of forty gluon graphs passed at one event (the one drawn at random; 1 January, 08:42 UTC). They were drawn by lot from the 3,105 without a light-quark loop and calculated from the Feynman rules by a session that did not know our numbers. 39 agree, the fortieth is zero on both sides. This excludes more than about 7 per cent of faulty graphs at 95 per cent confidence, for faults that show at this event and at this accuracy. It is no second calculation of the sum, and the rare symmetry factors 4 and 6 are not in it. The blind tests with one light-quark loop concern another part",
                     "List of what is needed to repeat the six complete results, with a guide (1 January, 12:50 UTC): of the 8,114 original input files of the 600 GeV result on this list none is missing; this says nothing about the copy",
                     "New build of the program that carries integrals, from its source, compared with the old one (1 January, 14:36 UTC). On twelve of 860 stored calculations of the 600 GeV event, chosen by a rule, both give the same numbers to the last digit. Only the first settings were run. This says that the two builds do the same, not that the integrals are right",
                     "Second copy of the files (1 January, 22:42 UTC): about 600,000 files, 55 GB. The whole result has not been made again from the copy. It is on the same disk: it helps against deletion, not against a disk failure. Two small programs that made the lists of the quark integrals at 600 and 693 GeV are not in it yet; they are being added (2 January). Our search does not see names put together while a program runs, very long lists, or what some steps read beyond their settings. “Nothing is missing” can be said only after one event has run in full from the copy alone. In two tests 3 of 360 gluon groups of integrals and 2 of 77 quark groups at 600 GeV (a small share) were calculated again from their settings to the final numbers, and one or a few cases of most other steps; all agree with the stored numbers. Programs and inputs are the same, so this tests the copy, not the physics. Not tried: the last steps, which open the result. Not in the copy: the reductions at 500 GeV, without which the start values cannot be made again, and compilers, libraries and the algebra program", "What the second copy had lacked, for all six events: about 16,000 files that two checks on paper had missed, and about 5,000 found later. After the last test (19:50) one program for the light-quark loop in the quark channel and seven other files still were in no part of the copy. All are added; that program gives its stored 600 GeV numbers again from the copy alone. About 5,300 coefficient files of other events were left out on purpose and can be made again", build.words("Search for the same faults in the stored files (2 January, 00:13 UTC). Some checks of the program were also used, in the same or a like form, when the six results were made. So the stored files of all six events and the start files of the first event were searched: none found. No number is cut short, empty or not a number; no file has a wrong event; no row is missing or there twice. In each event 836 quark lines and 224 lines with a closed top loop were formed again at one value of ε and are right. What this does not show: a mistake made before a file was written, or the same in both calculations, would not be seen. The lines of the gluons were not formed again; about 1,100 files of equations and records were not read. The first version of the search missed some planted faults and was widened"), build.words("Small test of the common start (1 January, 22:57 UTC). All six results start from the same integrals at the first 500 GeV event, which is none of the six. 147 of these 20,195 were compared with exact formulas that use nothing of ours. All agree, to at least 18 digits; 69 of the numbers went through at first without a test, because a formula gave no number there; they agree after mending. This is less than one per cent, and only simple ones. None has five or more lines (95 per cent of all), and three families were left out. 18 of 616 numbers that must be zero are not exactly zero, at most {1e-76} of the largest integral of their file; the limit was changed after the comparison, and the cause was not searched. An error in the other integrals would not be seen"), "The top loop on the outer light-quark legs is in the calculation, as an on-shell factor of the legs. Without it some poles would not cancel; this follows from the formulas and was not run. No pole test sees its finite constant, which rests on separate derivations", "Blind test of six gluon graphs passed at 600 GeV (1 January, 12:43 UTC). All six agree: 160 of 160 nonzero numbers; two poles lie between 2 and 3 times the summed errors, none above. A session that did not know our numbers calculated them from the Feynman rules. Two belong to the large family of integrals whose direct calculation was given up, four were drawn by lot. Limits: six of about 3,000 graphs, no bound on faulty graphs; in four of the six a fault below one to three parts in a thousand of a graph is not seen; two have no second way of another kind on the other side; a definition wrong on both sides would not be seen. Bare graphs only, without a light-quark loop; no proof of the sum. Together: forty and ten graphs at one 500 GeV event, eight at 693 GeV, six at 600 GeV: no disagreement",
                     "What a program for the cross section needs from us (1 January, 16:59 UTC). Two published calculations (arXiv:2210.07846, arXiv:2411.15340), as one session reads them, take the two-loop part at the mass of the whole final state; ours stands at the top mass. This is a choice of scale and no error; our numbers do not change. The conversion takes five lower-order numbers per event, all calculated for the six events. The program must use the same strong coupling, top Yukawa coupling and subtraction as we do. Calculated directly at the new scale, the one-loop part agrees with the conversion, and so does the change of the two-loop part. This tests the conversion, not our two-loop numbers; both ways take the same constants from the literature. Tried with a program only on invented numbers; no cross section is chosen or calculated",
                     "Blind test of eight gluon graphs passed at 693 GeV (1 January, 11:30 UTC), the first blind check at a second energy. All eight agree: 190 of 190 nonzero numbers, none off by more than twice the summed errors. All eight have symmetry factor 1. No random sample and no bound on faulty graphs: four were known from the test at 500 GeV, four were chosen because they are demanding. For most of them the other session had no good second way of its own. In some a fault below one or two parts in a thousand of a graph is not seen. Bare graphs only, without a light-quark loop; no proof of the sum",
                     "Event at 600 GeV: complete two-loop result for gluons and quarks (1 January, 08:30 UTC). Two programs agree in 32 of 32 numbers; this tests the adding, not the parts. Provisional; no cross section, no real radiation; the finite parts without a light-quark loop were calculated only once, in both channels; six single graphs agree in a blind test, no group of integrals was calculated directly; all events start from the same values at the first 500 GeV event, so an error common to all would not be seen. All pole sums agree; 13 of 128 gluon sums test little",
                     "Event at 693 GeV: complete two-loop result for gluons and quarks (1 January, 07:02 UTC). Provisional; the finite gluon part was calculated only once. One finite part of the quarks agrees with our own earlier sum of December, the others were calculated only once; both share the expressions for the graphs. Direct checks with a closed top loop: two of 28 groups, both agree. 6 of 128 gluon sums and one quark sum test little",
                     "List of all quark graphs: none of ours is missing or doubled, signs and symmetry factors equal for all 728, each in the sum once or exactly zero (1 January; names, signs and factors, not values)", "Blind test of ten gluon graphs with symmetry factors 4 and 6 passed at one event (1 January, 09:38 UTC). Six agree, four are zero on both sides. 36 of our gluon graphs have such a factor, and thirty of them are zero in the sum; so every one that adds to the sum is compared, at this event. They are simple graphs in closed form: this tests symmetry factor, sign, colour and vertices, not hard integrals. The rule was fixed after the result of the other side and before the comparison", "Third gluon number at 500 GeV, provisional (1 January, 04:33 UTC)", "Bare amplitude at one event, no cross section; three integrals have no second value", "Complete two-loop result at four events at 500 GeV, for gluons and quarks (1 January, 05:06 to 06:10 UTC): the event drawn at random and three new random ones. Provisional. At the three new ones: no second calculation of the finite parts, no direct check, no second way by another event; at the event drawn at random the finite quark part without a light-quark loop was calculated only once. All pole sums agree; some test little (see its card); poles say nothing about the finite part",
                     "Finite weight at all six events: two programs put the squared one-loop part and the two-loop part together, 72 of 72 numbers equal. Both read the same input files, so this tests the putting together, not the inputs. Virtual part only, in one subtraction scheme; no cross section",
                     "Direct check at the event drawn at random (1 January, 06:57 UTC): ten of ten groups of integrals, drawn by lot, agree with the carried ones, three of them with fewer digits. These are 10 of 360 groups; three costly ones were replaced, so none has more than 361 integrals. The reduction and the expressions for the graphs are common to both sides",
                     "List of all pieces at the event drawn at random, from the graphs to the input files of the complete result: no piece was found missing, double or wrongly weighted. Quark graphs with one light-quark loop were followed only as eight groups; signs of loops and symmetry factors are not tested by it",
                     "Squared one-loop part at all six events, gluons and quarks (1 January): two ways agree in the totals. Single powers of N rest on one way only",
                     "Constants of the renormalisation, derived again: none differs from those in our programs. Not blind, the session knew them; the bare graphs and the subtraction are not tested by this", "the finite sum after renormalisation passed a blind test at one event (1 January, 03:59 UTC). Continuation of the third test on the same bare sums, so the integrals were not tested again; no single graphs. The first test FAILED, the second was INCOMPLETE", "third blind test passed for the bare sum at one event (1 January, 03:04 UTC)", "Not in this test: renormalisation, infrared subtraction, single graphs. The first test FAILED, the second is INCOMPLETE", "Symmetry factor of gluon graphs, blind: passed for three graphs (1 January, 03:22 UTC). Factor 2 only, one event; factors 4 and 6 and graphs with a closed top loop are not in it", "all six printed digits", "Leading power of N only, no closed top loop, one event", "Not tested: other powers of N, closed top loops, quarks, the carrying between events",
                     "closed; nobody had read them at 00:53 UTC, 1 January", "No blind check by groups at this distance; the direct checks agree, for ten gluon groups and for the quark integrals with a closed top loop", "left out: the way there works, but the test of the error estimate gives no answer, and the cause is not known"):
            self.assertIn(term, fold)
        # The places of the entries: the 85 quark graphs, the six graphs, the quark test, the failed checks, then the others in the fold.
        self.assertEqual([x[:21] for x in t["finished"][:30]], ["One program has steps", "Blind calculation of ", "Blind test of 117 qua", "Near event: both fini", "Search for the same f", "Small test of the com", "Blind test of six glu", "Blind test of forty g", "Blind test of eight g", "Event at 600 GeV: com", "Event at 693 GeV: com", "Complete two-loop res", "Blind test of ten glu", "Finite weight at all ", "Form for giving the n", "List of what is neede", "New build of the prog", "Second copy of the fi", "What the second copy ", "What a program for th", "Direct check at the e", "List of all pieces at", "Squared one-loop part", "Constants of the reno", "The top loop on the o", "Third gluon number at", "One light-quark loop,", "List of all quark gra", "One light-quark loop,", "Symmetry factor of gl"])
        for k, old, new in ((0, "listed before it had read any program", ""), (0, "Several were not noticed", ""), (0, "The two worst went through every step as good: limits taken from another event, and a number cut short in a file of the gluons", ""), (0, "only after seven repairs", ""), (0, "no event has run in full", ""), (0, "an event with a vanishing denominator stops the program", ""), (0, "some decisions and checks are still made by hand", ""), (0, "This is no new test of the physics", ""), (4, "a mistake made before a file was written, or the same in both calculations, would not be seen", ""), (4, "The lines of the gluons were not formed again", ""), (4, "about 1,100 files of equations and records were not read", ""), (4, "The first version of the search missed some planted faults and was widened", ""), (17, "Two small programs that made the lists of the quark integrals at 600 and 693 GeV are not in it yet; they are being added", "Nothing is missing"), (17, "Our search does not see names put together while a program runs, very long lists, or what some steps read beyond their settings", ""), (5, "69 of the numbers went through at first without a test, because a formula gave no number there; they agree after mending", ""), (17, "“Nothing is missing” can be said only after one event has run in full from the copy alone", "Nothing is missing"), (18, "were in no part of the copy", "were added"), (5, ", and only simple ones", ""), (5, "none of the six", "one of the six"), (5, "None has five or more lines (95 per cent of all), and t", "T"), (5, "the limit was changed after the comparison, and the cause was not searched", "no matter"), (5, "An error in the other integrals would not be seen", ""), (24, "this follows from the formulas and was not run", "tried"), (24, "No pole test sees its finite constant", "The poles test its finite constant"), (17, ": it helps against deletion, not against a disk failure", ""), (17, "The whole result has not been made again from the copy", "Done"), (17, " (a small share)", ""), (17, "3 of 360 gluon groups of integrals and 2 of 77 quark groups at 600 GeV", "All groups"), (17, ", so this tests the copy, not the physics", ""), (17, "Not tried: the last steps, which open the result. ", ""), (17, ", without which the start values cannot be made again", ""), (18, "about 16,000 files", "a few files"), (16, ", not that the integrals are right", ""), (19, " This is a choice of scale and no error; our numbers do not change.", ""), (19, " The program must use the same strong coupling, top Yukawa coupling and subtraction as we do.", ""), (19, "This tests the conversion, not our two-loop numbers; ", ""), (19, "only on invented numbers", ""), (1, "our test of 24 December against the printed number stays FAILED", "done"), (1, "; the same AI model on both sides", ""), (1, "our renormalisation and infrared terms and the step between two schemes stand on both sides; ", ""), (6, "; in four of the six a fault below one to three parts in a thousand of a graph is not seen", ""), (6, "six of about 3,000 graphs, no bound on faulty graphs", "a sample"), (6, "; no proof of the sum", ""), (6, " at 600 GeV (", " ("), (8, "No random sample and no bound on faulty graphs", "A sample"), (8, "For most of them the other session had no good second way of its own. ", ""), (8, "In some a fault below one or two parts in a thousand of a graph is not seen. ", ""), (8, "; no proof of the sum", ""), (8, " at 693 GeV", ""), (14, "No value is published", "Done"), (2, "first 21 agree and 8 fail, then 29 agree", "29 agree"), (2, "failed on the first run, because the other session had written its numbers with too few digits; ", ""), (2, ", failed at first", ""), (2, "one is undecided", "all agree"), (2, "; no proof for the sum", ""), (12, ", not hard integrals", ""), (12, "The rule was fixed after the result of the other side and before the comparison", "The rule was fixed"), (12, "Six agree, four are zero on both sides", "All agree"), (9, "Provisional; no cross section", "Done"), (9, "; the finite parts without a light-quark loop were calculated only once, in both channels", ""), (9, "; six single graphs agree in a blind test, no group of integrals was calculated directly", ""), (9, ", no real radiation", ""), (9, "; this tests the adding, not the parts", ""), (9, ", so an error common to all would not be seen", ""), (7, "more than about 7 per cent of faulty graphs at 95 per cent confidence", "all faults"), (7, ", for faults that show at this event and at this accuracy", ""), (7, "It is no second calculation of the sum, and the", "The"), (7, "the rare symmetry factors 4 and 6 are not in it", "all symmetry factors are in it"), (7, "concern another part", "ended"), (10, "; the finite gluon part was calculated only once", ""), (10, "; both share the expressions for the graphs", ""), (10, "two of 28 groups", "done"), (11, ", no direct check", ""), (11, "; at the event drawn at random the finite quark part without a light-quark loop was calculated only once", ""), (11, "; poles say nothing about the finite part", ""), (3, "FAILED", "done"),
                            (13, "Virtual part only", "All parts"), (13, "; no cross section", ""), (13, ", not the inputs", ""), (20, "10 of 360 groups", "ten groups"), (20, "three costly ones were replaced", "none was left out"), (21, "only as eight groups", "too"), (21, "are not tested by it", "agree"), (22, "rest on one way only", "agree"),
                            (25, "Bare amplitude at one event, no cross section", "Amplitude"), (25, "; three integrals have no second value", ""), (26, "Continuation of the third test on the same bare sums", "New sums"), (26, "; no single graphs", ""), (26, "The first test FAILED", "The first test ended"), (28, "Not in this test: renormalisation", "Tested: renormalisation"), (28, " for the bare sum at one event", ""), (28, "The first test FAILED", "The first test ended"), (29, "Factor 2 only, one event; ", ""), (30, "Leading power of N only", "All powers"), (30, "Not tested", "Tested")):
            self.assertIn(old, t["finished"][k])
            with self.subTest(finished=k, old=old), self.assertRaises(ValueError):
                build.validate_open(dict(t, finished=[x.replace(old, new) if n == k else x for n, x in enumerate(t["finished"])]), build.instant(build.updated(self.page, t)))
        self.assertNotRegex(self.html, "[Nn]obody has read (?!them\\. Not seen|the total or the size of a change, and)")
        self.assertIn(".todo .end.long .chip{display:inline-block;white-space:normal", css)
        self.assertEqual([r["id"] for r in t["running"]], ["chain-repairs"])

    def test_a_new_count_changes_one_data_file(self):
        t = deepcopy(self.left)
        t["running"].append(dict(COUNTED, done=139, total=143, at="2027-01-02T00:21:00Z", note="{rest} of {total} are left."))
        data = deepcopy(self.page)
        data["left"]["weakest"]["bars"] = [dict(row="counted", note=None)]
        t["now"] = "2027-01-02T00:25:00Z"
        now = build.instant("2027-01-02T00:35:00Z")
        build.validate_open(t, now)
        build.validate_left(data, t)
        page = build.progress_block(data, t)
        # The block, the details and the time of the page follow.
        self.assertEqual(page.count('style="width:97.20%"'), 2)
        self.assertIn("4 of 143 are left.", page)
        self.assertIn('datetime="2027-01-02T00:25:00Z"', page)
        self.assertNotIn('"row": "second-12"', json.dumps(self.page["left"]))

    def test_bad_files_on_what_is_left_are_refused(self):
        now = build.instant(build.updated(self.page, self.left))
        build.validate_open(self.left, now)
        # A waiting piece with a count has a pale bar and a word for it.
        poles = dict(id="poles", name="Pole sums", state="waiting", done=18, total=32, unit="sums", at=self.left["now"], end="the last groups", note=None)
        base = dict(self.left, running=[FULL, dict(FULL, id="full-2"), STEPPED, dict(BARE, id="blind-1"), dict(BARE, id="blind-2"), COUNTED, dict(BARE, id="blind-3"), TWO, BARE], waiting=[WAITS, poles])
        build.validate_open(base, now)
        shown = build.left_block(base)
        self.assertIn('<span class="wait" style="width:56.25%"></span>', shown)
        self.assertIn('<b class="wait" aria-hidden="true"></b><span>Pale: waiting.</span>', shown)
        self.assertIn("Pale: waiting.", build.left_block(self.left))
        self.assertNotIn("Pale: waiting.", build.left_block(dict(self.left, waiting=[WAITS])))
        self.assertEqual((8695 + 31, 5 + 2, 5 + 7), (8726, 7, 12))
        for word in ("Waiting for a test", "", None):
            with self.subTest(word=word), self.assertRaises(ValueError):
                build.validate_open(dict(self.left, waiting=[dict(WAITS, id="near-finite", word=word)]), now)
        self.assertIn(".meter .wait,.how .wait{", (build.ROOT / "dashboard.css").read_text())
        counted, bare = len(base["waiting"]) - 1, next(k for k, r in enumerate(base["running"]) if not r["total"])
        for part, k, changes in (("running", 5, dict(done=99999)), ("running", 5, dict(done=33, total=33)), ("running", 5, dict(done=-1)), ("running", 5, dict(done=True)), ("running", 5, dict(at=None)), ("running", 5, dict(at="2027-01-03T00:00:00Z")),
                                 ("running", 5, dict(total=None)), ("running", 0, dict(state="done")), ("running", 0, dict(state="waiting")), ("running", 0, dict(name="")), ("running", 0, dict(extra=1)), ("running", 5, dict(unit=" ")), ("running", 5, dict(word="Good")), ("waiting", 0, dict(word="")), ("waiting", 0, dict(word=None)), ("running", 0, dict(note="{x} left")),
                                 ("running", 5, dict(done=None, total=None, unit=None, at=None, note=None)), ("running", 5, dict(done=10)), ("running", 2, dict(done=5)), ("running", 2, dict(done=2, total=4)), ("running", 2, dict(unit="groups")), ("running", 2, dict(steps=[])), ("running", 2, dict(steps=STEPPED["steps"][:4])), ("running", 2, dict(steps=[dict(name=x["name"], state="done") for x in STEPPED["steps"]], done=5)), ("running", 2, dict(steps=[dict(x, state="soon") for x in STEPPED["steps"]])), ("running", 0, dict(note="All pole sums agree.")), ("running", 0, dict(note=None)), ("running", 2, dict(steps=[dict(x, word="almost") for x in STEPPED["steps"]])), ("running", 5, dict(id="blind-1")), *(("running", 7, dict(also=x)) for x in (None, {}, dict(done=77, total=77, unit="quark groups"), dict(done=74, total=77, unit=" "), dict(done=74, total=77), dict(done=-1, total=77, unit="quark groups"))), ("running", bare, dict(also=dict(done=1, total=2, unit="groups"))), ("running", bare, dict(note=None)), ("running", bare, dict(done=3)), ("running", bare, dict(note=build.THIRD_TEST + " It was sealed.")), ("running", 0, dict(note="Family M0123abcdef")), ("running", 0, dict(note="This is proven.")), ("running", 0, dict(note="The third blind test passed.")), ("running", 0, dict(note="The check passed for the bare sum at one event.")),
                                 ("waiting", counted, dict(done=33, total=32)), ("waiting", counted, dict(end=None)), ("waiting", counted, dict(state="running")),
                                 ("open", 0, dict(more="20 % done")), ("open", 0, dict(more="from 3 January")), ("open", 0, dict(state="soon")), ("open", 0, dict(state="running")), ("open", 0, dict(name="")), ("open", 0, dict(more="first blind test FAILED, second INCOMPLETE")), ("open", 0, dict(more="bare and renormalised sums passed a blind test at one event")), ("open", 0, dict(state="problem")), ("open", 0, dict(more=None)), ("open", 0, dict(state="running"))):
            t = deepcopy(base)
            t[part][k].update(changes)
            with self.subTest(part=part, row=k, changes=changes), self.assertRaises(ValueError):
                build.validate_open(t, now)
        for changes in (dict(extra=1), dict(way=[]), dict(way=self.left["way"][:3]), *(dict(way=[dict(x, **change) if n == k else x for n, x in enumerate(self.left["way"])]) for k, change in ((0, dict(text="There")), (0, dict(state="done")), (1, dict(text="NOT STARTED")), (3, dict(state="running")), (3, dict(text="NOT STARTED")), (3, dict(text="It is not known yet how many events are needed")), (3, dict(name=" ")))), dict(running=[]), dict(open=[]), dict(finished=[]), dict(now="2027-01-03T00:00:00Z"), dict(schema="x")):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                build.validate_open(dict(self.left, **changes), now)
        t = deepcopy(self.left)
        t["open"][0]["link"] = "nowhere"
        with self.assertRaises(ValueError):
            build.validate_left(self.page, t)

    def test_details_of_what_is_left_are_folded_and_keep_their_limits(self):
        r = self.page["left"]
        piece = self.block.split('id="left-details"')[1].split("</article>")[0]
        self.assertLess(self.block.index('class="overview"'), self.block.index('id="left-details"'))
        self.assertLess(self.block.index('id="left-details"'), self.block.index('class="lead"'))
        self.assertEqual((piece.count("<details>"), piece.count("<details")), (9, 9))
        self.assertEqual(piece.split("<details>", 1)[0].count("<p"), 0)
        titles = ["Second calculations that make the error smaller", "Small second calculations", "Weakest integrals", "The second event", "The third and the fourth event", "Three more events: the fifth one near the first, one half way to it, one drawn at random", "Checks of single steps", "The order of the work", "Done: the way to the first gluon number"]
        places = [piece.index(f"<summary>{x}") for x in titles]
        self.assertEqual(places, sorted(places))
        self.assertNotIn("Checks of the whole calculation", self.block)
        g, values = r["graphs"], self.item("gluon-values")
        self.assertEqual((g["total"], values["total"] - values["done"]), (134, 134 - g["done"]))
        self.assertIn("<strong>All 134 of the last gluon graphs have arrived</strong> (31 December, 05:40 UTC).", piece)
        self.assertIn("It does not mean a separate check: when they arrived, none of these graphs had a second value. 44 of them have a second value now (1 January, 04:33 UTC).", piece)
        self.assertNotIn("meter", build.last_graphs(g))
        self.assertIn("23 missing", build.last_graphs(dict(g, done=111)))
        self.assertIn('style="width:82.84%"', build.last_graphs(dict(g, done=111)))
        self.assertNotRegex(piece, "Fast case|Middle case|Slow case|still being calculated|<table|early test|13 gluon graphs|processor hours|stage")
        self.assertIn('Their limits stand in <a href="#first-number">the card of the first quark number</a>.', piece)
        self.assertEqual(r["after"]["text"], ["The order of this work is decided. For the published number that is unexplained there is no date."])
        self.assertIn(r["after"]["text"][0], piece)
        self.assertNotRegex(self.block, "[Pp]age 177|last page|more events have no place|side by side")

    def test_eight_pieces_to_the_number(self):
        n = self.page["left"]["number"]
        self.assertEqual(len(n["pieces"]), 8)
        # All done: one line with the times, no bar.
        self.assertNotIn('class="road"', self.block)
        self.assertIn("<strong>To the first complete gluon number, 500 GeV: all 8 pieces are done</strong> (31 December, UTC): all graphs have a value 05:40; the inputs are fixed 06:06; pole tests with the first program 06:13; pole tests with the second program 06:13; the first program adds the finite part 06:27; the second program adds it too and agrees 06:27.", self.block)
        done = sum(x["state"] == "done" for x in n["pieces"])
        self.assertEqual(done, 8)
        self.assertEqual([x["when"] for x in n["pieces"]], ["05:40", None, "06:06", "06:13", "06:13", None, "06:27", "06:27"])
        part = dict(n, pieces=[dict(x, state="done" if k < 5 else "waiting") for k, x in enumerate(n["pieces"])])
        for k, (x, line) in enumerate(zip(part["pieces"], build.road(part).split("<li ")[1:]), 1):
            self.assertTrue(line.startswith(f'class="{x["state"]}"><b aria-hidden="true"><i>{k}</i></b><div><strong>{build.words(x["text"])}</strong><span class="state-word">{build.PIECES[x["state"]]}</span>'))
        for text in ("5 of 8 pieces done", "The pieces are steps of different length.", "The rule was: a failed pole test stops the work here, nothing is patched, and the number is not opened."):
            self.assertIn(text, build.road(part))
        for start, term in zip(n["pieces"], ("a value", "separate AI session", "inputs", "first program", "second program", "Both reports", "first program adds the finite part", "second program adds it too")):
            self.assertIn(term, start["text"])
        # Nothing has failed, but the look of a failure exists: a sign, a word and a colour of its own.
        self.assertNotIn('class="failed"', self.block)
        page = deepcopy(self.page)
        for x, state in zip(page["left"]["number"]["pieces"], ("done", "done", "done", "failed", "now", "waiting", "waiting", "waiting")):
            x["state"] = state
        next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith("The tables are fixed"))["state"] = "done"
        next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith("Pole tests at every power"))["state"] = "waiting"
        next(s for s in self.item("gluon-number", page)["steps"] if s["text"].startswith("The number is looked at"))["state"] = "waiting"
        build.validate_items(page)
        build.validate_open_work(page)
        failed = build.left_details(page, self.left).split('<li class="failed">')[1].split("</li>")[0]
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

    def test_second_calculations_show_what_is_finished_and_what_runs(self):
        s = self.page["left"]["second"]
        self.assertEqual([(r["graphs"], r["state"]) for r in s["rows"]],
                         [(16, "done"), (8, "done"), (6, "done"), (4, "done"), (4, "done"), (8, "done"), (12, "done")])
        self.assertIn("7 of 7 finished, for 58 graphs", self.block)
        for text in s["text"]:
            self.assertIn(f"<p>{build.words(text)}</p>", self.block)
        lines = [self.block.split(f"<strong>Calculation {k}<span>")[1].split("</li>")[0] for k in range(1, 8)]
        for line in lines:
            self.assertIn('<span class="did" style="width:100.00%"></span></div><p>Finished</p>', line)
        # The one with the same setup says so at its bar.
        self.assertIn("It uses the same lines for the auxiliary mass as the first calculation. So it tests the path and the fit in ε, not the start values, and it is no second calculation in another setup.", lines[3])
        # While one runs, the bar of its row in the block stands here too.
        x = COUNTED
        line = build.second_row(6, dict(graphs=8, state="running", note=None, row="counted"), {"counted": x})
        for term in (f'<p>Running: {x["done"]:,} of {x["total"]:,} {x["unit"]}</p>', "End: no date</p>", '<span class="run" style='):
            self.assertIn(term, line)
        self.assertIn("These graphs carry about half of the error of the second number. The second calculation agreed in both sets of sample points.", lines[4])
        for term in ("All seven are finished, for 58 graphs. All 34 graphs of the first four calculations are in the second number; the 24 graphs of the last three came later and are in the third number, in place of integrals calculated once.", "An error common to both calculations would not be seen."):
            self.assertIn(term, self.block)
        for k, changes in ((0, dict(state="x")), (0, dict(stage=3)), (0, dict(graphs=0)), (0, dict(graphs=17)), (0, dict(note=" ")), (0, dict(name="x")), (3, dict(note="Finished early")), (5, dict(row="nowhere")), (0, dict(row="weakest")), (5, dict(state="running"))):
            page = deepcopy(self.page)
            page["left"]["second"]["rows"][k].update(changes)
            with self.subTest(row=k, changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_bars_of_the_details_count_what_they_say(self):
        left = self.page["left"]
        self.assertEqual({name: [b["row"] if "row" in b else (b["total"], [(n, kind) for kind, n, _ in b["parts"]]) for b in left[name]["bars"]] for name in ("small", "weakest", "event", "extra", "trials", "checks")},
                         dict(small=[(7, [(5, "did"), (2, "check")])], weakest=[(143, [(140, "did"), (3, "open")])],
                              event=[(360, [(360, "did")]), (77, [(77, "did")]), (29, [(29, "did")]), (24, [(24, "did")]), (32, [(32, "did")]), (2, [(2, "did")])],
                              extra=[(38, [(38, "did")]), (23, [(23, "did")]), (92, [(92, "did")]), (21, [(21, "did")])],
                              trials=[(32, [(32, "did")]), (12, [(9, "did"), (3, "no")]), (24, [(24, "did")]), (6, [(3, "did"), (3, "no")]), (32, [(32, "did")]), (24, [(24, "did")]), (12, [(11, "did"), (1, "no")]), (6, [(4, "did"), (2, "no")]), (462, [(460, "did"), (1, "did"), (1, "check")]), (32, [(32, "did")]), (24, [(24, "did")]), (360, [(352, "did"), (4, "open"), (4, "open")]), (192, [(192, "did")]), (10, [(10, "did")]), (96, [(96, "did")]), (72, [(72, "did")]), (14, [(14, "did")]), (70, [(14, "did"), (56, "did")]), (14, [(14, "did")])],
                              checks=[(443, [(443, "did")]), (360, [(358, "did"), (2, "open")]), (2197, [(2197, "did"), (0, "no")]), (7, [(7, "did")]), (3512, [(3105, "did"), (407, "did")]), (3, [(3, "did")]), (40, [(39, "did"), (1, "did")]), (728, [(728, "did")]), (117, [(116, "did"), (1, "open")]), (8, [(8, "did")]), (6, [(6, "did")]), (85, [(85, "did")])]))
        self.assertEqual((98 + 45, 38 + 7, 55 + 2, 16 + 13, 10 + 7 + 4), (143, 45, 57, 29, 21))
        reduction = self.item("gluon-reduction")
        self.assertEqual((left["checks"]["bars"][2]["parts"][0][1], left["checks"]["bars"][2]["total"]), (reduction["done"], reduction["total"]))
        piece = self.block.split('id="left-details"')[1].split("</article>")[0]
        for name in ("small", "weakest", "event", "extra", "trials", "checks"):
            for text in left[name]["text"]:
                self.assertIn(f"<p>{build.words(text)}</p>", piece)
        for term in ("For 19 graphs, with the auxiliary mass on other lines. At 18:00 UTC, 31 December, five calculations had ended, and all five agree; two were still running.", "148 of the integrals that enter only the finite part were also calculated directly by a separate program. None disagrees. In the morning one had disagreed; the cause was found in the direct program.", "For some of the 148 integrals the direct value has too few digits for a full test.", "The direct program shares nothing with our equations.", "All false values planted in the comparison were refused.", "“No second value” does not mean wrong.",
                     "360 of 360 groups of integrals done", "32 of 32 sums cancel within the limit", "The poles do not test the finite part.", "A direct calculation at this event, by a second way, agrees in all 362 integrals of their group, for one set of ε values. The other set has no direct calculation, and the definition of the integrals and the reduction program are shared.", "24 of 24 agree at the first event and at the second. For 8 and 2 of these sums the stated error is wider than the limit, so they are weaker tests.", "2 of 2 sums formed", "two separate programs agree in all 188 numbers", "It does not see a fault that both events share.", "Most integrals were calculated once at this event.",
                     "For some integrals the second value has fewer digits than the error would need.", "For 461 of the 462 calculations the straight path was free by the rule fixed before.", "One passes nearer to a singular point than the rule allows", "598 lines carry a wide error estimate", "Nine of the twelve groups stayed within it, three FAILED. Nobody had read the total or the size of a change at 22:52 UTC, 31 December.", "9 within the small change that the check allows", "3 FAILED", "What explains the failed check.", "Its author knew which groups had failed, but no size. A first version tested only the real part; the author completed it without knowing how the first run had ended.", "For the other two the test is not sharp, because a list of graphs drawn by chance would do as well too often.", "otherwise the finite part of the near event would not have been used. The rule was fixed at 19:45 UTC and the prediction at 20:00 UTC, 31 December, before any two-loop result existed there.", "of 8,726 integrals 8,695 agree within three times the stated errors, and the other 31 differ by at most", "up to about 100 times too small", "The groups share programs, so this is no independent check.", "460 with a straight path", "1 in two straight pieces", "1 too near to singular points, needs small steps", "7 of 461 at the near event, 152 of 460 at the random event, of three kinds", "five at the random event (13,208 values), which cover all three kinds, two of them by one path each.", "means here only that no physical threshold is in the way", "every group is carried there a second time by way of the near event, and 10 of 356 groups, drawn by a fixed rule, are calculated directly without the first event", "The first two blind tests of this part stay FAILED and INCOMPLETE.",
                     "the first five to at least five digits, the last two to about four and a half. These two exclude a mistake in rules, colour, sign or factor, not a deviation below one part in ten thousand. One number of the third graph differs by 1.6 times its stated error, all others of the first five lie within it.", "shares the written rules, the event and the algebra program FORM with ours, nothing else", "The first five graphs are without poles, and all together they are seven of about 3,000, at one event; for the other graphs this is no proof.", "in all eight lines, to 14 or 15 digits. This tests only the simple program for products.",
                     "Event half way, gluons without a light-quark loop: all integrals are calculated. For four of the 32 pole sums and both totals the stated error is wider than the limit, so they are weaker tests. The finite part was formed once by both programs, which agree. Nobody had read it at 22:52 UTC, 31 December. In the blind check 11 of 12 groups stayed within the limit and one FAILED. It is one of the three that failed at the near event, and the prediction says that it fails here too. All 15,166 single contributions were compared over the three events: none was found that is not smooth, 38 miss a tighter limit slightly, and 6 change too little to be judged.",
                     "The gluon and quark predictions for the near event were both made after the blind checks had failed; those for the event half way were fixed before any sum there existed. The prediction covers five of the twelve groups; the other seven stayed within the limit at both events. Not excluded: an error that all these events share, or one that changes smoothly between them.",
                     "Quarks at the near event: all integrals are calculated, in all three parts. All 24 pole sums lie within the limit, one third of the tolerance; two of them are weak tests, because their stated error is wider. For the six graphs with two closed top loops there are four pole sums: the program for them has been read by a second session since, and two of the four still test nothing, because they are zero on both sides.",
                     "Blind check of the quarks at the near event: three of the six groups FAILED. A prediction from the same threshold, fixed before its author knew which groups had failed, fits for all six groups here: the change lies inside the predicted band. For one of the three failed groups the prediction lay too near the limit to say whether it would fail. The finite quark part was formed once, at 22:40 UTC, 31 December, and nobody had read it at 22:52 UTC. “Three of six groups failed the blind check at this event; a prediction from the threshold, sealed before its author knew which, fits; a half-way event shows a smooth change.” “Calculated once at this event. The poles are the test. The integrals were carried to this event from the first event by differential equations, so an error common to both events is not seen here.” For 18 small lines the poles here would not show a wrong sign; at the first event all 18 agree with a second value.",
                     "Event half way, quarks without a light-quark loop: all integrals are calculated. All 24 pole sums lie within the limit, one third of the tolerance; two of them are weak tests. Two tests were run once, both by rules fixed before. First: the change from the first event is smooth in all five groups that can be tested and in all 835 single contributions. For two of the six groups this test says little; they had stayed within the blind check. It does not see a mistake that grows evenly along the way, that all three events share, or that is small beside the change. Second: the prediction from the threshold fits in all six groups. The blind check itself FAILED here in two groups, as predicted.",
                     "Random event, gluons: nine of the 32 pole sums and both totals are weaker tests, because their stated error at the lowest pole is wider than the limit. In 144 of 360 groups the stated error is an estimate taken from the near event. This is a good result at a far event, and still no test of the finite part. For one group of integrals the test at one pole is weak.",
                     "Random event, cross-check by a second route: 352 of 360 groups are compared. 115,175 numbers agree within their stated errors, and none fails. In 8,830 of them the stated error is too large to prove the accuracy asked for. 8 groups are not in the count: 4 were refused by a rule on files and compared beside it, with agreement, and 4 have no second route. This tests the carrying only.",
                     "Random event, quarks: all integrals are calculated. All 24 pole sums match the prediction (00:47 UTC, 1 January). Two of them test little, because their stated error is large, and two of the four for the six graphs with two closed top loops test nothing. Three families have no usable direct test. The finite part was formed once, at 00:49 UTC on 1 January, after the pole check. It is closed, and nobody had read it at 00:53 UTC, 1 January. The errors of the part with a closed top loop are estimates taken over from the first event.",
                     "Random event, error estimates. Two rules for the error estimates were wrong, and both were found before any use. No value changed. The new rule takes 100 times the error of the same contribution at the near event; in 209 of 214 test cases the real change was smaller.",
                     "New random events: five more were drawn. The integrals of three of them are calculated, and all their pole sums agree. In 22 of 128 gluon sums and 2 of 12 quark sums the stated errors are larger than the limit, so these test less than wanted, at the first event; at the second and the third it is 4 and 9 gluon sums and two quark sums each. Poles say nothing about the finite part, nor about an error common to all events. The first run of the quark pole test at the first new event said FAIL for two of the twelve sums. Its program used this word also when only the stated error is too large, as announced for these two sums; a second version tells the two apart, and both agree. The first result stays on record. At these events there is no second way by another event, no direct check and no blind test: an error that enters only the finite part would not be seen. The program that forms the gluon sums was tested with planted mistakes by a second session: the answer was no at first, and yes after nine corrections (00:38 UTC).",
                     "New random events, the check that was refused: at the first of them two ways to follow a changed start value differ by factors of 6 and 60 in two graphs, where 3 was allowed; in the eight other graphs of this group they agree. The check was repeated once. The values agree on both ways to 28 digits at all unmoved points. In the two graphs a changed start value still acts 6 and 60 times more strongly on one way, and why is not known. It concerns the size of the errors, not the values. The rule for the stated errors was also tried on ten more groups: five finished and agree, five gave no result; these are the harder ones, so they are not covered by this test. A stricter rule for error estimates was applied to the three older events of this fold too: the sums of these errors stay below the accuracy wanted (0.35 to 12 per cent of it), but 11, 8 and 16 of 72 pole sums there test less than wanted; nothing was opened again.",
                     "All 10 agree (06:57 UTC; counts under “Finished”).", "At another 500 GeV event the one direct calculation of a gluon group (316 integrals) was lost through a handling mistake of ours; a safeguard existed and was not used (see the log). So no gluon group was calculated directly there.", "List of all pieces at the event drawn at random (see “Finished”). A wrong weight planted on the finite part of one input file was not noticed by the adding programs, so this check rests on the list. A graph missing both in the generator and in our lists would not be seen. Graphs with two light-quark loops were not followed inside either; the factor 2 of the interference and the projection on the lowest order are not tested.",
                     "Constants of the renormalisation, derived again (see “Finished”): the first version of the gluon part counted one graph twice and was mended after the value of the program had been printed.",
                     "List of all gluon graphs (see the log): no graph of our sum is missing, doubled or wrongly weighted (3,105 without a light-quark loop, 407 with one). It compares names, weights and signs, not values. Not in it: the factors for the outer legs, the counterterms and the six graphs with two light-quark loops. A rule missing in both lists would not be seen.", "14 finite sums agree, to about four digits", "56 pole sums agree, 28 of them zero", "3,105 without a light-quark loop: equal", "2 FAILED, as predicted", "the other side had left out one set of integrals before it fixed its result", "For the part with a closed top loop one direct check, drawn by lot, had agreed before the complete result of 07:02 UTC; a second one, chosen and not drawn, agrees since 07:09 UTC in 143 of 143 integrals; two more were not compared. So two of 28 groups with a closed top loop are tested directly at 693 GeV, 26 are not.", "Gluons with one light-quark loop: the pole sums at the second, the near and the random event agree with a prediction fixed before, 14 of 14 rows. The poles do not test the finite part. The first two blind tests of this part stay FAILED and INCOMPLETE. What these tests do not say stands in the card “Gluons with one light-quark loop”.",
                     "Ten of these gluon lines stand out only at <span class=\"pole\">1/ε</span>.", "25 gluon parts stood out at the third event too.", "8 more gluon parts are open, far below",
                     "77 of 77 groups of integrals done", "29 of 29 calculations done", "24 of 24 sums cancel within the limit", "It tests the cancellation of the poles at a second place. It does not confirm the gluon number.",
                                          "Three groups had wrong values at first, were calculated again and are in these counts.",
                     "38 of 38 groups calculated", "23 of 23 groups calculated", "92 of 92 graphs calculated", "In the finite part all 137 named gluon lines and 55 of 57 named quark numbers are explained as a smooth curve", "The two named quark numbers that are left cannot be judged either.",
                     "All 29 quark numbers and all 25 gluon parts are smooth curves there; nothing stands out.", "29 other quark numbers stood out at the third event: 16 without a closed loop and 13 with a closed top loop (12 of these 13 only in the poles). For 87 more numbers with a closed top loop the change is too small to be judged; that is not the same as explained.", "The 137 gluon lines are the named ones only.", "21 of 21 groups calculated",
                     "A fourth event, a quarter of a degree away, was calculated for the numbers that stood out.", "A mistake common to all events would not be seen.",
                     "443 of 443 groups equal", "2,197 equal", "0 different",
                     "Numerators and labels: at the second event the labels of the last two groups there are not tested yet. Another session formed the numerator of every graph in these groups again from the Feynman rules; all agree exactly at random momenta modulo a prime, and each integral that is read is the one that is meant. This does not test the reduction, the integrals, the list of graphs, or a convention both sides share. The 20 value files of the graphs that split into two one-loop factors have no such group and are outside this test."):
            self.assertIn(term, piece)
        # The numbers of digits and the plan of the direct integrals went away with the addition of 31 December, 16:17 UTC.
        self.assertNotRegex(piece, "too few digits</span>|stay without a test|in 42 graphs|compared so far")
        self.assertNotRegex(piece, "42 of 193|second batch|adds up to 198|agrees with 23|126 integrals|The cause may be|made again since|102 of 143|100 of 143|2,193")
        for part, k, changes in (("small", 0, dict(row="nowhere")), ("weakest", 0, dict(extra=1)), ("weakest", 0, dict(row="small-2")), ("trials", 0, dict(row="nowhere")), ("event", 1, dict(parts=[])), ("event", 1, dict(total=0)), ("event", 1, dict(so_far=1)), ("event", 1, dict(extra=1)), ("event", 1, dict(parts=[["x", 1, "done"]])), ("extra", 0, dict(total=37)), ("checks", 1, dict(total=361))):
            page = deepcopy(self.page)
            page["left"][part]["bars"][k].update(changes)
            with self.subTest(part=part, changes=changes), self.assertRaises(ValueError):
                build.validate_items(page)

    def test_gluon_number_stands_first_with_its_limits_and_without_its_value(self):
        r, view = self.page["gluon_result"], self.page["overview"]
        number = ("Since 1 January, 04:33 UTC, a third number replaces the second as the provisional one. In 24 of the 2,197 two-loop graphs, integrals that had been calculated once were replaced by integrals calculated twice. Two programs agree in all 188 numbers. A limit for the change was formed from the stated errors and sealed before the opening; the change is inside it. This says nothing about the graphs that did not change.",
                  "The estimated error is about {9e-12} GeV⁻², 0.30 of that of the second number. The error is an estimate, not a strict bound; it may be too small by a factor of a few, which would still be well below the goal. Not in it: three integrals of the finite part have no second value (07:03 UTC, 1 January); when the number was formed, ten were not protected in this way. Both sets of integrals come from the same program and author.",
                  "104 two-loop graphs still have only one set of ε values.",
                  "All pole sums cancel: 32 of 32 rows in one program, 34 of 34 in the other. The largest difference is 1.4 per cent of the limit. At 3 of 128 places the stated errors add up to more than the limit; these sums test little.")
        self.assertEqual(build.NUMBER, number)
        self.assertEqual((1823 + 367 + 7, 128 - 24, 267 - 24, 34 + 24), (2197, 104, 243, 58))
        self.assertEqual(view["headline"], ["Complete two-loop result at six events: provisional, no cross section; most finite parts without light-quark loops calculated once.",
                                            "Blind tests at single events agree: gluons with one light-quark loop (before: FAILED, INCOMPLETE), 117 quark graphs (first run FAILED), a few gluon graphs at 500, 600 and 693 GeV. Three published quark numbers differ, one unexplained."])
        self.assertIn(f'<p class="about">{build.NUMBER_OF}</p><p class="headline"><a href="#p-complete-event">{build.words(view["headline"][0])}</a></p><p class="headline"><a href="#p-gluon-light">{build.words(view["headline"][1])}</a></p></div>\n    <article class="card left" id="what-is-left">', self.block)
        log = json.loads((build.ROOT / "status.json").read_text())["log"]
        # The entry of today holds the whole text; the dated entry on the second number keeps its words.
        new, old = log[32], log[71]
        self.assertEqual((new["time"], new["highlight"]), ("04:33", "Gluons at 500 GeV · " + build.HEADLINE + " Estimated error about {9e-12} GeV⁻²."))
        self.assertTrue(new["text"].startswith("Gluons at 500 GeV · " + " ".join(number).replace("three integrals of the finite part have no second value (07:03 UTC, 1 January)", "five integrals of the finite part have no second value (05:12 UTC, 1 January)")))
        self.assertEqual((old["time"], old["highlight"]), ("14:32", "Gluons at 500 GeV · Since 31 December, 14:32 UTC, a second number replaces the first as the provisional one."))
        for term in ("34 of the 2,197 two-loop graphs have a second calculation in it", "The estimated error falls from {6.9e-11} to {3.0e-11} GeV⁻².", "The 2,163 other graphs keep their values", "128 two-loop graphs still have only one set of ε values.", "At 5 of 128 places the stated errors add up to more than the limit."):
            self.assertIn(term, old["text"])
        for e in (new, old):
            self.assertIn(f'<time>{e["time"]}</time><span>{build.words(e["text"])}', self.html)
        card = self.block.split('id="first-gluon-number"')[1].split("</article>")[0]
        # What the number is stands open. What agreed and what is weak stands in one fold, which says how many weak points there are.
        shown, wrong, fold = card.split("<details>")
        for text in number[:2]:
            self.assertIn(f"<p>{build.words(text)}", shown)
        self.assertIn(build.words(build.BARE), shown)
        for text in number:
            self.assertIn(build.words(text), card)
        self.assertIn(f'<summary>What agreed, and the {len(r["weak"])} weak points</summary>', fold)
        signs = ("How a single wrong sign would be seen: at one event only, by the poles for 13,494 of 15,166 lines, or by the comparison of the two events for 15,088. The same wrong sign at both events in the other 1,672 lines (319 graphs), or the same mistake in the finite part at both events, is seen by neither. "
                 "There the test of the numerators and labels and the second calculations are the check, with gaps: 20 value files are outside the first, and most graphs have no part in the new second calculations.")
        self.assertIn(f"<summary>How a single wrong sign would be seen</summary><div><p>{signs}</p>", wrong)
        self.assertEqual((15166 - 13494, 2197 - 333 - 1838), (1672, 26))
        page = deepcopy(self.page)
        page["gluon_result"]["signs"] = signs.replace("neither", "both")
        with self.assertRaises(ValueError):
            build.validate_items(page)
        # The weak points word for word.
        weak = ("Ten integrals of the finite part were not protected by a second calculation when this number was formed. Two of them had a second value with too few digits, which left about {3e-10} GeV⁻² open beside the estimated error; both have one with enough digits now. No second value contradicts the first. The number stays as it is.",
                "The start values were tested together for 24 graphs of three families. There the poles do not limit the start error. If their open start integrals (start values without another calculation) are as good as the confirmed ones (start values that agree with another calculation), the effect on the finite part is below {1.7e-15} GeV⁻². The other graphs were not tested in this way.",
                "Of the 2,197 two-loop graphs, 117 have an integral that enters the finite part but no pole and was calculated one way only (a direct calculation counts as a second one here); by a stricter rule (auxiliary mass on other lines) it is 146 (31 December, 16:07 UTC). 45 of the weakest integrals have no usable second value (18:00 UTC, 31 December); three are left now (07:03 UTC, 1 January). "
                "See “Weakest integrals” under “Details of what is left”.",
                "Some integrals were calculated with coarser settings; the effect, measured for 333 graphs and assumed for 1,838 others (26 are in neither group), is far below the error.",
                "A common factor that is wrong only from the fourth order in ε on would not be seen by the poles. Two complete gluon graphs agree with an exact formula through the finite part, so such a factor is excluded up to the single graphs; the step from the graphs to the sum is tested separately.",
                "At 3 of 128 pole places our stated errors add up to more than the limit; the poles agree there within the limit as well.",
                "104 two-loop graphs still have only one set of ε values. There the errors rest on one set.", "243 values have no second value.", "Most of the programs and checks come from sessions of one AI model.")
        # The weak points of page 177 stand nowhere as the present state.
        self.assertNotRegex(self.block, "Such a test is being made|is being worked out|question is settled|the first number and its estimated error stand|138 have an integral|162 graphs have|301 values")
        # The common factor stands beside both numbers, each with its own graphs.
        quark = self.block.split('id="first-number"')[1].split("</article>")[0]
        for text in (weak[4].replace("gluon graphs", "quark graphs"), "The effect on the second values was not calculated. For 144 lines both values come from coarser settings."):
            self.assertIn(build.words(text), quark)
        self.assertEqual(tuple(r["weak"]), weak)
        for text in weak:
            self.assertIn(f"<li>{build.words(text)}</li>", card)
        # The only sizes in the card are those of the errors. Nothing about value, size or sign.
        plain = " ".join([r["title"], *r["text"], *r["agreed"]])
        self.assertEqual(re.findall(r"\{[^}]*\}", plain), ["{9e-12}", "{gluon_process}"])
        for text in number:
            plain = plain.replace(text, "")
        self.assertNotRegex(plain, r"\d\.\d+|per cent|%|positive|negative|GeV⁻²")
        self.assertIn("The value is not shown here, nor its size or its sign.", card)
        # The two strong words of the weak points are allowed in these two sentences only, and so are the words on the limit and on the direct program.
        for text in ("The number is confirmed.", "The errors are proven.", weak[1] + " The rest is confirmed.", weak[1] + " " + weak[1], "It was sealed.", build.SEALED_LIMIT + " It was sealed.", "The sum is repaired."):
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
        news = self.page["overview"]["headline"]
        for bad in ("The gluon number is finished, 14:32 UTC.", news[:1], [news[0], "Gluons with one light-quark loop: bare and renormalised sums passed a blind test at one event."]):
            page = deepcopy(self.page)
            page["overview"]["headline"] = bad
            with self.subTest(headline=bad), self.assertRaises(ValueError):
                build.validate_items(page)
        # This number is not the one that was compared with a published value.
        self.assertIn("This is not the gluon value that agrees with a published one: that one is the leading power of N at another event, without closed top loops. The number here has not been compared with a published value.", self.block.split('id="first-gluon-number"')[1].split("<details")[0])
        for old in ("still missing", "comes next", "Next result", "earliest 1 January", "None of the four has"):
            self.assertNotIn(old, self.block)

    def test_bad_details_of_what_is_left_are_refused(self):
        left = self.page["left"]
        for changes in (dict(more=1), dict(quarks=""), dict(graphs=dict(left["graphs"], done=133)), dict(graphs=dict(left["graphs"], done=135)), dict(graphs=dict(left["graphs"], text=["Arrived."])),
                        dict(number=dict(left["number"], text=["Eight pieces."])), dict(second=dict(left["second"], text=["Five sets."])), dict(second=dict(left["second"], rows=[])), dict(second=dict(left["second"], at="2027-01-03T00:00:00Z")),
                        dict(small=dict(left["small"], bars=[])), dict(trials=dict(left["trials"], bars=[b for b in left["trials"]["bars"] if ["no", 3, "FAILED"] not in b.get("parts", ())])), dict(checks=dict(left["checks"], text=["Checks."])), dict(checks=dict(left["checks"], at="2027-01-03T00:00:00Z")),
                        dict(weakest=dict(left["weakest"], text=["Checks."])), dict(event=dict(left["event"], text=["An event."])), dict(event=dict(left["event"], at="2027-01-03T00:00:00Z")), dict(event=dict(left["event"], bars=[])), dict(extra=dict(left["extra"], text=["Two events."])), dict(trials=dict(left["trials"], text=["Two events."])),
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
        self.assertIn(f'</p><p class="made">{made}</p><ul>', self.block)
        for bad in ("", made.replace("nearly always of the same model, ", ""), made.replace("an AI model", "a team")):
            page = deepcopy(self.page)
            page["overview"]["made"] = bad
            with self.subTest(made=bad), self.assertRaises(ValueError):
                build.validate_items(page)
        # The wrong words stand once, in the correction in the log.
        person = r"\b(?:persons?|people|someone|somebody|colleagues?)\b"
        entry = json.loads((build.ROOT / "status.json").read_text())["log"][79]["text"]
        wrong = "this page called separate sessions of an AI model “a second person”, “another person” or “two people”. That was wrong."
        self.assertIn(wrong, entry)
        note = "mean sessions of an AI model, not people."
        self.assertEqual((self.html.count(wrong), self.html.count(note)), (1, 1))
        self.assertNotRegex(self.html.replace(wrong, "").replace(note, ""), person)
        for name in ("progress.json", "left.json", "status.json", "DATA.md"):
            text = (build.ROOT / name).read_text().replace(wrong, "").replace("separate work, not another person", "")
            self.assertNotRegex(text, person)
        self.assertNotRegex(self.block, "independent colour calculation")
        # The frozen card keeps its words; the sentence about them stands directly under its heading.
        frozen = self.html.split('<article class="work" id="gg">')[1]
        self.assertRegex(frozen, r"^\s*<h3>.*</h3>\s*" + re.escape(build.FROZEN_WORDS))

    def test_new_checks_of_the_gluon_values_keep_their_limits(self):
        numerators, gap, labels = (self.item(x) for x in ("gluon-numerators", "gluon-gap", "gluon-labels"))
        self.assertIn("2,199 of the 3,313 graphs", numerators["steps"][0]["text"])
        self.assertIn("modulo two large prime numbers, at the 500 GeV event", numerators["steps"][0]["text"])
        nonzero = self.item("gluon-second")["total"]
        for term in ("A separate AI session formed the numerators and the colour factors, sign included, again with its own rules for all 2,169 two-loop graphs that had a value at 02:31 UTC, 31 December. All agree.", "further 873 graphs", "No pole test sees", "says nothing about the integrals"):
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
        for term in ("same rebuilt file twice", "would not have seen a mistake there", "All 315 carried sets at 500 GeV", "calculated again separately and agree", "before their values count", "Two more sets were still running then (30 December, 11:21 UTC)", "no later word on that test", "693 GeV has not been searched yet"):
            self.assertIn(term, gap["steps"][0]["text"])
        self.assertIn("all 2,932 graphs", labels["steps"][0]["text"])
        new, stated = self.item("gluon-second")["note"]
        count, weaker, correction = self.item("gluon-second")["fold"][:3]
        here = self.page["left"]["graphs"]["done"]
        self.assertIn(f"Of the {here} new values from the last 134 graphs, of 30 and 31 December, 90 still have no second value (1 January, 04:33 UTC).", new)
        for term in ("For the 20 that came between 04:17 and 05:40 UTC, 31 December, the errors are estimated.", "For eight graphs the errors rest on an assumption: that the start values of some integrals, for which there is no other calculation, are as exact as their own program states.", "as exact as their own program states", "104 have one set of sample points only.",):
            self.assertIn(term, new)
        self.assertIn(f"Of the {self.item('gluon-second')['total'] - self.item('gluon-second')['done']}, 104 have", new)
        self.assertEqual((90 + 44, 162 - 34 - 24, 301 - 34 - 24), (134, 104, 243))
        for term in ("state of 31 December, 06:00 UTC", "For the third gluon number (1 January, 04:33 UTC) it is 1,823, 367 and 7.", "all 2,197 nonzero two-loop graphs with a value were looked at integral by integral", "In 33 an integral with a large contribution", "In 398 some of these integrals", "in 1,766 every integral that can matter by the rule below was calculated twice"):
            self.assertIn(term, count)
        self.assertEqual((33 + 398 + 1766, 24 + 403 + 1770, 18 + 385 + 1794, 9 + 389 + 1799, 7 + 367 + 1823, 51 + 243 + 2783), (2197, 2197, 2197, 2197, 2197, 3077))
        for term in ("includes weaker comparisons", "in 641 of the 1,766 graphs some integral has only such a one (not counted again since).", "other values of ε", "auxiliary mass on other lines", "In 46 of the 1,766 graphs", "exact relation to other finished calculations"):
            self.assertIn(term, weaker)
        for term in ("Correction, 30 December", "too high", "rule was too narrow", "cancel strongly", "above a millionth of the finished finite part"):
            self.assertIn(term, correction)
        for term in ("269 graphs without a pole", "the fit in ε", "poles held at zero", "no graph moved by more than three times its stated error", "11 by about as much", "stated errors are much too large", "does not test start values, path, reduction or numerators"):
            self.assertIn(term, stated)
        # The old count stands only in the correction in the log.
        self.assertEqual((self.html.count("1,727"), self.html.count("2,067")), (1, 0))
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
        for text in (new, stated, count, weaker, correction):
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
        for term in ("error used for the test", "0.09 per cent", "0.0065 per cent", "older, much wider error tables", "none of 128 sums of errors at 500 GeV is above the tolerance (third number, 1 January, 04:33 UTC)", "there the pole test tests little", "These are sums of stated errors, not failed pole tests.", "Two totals over all parts are, at the pole {eps1}: 1.6 and 1.1 times the tolerance.", "The pole tests of the third number agree within their limit there too.", "A pole test that misses its limit counts as failed at these places as well.", "3 of the 128 sums of stated errors are above one third of the tolerance, all without a closed top loop and at the pole {eps1}",
                     "counts three times in every graph that has one set of sample points", "210 times"):
            self.assertIn(term, errors["missing_text"])
        self.assertNotRegex(self.block, "12 of 128|being calculated again\\.")
        total = self.item("gluon-error")
        self.assertEqual((total["state"], [s["state"] for s in total["steps"]]), ("done", ["done"]))
        self.assertIn(f"over the larger list ({self.item('gluon-values')['done'] + 44:,} graphs)", total["steps"][0]["text"])
        for term in ("of the third number at the finite order is about {9e-12} GeV⁻² (1 January, 04:33 UTC).", "a linear sum over the stated errors of all entries of the larger list", "the whole part without light-quark loops", "The graphs without a closed top loop give practically all of it.",
                     "The largest contributions are errors of the fit in ε in graphs with one set of sample points.", "An error common to both calculations of a graph would not be seen.", "working goal is {6e-10} GeV⁻²"):
            self.assertIn(term, total["missing_text"])
        self.assertNotRegex(self.block, "named in our table|missing graphs")
        self.assertNotIn("for the part without a closed top loop", total["missing_text"])
        self.assertIn("Estimated error {9e-12} GeV⁻²; three integrals have no second value", self.page["overview"]["rows"][1]["next"])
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
        for term in ("which version of our program made the path", "Of 111 calculations", "known source for 108, the final stage (or all stages) for 17, the way from the start for 8.", "the limit stays open", "gave the same result in every case that ran to its end; one repeat was stopped by its time limit and says nothing.", "This says nothing against a value", "all 630 quark entries have an agreeing second value"):
            self.assertIn(term, quarks["note"])
        self.assertIn(f"<p>{build.words(quarks['note'])}</p>", self.block)
        self.assertEqual((875 + 199 + 190 + 722 + 33, 215 + 43 + 33), (2019, 291))
        self.assertIn("seen by no pole test", self.item("gluon-number")["missing_text"])

    def test_gluon_comparisons_keep_their_limits(self):
        for name, shown, folded in (
                ("gluon-released", ("1,257 of the 2,866", "single graphs, not a sum", "not a result for the process"),
                 ("266 graphs", "98 belong", "540", "353", "only the sum of both colour orders", "2,875 graphs", "colour factors only", "separate colour parts for 38 graphs",
                  "seen in 22 of these 38", "not in the other 16", "None of the 38", "coarse for 22 graphs", "127 graphs", "693 GeV point is not tested", "1,609")),
                ("gluon-files", ("Not every integral can be reached", "4,346", "3,242"), ("highest colour power", "common to all files"))):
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
        # The word on the limit of the change stands in one sentence only, in the card.
        self.assertEqual(text.count(build.SEALED_LIMIT), 1)
        # The fixed sentence on the quarks uses it too, in the fold, and the one on the third blind test, in its card.
        self.assertEqual((text.count(build.QUARK_WORDS[0]), text.count(build.THIRD_TEST)), (1, 1))
        self.assertIsNone(build.INTERNAL.search(text.replace(build.SEALED_LIMIT, "").replace(build.QUARK_WORDS[0], "").replace(build.THIRD_TEST, "")))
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
