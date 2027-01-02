"""Run from dashboard with python -B -m unittest discover -s tests."""
from hashlib import sha256
from html import unescape
from copy import deepcopy
from datetime import timedelta
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import build


def snapshot(data, released=True):
    """Keep superseded copy in fixtures only."""
    d = deepcopy(data)
    if not released:
        d["quark_released"] = False
        d["intro"] = "No complete finite {n1} or {n0} term is released."
        q = next(a for a in d["amplitudes"] if a["id"] == "quark_nl1")
        q.update(state="Under test", what="One light loop.", check="Package under audit.")
        d["map"]["qqbar"]["n1"] = "In audit"
        d["work"]["qqbar"].update(verdict="In audit", next=(
            "One call, 1–64 digits. No blocking fault reported at 15:08 UTC. "
            "Release planned for 24 Dec evening if the audit succeeds."))
        d["digits"]["missing"] = "Unavailable · full {qq} two-loop poles and finite {n1} or {n0} terms."
        d["release"].update(time=None, commit=None)
    return d


def finite_card(page):
    return page.split('id="qq-finite">')[1].split("</article>")[0]


def results(page):
    return page.split('<section id="results">')[1].split("</section>")[0]


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.links = [], []

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key == "id":
                self.ids.append(value)
            if key in ("href", "src"):
                self.links.append(value)


class Report(unittest.TestCase):
    def setUp(self):
        self.data, self.perf = build.read_inputs()
        self.as_of = build.instant(self.data["as_of"])
        self.now = build.log_time(self.data)

    def test_final_blind_verdict_matches_the_fixed_text(self):
        gg = self.data["work"]["gg"]
        visible, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        summary = ("Second blind test: INCOMPLETE. One event was refused by the second program and no replacement "
                   "was left. No compared number failed. This is not a pass, and no agreement may be claimed from "
                   "it. The first blind test (24 December) FAILED.")
        self.assertIn(f"<p>{summary}</p>", visible)
        for term in ("nearly", "all but one", "only", "%", "H1_1", "D0935", "15 new events"):
            self.assertNotIn(term, visible)
        raw = "\n".join(gg["verdict_lines"]) + "\n"
        self.assertEqual(sha256(raw.encode()).hexdigest(),
                         "79e3ecca691b871ad157f1bdf7c45dfd2825451cae035b6b06c6a672f35b6ec9")
        doc = (build.ROOT / "DATA.md").read_text()
        self.assertIn(summary, doc)
        self.assertIn(raw, doc)
        content = detail.split('<section class="blind-verdict">')[1].split("</section>")[0]
        rendered = unescape(re.sub(r"<[^>]*>", "", content))
        expected = re.sub(r"^(# |- )", "", raw, flags=re.M).replace("**", "").replace("`", "")
        self.assertEqual(rendered.split(), expected.split())
        self.refuses(("work", "gg", "verdict_lines", 1), "INCOMPLETE")
        for source in (doc, build.render(self.data, self.perf), (build.ROOT / "status.json").read_text()):
            for stale in ("Ten events running", "Second running", "Ends by 30 Dec", "No verdict date is promised"):
                self.assertNotIn(stale, source)

    def test_blind_spot_rule_and_independent_checks(self):
        q = self.data["no_light"]
        card = build.stored(q).split('id="start-errors">')[1].split("</article>")[0]
        visible, fold = card.split("<details")
        doc = (build.ROOT / "DATA.md").read_text()
        errors = q["start_errors"]
        for key in ("title", "finding", "finite"):
            self.assertIn(errors[key], visible)
            self.assertIn(errors[key], doc)
        for key in ("method", "latest", "rule", "evidence", "inside", "outside", "reading", "misses",
                    "turn_test", "equal", "impact", "program", "limits_program", "known", "missing", "margin",
                    "precision", "loss", "cancellation", "stop", "large"):
            self.assertIn(errors[key], fold)
            self.assertIn(errors[key], doc)
            self.assertNotIn(errors[key], visible)
        self.assertLess(fold.index("1,539 of 1,576"), fold.index("08:50 UTC"))
        for key, term in (("finding", "lost digits"), ("finding", "missing terms"), ("finding", "outside a singular point"),
                          ("equal", "same number of terms"), ("equal", "turn around zero mass"),
                          ("impact", "1,539 of 1,576"), ("impact", "trial distance"),
                          ("impact", "quark entries remain open"), ("impact", "gluon graphs stay on hold"),
                          ("rule", "at least twice"), ("evidence", "That is no proof."),
                          ("finite", "independent term count"), ("finite", "shared wrong factor"),
                          ("method", "measured distance alone no longer suffices"),
                          ("method", "Each run needs exact arithmetic"),
                          ("method", "every solution is smooth"), ("method", "all stored runs"),
                          ("latest", "incomplete"), ("latest", "an exact check"), ("latest", "every run in use"),
                          ("impact", "37 of the 1,576"), ("impact", "do not count"),
                          ("inside", "732"), ("inside", "517"), ("inside", "19"), ("outside", "120"),
                          ("outside", "58"), ("outside", "12 enclose"), ("outside", "6 enclose"),
                          ("reading", "13 of 15"), ("reading", "12 of 15"), ("reading", "too few"),
                          ("reading", "Without the key"), ("reading", "3 clean"), ("reading", "no false alarms"),
                          ("misses", "all three"), ("misses", "compared coefficients"),
                          ("misses", "wrong factor"), ("misses", "original record")):
            self.refuses(("no_light", "start_errors", key), errors[key].replace(term, ""))

    def test_small_family_calibration_and_its_limits(self):
        e = self.data["no_light"]["start_errors"]
        checks = {
            "turn_test": ("known answer", "disabled two safeguards", "38 terms", "comparison succeeded",
                          "10⁹ times", "20 terms", "fail clearly", "at least 20 more terms", "older pairs"),
            "program": ("11:12 UTC", "one program", "all error tables", "versions 7 and 8", "small families",
                        "25 runs", "1,112 estimates", "exceeded the true errors", "only 3.2",
                        "omitted one repetition", "ten times stricter"),
            "limits_program": ("small families only", "11:43 UTC", "version 10, now in use", "same 25 runs",
                               "3.2 without the stricter rule", "missing repetition", "about 32 with that rule"),
            "missing": ("one solution type missing", "up to 1.4 times the old estimate", "separate test",
                        "omitted two solution types", "2 of 37 runs", "up to 2.1 times", "33 times",
                        "remain uncovered",
                        "stricter rule for possibly incomplete lists", "after seeing those runs", "11:25 UTC",
                        "covers all 37", "cannot test the rule independently"),
            "margin": ("568 of 1,549", "240 times the first", "every case tested", "at least about 100",
                       "tested rule without proof", "two or more", "alone cannot bound",
                       "did not cover a double logarithm at zero"),
            "large": ("Version 10", "no powers of η or logarithms", "170 of 640", "9,000",
                      "not yet in force", "factor of 10", "never the largest"),
            "stop": ("missed five planted runs", "outside a singular point", "agree and both be wrong",
                     "outside the same singular point", "Every run must also clear the exact pole test"),
            "loss": ("Neither the program nor the closing test", "digits lost",
                     "Runs that affect the result must now repeat that path at a different precision.",
                     "36 integrals", "13 and 6 words", "2⁻²²³", "about 67 digits"),
            "cancellation": ("cancellation", "from others after a run", "three such integrals", "one top loop",
                             "raised their errors", "separate sum", "dropped starting coefficient",
                             "shift in one ε value"),
            "precision": ("two made-up runs", "one stage used fewer bits", "4 words instead of 13",
                          "Version 10 missed this", "underestimated all 32 errors in each run", "about 19 million",
                          "11:50 UTC", "precision of each stage", "use the lowest precision",
                          "checking the real runs for this"),
            "known": ("We checked 1,040 stored files", "each occurrence", "22,737 of 152,299 entries", "about 15%",
                      "known exact formula", "1,872 must vanish", "zero test",
                      "others agreed to at least 28 digits", "Files on hold and some others remain unchecked",
                      "does not show that the two sets are independent", "same starting formulas", "shared factor"),
        }
        for key, terms in checks.items():
            for term in terms:
                self.refuses(("no_light", "start_errors", key), e[key].replace(term, ""))

    def test_calibration_report_is_dated_separately_in_the_fold(self):
        page = build.render(self.data, self.perf)
        self.assertIn("29 Dec 2026 · 22:30 UTC", page)
        visible, fold = page.split('id="start-errors">')[1].split("</article>")[0].split("<details")
        self.assertNotIn("11:43 UTC", visible)
        self.assertLess(fold.index("11:43 UTC"), fold.index("2 of 37 runs"))
        for text in (page, (build.ROOT / "DATA.md").read_text(), (build.ROOT / "status.json").read_text()):
            for stale in ("In all 1,040 stored files", "about 14%", "which can only increase",
                          "yet to repeat the test with version 10"):
                self.assertNotIn(stale, text)

    def test_withdrawn_claims_are_absent(self):
        for text in (build.render(self.data, self.perf), (build.ROOT / "DATA.md").read_text(),
                     (build.ROOT / "status.json").read_text()):
            for stale in ("We require either a measured distance", "Eight finite entries from four graphs", "The remaining difference is unexplained",
                          "The paths to 693 GeV also need an exact check", "none of 4,230 individual lines",
                          "reached a third of the allowed difference", "We corrected some at 10:12 UTC",
                          "finished with much smaller errors than requested"):
                self.assertNotIn(stale, text)

    def test_individual_quark_errors_instead_of_a_total(self):
        q = self.data["no_light"]
        public, fold = finite_card(build.stored(q)).split("<details")
        doc = (build.ROOT / "DATA.md").read_text()
        self.assertNotIn("total", q["start_errors"])
        for key in ("withdrawal", "lines"):
            self.assertIn(q["finite_plan"][key], public)
            self.assertIn(q["finite_plan"][key], doc)
        for key in ("limits", "cause", "repeat", "ongoing", "outcome", "detail", "sample"):
            self.assertIn(q["start_errors"][key], fold)
            self.assertIn(q["start_errors"][key], doc)
        for key in ("breakdown", "size_rule", "carried", "progress"):
            self.assertIn(q["finite_plan"][key], fold)
            self.assertIn(q["finite_plan"][key], doc)
        for key, term in (("withdrawal", "sum of stated errors"), ("withdrawal", "No replacement"),
                          ("size_rule", "10:12 UTC"), ("lines", "count of finished numbers is also withdrawn"),
                          ("size_rule", "size factor for small integrals"), ("lines", "recalculating the estimates"),
                          ("lines", "without changing the values"), ("breakdown", "withdrew the sum because"),
                          ("detail", "7,896"), ("detail", "selection alone"),
                          ("shortfall", "measured and estimated, exclude")):
            self.refuses(("no_light", "finite_plan", key), q["finite_plan"][key].replace(term, ""))
        for key, term in (("cause", "1,000,000"), ("repeat", "271"), ("repeat", "40 points"),
                          ("outcome", "withdrew all counts"), ("outcome", "individual gluon entries"),
                          ("outcome", "recalculating the errors for both channels"), ("limits", "32 omitted"),
                          ("limits", "16 missing entries from 11 graphs"), ("limits", "16 awaiting"), ("sample", "24 of 142"), ("detail", "provisional")):
            self.refuses(("no_light", "start_errors", key), q["start_errors"][key].replace(term, ""))

    def test_current_error_coverage_and_carried_subset(self):
        f = self.data["no_light"]["finite_plan"]
        checks = {
            "progress": ("Without closed quark loops", "674 finite numbers", "418 from runs in η", "137 products of one-loop parts", "119 bubble insertions"),
            "carried": ("47 of the 337 finite entries in Table 12", "11:14 UTC", "all 47 lacked"),
        }
        for key, terms in checks.items():
            for term in terms:
                self.refuses(("no_light", "finite_plan", key), f[key].replace(term, ""))

    def test_quark_table_size_is_not_a_count_of_finished_numbers(self):
        for name in ("status.json", "DATA.md", "index.html"):
            text = (build.ROOT / name).read_text()
            self.assertNotRegex(text, r"\d[\d,]* of (?:1,685|337) (?:numbers|coefficients|finite terms)")
            self.assertNotIn("removed from the count", text)
            self.assertNotRegex(text, r"flagged \d+ entries of table \d+")

    def test_suspension_visible_before_path_details(self):
        g = self.data["no_light"]["gluon_poles"]
        page = build.render(self.data, self.perf)
        doc = (build.ROOT / "DATA.md").read_text()
        visible, details = page.split('id="gg-poles">')[1].split("</article>")[0].split("<details")
        self.assertIn(build.words(g["carried"]), visible)
        self.assertIn(g["carried"].replace("{N5}", "N⁵"), doc)
        checks = {
            "carried": ("{N5}", "without a closed top loop", "PASS at 500 GeV on 30 December, 01:41 UTC", "at 693 GeV on 30 December, 02:11 UTC", "poles only",
                        "not independent of each other", "suspended on 29 December", "checked paths",
                        "rebuilt error tables", "no blind test"),
            "paths": ("outgoing particles", "singularities", "solution itself may still be smooth",
                      "direct calculation", "does not show that a value is wrong"),
            "path_counts": ("State of 29 December", "since been made at both energies", "Every carried entry", "exact path check", "500 GeV",
                            "remains in the test cleared that check", "693 GeV most paths fail",
                            "500 GeV alone", "cannot proceed at 693 GeV alone", "30 December"),
            "second_path": ("57 of 115 paths", "without knowledge of the first", "wherever both give an answer",
                            "eleven paths by 13:05 UTC",
                            "orders 1 to 4", "without a match", "could not decide"),
            "replacements": ("State of 29 December", "500 GeV", "sum of errors", "at most 10%", "allowed difference", "New direct runs", "318 entries"),
            "condition": ("State of 29 December", "cannot reuse", "relaxed one condition before calculating any differences", "relaxed one condition", "also accept", "at most 0.01%", "at every pole", "one thousandth", "limit on the sum stays unchanged"),
            "recheck": ("At midday on 29 December the error estimate of one graph",
                        "opened N⁴ and N² tests at 500 GeV above their limit under the new rule",
                        "A new table for that graph now exists.", "We have not yet formed the test totals again.",
                        "The N⁴ test at 693 GeV was also above its limit.", "These are error estimates.",
                        "No difference of that size has been observed."),
            "withdrawn": ("withdrew the incomplete sums", "0.23 and 0.30", "allowed difference", "size factor",
                          "values themselves did not change"),
        }
        for key, terms in checks.items():
            if key != "carried":
                self.assertIn(g[key], details)
                self.assertIn(g[key], doc)
            for term in terms:
                self.refuses(("no_light", "gluon_poles", key), g[key].replace(term, ""))

    def test_highest_power_pole_test_keeps_its_limits_and_history(self):
        page = build.render(self.data, self.perf)
        self.assertIn("29 Dec 2026 · 22:30 UTC", page)
        doc = (build.ROOT / "DATA.md").read_text()
        p = self.data["no_light"]["gluon_poles"]
        pole = page.split('id="gg-poles">')[1].split("</article>")[0].split("<details")[1]
        self.assertIn('id="gg-n5"><strong>' + build.words("{N5}") + ' · 500 and 693 GeV</strong>', pole)
        for key in ("again_500", "reruns", "turns", "error_rule", "suspension", "second_pass", "again_693", "raised"):
            self.assertIn(build.words(p[key]), pole)
            self.assertIn(p[key].replace("{N5}", "N⁵").replace("{eps1}", "1/ε").replace("{1.4e-5}", "1.4 × 10⁻⁵"), doc)
        for key, term in (("again_500", "PASS at 500 GeV on 30 December, 01:41 UTC"), ("again_500", "at 693 GeV on 30 December, 02:11 UTC"),
                          ("again_500", "suspended at 05:23 UTC on 29 December"), ("again_500", "500 and 693 GeV"),
                          ("again_500", "39 times"), ("again_500", "without a newer run"),
                          ("again_500", "4,000 times"), ("again_500", "or more"), ("again_500", "table was unfinished"),
                          ("again_500", "one third"), ("again_500", "estimates, not bounds"),
                          ("reruns", "23 runs tested exactly"), ("reruns", "independent method"),
                          ("reruns", "one run"), ("reruns", "now dropped"), ("reruns", "4.6 times"),
                          ("turns", "150 terms"), ("turns", "turns around zero mass"), ("turns", "closing test"),
                          ("turns", "51 integrals"), ("turns", "0.988 to 1.001"), ("turns", "250 terms"),
                          ("turns", "no other change"), ("turns", "more than 1,000 times closer"),
                          ("turns", "Shown for this integral, not for others."), ("turns", "third run"),
                          ("turns", "old starting value"), ("turns", "remaining difference to the coarse path"),
                          ("reruns", "barely covered"),
                          ("error_rule", "Every new run"), ("error_rule", "stricter limit"),
                          ("error_rule", "older runs"), ("error_rule", "51 integrals"),
                          ("error_rule", "at least 6,000 times larger than the true deviation"),
                          ("error_rule", "Only one integral"), ("error_rule", "no bound"),
                          ("error_rule", "own size can underestimate"),
                          ("suspension", "30 December, 01:41 UTC"), ("suspension", "all four poles"), ("suspension", "1,214 entries"),
                          ("suspension", "less than a hundred-thousandth of the allowed difference"),
                          ("suspension", "poles only"), ("suspension", "nothing about the finite part"), ("suspension", "about 500 GeV only"),
                          ("suspension", "195 were not compared with their older value"), ("suspension", "88 more"),
                          ("suspension", "other 67 agree within the errors"), ("suspension", "same tables of values"),
                          ("suspension", "raised the limits for the errors to a third"),
                          ("suspension", "after the sizes of the errors were known"), ("suspension", "before the new difference"), ("suspension", "extended the list of entries"),
                          ("suspension", "ten times the largest difference"), ("suspension", "far above the limit"),
                          ("suspension", "up to {1.4e-5}"),
                          ("suspension", "same lists of entries and the same prediction"),
                          ("suspension", "Errors that cancel in the sum are not seen"),
                          ("second_pass", "30 December, 02:11 UTC"),
                          ("second_pass", "PASS at 693 GeV"),
                          ("second_pass", "all four poles"),
                          ("second_pass", "same twelve numbers"),
                          ("second_pass", "one ten-millionth"),
                          ("second_pass", "stated errors are larger"),
                          ("second_pass", "five millionths"),
                          ("second_pass", "limit is a third"),
                          ("second_pass", "poles only"),
                          ("second_pass", "nothing about the finite part"),
                          ("second_pass", "not independent of the one at 500 GeV"),
                          ("second_pass", "282 entries"),
                          ("second_pass", "338 entries with new values"),
                          ("second_pass", "184 were really tested"),
                          ("second_pass", "72 were not compared"),
                          ("second_pass", "For 64"),
                          ("second_pass", "no valid error"),
                          ("second_pass", "For 18"),
                          ("second_pass", "too uncertain"),
                          ("second_pass", "share the values, the lists of entries and the prediction"),
                          ("second_pass", "Errors that cancel in the sum are not seen"),
                          ("second_pass", "widened the limits"),
                          ("second_pass", "extended the list"),
                          ("second_pass", "after the sizes of the errors were known"),
                          ("second_pass", "before the new differences"),
                          ("second_pass", "far above the limit"),
                          ("second_pass", "no blind test"),
                          ("suspension", "suspended at both energies"), ("suspension", "recalculation of the error tables"),
                          ("suspension", "once"), ("suspension", "new runs and checks were complete"),
                          ("suspension", "path checks"),
                          ("again_693", "original pole sums agreed with the predictions"),
                          ("again_693", "same program and equations"), ("again_693", "shared faults"),
                          ("again_693", "one random sample"), ("again_693", "14 other lines"),
                          ("again_693", "no proof that it bounds the error")):
            self.refuses(("no_light", "gluon_poles", key), p[key].replace(term, ""))
        for source in (page, doc, (build.ROOT / "status.json").read_text()):
            for stale in ("had no older value", "Not yet made at 693 GeV. Before", "has not been made yet", "still suspended", "remains suspended", "Suspended since", "There is no sum yet", "suspended at 500 and 693 GeV",
                          "The verdicts stand", "All sums stay below a third", "Without D532 the sum",
                          "other twelve opened tests", "The missing part named above", "the true sum is larger",
                          "0.23 of the allowed difference", "open again at 500", "We are checking the 122 files"):
                self.assertNotIn(stale, source)

    def test_error_estimates_and_limits_survive_in_every_copy(self):
        page = build.render(self.data, self.perf)
        doc = (build.ROOT / "DATA.md").read_text()
        for section, key, term in (
            ("programs", "public", "Its stated errors are estimates, and we claim no test of them."),
            ("programs", "public", "They can also be too large by many orders of magnitude."),
            ("gluon_poles", "raised", "We have not settled whether their errors at opening lack the correction for zero mass."),
            ("gluon_poles", "raised", "If they do, their sums are larger."),
            ("gluon_poles", "earlier", "No incorrect value was found. That is no proof."),
        ):
            paragraph = self.data["no_light"][section][key]
            self.assertIn(term, paragraph)
            self.assertIn(term, page)
            self.assertIn(term, doc)
            self.refuses(("no_light", section, key), paragraph.replace(term, ""))
        earlier = self.data["no_light"]["gluon_poles"]["earlier"]
        self.refuses(("no_light", "gluon_poles", "earlier"), earlier.replace("That is no proof.", ""))
        public = self.data["no_light"]["programs"]["public"]
        for term in ("stated errors are estimates", "we claim no test of them"):
            self.refuses(("no_light", "programs", "public"), public.replace(term, ""))

    def test_measured_event_and_estimates_are_outside_the_released_chart(self):
        page = build.render(self.data, self.perf)
        f = self.data["no_light"]["finite_plan"]
        card = build.event_time(f)
        self.assertIn(card, page)
        self.assertLess(page.index("</figure>"), page.index(card))
        self.assertNotIn("<details", card)
        self.assertIn("No light-quark loop · 16 cores · Unreleased", card)
        measured, estimated = card.split("<dt>Estimated</dt>")
        self.assertIn("<dt>Measured</dt>", measured)
        doc = (build.ROOT / "DATA.md").read_text()
        for key in ("timing", "shortfall", "estimate", "gluon_cost"):
            self.assertIn(f[key], measured if key in ("timing", "shortfall") else estimated)
            self.assertIn(f[key], doc)
        for key, term in (("timing", "600 GeV"), ("timing", "253 s"), ("timing", "2,925 CPU s"),
                          ("timing", "No usable stated error"), ("shortfall", "No complete event has been timed"),
                          ("costs", "253 s on 16 cores"), ("costs", "tables and start values loaded"),
                          ("shortfall", "11 of 453"), ("costs", "requested 36 digits"),
                          ("estimate", "6 min with the repeat"), ("estimate", "2 min after three planned changes"),
                          ("shortfall", "162 with closed top loops"), ("gluon_cost", "30 min"),
                          ("gluon_cost", "factor of two either way"), ("gluon_cost", "Most start values are missing")):
            self.refuses(("no_light", "finite_plan", key), f[key].replace(term, ""))

    def test_comparison_limits_and_coefficient_scope(self):
        q = self.data["no_light"]
        page = build.render(self.data, self.perf)
        doc = (build.ROOT / "DATA.md").read_text()
        for term in ("This count predates the new rule for singular points.", "cannot rule out underestimates",
                     "shares the numerator, reduction and Born projection", "An independent amplitude at that order",
                     "4,339 gluon coefficients", "196,717,551 terms", "49 more sealed sets"):
            self.assertIn(term, page)
            if not term.startswith("This count"):
                self.assertIn(term, doc)
        self.refuses(("no_light", "count_now"), q["count_now"].split(" This count")[0])
        self.refuses(("amplitudes", 7, "check"), "Independent comparison of the published totals")
        for group, key, term in (("programs", "public", "cannot rule out underestimates"),
                                 ("gluon_poles", "coefficients", "49 more sealed sets")):
            self.refuses(("no_light", group, key), q[group][key].replace(term, ""))

    def test_fixed_event_comparison_software_and_correction(self):
        q = self.data["no_light"]
        page = build.render(self.data, self.perf)
        doc = (build.ROOT / "DATA.md").read_text()
        for phrase in ("Independent comparison of the published totals", "six individual contributions",
                       "not been compared separately", "153 of 156", "Four share", "weak singular point",
                       "READ-SAME for the collocation library", "MERGE for the linear source", "06:47 UTC",
                       "1,373 successful", "24 switched off", "Python, wasm and GitHub’s own check did not run",
                       "too large by many orders"):
            self.assertIn(phrase, page)
            if not phrase.startswith("Independent comparison"):
                self.assertIn(phrase, doc)
        self.assertNotIn("never compared", page)
        self.assertNotIn("Independent repetition", page)
        for term in ("READ-SAME for the collocation library", "MERGE for the linear source", "1,373 successful",
                     "24 switched off", "Python, wasm", "too large by many orders"):
            self.refuses(("no_light", "programs", "public"), q["programs"]["public"].replace(term, ""))
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        self.assertIn("Our stated errors were too small. We are recalculating them.", visible)
        self.assertIn("Gluon path checks continue. We are rebuilding all error tables.", older)
        self.assertIn("Since board message 426 we’ve withdrawn the quark count and traced one gluon discrepancy.", older)
        self.assertIn("Board message 426 corrects 425 on the quark error sum and blind spot.", older)
        self.assertIn("Gluons · FAIL on 24 Dec. Second blind test: INCOMPLETE.", older)

    def test_retired_error_totals_absent_from_page_documentation_and_json(self):
        # Also match the typeset scientific notation used by the page and documentation.
        forbidden = re.compile(r"(?<![\d.])(?:1\.[146]e-13|3\.[2]e-13|5\.[9]e-14|8\.[0]e-12|2\.[05]e-13|1\.[01]e-12|3\.9e-12|1\.3e-10)(?!\d)", re.I)
        for path in [build.ROOT / "index.html", build.ROOT / "DATA.md", build.ROOT / "build.py",
                     Path(__file__), *build.ROOT.rglob("*.json")]:
            text = path.read_text()
            if path.suffix in (".html", ".md"):
                text = re.sub("<[^>]+>", "", unescape(text)).translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻−", "0123456789--"))
                text = re.sub(r"\s*×\s*10(?=-\d)", "e", text)
            # The unrelated MadLoop helicity comparison shares a mantissa and exponent.
            text = re.sub(r"Finite part within \{?1\.1e-12\}? of the helicity sum\.", "", text)
            self.assertIsNone(forbidden.search(text), path.name)

    def test_gluon_scope_and_sources_after_the_error_review(self):
        p = self.data["no_light"]["gluon_poles"]
        poles, counts = build.gluon_poles(p).split('id="gg-counts">')
        doc = (build.ROOT / "DATA.md").read_text()
        for term in ("371/3,077", "open top line", "among thirteen being rechecked", "No finite part"):
            self.assertIn(term, poles.split("<details")[0])
            self.assertIn(term, doc)
        for term in ("3,313", "3,077", "176 exact zeros", "44 with two top loops", "16 external", "No stricter count"):
            self.assertIn(term, counts.split("<details")[1])
            self.assertIn(term, doc)
        for key, term in (("rules", "20 more graphs"), ("rules", "38 of 211"), ("rules", "none at three others"),
                          ("earlier", "twelve value files"), ("raised", "thirteen opened tests"), ("factors", "582"), ("factors", "540"), ("fit", "smallest ε")):
            self.assertIn(term, poles)
            self.assertIn(term, doc)
            self.refuses(("no_light", "gluon_poles", key), p[key].replace(term, ""))
        self.assertIn(p["hold"], counts.split("<details")[0])
        for key in ("settings", "way"):
            self.assertIn(p[key], counts.split("<details")[1])
            self.assertIn(p[key], doc)
        for key, term in (("hold", "on hold"), ("settings", "40,103"), ("settings", "43%"),
                          ("way", "2 of 14"), ("way", "other 12"), ("result", "among thirteen being rechecked"),
                          ("result", "PASS at opening"), ("result", "At midday on 29 December some error estimates exceeded their limits.")):
            self.refuses(("no_light", "gluon_poles", key), p[key].replace(term, ""))
        bad = deepcopy(p["classes"])
        for index, change in ((0, 1), (1, -1)):
            bad[index][1] += change
            bad[index][2] -= change
        self.refuses(("no_light", "gluon_poles", "classes"), bad)

    def test_dated_estimates_and_rounding_warning(self):
        q = self.data["no_light"]
        g = q["gluon_poles"]
        for key, stale in (("result", "Error estimates now exceed limits at both energies."),
                           ("recheck", "We are rebuilding the tables."),
                           ("recheck", "The stated errors exceed the limit in the opened pole tests."),
                           ("condition", "publicly before")):
            self.refuses(("no_light", "gluon_poles", key), g[key] + " " + stale)
        budget = q["top_budget"]
        risk = "We have not measured this rounding. It could exceed the total."
        self.refuses(("no_light", "top_budget"), budget.replace(risk, ""),
                     budget.replace("It could exceed the total.", ""),
                     risk + " " + budget.replace(risk, ""), budget + " About {1e-11} GeV⁻².")
        self.refuses(("no_light", "top_runs"), q["top_runs"] + " About {1e-11} GeV⁻².",
                     q["top_runs"].replace("189 of the 205", "187 of the 205"))
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        note = "Bulletin 425 is board message 427."
        self.assertNotIn(note, visible)
        self.assertIn(note, older)

    def test_repeatable_and_current(self):
        page = build.render(self.data, self.perf)
        self.assertEqual(page, build.render(*build.read_inputs()))
        self.assertEqual(page.encode(), (build.ROOT / "index.html").read_bytes())

    def test_timing_pairs_keep_both_labels(self):
        page = build.render(self.data, self.perf)
        rows = page.split('class="plot"')[1].split("</figure>")[0].split('class="reading ')[1:]
        self.assertEqual(len(rows), 20)
        for i in range(0, len(rows), 2):
            fresh, loaded = rows[i:i + 2]
            self.assertIn('role="cell">Fresh', fresh)
            self.assertIn('role="cell">Loaded', loaded)
            for key in ("series", "channel"):
                label = fresh.split(f'id="{key}-{i}"><span>')[1].split("</span></div>")[0]
                self.assertIn(f'aria-labelledby="{key}-{i}"><span>{label}</span></div>', loaded)

    def test_every_visible_timing_has_a_target_and_three_named_times(self):
        chart = build.render(self.data, self.perf).split('<figure class="chart">')[1].split("<details")[0]
        self.assertIn('role="columnheader">Digits</span>', chart)
        rows = chart.split('class="reading ')[1:]
        expected = (["7 target", "7 target, 10 measured"] + ["16 requested"] * 2 + ["14 measured"] * 2
                    + ["13 measured"] * 2 + ["15–16 target"] * 4 + ["11 measured"] * 2
                    + ["12 measured"] * 2 + ["14 measured"] * 4)
        for row, goal in zip(rows, expected, strict=True):
            self.assertIn(f'<div class="goal" role="cell">{goal}</div>', row)
            self.assertEqual(re.findall(r'data-label="([^"]+)"', row), ["Median", "95% below", "Slowest"])
        for label in ("Median", "95% below", "Slowest"):
            self.assertIn(f'</b>{label}</span>', chart.split('class="ruler"')[1].split('class="reading ')[0])
        for phrase in ("Fresh</strong> starts a process.", "Loaded</strong> reuses the library.",
                       "Measured digits test rounding only. Formulas are shared.", "11 of 40 events compared",
                       "Loaded only", "Other measured rows · 40/40", "Unmeasured · 16 requested, 15–16 target."):
            self.assertIn(phrase, chart.split('class="plot"')[0])

    def page_of_last_night(self):
        """The log at 00:33 UTC on 31 December, when the headlines of 30 December were less than 24 hours old."""
        data = deepcopy(self.data)
        data["log"] = [e for e in data["log"] if (e["date"], e.get("time", "")) <= ("2026-12-31", "00:33")]
        data["corrected_utc"] = "2026-12-31T00:33:00Z"
        return data

    def test_headline_of_the_newest_entry(self):
        latest = build.render(self.data, self.perf).split("<aside>")[1].split("</aside>")[0].split("</li>")
        hunt, read, start_test, strong, steps, chain, counted, tried, gaps, scale, copied, rebuilt, withdrawn, again, listed, table, blind_6, ended, eight, both, ten, twice, forty, pieces, sixth, energy, checked, top, square, now_1, now_0, now_x, now_2, now_3, today_0, today_1, today_2, today_3, new_0, new_1, new_2, new_3, new_4, new_5, six, drawn, main, quark, half, light, price, failed, five, eight_31, path, strict, stands, rules, finite, published, closed, slip, second, more, quarks, owner, integrals, third, reductions, fourth, direct, new, checks, start, overlooked, event, formula, older, results, entry = self.data["log"][:80]
        self.assertEqual([e["time"] for e in self.data["log"][:80]], ["00:13", "23:34", "22:57", "22:42", "22:14", "20:48", "20:15", "19:50", "17:29", "16:59", "15:46", "14:36", "14:14", "14:10", "12:50", "12:46", "12:43", "11:35", "11:30", "11:05", "09:38", "09:26", "08:42", "08:32", "08:30", "07:02", "07:01", "06:10", "06:07", "05:29", "05:06", "05:02", "04:33", "03:59", "03:40", "03:22", "03:04", "02:57", "00:49", "00:10", "00:09", "23:58", "23:49", "23:30", "22:52", "22:49", "22:40", "22:40", "22:31", "22:31", "22:31", "19:59", "19:59", "19:59", "19:55", "19:45", "19:05", "18:16", "18:13", "18:00", "18:00", "18:00", "17:57", "17:30", "16:37", "16:17", "16:07", "15:52", "15:37", "15:16", "15:13", "14:32", "14:32", "14:00", "13:52", "13:51", "10:57", "10:29", "10:29", "06:47"])
        self.assertIn('href="#gg">FAIL · 24 Dec blind gluon test. Second test: INCOMPLETE.', latest[0])
        self.assertIn(f'<li>{build.words(forty["highlight"])}<span class="scope">{build.words(forty["limits"])}</span>', latest[5])
        for term in ("more than about 7 per cent of faulty graphs at 95 per cent confidence", "It is no second calculation of the sum", "the rare symmetry factors 4 and 6 are not in it"):
            self.assertIn(term, latest[5])
        # The news stand next with their limits, newest results first, then the failed blind checks of both parts with theirs.
        for k, e, link in ((1, again, "g-published"), (2, blind_6, "what-is-left"), (3, eight, "what-is-left"), (4, twice, "p-quark-rules"), (6, now_3, "p-gluon-light"), (7, today_2, "p-gluon-light")):
            self.assertIn(f'<li><a href="#{link}">{build.words(e["highlight"])}</a><span class="scope">{build.words(e["limits"])}</span>', latest[k])
        for term in ("One event at 600 GeV, provisional, no cross section, no real radiation.", "The finite parts without a light-quark loop were calculated only once, in both channels; no direct check and no blind test.", "so an error common to all would not be seen", "this tests the adding, not the parts", "The values are not published."):
            self.assertIn(term, sixth["limits"] + sixth["text"])
        for e in (new_1, both, sixth):
            self.assertNotIn(build.words(e["highlight"]), "".join(latest))
        # The earlier results are history. Two entries repeated the long texts of the card; they are shorter since page 188 and say so.
        for e, limits in ((energy, "One event at 693 GeV, provisional, no cross section, no real radiation."), (top, "Four single events at 500 GeV, provisional, no cross section, no real radiation.")):
            self.assertTrue(e["folded"] and "highlight" not in e and e["text"].endswith("(Shortened on page 188.) " + build.COMPLETE_CARD))
            self.assertIn(limits, e["limits"])
            for term in ("this tests the adding, not the parts", "It is provisional and no cross section", "calculated only once", "so an error common to all would not be seen"):
                self.assertIn(term, e["text"])
        # The results at one and at four events are history: each entry keeps its words and its limits, in the fold, and is no headline.
        self.assertTrue(now_0["text"].startswith("All two-loop parts at one event · At the event drawn at random") and now_0["folded"] and "highlight" not in now_0)
        self.assertIn("One event, provisional, no cross section.", now_0["limits"])
        self.assertTrue(top["text"].startswith("All two-loop parts at four events · At 500 GeV") and top["folded"] and "highlight" not in top)
        self.assertIn("Four single events at 500 GeV, provisional, no cross section, no real radiation.", top["limits"])
        for term in ("Bare amplitude, one event, no cross section.", "Five integrals of the finite part had no second value at that time (05:12 UTC, 1 January; three since 07:03 UTC) and are not in the estimated error."):
            self.assertIn(term, now_2["limits"])
        self.assertNotIn(build.words(now_2["highlight"]), "".join(latest))
        for term in ("It uses the same bare sums as the test before, so it is no second test of the integrals.", "The first blind test FAILED and the second was INCOMPLETE; both stay on record."):
            self.assertIn(term, latest[6])
        for term in ("renormalisation and infrared subtraction were not in the test", "The first blind test FAILED and the second was INCOMPLETE; both stay on record."):
            self.assertIn(term, latest[7])
        self.assertIn("is withdrawn: the thirty graphs came from two draws, and one stayed undecided.", withdrawn["text"])
        self.assertIn("Earlier summaries of this page and our posts 442 to 444 named only the first", both["text"])
        self.assertIn("Factors 4 and 6 (six graphs) and graphs with a closed top loop are not in it.", today_1["limits"])
        self.assertNotIn(build.words(today_1["highlight"]), "".join(latest))
        self.assertIn(build.words(table["highlight"]), latest[9])
        self.assertIn("The blind checks FAILED in 3 of 12 and 3 of 6 groups of graphs.", latest[8])
        self.assertIn(f'<li>{build.words(main["highlight"])}<span class="scope">{build.words(main["limits"])}</span>', latest[8])
        self.assertEqual([k for k, e in enumerate(self.data["log"][:77]) if "highlight" in e], [13, 15, 16, 18, 19, 21, 22, 24, 32, 33, 35, 36, 39, 46, 71, 74])
        for new_entry, term in ((published, "kept from everybody who calculates until our number is fixed. A disagreement will be reported too."), (rules, "they are two of about 3,000; for the other graphs this is no proof."), (half, "The prediction covers five of twelve groups. An error common to all events, or one that changes smoothly between them, would not be seen."), (main, "Not seen: an error that all these events share, or one that changes smoothly between them. The poles do not test the finite part."), (quark, "is not seen by the test of the smooth change"), (drawn, "was not smaller than the new error estimate"), (light, "The poles do not test the finite part."), (six, "share the written rules, the event and the algebra program"), (price, "The integration has not started."), (failed, "If the third test does not fit, the finite sum of this event is not used."), (failed, "The poles do not test the finite part."), (five, "no proof for the other graphs"), (path, "two kinds by one path each"), (strict, "The poles do not test the finite part."), (stands, "does not see a fault that both events share"), (finite, "does not see a fault that both events share"), (rules, "only the simple program for products"), (closed, "does not mean wrong"), (closed, "fewer digits than the error would need"),
                                (slip, "Nobody is known to have read the two copies."), (second, "The poles do not test the finite part."), (second, "weaker tests at the lowest pole"), (more, "the tests are not finished"), (more, "26 of the first 63 at the random event"), (quarks, "it does not confirm the first number"), (quarks, "A mistake common to all events would not be seen."), (owner, "The search for mistakes goes on."), (third, "are not opened"), (reductions, "tests the reduction only"), (integrals, "does not mean wrong"), (integrals, "too few digits for a full test"), (fourth, "stay closed until this is read")):
            self.assertIn(term, new_entry["limits"])
        self.assertIn("The value is not shown.", new["limits"])
        self.assertIn("does not confirm the gluon number", event["limits"])
        self.assertIn("not whole graphs", direct["limits"])
        self.assertIn("1,766 graphs, not in 1,768", older["highlight"])
        self.assertIn("not in the first number yet", results["limits"])
        self.assertIn("The estimated error is no bound.", entry["limits"])
        self.assertIn("The 134 newest gluon values rest on one set of sample points each.", entry["limits"])
        # Only the newest count of the last graphs is a headline. The entry before keeps its text and its limits.
        self.assertNotRegex("".join(latest), "(?:106|114) of the last 134")
        self.assertIn("Gluons · 114 of the last 134 graphs at 500 GeV have arrived, 20 are missing", self.data["log"][80]["text"])
        self.assertIn("Forecasts do not include delays.", self.data["log"][80]["limits"])
        self.assertIn("Gluons · 106 of the last 134 graphs at 500 GeV have arrived", self.data["log"][81]["text"])
        self.assertIn("two calculations, not two independent programs", self.data["log"][81]["limits"])

    def test_dated_correction_moves_only_the_log(self):
        page = build.render(self.data, self.perf)
        self.assertGreater(self.now, self.as_of)
        changed = self.now.strftime("%d %b %Y · %H:%M UTC")
        self.assertIn(f'The text about them was changed on <time datetime="{self.data["corrected_utc"]}">{changed}</time>.', page)
        self.assertIn("are of 30 Dec 2026, 01:41 UTC (500 GeV) and 02:11 UTC (693 GeV).", page)
        self.assertIn("The first complete quark number is of 30 Dec 2026, 03:33 UTC.", page)
        # One entry for each result since the last page.
        entries = page.split('id="log">')[1].split("<time>")[1:78]
        # The search of the stored files and the reading of the program stand open, the others in the fold.
        self.assertEqual([e.get("folded", False) for e in self.data["log"][:34]], [False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, False, True, False, False, True, False, True, True, True, True, True, True, True, False, False])
        for shown, entry, terms in zip(entries, self.data["log"], (
                (build.words("Search of the stored files · The same faults were searched for in the files of our six results: none found. A mistake made before a file was written, or the same in both calculations, would not be seen. More stands under “Finished”."),),
                (build.words("Independent reading of the program for a whole event · Another session ran parts of both stored events from the guide alone: all results are the same as the stored ones. But of 31 planted faults several were not noticed, and two went through every step as good. So seven repairs come before a full event. More stands under “Finished”."),),
                (build.words("Common start · 147 of the 20,195 integrals from which all six results start agree with exact formulas, to at least 18 digits. (Added on 2 January: less than one per cent, and only simple ones.) More stands under “Finished”."),),
                (build.words("Correction · On the last test of the second copy pages 196 and 197 and post #448 said “no file was missing”. That was too strong: it held only for the steps tried. One program for the light-quark loop in the quark channel and seven other files were in no part of the copy. They are added (22:42 UTC; post #449)."),),
                (build.words("One program for the chain of calculations · Tested with one case of nearly every kind of step: 79 of 80 compared results are the same at 600 GeV, 73 of 77 at 693 GeV. No event has run in full. The differences and limits stand under “Finished”."),),
                (build.words("One program for the chain of calculations · A stored event now runs from one settings file, at 600 and at 693 GeV, and all compared results are the same as before. Only three cheap cases an event, no event in full, and nobody else has read the program. More stands under “Finished”."),),
                (build.words("Correction · Two checks on paper had missed about 16,000 files of the second copy, not about 20,000 as page 196 said: 4,272 of the 20,000 had been named before (post #448)."),),
                (build.words("Correction · corrected again at 22:42, see there · Page 195 said that for 600 GeV nothing more is known to be missing in the second copy. That was wrong: many more files were missing. They were found when programs were started with only the copy visible (18:21 and 19:02 UTC), and added. In the last test (19:50 UTC) no file was missing, and the few diagrams calculated again from the copy agree with the stored numbers. (Added on 2 January: these were groups of integrals.) The whole result has not been made again from the copy. More stands under “Finished”."),),
                (build.words("Correction · corrected again at 19:50, see there · The second copy of the files had more gaps than the line of 15:46 says. Two checks on paper found files missing that the 600 GeV result needs; they were added at 17:16 and 17:29 UTC. Nobody has made a result again from a copy. More stands under “Finished” and in post #447."),),
                (build.words("Scale of a cross section program · Calculated directly at the new scale, the one-loop part and the change of our two-loop part agree with the conversion, at all six events (16:59 UTC). This tests the conversion, not our two-loop numbers. More stands under “Finished”."),),
                (build.words("Second copy of the files · corrected at 17:29, see there · About 501,000 files, each with the same digest as the original (15:46 UTC). A gap in its first part was found and closed the same afternoon."),),
                (build.words("New build of the program that carries integrals · On twelve stored calculations of the 600 GeV event it gives the same numbers as the old build, to the last digit (14:36 UTC). Limits stand under “Finished”."),),
                (build.words("Correction · The limit of about 10 per cent for faulty quark graphs that pages 189 and 190 and post #445 stated is withdrawn: the thirty graphs came from two draws, and one stayed undecided. The direct calculation that was lost (11:35 UTC) was our handling mistake; a safeguard existed and was not used."),),
                (build.words("Blind recalculation · An AI session that did not know our numbers calculated all 85 quark graphs with one light-quark loop at the first event of arXiv:2402.03301 again (14:10 UTC). It agrees with ours in both sums and in every group of graphs, and it does not fit the printed number. So the error quoted there is probably too small, as for the number with 3.3; why, we do not know. Counts and limits stand under “Finished”."),),
                (build.words("List for repeating the six results · Ready, with a guide (12:50 UTC). No input file of the 600 GeV result is missing, but only one copy was found; what else is lacking stands under “Finished”."),),
                (build.words("Published quark numbers · All 27 finite numbers of arXiv:2402.03301 that were compared with ours stand in one table now (about 25 are independent). Three lie beyond three quoted errors, all at the same event of the paper: 3.3 with two light-quark loops, 3.6 with one light-quark loop, 3.1 with one closed top loop. For the first an exact formula exists and ours follows it, so there the paper's error is too small. Besides, one pole whose value is known from lower orders lies 7.0 quoted errors away. So some quoted errors of the paper are too small. This makes an explanation outside our calculation likely for the other two; it does not show it. The number with 3.3 has stood in a file of this project for weeks, and no page and no post had named it."),),
                (build.words("Blind test of six gluon graphs at 600 GeV · All six agree with ours (12:43 UTC). It is the first check at this event that does not start from our carried integrals. Counts and limits stand under “Finished”."),),
                (build.words("Direct calculation given up · The direct calculation of a large group of 316 gluon integrals at one of the 500 GeV events ended without result. After a restart it ran in the wrong direction, because a setting was missing, and the good state was overwritten. About 5.4 core hours were spent. So no gluon group was calculated directly at that event. In its place six other gluon graphs are calculated blind at 600 GeV, two of them from the same family of integrals."),),
                (build.words("Blind test of eight gluon graphs at 693 GeV · All eight agree with ours (11:30 UTC). It is the first blind check at a second energy. Counts and all limits stand under “Finished”."),),
                (build.words("Correction · Two published numbers for quarks differ from ours, not one. Both stand in arXiv:2402.03301, and for both the cause is not known. One of nine finite parts with one closed top loop differs by 3.1 summed errors (as stated on 24 December); one of 15 numbers with one light-quark loop, at another Higgs mass, differs by 3.6. Earlier summaries of this page and our posts 442 to 444 named only the first, although the second has stood in a detail of this page since December."),),
                (build.words("Checks · The blind test of ten gluon graphs with symmetry factors 4 and 6 passed at one event: simple graphs in closed form, no hard integrals. A blind test of eight gluon graphs at 693 GeV runs. After a strategic review (08:58 UTC) the results stay provisional and are not released; no further events before a cross section is chosen, and little computing time for gaps in the tests."),),
                (build.words("Blind test of 117 quark graphs · It failed on the first run, because the other session had written its numbers with too few digits; passed on the second run with the same numbers written out in full (09:22 and 09:26 UTC). Counts and limits stand in its card."),),
                (build.words("Blind test of forty gluon graphs · 39 of the forty agree, and the fortieth is zero on both sides (08:42 UTC). They were calculated from the Feynman rules by a session that did not know our numbers. What the test says and what it does not say stands with the checks."),),
                (build.words("Checks · Finite weight at all six events: 72 of 72 numbers of two programs are equal; both read the same input files, so this tests the putting together, not the inputs. Second direct check of a closed top loop at 693 GeV: 143 of 143 integrals agree; 26 of 28 such groups are not tested there. List of all pieces at the event drawn at random: no piece is missing, double or wrongly weighted; what it does not test stands with the checks. Squared one-loop part of the quarks without light-quark loops at 600 and 693 GeV: equal to that of an older program in 6 of 6 rows. A large group of 316 integrals at one of the 500 GeV events is being calculated directly."),),
                (build.words("All two-loop parts at 600 GeV · A sixth event has the complete two-loop result for gluon and quark collisions (08:30 UTC). Two programs agree in all 32 numbers; this tests the adding, not the parts. It is provisional and no cross section, and its values are not published. The finite parts without a light-quark loop were calculated only once, in both channels, and nothing was compared with a direct calculation at this event. All events start from the same values at the first event at 500 GeV, so an error common to all would not be seen. All pole sums agree; 13 of 128 gluon sums test little. No integral was interpolated. The event was chosen, not drawn. What it is and what it does not show stands once, in the card “Complete two-loop result at six events”."),),
                (build.words("All two-loop parts at 693 GeV · The complete two-loop result for gluon and quark collisions was added at a fifth event, the first at another energy (07:02 UTC). Two programs agree in all 32 numbers; this tests the adding, not the parts. It is provisional and no cross section, and its values are not published. The finite gluon part was calculated only once. All events start from the same values at the first event at 500 GeV, so an error common to all would not be seen. (Shortened on page 188.) What it is and what it does not show stands once, in the card “Complete two-loop result at six events”."),),
                (build.words("Direct check at the event drawn at random (1 January, 06:57 UTC): ten of ten groups of integrals, drawn by lot, agree with the carried ones. These are 10 of 360 groups; three costly ones were replaced, so none has more than 361 integrals. The reduction and the expressions for the graphs are common to both sides"), build.words("Finite weight: at the four events at 500 GeV the squared one-loop part and the two-loop part were put together into one finite weight by two programs; 48 of 48 numbers are equal. The factors in front (averages, flux, coupling) were derived twice and agree. It is the virtual part only, in one subtraction scheme, and no cross section. The values are not shown."), build.words("Constants of the renormalisation were derived again: field and mass of the top quark, the gluon field with one heavy quark, and the relation between the couplings with five and six flavours. None differs from those in our programs. This was not blind: the session knew the constants."), build.words("An event at 600 GeV was started at 07:01 UTC, 1 January. It was chosen, not drawn, to see whether 693 GeV was one lucky case. After it no further event is started before it is clear which cross section is wanted.")),
                (build.words("All two-loop parts at four events · At 500 GeV the complete two-loop result for gluon and quark collisions was added at three new random events too (05:57, 06:02 and 06:10 UTC), after the event drawn at random (05:06 UTC). Two programs agree in all 32 numbers at each event; this tests the adding, not the parts. It is provisional and no cross section, and its values are not published. At the three new events the finite parts were calculated only once. All events start from the same values at the first event at 500 GeV, so an error common to all would not be seen. (Shortened on page 188.) What it is and what it does not show stands once, in the card “Complete two-loop result at six events”."),),
                (build.words("Squared one-loop part: it is there at the same four events (05:57 UTC, 1 January) and at 693 GeV (06:06 UTC), for gluons and quarks. Two independent ways agree in the totals to 12 digits or better. The single powers of N and of the numbers of quark flavours rest on the first way only; for quarks without light-quark loops they agree with older calculations at the four events. At 693 GeV there is no older quark calculation to compare with. The values are not published."), "t 06:07 UTC, 1 January, the coefficients of all gluon and quark groups were done, 463 ways were chosen, and none is blocked; 350 of 360 gluon groups and 74 of 77 quark groups were finished. Eight gluon groups are held back until a second way, from 500 GeV, agrees. The part of the quarks with a closed top loop waits for a test of its equations at another energy. There is no complete two-loop result at this event yet.", "The gluon pole sums at the third new event agree too (06:02 UTC)"),
                ("32 of 32 in one program and 34 of 34 in a second one", "said FAIL for two of the twelve sums", "The first result stays on record.", "1.7 per cent of the limit", "At these events there is no second way by another event, no direct check and no blind test", "an error that enters only the finite part would not be seen", "so this is not yet a complete result there", "Poles say nothing about the finite part", "the values agree on both ways to 28 digits at all unmoved points", "why is not known", "a setting that was too coarse, was wrong", "one of its four runs refused by the step control"),
                ("were added for the first time (1 January, 05:06 UTC)", "each formed it once; all 32 numbers agree", "Not in it are the squared one-loop amplitude and real radiation.", "It is not a cross section.", "not that each part is right"),
                ("none of ours is missing or doubled, signs and symmetry factors are equal for all 728, and each is in the sum once or exactly zero.", "nine of ten groups of integrals are done, and all nine agree, one of them with fewer digits", "a full event is not decided"),
                (build.words(build.NUMBER[0]), build.words(build.NUMBER[1].replace("three integrals of the finite part have no second value (07:03 UTC, 1 January)", "five integrals of the finite part have no second value (05:12 UTC, 1 January)")), "It is the bare amplitude at one event, no cross section.", "1,823 graphs, only small ones once in 367, a large one once in 7; before it was 1,799, 389 and 9"),
                ("the finite sum after renormalisation passed a blind test at one event, the one drawn at random", "the 14 finite results to 3.5 in 10,000 or better", "The rule was fixed before, and the comparison was run once."),
                ("Checks and events · Carrying in energy, a trial for the event at 693 GeV: the integrals agree with direct calculation in all 28 groups compared; in another sample 3 of 13 groups did not arrive, and a full event is not decided.", "A blind test with forty gluon graphs without a light-quark loop, drawn at random, has started; the graphs and the rule for pass and fail are fixed, and there is no result yet.", "The direct check at the event drawn at random: six of ten groups of integrals are done, and all six agree.", "The second calculation for the last 12 graphs is finished and agreed in both sets of sample points.", "The two events at the edge of the physical region are left out: the way there works, but the test of the error estimate gives no answer, and the cause is not known.", "The main calculation of the third new random event runs since 03:01 UTC.",),
                ("Symmetry factor of gluon graphs · The blind test of symmetry factors passed for three graphs.", "Graphs with a symmetry factor had never been tested, because every graph recalculated before had factor 1.", "Another session calculated three graphs with factor 2 from the Feynman rules, at the event drawn at random.", "All 8 finite numbers and all 16 poles agree; the largest relative difference at finite order is 2 in a million.", "Both places where our programs divide by the factor are covered.", "Three similar graphs, one event.", "Factors 4 and 6 (six graphs) and graphs with a closed top loop are not in it.",),
                ("Gluons with one light-quark loop · The third blind test passed for the bare sum at one event.", "Another session, which did not know our numbers, calculated this part again from the Feynman rules at an event drawn at random: 407 graphs, with its own list of graphs, its own algebra and its own integrals.", "Our side and the rules for pass and fail were sealed before it began.", "The comparison was run once.", "All 14 finite sums agree, to about four digits (largest relative difference 1.1 in 10,000), and all 56 pole sums agree, 28 of them zero.", "Only the bare sum was compared; renormalisation and infrared subtraction were not in the test.", "One event; sums, not single graphs.", "Nothing follows for the graphs without a light-quark loop.", "Both sides were made by sessions of the same model, which can share mistakes.", "The first blind test FAILED and the second was INCOMPLETE; both stay on record.",),
                ("New random events · The integrals of two more random events are calculated.", "At the first of them a check of the stated errors was refused: two ways to follow a changed start value differ by factors of 6 and 60 in two graphs, where 3 was allowed; in the eight other graphs of this group they agree.", "No sum is formed before this is settled.", "The check is repeated once, because the first run was less exact than wanted; what follows from each outcome was written down before.", "For both events the poles of the quark part with closed top loops agree (4 of 4 and 8 of 8 at each).",),
                ("Event drawn at random · Quarks without a light-quark loop: all 24 pole sums match the prediction, and the finite part was formed once after this.", "It is closed, and nobody had read it at 00:53 UTC, 1 January.", "Two of the pole sums test little, because their stated error is large.", "The errors of the part with a closed top loop are estimates taken over from the first event.", "16 groups of integrals with a closed top loop, one of each of 16 families, were calculated directly there, and all 1,148 integrals agree; three families have no usable direct test.", "The first of the 10 groups of the direct check for the gluons agrees too: 75 of 75 contributions, by a rule fixed before it was opened (00:40 UTC).",),
                ("Comparison with a published value · Our finite two-loop gluon value agrees with a published one in all six printed digits (arXiv:2612.27112, Table 7, two-loop row, the fourth of its points).", "It is the first agreement of our gluon part without a closed top loop with a value made by others.", "The leading power of N only, with five light flavours and no closed top loop.", "The value was calculated directly at that event, so the carrying between events is not tested.", "The other powers of N, closed top loops and quarks are not tested.", "Two mistakes that cancel would not be seen.", "Our number, its error and the rule for yes and no were sealed before the comparison, and the comparison was run once.", "No session that calculated knew the published number; the coordinating session, which did not calculate, did.",),
                ("Event drawn at random · Gluons without a light-quark loop: the finite part was formed once, by two programs that agree.", "It is closed, and nobody had read it at 00:53 UTC, 1 January.", "The cross-check by a second route: 352 of 360 groups are compared, 115,175 numbers agree within their stated errors, none fails.", "In 8,830 of them the stated error is too large to prove the accuracy asked for.", "8 groups are not in the count: 4 were refused by a rule on files and compared beside it, with agreement, 4 have no second route.", "The cross-check tests the carrying only.", "There is no blind check by groups, because at this distance it says nothing.", "One pole test there is weak.", "The direct check at this event has begun (00:05 UTC) and is not finished.",),
                ("More events · The first of five more random events was started, as a trial of the price and the failures of a routine.", "Those of the five at the edge of the physical region wait for a test of the error estimate there; without an answer they are left out.",),
                ("Gluons with one light-quark loop · A third blind test of the finite part: another session calculates this part, 407 graphs, again from the Feynman rules at the event drawn at random.", "Our side and the rules for pass and fail were sealed before it began.", "The first blind test FAILED, the second is INCOMPLETE; both stay on record.",),
                ("List of all gluon graphs · Another session made all 22,298 two-loop gluon diagrams from the Feynman rules with its own generator; they equal those of a known public generator.", "A third session compared: no graph of our sum is missing, doubled or wrongly weighted (3,105 without a light-quark loop, 407 with one).", "It compares names, weights and signs, not values.", "Not in it: the factors for the outer legs and the counterterms.", "A rule missing in both lists would not be seen.", "For the quarks it is still to be done.",),
                ("All seven gluon graphs", "the last two to about four and a half", "1.6 times its stated error", "not a deviation below one part in ten thousand", "seven of about 3,000 graphs, at one event, and no proof for the others"),
                ("All 32 pole sums of the gluons match", "still no test of the finite part, which is not formed yet", "Two rules for the error estimates were wrong", "no value changed", "16 of 24 pole sums are formed"),
                ("may now be used inside this project", "FAILED there in 3 of 12 gluon groups and 3 of 6 quark groups", "were both made after the blind checks had failed; those for the event half way were fixed before any sum there existed.", "nobody has read them", "Not seen: an error that all these events share"),
                ("FAILED in three of six groups of graphs.", build.QUARK_WORDS[0], build.QUARK_WORDS[1], "For one of the three failed groups the prediction lay too near the limit to say whether it would fail.", "for two of the six groups this test says little", "FAILED in two groups, as predicted"),
                ("the prediction fits", "fixed at 19:45 and the prediction at 20:00, both UTC, before any two-loop result existed there", "“Three of twelve groups failed the blind check; one explaining test was not sharp for two of them; a prediction from the threshold, fixed before, fits at two events.”", "covers five of the twelve groups", "one of 12 groups FAILED, as predicted"),
                ("14 of 14 rows", "the first FAILED, the second is INCOMPLETE. Whether there will be a third test is not decided."),
                ("about 75 hours on one processor core", "error estimates and safety checks"),
                ("FAILED in three of twelve groups of graphs", "Nobody has read the total or the size of a change", "its author knew which groups had failed, but no size", "not sharp for two of the three", "The explanation is not finished: a third test, at an event half way between the two, decides."),
                ("Five of six gluon graphs", "to about nine, 7.6, about six, 7.3 and 7.2 digits", "1.6 times its stated error", "five of about 3,000 graphs and no proof for the others"),
                ("in 8 of 8 rows", "No two-loop comparison exists yet."),
                ("460 of 462 groups have a straight path", "152 of the 460", "13,208 values"),
                ("24 of 24 agree at the first event and at the second", "For 8 and 2 of these sums", "there is no complete quark sum there"),
                ("stands without the reservation of 18:13 UTC", "agrees in all 362 integrals", "one group and one set of ε values"),
                ("two of about 3,000 and no proof for the others", "the first two of six", "to about nine digits, in two complex numbers", "for the second to 7.6 digits, within its stated error", "in all eight lines, to 14 or 15 digits"),
                ("the finite sum was formed once, at 18:13 UTC", "agree in all 188 numbers", "before anybody read the total", "The value is with the project owner.", "34 integrals had no other test; since 19:05 UTC they have one, and it agrees", "does not see a fault that both events share"),
                ("arXiv:2612.27112", "agree at three points in all printed digits (six)", "9 of 33 groups of integrals are done"),
                ("148 compared, none disagrees", "98 have a second value; 45, in 35 graphs, have no usable one", "22 in 19 graphs stay"),
                ("a program test copied a folder that held the closed file with the second gluon value", "removed after about ten minutes", "one of them was printed in a session of our own", "only from a written list of single files", "Nobody is known to have read the two copies."),
                ("360 of 360 groups of integrals, and 32 of 32 pole sums agree in two programs", "34 of its 362 integrals have no other test yet"),
                ("for 461 of 462 calculations", "1,744 of 1,755 jobs", "all 42 groups of a sample", "65 are judged (18:22 UTC)"),
                ("the finite sum was formed at 16:37 UTC on 31 December", "The integrals were calculated once at this event.", "All 29 quark numbers and all 25 gluon parts are smooth curves there"),
                ("may be about three times too small, as long as it is low", "Work that only sharpened error estimates was stopped."),
                ("142 of the integrals that enter only the finite part", "None disagrees.", "91 of the 143 weakest integrals have a second value now, 52 have none yet."),
                ("38 of 38 quark groups, 23 of 23 gluon groups and 92 quark graphs", "all 137 named gluon lines and 55 of 57 named quark numbers", "29 other quark numbers stand out"),
                ("2,197 of 2,197 two-loop graphs are equal, 0 different", "Correction to the entry of 14:32", "The 20 value files"),
                ("running since about 15:00 UTC", "ten groups for the quarks without a closed loop, four for the gluons and, decided at 15:55 UTC, seven"),
                (build.LOST_TERMS, "11:39 UTC", "108 integrals compared, 71 agree", "none disagrees", "100 integrals in 67 graphs"),
                ("a second number replaces the first as the provisional one", "The 2,163 other graphs keep their values", "128 two-loop graphs still have only one set of ε values.", "32 of 32 rows in one program, 34 of 34 in the other"),
                ("443 of 443 groups at the first event, 360 of 360 numerators and 358 of 360 labels at the second", "2,193 of 2,197 equal, 0 different, 4 not compared yet (14:49 UTC)"),
                ("The effect is measured now for 333 graphs", "This page called the same question settled. That was too strong", "for 144 lines both values come from coarser settings", "For 174 of 202 quark contributions"),
                ("Correction: this page said that 138 of the 2,197", "It is 135", "it is 155", "In 67 of the 135 (at 10:29 UTC this page said 87, or 82 with the direct integrals)", "these are 100 integrals", "82 integrals in 61 graphs", "it was 84 graphs"),
                ("Quarks (13:43 UTC): 24 of 24 cancel within the limit", "up to 200,000 times our stated error", "18 of 32 sets are complete and all 18 cancel"),
                ("Two complete gluon graphs and two complete quark graphs agree with an exact formula through the finite part",))):
            self.assertTrue(shown.startswith(f'{entry["time"]}</time><span>{build.words(entry["text"])}'))
            for term in terms:
                self.assertIn(term, shown)
        first = page.split('id="log">')[1].split("<time>10:29</time>")[1].split("</li>")[0]
        for term in ("Correction: this page said that in 1,768 of 2,197 two-loop gluon graphs every integral that can matter by our rule was calculated twice", "in 643 of them with a weaker comparison, and that in 396 only small contributions were calculated once", "the right counts are 1,766, 641 and 398; the 33 graphs", "it is 1,770, 645, 403 and 24 (08:03 UTC)", "there it is 160 and 146 now, not 162 and 144",
                     "had been counted for 36 graphs, 24 of them with such integrals and 14 without a test for some, and that at least four more graphs have them", "138 of 2,197 graphs, 87 of them", "uses the same lines for the auxiliary mass as the first one", "This page did not say so.", "New weak point of the first gluon number (07:33 UTC)", "New weak point of both numbers (09:10 UTC)"):
            self.assertIn(term, first)
        second = page.split('id="log">')[1].split("<time>10:29</time>")[2].split("</li>")[0]
        for term in ("Three of seven second calculations are finished, for 30 graphs (09:15 UTC)", "17 of the 30 differ by more than the error in use, by up to 8 times", "29 agree to all the digits that are needed, 23 agree but the direct method has too few digits, none disagrees; 11 are not possible", "For 2,163 of 2,197 two-loop graphs the reduction agrees with a second program; 34 are not compared yet (08:06 UTC)", "since 07:21 UTC", "117 of 360 groups", "24 of 29 calculations", "equations of a mirrored group"):
            self.assertIn(term, second)
        # The entry on the first gluon number keeps its text; it stands in the fold now.
        first = page.split('id="log">')[1].split("<time>06:47</time>")[1].split("</li>")[0]
        for term in ("For gluons at 500 GeV, the two-loop part without a light-quark loop has its first complete number (31 December, 06:27 UTC). It is provisional and holds for one event.", "All 128 pole sums agree with the known prediction", "agree to 39 digits; that does not test the input values", "Twelve integrals were calculated again by direct integration, a different method, without knowing our values. All twelve agree, to 5.7 to 13.9 digits (31 December, 06:41 UTC). This excludes gross errors in these twelve only.", "3,077 of 3,077 have a value", "2,725 of 3,026 nonzero values", "In 1,768 of 2,197 two-loop graphs", "in 396 only small contributions", "For 2,127 of the 2,197 the reduction agrees with a second program; 70 are not compared yet", "114 of 134 arrived, 12 and 8 graphs in two calculations, both in stage 13 of 15", "06:15 in the fast case, 10:00 in the middle one and 12:00 in the slow one", "all 20 have been done since midnight", "“Still running” is now “What is left”", "this page called separate sessions of an AI model “a second person”", "That was wrong.", "since 23 December, 22:05 UTC", "no number changes"):
            self.assertIn(term, first)
        self.refuses(("log", 0, "time"), (self.now + timedelta(minutes=1)).strftime("%H:%M"))
        self.refuses(("corrected_utc",), "2026-12-31T15:12:00Z", (self.now + timedelta(minutes=1)).strftime("%Y-%m-%dT%H:%M:%SZ"))
        del self.data["corrected_utc"]
        with self.assertRaisesRegex(ValueError, "Log in the future"):
            build.render(self.data, self.perf)
        del self.data["log"][:95]
        self.assertNotIn("was changed on", build.render(self.data, self.perf))

    def test_gluon_pole_scope_and_limits_are_visible(self):
        p = self.data["no_light"]["gluon_poles"]
        page = build.render(self.page_of_last_night(), self.perf)
        news = page.split("<aside>")[1].split("</aside>")[0]
        self.assertLess(news.index("FAIL"), news.index('href="#gg-n5"'))
        self.assertIn(build.words("Gluon poles · {N5} (no closed top loop) · PASS at 500 and 693 GeV on 30 December."), news)
        card, fold = page.split('id="gg-poles">')[1].split("</article>")[0].split("<details")
        self.assertNotIn("<table", card)
        self.assertEqual(fold.count("<table"), 1)
        self.assertEqual(fold.count('<th scope="row">'), 5)
        self.assertIn("Nonzero<br>graphs", fold)
        self.assertIn("Counted<br>error", fold)
        for key in ("new", "result", "limits"):
            self.assertIn(build.words(p[key]), card)
        for key in ("powers", "scale", "precision", "weak", "repair", "second_energy", "path", "fit",
                    "test", "numbers", "repeat", "shared", "start", "transport", "again_500", "again_693",
                    "earlier", "checks", "tail",
                    "rules", "factors"):
            self.assertIn(build.words(p[key]), fold)
        for key, term in (("test", "{eps3}"), ("new", "open top line"), ("limits", "not blind"),
                          ("limits_detail", "Errors that cancel"), ("limits_detail", "No finite value adopted"),
                          ("numbers", "223 graphs"), ("numbers", "24 graphs"), ("repeat", "{8.8e-8}"),
                          ("shared", "stored two-loop coefficients"), ("shared", "two-loop integrals"),
                          ("repeat", "500 GeV only"), ("shared", "choice of values"), ("shared", "momentum routing"),
                          ("start", "second start"), ("transport", "not an independent repeat"),
                          ("transport", "starting values"), ("transport", "records"), ("transport", "starting flows"),
                          ("powers", "36/36"), ("powers", "12/12"), ("powers", "excluding {N4}"),
                          ("precision", "{3.1e-3}"), ("precision", "{4.4e-4}"), ("scale", "same rounded input"),
                          ("weak", "{eps3} tests nothing"), ("weak", "12, 12 and 10"), ("repair", "196"),
                          ("path", "close pairs of poles"), ("second_energy", "46/236"), ("second_energy", "without a second calculation")):
            self.refuses(("no_light", "gluon_poles", key), p[key].replace(term, ""))
        for i, (power, energy, graphs, gap, error) in enumerate(p["rows"]):
            self.assertIn(f'{build.TERMS[power]}</th><td>{energy}</td><td>{graphs}</td>'
                          f'<td>{build.scientific(gap)}</td><td>{build.scientific(error)}</td>', fold)
            self.refuses(("no_light", "gluon_poles", "rows", i, 2), graphs + 1)
        self.refuses(("no_light", "gluon_poles", "rows", 3, 4), "1.4e-7")

    def test_gluon_check_classes_are_not_released_tables(self):
        p = self.data["no_light"]["gluon_poles"]
        visible, fold = build.gluon_poles(p).split('id="gg-counts">')[1].split("<details")
        doc = (build.ROOT / "DATA.md").read_text()
        expected = [[700, 365, 1065], [633, 258, 891], [193, 238, 431], [102, 4, 106],
                    [60, 11, 71], [373, 89, 462], [31, 20, 51]]
        self.assertEqual([r[1:] for r in p["classes"]], expected)
        for row in expected + [[2092, 985, 3077]]:
            self.assertIn("".join(f"<td>{n:,}</td>" for n in row), visible)
            self.assertIn(" | ".join(f"{n:,}" for n in row), doc)
        for text in (visible + fold, doc):
            for term in ("N = 3", "500 GeV", "04:24 UTC", "weakest integral", "coefficients and colour factors",
                         "about 50", "equivalent lines", "auxiliary masses", "possible shared error"):
                self.assertIn(term, text)
            self.assertNotIn("1,467 of 2,092", text)
        for text in (fold, doc):
            for term in ("1,954 of 3,313", "D0742 and D0752", "set A", "set B", "91 and 1.6", "319"):
                self.assertIn(term, text)
        self.assertIn("1,954 of 3,313 released", build.coverage(self.data))
        self.refuses(("no_light", "gluon_poles", "classes", 1, 3), True, -1, 1084)
        self.refuses(("no_light", "gluon_poles", "classes"), [], p["classes"][::-1])

    def test_finite_quark_plan_and_programs(self):
        q = self.data["no_light"]
        visible, fold = finite_card(build.stored(q)).split("<details")
        f = q["finite_plan"]
        for k in ("scope", "withdrawal", "lines"):
            self.assertIn(build.words(f[k]), visible)
        for k in ("light", "table", "forecast", "heavy", "poles", "double", "done", "families", "detail", "top", "addition", "costs", "breakdown"):
            self.assertIn(build.words(f[k]), fold)
        for line in q["programs"].values():
            self.assertIn(build.words(line), fold)
        chart = build.render(self.data, self.perf).split('<figure class="chart">')[1].split("</figure>")[0]
        self.assertNotIn("253 s", chart)
        for text in (visible + fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("639 graphs", "477 without closed quark loops", "16 from 11 graphs", "658/674",
                         "48 pole tests", "156 with one closed top loop", "24 poles",
                         "153 of 156 graphs have second finite values", "6 with two closed top loops", "Two derivations",
                         "invented numbers", "four graphs vanish exactly", "71/77 charts", "without the repeat",
                         "14 of 15", "1.14 and 1.08", "doubled", "after seeing", "No finite sum",
                         "RustFlow pull request 44", "24 switched off", "242 integrals", "2.8 times",
                         "comparisons only", "108 gluon", "0.002", "71 quark", "0.025", "set A only"):
                self.assertIn(term, text)
        for group, key, term in (("finite_plan", "timing", "without the repeat"), ("finite_plan", "forecast", "48 pole tests"),
                                 ("finite_plan", "addition", "invented numbers"), ("finite_plan", "families", "after seeing"),
                                 ("programs", "public", "weak singular point"), ("programs", "fast", "comparisons only"),
                                 ("programs", "repeat", "set A only"), ("programs", "fits", "excludes integrals")):
            self.refuses(("no_light", group, key), q[group][key].replace(term, ""))


    def test_last_quark_graphs_and_seals_do_not_advance_comparisons(self):
        d = self.data["no_light"]
        card, fold = finite_card(build.stored(d)).split("<details", 1)
        self.assertIn("442 of 453", fold)
        self.assertIn(d["last_news"], fold)
        for key in ("last_check", "last_paths", "last_limit"):
            self.assertIn(build.words(d[key]), fold)
        for key, term in (("last_check", "{1.7e-33}"), ("last_check", "16 entries"),
                          ("last_limit", "D535, set B"), ("last_limit", "modulo a prime"),
                          ("stored_693", "25 more graphs"), ("stored_693", "were running then (28 December)"), ("stored_693", "Four results are sealed"), ("stored_693", "by our earlier count by up to {5e-20} of the integral"), ("stored_693", "stated errors may be too small"), ("stored_693", "At least 20 of its results"), ("stored_693", "Not all results of the second set"), ("stored_693", "The poles of the first set were not examined")):
            self.refuses(("no_light", key), d[key].replace(term, ""))
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            self.assertIn("Four results are sealed, with no comparison reported", text)
            self.assertNotIn("Three groups running", text)
            self.assertNotIn("overnight into 28 Dec", text)
            self.assertNotIn("other 390 have one calculation", text)

    def test_accuracy_checks_samples_and_uncertainty(self):
        page = build.render(self.data, self.perf)
        visible, fold = page.split('<figure class="chart">')[1].split("</figure>")[0].split("<details", 1)
        self.assertIn("40 events (10 requesting 16 digits).", visible)
        self.assertIn("Older versions can silently lose digits.", visible)
        self.assertNotIn("no goal stated", visible)
        self.assertEqual(visible.count(' measured</div>'), 13)
        self.assertNotIn('role="cell">default', visible)
        for term in ("40 events at the default 7-digit target and 10 with 16 digits requested", "95th percentile is the slowest time",
                     "We have not repeated the two calls at equal load", "170 values across both channels",
                     "within 0.39 of the stated error", "separate from the timing sample"):
            self.assertIn(term, fold)
        for text in (page, (build.ROOT / "DATA.md").read_text()):
            for term in ("Only machine load", "Both cost the same", "accuracy of every row stated",
                         "0/20 on 26 Dec", "freeze by 15:00 UTC", "Otherwise 29 Dec"):
                self.assertNotIn(term, text)
        for entry in self.data["log"]:
            if "second blind gluon" in entry["text"].lower():
                self.assertIn("first blind gluon test failed", entry["text"])

    def test_all_quark_calls_are_visible(self):
        rows = build.measurements(self.data, self.perf)
        amps = build.validate(self.data, self.now)
        panel = build.chart(rows, amps, self.data)
        closed, folded = panel.split("<details", 1)
        self.assertEqual(closed.count(build.words("Two loops · {n1}")), 4)
        for row in rows[:4]:
            values = [build.duration(row[k]) for k in ("median", "p95", "max")]
            for value in values:
                self.assertIn(f'aria-label="{value}"', closed)
            self.assertNotIn(" / ".join(values), folded)
        single = build.chart([rows[1]], amps, self.data).split("<details")[0]
        self.assertIn('aria-label="3.58 s"', single)
        self.assertNotIn("slower Fresh runs shown", single)

    def test_measured_digit_sources_and_samples(self):
        rows = self.perf["rows"]
        groups = {(10, 12): "14", (11, 13): "13", (14, 15): "11",
                  (16, 18): "12", (17, 19): "14", (6, 7): "14"}
        self.assertEqual([i for i, r in enumerate(rows) if "measured_digits" in r], [6, 7, *range(10, 20), 22])
        for pair, value in groups.items():
            for i, call in zip(pair, ("fresh process", "loaded library")):
                row = rows[i]
                self.assertEqual(row["call"], call)
                self.assertEqual(row["energies_TeV"], rows[10]["energies_TeV"])
                self.assertEqual(row["measured_digits"]["value"], value)
                self.assertIn("a80aec018ec1ef23", row["measured_digits"]["source"])
                self.assertEqual(row["measured_digits"]["points"], 40)
        original = rows[11]["measured_digits"]
        for bad in (None, {}, dict(original, points=11), dict(original, points=40.0),
                    dict(original, source=""), dict(original, value=True), dict(original, value="16 requested")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                build.render(self.data, dict(self.perf, rows=[dict(rows[11], measured_digits=bad)]))
        for i in (0, 8, 9, 20, 21):
            with self.subTest(i=i), self.assertRaises(ValueError):
                build.render(self.data, dict(self.perf, rows=[dict(rows[i], measured_digits=rows[6]["measured_digits"])]))

    def test_fast_quark_measurement_is_limited_to_eleven_points(self):
        rows = self.perf["rows"]
        page = build.render(self.data, self.perf)
        visible, details = page.split('<figure class="chart">')[1].split("</figure>")[0].split("<details", 1)
        self.assertEqual(visible.count("7 target, 10 measured"), 1)
        self.assertEqual(visible.count('role="cell">16 requested</div>'), 2)
        self.assertIn("11 of 40 events compared", visible)
        for i in (20, 22):
            row = rows[i]
            self.assertEqual(row["points"], 40)
            if i == 20:
                self.assertNotIn("measured_digits", row)
                with self.assertRaises(ValueError):
                    build.validate_performance(dict(self.perf, rows=[dict(row, measured_digits=rows[22]["measured_digits"])]),
                                               build.validate(self.data, self.now), self.as_of)
            else:
                self.assertEqual(row["measured_digits"]["points"], 11)
                self.assertIn("c3bd86239b291867", row["measured_digits"]["source"])
            self.assertNotIn("measured_digits", rows[i + 1])
            self.assertEqual(rows[i + 1]["points"], 10)
            self.assertEqual(rows[i + 1]["setting"], "digits=16")
            with self.assertRaises(ValueError):
                build.render(self.data, dict(self.perf, rows=[dict(rows[i + 1], measured_digits=rows[22]["measured_digits"])]))
        for text in (details, (build.ROOT / "DATA.md").read_text()):
            for term in ("worst of the eight printed sums", "at 11 of the 40 points", "same program",
                         "We reran the loaded library only", "10 digits at 0.550 TeV",
                         "minimum was 11 and the median 14", "other 29 points", "largest estimate over all 40",
                         "share formulas and code", "0.19 of the stated error", "0.99 of the two errors combined"):
                self.assertIn(term, text)
        self.assertIn(build.scientific("3.2e-10"), details)

    def test_digit_measurements_are_optional_and_sample_specific(self):
        perf = deepcopy(self.perf)
        for row in perf["rows"]:
            row.pop("measured_digits", None)
        chart = build.render(self.data, perf).split('<figure class="chart">')[1].split("</figure>")[0]
        self.assertNotIn("Measured minima", chart)
        self.assertNotIn("worst printed spin", chart)
        self.assertNotIn("worst of the eight", chart)
        self.assertIn('role="cell">7 target</div>', chart)
        perf["rows"][22]["measured_digits"] = self.perf["rows"][22]["measured_digits"]
        chart = build.render(self.data, perf).split('<figure class="chart">')[1].split("</figure>")[0]
        self.assertIn("Measured minima over 11 of 40 points", chart)
        self.assertIn("worst of the eight", chart)
        self.assertNotIn("worst printed spin", chart)

    def test_measurement_limits_match_guide(self):
        page = build.render(self.data, self.perf)
        details = page.split("Benchmark details</summary>")[1].split("</details>")[0]
        for text in (details, (build.ROOT / "DATA.md").read_text()):
            for term in ("worst printed spin and colour sum at the worst of the 40 points",
                         "real and imaginary part each relative to its own size", "at least 16 digits",
                         "separate 50-digit calculation", "timed program of 23 Dec", "shares formulas",
                         "ultraviolet shifts", "quark two-loop poles", "HV gluon poles", "edge of phase space",
                         "all five points checked for each of the other five calls"):
                self.assertIn(term, text)

    def test_two_energies_one_result_and_limited_scope(self):
        page = build.render(self.data, self.perf)
        self.assertEqual(page.count('id="gg-poles"'), 1)
        visible, fold = page.split('id="gg-poles">')[1].split("</article>")[0].split("<details")
        for term in ("693 GeV", "46/236", build.scientific("1.9e-9"), build.scientific("1.2e-8")):
            self.assertIn(term, fold)
        for term in ("not an independent repeat", "Errors that cancel", "No finite value adopted",
                     "allowed difference", "500 GeV only · A separate calculation"):
            self.assertIn(term, fold)
        self.assertNotIn("second sum at 693", fold)
        current, history = build.logbook(self.data, self.as_of).split("<details")
        self.assertEqual(current.count("<li>"), 1)
        self.assertIn("Second blind test: INCOMPLETE", history)
        for phrase in ("693 GeV, 12/12", "12/12 at 500 GeV", "measured digits", "audit permits internal use", "13:07"):
            self.assertIn(phrase, history)

    def test_scope_of_draw_and_current_transport_approval(self):
        card, fold = build.gluon_card(self.data["work"]["gg"], self.data["gluon_test"]).split("<details")
        self.assertIn("independent repeats", fold)
        self.assertIn("no later report", fold)
        for word in ("No approval or guarantee", "understates some box errors"):
            self.assertIn(word, card)
            self.refuses(("work", "gg", "status"), self.data["work"]["gg"]["status"].replace(word, ""))
        q = self.data["no_light"]
        for text in (build.stored(q), (build.ROOT / "DATA.md").read_text()):
            self.assertIn(q["transport_approval"], text)
            self.assertIn(q["missing_runtime"], text)
            self.assertIn(q["schedule"], text)
            self.assertNotIn("A second audit follows", text)
        self.refuses(("no_light", "schedule"), q["schedule"].replace("only one graph in the unfinished family", ""))

    def test_targets(self):
        links = Links()
        links.feed(build.render(self.data, self.perf))
        self.assertEqual(len(links.ids), len(set(links.ids)))
        self.assertEqual(links.links.count(build.ARCHIVE), 1)
        for url in links.links:
            if url.startswith("#"):
                self.assertIn(url[1:], links.ids)
            elif url.startswith(build.REPO + "/commit/"):
                self.assertEqual(url, build.REPO + "/commit/" + self.data["release"]["commit"])
            elif url not in (build.REPO, build.REPO + "#full-virtual-at-any-event",
                             build.REPO + "/blob/main/oneloop_live/README.md#a-chosen-number-of-correct-digits",
                             build.REPO + "#all-gluon-poles-in-one-call", build.ARCHIVE, build.RESULTS, "data:,"):
                self.assertIn(url, ("dashboard.css", "dashboard.js"))
                self.assertTrue((build.ROOT / url).is_file())
        for font in ("inter", "ibm-plex-mono"):
            self.assertTrue((build.ROOT / "fonts" / (font + ".woff2")).is_file())

    def refuses(self, field, *values):
        for replacement in values:
            with self.subTest(field=field, value=replacement):
                d = deepcopy(self.data)
                parent = d
                for k in field[:-1]:
                    parent = parent[k]
                parent[field[-1]] = replacement
                with self.assertRaises(ValueError):
                    build.render(d, now=self.now)

    def test_sums_and_stages(self):
        self.refuses(("work", "qqbar", "groups", 0, 1), 97)
        self.refuses(("work", "gg", "calculated"), 0, "Complete")
        self.refuses(("work", "gg", "listed"), 1)
        self.refuses(("work", "qqbar", "independent", "remaining"), -1)
        self.refuses(("no_light", "gg", "open"), -1)

    def test_dates_and_last_day(self):
        future = self.now + timedelta(days=1)
        self.refuses(("as_of",), future.strftime("%Y-%m-%dT%H:%M:%SZ"))
        self.refuses(("log", 0, "date"), (self.now + timedelta(days=1)).date().isoformat())
        self.refuses(("history", "gg"), {future.date().isoformat(): self.data["work"]["gg"]["calculated"]})
        for minutes, expected in ((1439, True), (1440, False), (-1, False)):
            when = self.as_of - timedelta(minutes=minutes)
            e = {"date": when.date().isoformat(), "time": when.strftime("%H:%M")}
            self.assertEqual(build.recent(e, self.as_of), expected)

    def test_states_and_checks(self):
        self.refuses(("amplitudes", 0, "state"), "Almost")
        self.refuses(("map", "gg", "n1"), "Almost", "Released")
        self.refuses(("amplitudes", 0, "check"), None, "", " ", "pending")
        self.refuses(("work", "qqbar", "limits"), "Proven", "Certified", "Validated", "Guaranteed")
        self.refuses(("work", "gg", "draw"), "Confirmed")
        self.refuses(("work", "gg", "status"), "Solved")
        self.refuses(("amplitudes", 0, "check"), "incomplete", "not yet", "untested", "tbd", "none", "n/a",
                     "First new-event test incomplete.", "Still pending")
        quark = next(a for a in self.data["amplitudes"] if a["id"] == "quark_nl1")
        quark["state"] = "Under test"
        with self.assertRaises(ValueError):
            build.render(self.data)

    def test_private_copy(self):
        self.refuses(("log", 0, "text"), *("/" + d + "/example" for d in ("home", "shared")),
                     "token=example", "access_token=example", "account: example", "@example",
                     "ghp_" + "x" * 28, build.getuser(), "SYMBOLICA_LICENSE=example",
                     "user=test", "username: test", "example.invalid", "https://example.invalid")
        build.screen(["Evaluates any user momenta", "Takes into account the input",
                      "performance.json", "HARD_ERROR_ERRATUM.md", "build.py", "main.rs"])

    def test_older_errors(self):
        for key in ("error", "error_max"):
            self.refuses(("older", 5, key), -1, float("nan"), float("inf"))

    def test_one_loop_release(self):
        self.refuses(("amplitudes", 1, "state"), "Under test", "Fixed points only")
        self.refuses(("amplitudes", 1, "check"), "", "pending")
        self.refuses(("amplitudes", 1, "channel"), "gg")
        self.refuses(("amplitudes", 1, "repair"), "old instructions")
        for source in (None, self.perf):
            page = build.render(self.data, source)
            row = page.split(">One loop<small>")[1].split("</tbody>")[0]
            for phrase in ("Released", "16 helicities", "coplanar", "exact thresholds", "precision checks",
                           "Checks every call", "MadLoop · 15 " + build.Q, "12 gg events",
                           "0.49–1.2 TeV", build.scientific(f"{11e-13:.1e}"), "helicity sum"):
                self.assertIn(phrase, row)
            self.assertIn("one loop through ε⁰", results(page))
            self.assertIn("pp_tth.full_virtual(", page)
            self.assertNotIn("FullVirtualCalculator", page)
            self.assertNotIn(">n/a<", row)
        self.assertIn("Independent audit of one loop", page)
        self.assertIn("40 random points per channel", page)
        self.assertIn("No refusals", page)
        self.assertIn("stored boundary tables", page)
        self.assertIn(build.scientific("1.7e-15"), page)

    def test_open_call_and_limits(self):
        page = build.render(self.data, self.perf)
        before, call = page.split('<div id="call" class="calls">')
        self.assertIn('href="#call"', before)
        # The call sits in the fold "What works today" and in no other.
        # That fold stands in the closed record.
        self.assertEqual(before.count("<details"), before.count("</details>") + 2)
        self.assertIn('id="works"', before.rsplit('<details class="older">', 1)[1])
        limits = before.split('class="limits"')[1].split("</p>")[0]
        for phrase in ("Default 15–16 digits", "Momentum rounding", build.scientific("1.7e-15")):
            self.assertIn(phrase, limits)
        poles, snippet = [block.split("</code>")[0] for block in call.split("<pre><code>")[1:]]
        compile(snippet, "example", "exec")
        compile(poles, "poles", "exec")
        for phrase in ('"gg", momenta', '"173.3", 125, "30625"', "last_epsilon_power=2", 'digits=30)["digits"]'):
            self.assertIn(phrase, snippet)
        self.assertEqual("".join(poles.split()),
                         'importpp_tthpoles=pp_tth.full_gluon_poles(momenta,"173.3",125,"30625",digits=30)["digits"]')
        for phrase in ('"qqbar"</code> put the quark first', "Five four-vectors in GeV",
                       "Gluon poles include their own one-loop input", "1/(16π²)", "unit vertex couplings",
                       "no initial-state average", "One refusal stops either batch.",
                       "#full-virtual-at-any-event", "#all-gluon-poles-in-one-call", "tree_poles_only=True",
                       "in GeV as decimal strings", "reached_digits", "CLI exit 4"):
            self.assertIn(phrase, call)
        self.assertEqual(call.count("One refusal"), 1)

    def test_timing_precision_and_batches(self):
        self.assertEqual([build.fmt(n) for n in (1.6, 2.5, 5, 125)], ["1.60", "2.50", "5.00", "125"])
        page = build.render(self.data, self.perf)
        self.assertIn("24 Dec 2026, 01:13 UTC (includes earlier measurements from 23 Dec)", page)
        self.assertNotIn("includes earlier measurements", build.render(self.data, self.measurements()))

    def test_legacy_setting_names_cannot_swap_pole_timings(self):
        rows = [r for r in self.perf["rows"] if r["id"] == "two_loop_poles" and r["channel"] == "gg"]
        self.assertEqual(len(rows), 4)
        for row in rows:
            with self.subTest(setting=row["setting"], call=row["call"]):
                scope = build.gluon_scope(row)
                self.assertEqual(scope, "4 HV" if row["setting"] == "normal" else "2 poles")
                for note in ("Two calls to compute the four poles.", None, "",
                             "Option tree_poles_only:" if scope == "4 HV" else "One call, all four poles"):
                    with self.assertRaises(ValueError):
                        build.render(self.data, dict(self.perf, rows=[dict(row, note=note)]))

    def test_pole_median_stays_in_chart(self):
        page = build.render(self.data, self.perf)
        intro = page.split("</header>")[0] + results(page)
        self.assertIn("all four ’t Hooft–Veltman (HV) two-loop poles by default", intro)
        self.assertNotIn("median", intro)
        self.assertNotIn("{pole_time}", page)
        self.assertIn("One-core CPU time", page)
        self.assertIn("From momenta to result. Fresh includes startup.", page)
        self.assertIn("Loaded excludes one-time setup.", page.rsplit("Benchmark details", 1)[1])
        self.assertIn("2.55", page.split("<figure")[1].split("</figure>")[0])

    def test_timing_selection_and_statistics(self):
        page = build.render(self.data, self.perf)
        chart = page.split("<figure")[1].split("</figure>")[0]
        records = build.measurements(self.data, self.perf)
        self.assertEqual(len(records), 20)
        self.assertEqual(chart.count('class="reading '), 20)
        self.assertEqual(page.split('class="wall"')[1].split("</table>")[0].count('<th scope="row">'), 20)
        self.assertEqual(build.measurements(self.data, dict(self.perf, rows=self.perf["rows"][::-1])), records)
        expected = [
            ("one_loop", "qqbar", "Fresh", 0.363067, 0.426886, 0.474142),
            ("one_loop", "qqbar", "Loaded", 0.355817, 0.414156, 0.475532),
            ("one_loop", "gg", "Fresh", 1.6137, 1.79016, 1.84046),
            ("one_loop", "gg", "Loaded", 1.59548, 1.76027, 1.86283),
            ("two_loop_poles", "gg", "Fresh", 2.55103, 3.25241, 3.60184),
            ("two_loop_poles", "gg", "Loaded", 2.83261, 3.44541, 3.4894),
        ]
        picked = [r for r in records if r["id"] == "one_loop" or r.get("scope") == "4 HV"]
        for r, values in zip(picked, expected, strict=True):
            self.assertEqual(tuple(r[k] for k in ("id", "channel", "call", "median", "p95", "max")), values)
            self.assertEqual(r["source"]["setting"], "default" if r["id"] == "one_loop" else "normal")
            self.assertEqual(r["source"]["refused"], 0)
            for value in values[3:]:
                self.assertIn(build.duration(value), chart)
        for r in records:
            self.assertEqual(r["source"]["points"], 10 if r["call"].endswith("16 digits") else 40)
        self.assertNotIn("Standalone program", page)
        self.assertNotIn("Repetition at ten points", page)
        for row in self.perf["rows"]:
            if row["id"] == "two_loop_poles" and row["channel"] == "gg":
                self.assertNotIn(row["note"], page)
        short = [r for r in records if r.get("scope") == "2 poles"]
        self.assertEqual([(r["call"], r["median"], r["p95"], r["max"]) for r in short],
                         [("Fresh", 0.0100235, 0.0108682, 0.011077),
                          ("Loaded", 0.000440767, 0.000464511, 0.000483147)])
        for row in short:
            self.assertIn(build.duration(row["median"]), chart)
            self.assertIsNone(row["error"])
        self.assertIn("four HV gluon poles", chart)
        self.assertIn("AMD EPYC 9754", page)
        self.assertIn("0.501–5.39 TeV", page)
        self.assertIn("7.71 MB", page)
        self.assertIn("14.8 MB", page)

    def test_chart_units_and_pairing(self):
        rows = build.measurements(self.data, self.perf)
        amps = build.validate(self.data, self.now)
        chart = build.chart(rows, amps, self.data)
        self.assertIn('data-units="row"', chart)
        readings = chart.split('<div class="reading ')[1:]
        for i, (markup, row) in enumerate(zip(readings, rows, strict=True)):
            for key in ("median", "p95", "max"):
                self.assertIn('aria-label="' + build.duration(row[key]) + '"', markup)
            self.assertIn('class="unit" role="cell">' + build.duration(row["median"]).split()[-1], markup)
            for kind in ("series", "channel"):
                if row["call"].startswith("Loaded"):
                    self.assertIn(f'aria-labelledby="{kind}-{i-1}"', markup)
                    self.assertIn(f'id="{kind}-{i-1}"', readings[i-1])
                else:
                    self.assertIn(f'id="{kind}-{i}"', markup)
        mixed = build.chart([dict(rows[0], median=0.5, max=200)], amps, self.data)
        self.assertIn('data-units="cell"', mixed)
        self.assertIn(build.duration(200), mixed)
        self.assertIn(build.duration(0.5), mixed)

    def test_pole_scope_and_harder_sample(self):
        html = build.render(self.data, self.perf)
        chart = html.split("<figure")[1].split("</figure>")[0]
        poles = html.split(">Two-loop poles<small>")[1].split("</tbody>")[0]
        for key in ("eps4", "eps3"):
            self.assertIn(build.TERMS[key], html)
        self.assertLess(chart.index("Two-loop poles · all 4"), chart.index("Two-loop poles · 2 of 4"))
        self.assertIn('CDR still lacks <span class="pole">1/ε</span> at new events.', poles)
        self.assertIn(build.Q + " · Internal second program", poles)
        for phrase in ("’t Hooft–Veltman", "10 events from 1.01 to 15 T", "0.39 of the stated error",
                       build.error(2.06348e-14), build.error(3.68338e-14), "17.0 MB", "29.9 MB"):
            self.assertIn(phrase, poles)
        for phrase in ("40 of 40 new points", "Numerical error for 1/ε only", "1,000 ordinary events"):
            self.assertIn(phrase, html)
        for obsolete in ("last_epsilon_power=1", "A single call is in work", "Two calls"):
            self.assertNotIn(obsolete, html)
        self.assertIn("tree_poles_only=True", html)
        self.assertNotIn("tree_poles_only", chart)
        for phrase in ("25–51 CPU s", "near −z", "tops or antitops",
                       "Helicity sums can partly hide the loss", "24 Dec", "Fresh", "Loaded"):
            self.assertIn(phrase, chart)
        self.assertIn("all four ’t Hooft–Veltman (HV) two-loop poles by default", html)
        self.assertIn('id="series-14"><span>Two-loop poles · ' + build.TERMS["n1"], chart)
        warning = chart.split("<strong>Precision fix</strong>")[1].split("</p>")[0]
        self.assertIn(build.words("Born and poles, {n2} and two-loop poles"), warning)
        self.assertIn("silently lost digits", warning)
        self.assertIn(build.words("At |{pz}| = 200 GeV, Born helicity errors were {4e-7} at {pt} = 1 MeV "
                                  "and 1% at 0.01 MeV."), chart.rsplit("Benchmark details", 1)[1])
        self.refuses(("fix",), "")
        self.refuses(("beam_error",), "")
        self.refuses(("amplitudes", 4, "state"), "Under test")
        self.assertEqual(chart.count("Two-loop poles · all 4"), 2)
        self.assertEqual(chart.count("Two-loop poles · 2 of 4"), 2)
        self.assertNotIn("1/e", html)
        perf = self.measurements()
        perf["rows"][0].update(id="two_loop_poles", channel="gg", setting="fine")
        with self.assertRaises(ValueError):
            build.render(self.data, perf)
        limits = html.split('class="limits"')[1].split("</p>")[0]
        for phrase in ("8 extreme events refused out of 120", "173 CPU s", "fine setting 322 s"):
            self.assertIn(phrase, limits)
        self.assertIn("95% of 112 results under 37 CPU s", html)
        self.assertNotIn("3.40 s", chart)

    def test_grouped_setup(self):
        perf = self.measurements()
        row = perf["rows"][0]
        row.update(setup_cpu_s=0.012, setup_what="Loading of the Python module.")
        perf["rows"].append(dict(row, channel="gg", setup_cpu_s=0.002))
        page = build.render(self.data, perf)
        chart = page.split("</figure>")[0]
        self.assertEqual(chart.count("One-time setup"), 1)
        self.assertEqual(chart.count("Python import"), 1)
        self.assertIn("2.00 ms–12.0 ms", chart)
        self.assertNotIn("Library", chart)
        self.assertIn("Setup 12.0 ms CPU", page)
        self.assertIn("Setup 2.00 ms CPU", page)
        self.assertNotIn("Fresh", build.call_scope([dict(call="Loaded")]))

    def test_timestamp_and_separate_samples(self):
        page = build.render(self.data, self.perf)
        label = self.as_of.strftime("%d %b %Y · %H:%M UTC")
        self.assertIn(f'Text of <time datetime="{self.data["as_of"]}">{label}</time>', page)
        updated = build.updated(build.read_progress(), build.read_left())
        self.assertIn(f'Updated <time datetime="{updated}">', page.split('id="record"')[1])
        self.assertIn(f'Updated <time id="as-of" datetime="{self.perf["today"]["updated_utc"]}">', page.split('id="record"')[0])
        self.assertIn("40 events at the default 7-digit target and 10 with 16 digits requested", page)
        self.assertIn("The largest estimate over all 40", page)
        self.assertNotIn("Quark test events", page)
        self.assertIn("Stated errors are relative estimates (median and maximum), not bounds.", page)
        for duplicate in ("Median times per calculation", "MB shows peak RAM", "“Both” in one call.", "No preparation."):
            self.assertNotIn(duplicate, page)
        self.assertIn("Earlier stress test without reference", page)

    def test_quark_package_measurements(self):
        rows = [r for r in build.measurements(self.data, self.perf) if r["id"] == "quark_nl1"]
        actual = [(r["call"], r["median"], r["p95"], r["max"], r["ram"]) for r in rows]
        self.assertEqual(actual, [("Fresh", 5.75, 6.66, 16.6, 21.1), ("Loaded", 3.58, 3.95, 9.46, 63.1),
                                  ("Fresh · 16 digits", 109, 134, 134, 36),
                                  ("Loaded · 16 digits", 65.7, 74, 74, 72.8)])
        page = build.render(self.data, self.perf)
        chart = page.split("<figure")[1].split("</figure>")[0]
        self.assertEqual("package under audit" in chart, not self.data["quark_released"])
        self.assertNotIn("internal use only", chart)
        note = chart.rsplit("Benchmark details", 1)[1].split("</details>")[0]
        self.assertIn("We attribute the time gap to machine load.", note)
        self.assertIn("Startup and loading took less than 0.1 s.", note)
        self.assertIn("Fresh and Loaded give the same result at the same accuracy for a given setting.", note)
        self.assertIn("Loaded excludes 0.014 s to load the library once.", chart)
        self.assertGreater(chart.index(note), chart.index('class="plot"'))
        for r in rows:
            self.assertEqual(r["source"]["refused"], 0)
            for field in ("median", "p95", "max"):
                self.assertIn(f'aria-label="{build.duration(r[field])}"', chart)
        for text in ("24 Dec 2026, 11:43 UTC", "40 random events at 0.550–5.49 TeV",
                     "Loaded RAM includes Python. Earlier stress test without reference · 95% of 112 results under 37 CPU s."):
            self.assertIn(text, page)

    def test_package_sample_consistency(self):
        for key, value in (("points", 11), ("setting", "fine"), ("energies_TeV", [0.1]*10)):
            perf = deepcopy(self.perf)
            r = next(r for r in perf["rows"] if r["setting"] == "digits=16")
            r[key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                build.render(self.data, perf)
        perf = self.measurements()
        perf["rows"][0]["setting"] = "digits=16"
        with self.assertRaises(ValueError):
            build.render(self.data, perf)
        self.perf["quark_sample"]["measured_utc"] = (self.now + timedelta(days=1)).strftime("%Y-%m-%dT%H:%M:%SZ")
        with self.assertRaises(ValueError):
            build.render(self.data, self.perf, now=self.now)

    def test_digits_by_program(self):
        works, underway = build.render(self.data, self.perf).split('<section id="underway">')
        calls = works.split('id="call"')[1]
        self.assertIn("1–130 digits on request " + build.badge("Released"), calls)
        rows = calls.split('class="requests"')[1].split("</table>")[0].replace("<wbr>", "")
        self.assertIn('16 digits</th><th scope="col">30 digits', rows)
        expected = [("full_virtual", "1.0–2.3", "3.9–8.3"),
                    ("full_virtual", "5.1–6.9", "14–22"),
                    ("one_loop_squared", build.MISSING, build.MISSING),
                    ("light_squared_double_virtual", build.MISSING, build.MISSING),
                    ("full_gluon_poles", "4.7", "15.7"),
                    ("two_loop_light_poles", "1.2", "4.3"),
                    ("born_and_poles", "1.3", "4.2")]
        self.assertEqual(rows.count('scope="row"'), len(expected))
        for name, low, high in expected:
            self.assertIn(f'<code>{name}</code></th><td>{low}</td><td>{high}</td>', rows)
        self.assertIn(build.words(self.data["digits"]["missing"]), calls.split("Precision benchmarks")[0])
        for text in ("timed through ε¹", "one event per channel", "reaches ε² on request", "finite part (HV)",
                     "72 and 170 MB", "36 and 80 MB", "147 and 50 tests", "126 of 130",
                     "numerical convergence for the printed event", "without <code>digits</code>"):
            self.assertIn(text, calls)
        self.assertIn("four HV two-loop poles", rows)
        self.assertIn(build.words("{qq} · two-loop {n1} poles"), rows)
        self.assertIn("Born and one-loop poles", rows)
        for text in ("Two-loop precision", "Release in progress", "1–130 digits. Audit"):
            self.assertNotIn(text, underway)

    def test_digit_checks_and_ranges(self):
        for key in ("sample", "missing", "state", "notes"):
            self.refuses(("digits", key), "", None)
        self.refuses(("digits", "state"), "In audit")
        self.refuses(("digits", "rows", 4, 2), None, -1, float("inf"), True, "4.7", [])
        self.refuses(("digits", "rows", 0, 3), [8, 4], [1], [0, 1], [False, 2])
        self.refuses(("digits", "rows", 6, 0), "other")
        self.refuses(("digits", "rows", 2, 2), 2)
        self.refuses(("digits", "rows"), [])

    def test_public_snapshot(self):
        data = self.data
        self.assertTrue(data["quark_released"])
        self.assertEqual(data["work"]["qqbar"]["verdict"], "Released, reviewed")
        self.assertEqual(data["map"]["qqbar"]["n1"], "Released")
        self.assertIn(data["release"]["commit"], data["work"]["qqbar"]["next"])
        page = build.render(data, self.perf)
        for source in ((build.ROOT / "status.json").read_text(), page):
            self.assertNotRegex(source.lower(), r"\bunder test\b")
        for text in ("In audit", "not drawn yet", "24 Dec evening", "overnight into 26 Dec", "starting calculations",
                     "Package under audit", "No complete finite", "accepted with conditions", "both calculations running",
                     "No result before 26 Dec", "reserved for the gluon", "14:06 UTC", "21:00 UTC", "independent test"):
            for source in ((build.ROOT / "status.json").read_text(), page):
                self.assertNotIn(text.lower(), source.lower())

    def test_switch_combinations(self):
        for released in (True, False):
            for third in (None, self.data["no_light"]["third_event"]):
                with self.subTest(released=released, third=third):
                    data = snapshot(self.data, released)
                    data["no_light"]["third_event"] = third
                    original = deepcopy(data)
                    page = build.render(data, self.perf)
                    self.assertEqual(page, build.render(data, self.perf))
                    self.assertEqual(data, original)
                    works, research = page.split('<section id="underway">')
                    chart = works.split("<figure")[1].split("</figure>")[0]
                    self.assertEqual(chart.count('class="reading released'), 20 if released else 16)
                    self.assertEqual(chart.count('class="reading testing'), 0 if released else 4)
                    self.assertEqual("Under test" in chart, not released)
                    self.assertEqual('id="qqbar"' in works, released)
                    self.assertEqual('id="qqbar"' in research, not released)
                    self.assertEqual(build.badge("In audit") in research, not released)
                    for item in ("two_loop_light_finite", "Released, reviewed", "/commit/c8dab662a56e",
                                 "finite remainder released, reviewed", "Only 50/64 checked at 600 GeV"):
                        self.assertEqual(item in page, released, item)
                    for stale in ("Package under audit.", "No complete finite", "if the audit succeeds"):
                        self.assertEqual(stale in page, not released)
                    top = research.split('id="top-loop">')[1].split("</article>")[0]
                    self.assertEqual("Third event in calculation" in top, third is None)
                    self.assertIn("5/6" if third is None else "8/9", top)
                    self.assertEqual(top.count('scope="row"'), 6 if third is None else 9)
                    self.assertEqual(top.count('class="differs"'), 1)
                    self.assertIn("FAIL · 24 Dec", research)

    def test_switch_guardrails(self):
        self.refuses(("quark_released",), 1, None, "yes")
        self.refuses(("release", "time"), "25:01", "1:20", "23:60")
        self.refuses(("release", "commit"), "", "name", "ABCDEF12", "a" * 13)
        pos = next(i for i, a in enumerate(self.data["amplitudes"]) if a["id"] == "quark_nl1")
        self.refuses(("amplitudes", pos, "check"), "Incomplete", "", None)
        self.refuses(("map", "qqbar", "n1"), "In audit")
        self.refuses(("work", "qqbar", "verdict"), "In audit")
        self.refuses(("as_of",), "2026-12-24T21:00:59Z")
        self.refuses(("gluon_test", "time"), "17:25", "20:42:00", "23:59")
        self.refuses(("gluon_test", "follow_up"), "20:42", "20:41", "21:10:00")
        self.refuses(("gluon_test", "comparison_time"), "21:01", "20:41", "23:59", None)
        self.refuses(("gluon_test", "verdict"), "", "Pending")
        self.refuses(("gluon_test", "cause_time"), "21:25", "22:09", None)
        self.refuses(("release", "beam"), "", None)
        self.refuses(("release", "separate"), "")
        self.refuses(("release", "convention"), None, "")
        self.refuses(("release", "checks"), [], ["Good"] * 3)
        for i in range(3):
            self.refuses(("release", "checks", i), "", "Unknown")
        self.refuses(("gluon_test",), True, {}, None, {"running": "12:40"})
        data = dict(self.data, quark_released=True, release=dict(self.data["release"], time=None, commit=None))
        release = build.render(data).split('id="qqbar">')[1].split("</article>")[0]
        self.assertNotIn("/commit/", release)
        self.assertNotIn("UTC", release.split("</h3>")[0])
        self.assertIn("09:39 UTC, 42ea38a9047d", release)

    def test_released_quark_call_and_limits(self):
        page = build.render(dict(self.data, quark_released=True), self.perf)
        visible, detail = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for item in ("two_loop_light_finite", build.TERMS["mixed"], "five momenta or exact invariants",
                     "Becher–Neubert", build.scientific("1e-7"), "Request 1–64 digits",
                     "Only 50/64 checked at 600 GeV", "without a value", "173.3 GeV",
                     "125 GeV", "phase-space edge", "No standalone cross section",
                     "At the highest energy, 8 one-loop values", "12 more near-beam events are unfinished",
                     "first test was incomplete", "stricter second test failed"):
            self.assertIn(item, visible)
        self.assertNotIn("At peak energy", visible)
        for item in ("final test included a near-beam antitop", "interference", "one-loop square linear in", "Summed over spins and colours",
                     "without the initial-state average", "quark-nl1 define", "individual graphs", "subtractions", "other masses and scales", "higher energies"):
            self.assertIn(item, detail)
        for gap in ("2e-10", "6e-12"):
            self.assertIn(build.scientific(gap), detail)
        self.assertIn("Review found no program error. Formulas were not rederived.", detail)
        self.assertIn("Graphs and final test differ from the gluon test. Some numerical libraries are shared.", detail)
        self.assertIn("froze the programs and rules before drawing the events", detail)
        sample = detail.split("<pre><code>")[1].split("</code></pre>")[0]
        compile(sample, "release-example", "exec")
        self.assertIn("pp_tth.two_loop_light_finite(", sample)
        self.assertIn("173.3**2, digits=16)", sample)
        tests = visible.split('class="checks">')[1].split("</div>")[0]
        self.assertEqual(tests.count("<p>"), 3)
        self.assertNotIn("<strong", tests)
        for line in self.data["release"]["checks"]:
            self.assertIn("<p>" + build.words(line, build.quark_counts(self.data["work"]["qqbar"])) + "</p>", tests)
        for item in ("40 random events", "1.05–12 T", "5 min at 30", "12–14 min at 40", "88 min at 64"):
            self.assertIn(item, detail)

    def test_gluon_failure_and_limits(self):
        test, gg = self.data["gluon_test"], self.data["work"]["gg"]
        card = build.gluon_card(gg, test)
        public, detail = card.split("<details")
        self.assertLess(public.index("FAIL"), public.index("Second blind test"))
        for phrase in ("24 Dec · 1/8 events failed, 1 untested", "No gluon result or public call.", "Second blind test: INCOMPLETE.",
                       "Not approved", "No compared number failed.", "No approval or guarantee."):
            self.assertIn(phrase, public)
        self.assertIn("1 of 8 events failed", detail)
        self.assertIn("1 event untested", detail)
        for phrase in ("eight public events", "none blind", "refused 638 GeV",
                       "Timing condition met on 26 cores"):
            self.assertIn(phrase, detail)
        for phrase in ("24 Dec at 20:42 UTC", "16-digit step", "second program", "amplified rounding errors",
                       "5 numbers of 4 graphs", build.TERMS["eps1"], "finite part", "limit 3 summed stated errors",
                       "2 other graphs", "refused 6 graphs", "6 met all limits", "5 met the tighter goal",
                       "Higher precision decides each graph", "One rotation about the beam",
                       "blind third calculation", "4 of 407 graphs at one event", "25 more graphs",
                       "trial at a known event", "18 light-quark boxes", "52 of 94 vertex graphs",
                       "highest energy", build.scientific("2e-6"), "factor of 1.6", "1.9 TeV",
                       "3.5 times the threshold", "1.65 TeV", "also after the repair",
                       "12 of 5,746 points", "The examined value was right.",
                       "405 graphs", build.scientific("2e-5"), "Six boxes · second-program errors tripled",
                       build.scientific("2e-7") + " of graph size", "These estimates are not bounds.",
                       "Any later claim would name what was left out."):
            self.assertIn(phrase, detail)
        for stale in ("2.6°", "most near-beam events", "about half", "milder", "estimate from trial draws",
                      "will exclude the first program", "harder than the one"):
            self.assertNotIn(stale, card.lower())
        self.assertNotIn("may need to refuse", card)
        self.assertIn("Blind test, trials and limits", detail.split("</summary>")[0])
        for phrase in ("22:08 UTC", "inverse Gram matrix twice", build.scientific("1e-6"),
                       build.scientific("2e-5"), "All settings shared", "56 graphs", "only one of eight",
                       "D0995, D1021, D1023 and D1024", "more digits", "finest setting", build.scientific("2e-11"),
                       "only four graphs at one event", "does not test the full fix",
                       build.words("missed 4/37 graphs wrong by more than {1e-7} of graph size"),
                       "ten new events", "drawn sample",
                       "Two readers independently", "one event per region", "freezing both programs"):
            self.assertIn(phrase, detail)
        for phrase in ("four refusals by the first program, two allowed", "relaxed before the draw", "128 bubble graphs",
                       "94 other graphs", "closed formulas", "33 products and six pentagons",
                       "same AI model wrote both programs", "No outside two-loop value",
                       "19:05 UTC", "before any comparison", "new factor", "stated errors at the failed event",
                       "four graphs were not in these runs",
                       "MadLoop", "all eight events (80 numbers)", "nothing about two loops",
                       "outside agent sealed all 20 numbers before comparison", "first-program tools",
                       "five failures and one more below the floor", "All agree with the first"):
            self.assertIn(phrase, detail)
        for phrase in (build.scientific("1e-6"), "set before the draw", "13 numbers at the failed event",
                       "six at three other events", "three times", "We missed the required check", "known integrals",
                       "final second program", "21:01 UTC", "met numerical limits",
                       "late check", "Two parts", "12 graphs", "cannot be checked this way",
                       "FAIL stands.", "below the floor",
                       "understates errors beyond the four graphs"):
            self.assertIn(phrase, detail)
        self.assertNotIn(build.scientific("1.4e-5"), card)
        self.assertNotIn("MadLoop", public)
        for obsolete in ("locating the fault", "No detailed plan", "We name the graphs", "only a rounding error",
                         build.scientific("2.4e-5"), "3.1–8.7"):
            self.assertNotIn(obsolete, card)
        for key in ("limits", "shared", "procedure", "floor", "late_check", "outside", "discrepancy",
                    "finding", "method", "next", "future", "news", "record", "cause", "cause_record",
                    "precision", "mechanism", "repeat", "status", "second_status", "control", "first_limits", "plan", "run", "third",
                    "public_check", "rehearsal", "public_trials", "repeat_trials", "refusal", "audit",
                    "audit_limits", "error_check", "third_check",
                    "clearance", "authors", "common", "library", "formulas", "prior", "trial_limits",
                    "safety", "high", "range", "scope", "tolerance", "judges", "records",
                    "third_inputs", "triangles", "record_tests", "reader", "event", "timing", "comparison", "gate", "box_errors", "tables", "fault", "further_rules", "repairs", "replacements", "pair_rule",
                    "pair_cut", "repeat_checks", "repeat_scope", "public_818", "cross_check"):
            self.refuses(("work", "gg", key), "", None)
        self.refuses(("work", "gg", "precision"), gg["precision"].replace("D0995", "D0996"))
        for key in ("events", "met", "tighter", "untested", "refused", "failed", "different", "numbers", "imprecise"):
            self.refuses(("gluon_test", key), True, 0)
        for name in ("groups", "candidate", "draw", "agree"):
            self.refuses(("work", "gg", name), "obsolete")
        self.refuses(("history", "agreement"), {"2026-12-24": 407})
        self.assertNotIn("agree", build.history(self.data))

    def test_removed_repetitions_and_totals(self):
        page = build.render(self.data, self.perf)
        for text in ("Quark package timed on a busy server", "Busy server · 4–7 CPU s",
                     "64 digits in 88 CPU min", "Poles cannot test the finite part.",
                     "Earlier checks without light loops", "451 of 639 graphs released",
                     "before noon", "since noon"):
            self.assertNotIn(text, page)
            self.assertNotIn(text, (build.ROOT / "status.json").read_text())
        # The frozen verdict alone names the 116 graphs in the third table.
        self.assertEqual(page.count("116 graphs"), 1)
        self.assertIn("116 graphs also with older programs", page.split('class="blind-verdict">')[1].split("</section>")[0])
        self.assertEqual(page.count("Poles miss finite errors and missing graphs"), 1)
        self.assertEqual(page.count("We attribute the time gap to machine load."), 1)
        self.assertIn("Two assemblies of the same 214 values", page)
        self.assertEqual(self.data["no_light"]["all_colours"]["total"], 126)

    def test_release_scope_and_published_comparison(self):
        page = build.render(snapshot(self.data, released=False), self.perf)
        self.assertIn(build.words("No complete finite {n1} or {n0} term is released."),
                      results(page))
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for phrase in ("Separate check at another Higgs mass", "14 of 15 published values",
                       "3 summed errors", "One differs by 3.6; this test stays FAILED, but a blind calculation of 1 January agrees with ours. Two more lie beyond three quoted errors, one with a closed top loop (cause unknown) and one with two light-quark loops; they stand in “Checks against published numbers”."):
            self.assertIn(phrase, folded)
            self.assertNotIn(phrase, visible)
        for phrase in ("arXiv:2402.03301", "0.3%", "one colour component"):
            self.assertIn(phrase, folded)

    def test_quark_verdict_and_independent_counts(self):
        self.data = snapshot(self.data, released=False)
        page = build.render(self.data, self.perf)
        works, research = page.split('<section id="works">')[1].split('<section id="underway">')
        result = "<strong>All 1,696 values agree within " + build.scientific("1e-6") + ". The earlier, stricter test failed and remains unexplained.</strong>"
        self.assertIn(result + " 8 new events. Package under audit.", works)
        self.assertIn(build.badge("In audit"), build.coverage(self.data))
        self.assertEqual(build.MAP["In audit"], build.STATES["Under test"])
        visible, folded = research.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        self.assertIn(result + " 8 new events", visible)
        for phrase in ("87 graphs in 8 groups", "full finite remainder", "No refusals",
                       "Shared graph list", "finite-part definition and subtractions", "173.3 GeV", "Higgs mass 125 GeV",
                       build.scientific("2e-10"), build.scientific("6e-12"), "group’s largest coefficient",
                       "remainder’s largest term", "One call, 1–64 digits",
                       "No blocking fault reported at 15:08 UTC.", "Release planned for 24 Dec evening if the audit succeeds"):
            self.assertIn(phrase, visible)
        for phrase in ("476, 619, 639, 714, 978, 1254, 3079, 3320 GeV",
                       "“Independent” · one program, 5 groups", "37 of 85 nonzero graphs",
                       "Separate programs cover 3 groups", "48 nonzero and 2 zeros",
                       "Rules and programs fixed before the random draw",
                       "All 28 package outputs matched the program used in the final test.", "Highest energy", "Default and 16 requested digits",
                       "raw outputs with separate code", "Second test did not pass", "Round 1 failed",
                       "Round 2 incomplete", "8 one-loop values", build.scientific("7e-13"), "4.7 to 16 times", "Integer format",
                       "173 exact printed matches", "3 of 9 judged", "6 lacked precise references"):
            self.assertIn(phrase, folded)
        self.refuses(("map", "qqbar", "n1"), "Released", "Final test running")
        self.refuses(("work", "qqbar", "verdict"), "Released", "Final test running")
        self.refuses(("work", "qqbar", "independent", "by_group", 1), 10, 12)
        self.refuses(("work", "qqbar", "independent", "by_group"), [1, 10, 0, 8, 8, 4, 6, 0])
        self.refuses(("history", "independent", "2026-12-24"), 25)
        self.refuses(("log", 0, "text"), "Test passed after correction", "Gluon sums passed")

    def test_quark_sample_and_limits(self):
        q = ("work", "qqbar")
        for key in ("limits", "scope", "next", "comparison", "final_test", "differences", "coverage"):
            self.refuses(q + (key,), "", None)
        for key in ("agreed", "compared", "refused"):
            self.refuses(q + ("sample", key), False, 1, -1)
        self.refuses(q + ("sample", "energies"), [476] * 8, [], "476")
        self.refuses(q + ("sample", "energies", 2), 619, 7120, False)
        self.refuses(q + ("second",), {})
        self.refuses(q + ("second", "rounds"), "Incomplete")
        self.data["log"][0].update(comparison=True, highlight="Example")
        self.refuses(("log", 0, "limits"), "", None)
        self.data["work"]["qqbar"]["sample"].update(agreed=1, compared=1)
        with self.assertRaises(ValueError):
            build.validate(self.data, self.now)

    def test_second_quark_test_needs_failure_and_context(self):
        for key in ("failure", "limits", "cause", "incomplete", "coverage", "notes"):
            self.refuses(("work", "qqbar", "second", key), "", None)

    def test_release_and_deadlines(self):
        page = build.render(self.data, self.perf)
        self.assertNotIn("may take until about", page)
        self.assertNotIn("A full rehearsal is running at a public event of 818 GeV", page)
        opening = "The first three rows were opened together on 28 Dec at 20:30 UTC."
        self.assertEqual(page.count(opening), 1)
        # The hours in the block on what is left may be among the old hours below.
        without_opening = page.replace(opening, "")
        for block in (build.left_block(build.read_left()), build.left_details(build.read_progress(), build.read_left())):
            self.assertEqual(page.count(block), 1)
            without_opening = without_opening.replace(block, "")
        for phrase in ("before release.", "12:30–14:00", "15:00–17:00", "20:00 UTC", "20:15 UTC", "20:30 UTC", "20:45 UTC",
                       "21:15 UTC", "under heavy load", "still refuses 1", "59 of 63",
                       "138 s CPU", "500 GeV Missing", "graph values below 1 TeV", "independent one is due"):
            self.assertNotIn(phrase, without_opening)
        missed_fault = "Both checks also passed faults that preserve the total,"
        self.assertEqual(page.count(missed_fault), 1)
        page_without_fault = page.replace(missed_fault, "").replace("The allowances are not proven bounds.", "")
        # The sentence on the direct program stands in the log only. One weak point of the gluon number uses such a word once.
        self.assertEqual(page_without_fault.count(build.LOST_TERMS), 1)
        page_without_fault = page_without_fault.replace(build.LOST_TERMS, "")
        # The checks of the finite sum of the quarks at the second event: in the log only.
        self.assertEqual(page_without_fault.count(build.words(build.NEWS_PASS)), 1)
        page_without_fault = page_without_fault.replace(build.words(build.NEWS_PASS), "")
        for sentence in (build.OPEN_STARTS,):
            self.assertEqual(page_without_fault.count(sentence), 1)
            page_without_fault = page_without_fault.replace(sentence, "")
        # The second word on the four blind quark graphs, in one fixed form; the first word, FAILED, stands before it.
        self.assertEqual(page_without_fault.count(build.BLIND_SECOND), 1)
        page_without_fault = page_without_fault.replace(build.BLIND_SECOND, "")
        # The third blind test has one fixed form; every other use of the word stays refused.
        page_without_fault = build.SIX_PASS.sub("", build.EIGHT_PASS.sub("", build.RARE_PASS.sub("", build.QUARK_PASS.sub("", build.SAMPLE_PASS.sub("", build.LIGHT_PASS.sub("", build.FACTOR_PASS.sub("", build.THIRD_PASS.sub("", page_without_fault))))))))
        build.screen("The third blind test passed for the bare sum at one event.")
        build.screen("Bare and renormalised sums passed a blind test at one event.")
        build.screen("The finite sum after renormalisation passed a blind test at one event.")
        build.screen("The blind test of symmetry factors passed for three graphs.")
        for bad in ("The renormalised sum passed.", "The finite sum after renormalisation passed a blind test.", "The bare sum passed a blind test at one event.", "The blind test of symmetry factors passed.", "The third blind test passed.", "The third blind test passed at one event.", "The second blind test passed for the bare sum at one event.", "The third blind test passed for the bare sum at one event. All tests passed."):
            with self.subTest(claim=bad), self.assertRaises(ValueError):
                build.screen(bad)
        for word in ("validated", "confirmed", "proven", "repaired", "solved", "passed", "this afternoon", "this evening", "tonight"):
            self.assertNotRegex(page_without_fault.lower().replace("not passed", ""), rf"\b{word}\b")
        current = page.split('id="underway">')[1].split('class="diary"')[0]
        # This is a completed observation, not a deadline.
        self.assertIn("sealed by 03:28 UTC.", current)
        current = current.replace("sealed by 03:28 UTC.", "")
        self.assertEqual(current.count("eleven paths by 13:05 UTC"), 1)
        current = current.replace("eleven paths by 13:05 UTC", "")
        draw = self.data["work"]["gg"]["needed"]
        self.assertIn("This is not a pass", draw)
        self.assertIn(draw, current)
        plan = self.data["work"]["gg"]["deadlines"]
        self.assertNotIn("18:00 UTC on 26 Dec", plan)
        self.assertIn("No compared number failed", current)
        self.assertIn("no agreement may be claimed", draw)
        self.assertIn("Limits, ranges and event types were fixed beforehand.", plan)
        self.assertIn("rated the full package good with remarks", current)
        self.assertIn(plan, current)
        current = current.replace(plan, "").replace(draw, "")
        self.assertNotRegex(current, r"(?i)\b(?:due|by|planned for) (?:0\d|1[0-7]):\d\d\b")
        for obsolete in ("07:30", "08:30", "09:00", "09:30", "13:00", "measuring the cutoff", "12:00–16:00"):
            self.assertNotIn(obsolete, current)
        self.assertNotRegex(page.lower(), r"(?<![\d,])5,000 cpu s\b")
        for obsolete in ("9-digit target", "missing integrals", "no precise second value", "67 of 68",
                         "3,000 per further", "graph still unsummed",
                         "two calls give", "without a finished method", "the repair awaits audit"):
            self.assertNotIn(obsolete, page.lower())
        self.assertTrue(all("repair" not in a and "research" not in a for a in self.data["amplitudes"]))

    def test_retired_claims(self):
        page = build.render(self.data, self.perf)
        self.assertNotIn("18:36 UTC", page)
        current = "28 Dec · Transport version 3.1.2"
        self.assertEqual(page.count(current), 1)
        page = page.replace(current, "")
        for stale in ("first part of the second test", "is being finalised", "876 numbers", "45 CPU hours", "44–53 CPU s",
                      "420–1,500", "389 graphs", "16:45 UTC", "0.084 s", "0.42 s",
                      "2 pentagons lack", build.scientific("8e-2"), "16:48", "19:00 UTC"):
            self.assertNotIn(stale, page)

    def test_provisional_graphs_keep_release_counts(self):
        coverage = build.coverage(self.data)
        for text in (build.badge("Unreleased"),
                     "Public tables cover 451/639 at 500 GeV (with top loops)", "No public call",
                     "We claim no result", "1,954 of 3,313 released", "INCOMPLETE", "FAIL · 24 Dec"):
            self.assertIn(text, coverage)
        self.assertEqual(coverage.count("500 GeV only"), 1)
        self.assertEqual(self.data["no_light"]["qqbar"]["done"], 451)
        self.refuses(("map", "qqbar", "n0"), "500 GeV only")
        self.refuses(("map", "gg", "n0"), "Unreleased")
        for key in ("light_code", "any_event", "next", "su3", "cost", "pilots", "gluon",
                    "top_plan", "shared", "errors", "prediction", "repair", "audit", "top_notes"):
            self.refuses(("no_light", key), "")
        for key in ("repeat", "gluon_notes"):
            self.refuses(("no_light", key), [], [""], "string")
        self.refuses(("no_light", "light_code"), "passed", "Proven", "Validated", "Confirmed", "{unknown}")
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))

    def test_leading_colour_by_event(self):
        section = build.stored(self.data["no_light"])
        visible, folded = section.split("Leading colour <span>")[1].split("<details")
        for phrase in ("693.2 GeV · all 210 nonzero graphs calculated twice", "last 102 agree only as sums of 15 groups",
                       "starting integrals at 500 GeV", "graph list, routing, Feynman rules", "numerators",
                       "integral lists for five families", "Shared errors may go unseen",
                       "500 GeV, 207 calculated twice", "pair or group sums", "Both counts unaudited"):
            self.assertIn(phrase, folded)
        for phrase in ("Two assemblies of the same 214 values", build.TERMS["eps4"], build.TERMS["eps1"],
                       "carried over from 500 GeV for 102 graphs", "sealed before opening",
                       "Parts 3–5 compared only as sums of 15 groups · 13 agree",
                       "Compared internally, unaudited.", build.scientific("3e-14"), build.scientific("6e-8"), build.scientific("9e-7"),
                       "within stated errors", "Leading-colour quark groups", "72 CPU s against about 640",
                       "15 of 15 with a value, 15 of 15 repeated", "196 repeated without seeing the first value",
                       "11 nonblind repeats", "3 integral checks only", "4 exact zeros"):
            self.assertIn(phrase, folded)
        self.assertNotIn("104 integrals", section)

    def test_unreleased_new_event_costs(self):
        section = build.stored(self.data["no_light"]).split("Leading colour <span>")[1]
        public, detail = section.split("<details")
        for phrase in ("Internal code computes the two-loop remainder. No public call.", "refused 472 GeV just above threshold",
                       "Two planted faults remain undetected"):
            self.assertIn(phrase, public)
        for phrase in ("Poles miss finite errors and missing graphs",
                       "No outside finite check for leading colour", "Independent audit required.",
                       "Measuring 16-digit costs", "No date."):
            self.assertIn(phrase, detail)
        for phrase in ("One call takes five momenta to the leading-colour", "cost of 16 digits",
                       "14–24 min on four cores", "2,940–5,240 CPU s", "Stated error at μ",
                       "no outside finite value, even at 500 GeV",
                       build.TERMS["N2"], build.TERMS["Nnl"], build.TERMS["n2"], "no top loops",
                       "Tested at seven points, 480 GeV–1 TeV", "173.3 GeV", "125 GeV", "All poles cancel",
                       "second assembly from the same integrals agrees", build.scientific("6e-6"),
                       build.scientific("1.3e-4"), "five evaluated points", "492, 578 and 693 GeV",
                       "earlier versions or stored integrals", "472 GeV", "471.6 GeV"):
            self.assertIn(phrase, detail)
        for text in ("18:41 UTC", "19:08 UTC", "did not write the program", "all five acceptance conditions",
                     "detection of both faults", "independent audit", "at least 16 digits",
                     "clear refusal", "released quark code", "no independent check", "Before release"):
            self.assertIn(text, detail)
        for key in ("limit", "acceptance", "sample", "threshold", "runtime", "before_release", "colours"):
            self.refuses(("no_light", key), "")

    def test_colour_inventory_and_new_family(self):
        public, detail = finite_card(build.stored(self.data["no_light"])).split("<details")
        for text in ("First values", "Second values", "453 nonzero graphs",
                     "442 of 453 nonzero graphs have two agreeing values. 11 lack a sealed first value.",
                     "11 second values sealed, none compared. Last-step recheck · 5/47 integral sets missed our limit.",
                     "Last 11 · integrands and coefficients agree", "No finite sum"):
            self.assertIn(text, detail)
        for text in ("Errors can cancel in pairs or sums.", "All pole tests must succeed",
                     "We name smaller exceptions and any disagreement keeps the sum closed.",
                     "Each graph above 1% of the largest needs a second value that agrees.",
                     "Second calculations agree for 52/442 graphs (chosen, not random)",
                     "D556 calculated in both sets", "Unsealed, so it does not count."):
            self.assertIn(text, detail)
        for text in ("through the finite part", "24 of the 477 graphs vanish exactly", "all four", build.TERMS["N2"],
                     build.TERMS["N0"], build.TERMS["Nm2"], "two highest", "independent predictions",
                     "24 Dec 22:55 UTC, 31 open", "First pole check of the sum", "Poles say nothing about the finite part",
                     build.words("({eps4} to {eps1})"), build.words("({eps4}, {eps3})"), "1% finite error",
                     "another program or method", "48 pole tests",
                     "stay closed until first values arrive", "Planted faults", "04:33 UTC", "two forms disagreed",
                     "incomplete list dropped nonzero terms", "affecting neither integrals nor accepted results",
                     "failed test succeeded with one program", "113 graphs", "AI model", "Integrals untested here",
                     "44 groups only", "62 blind repeats", "beyond 40 digits", "35/38 groups", "14 vacuum integrals",
                     "Path to 500 GeV untested", "Separate subtraction agrees to about " + build.scientific("3e-14"),
                     "shared subtraction form", "anomalous dimensions and beta function",
                     "38 groups", "3,800 relation checks", "65 more per set", "starting or path errors",
                     "Excludes graphs, sum"):
            self.assertIn(text, detail)
        for stale in ("05:05", "tracing the cause", "may slip", "29 of 32", "Three starts need", "largest 18", "all newly sealed", "old program"):
            self.assertNotIn(stale, detail)
        self.assertNotIn("Earlier start rule", public)
        self.assertNotIn("Actual count 73", detail)
        self.assertEqual(detail.count("own Feynman rules"), 1)
        for text in ("cancellations", "three families", "limits unchanged", "four graphs) met the start test",
                     "351 finished earlier + 126 in this set.", "477 factors and signs", "Exactly 214 have leading colour",
                     "Separate check", "own Feynman rules, graph list, reduction",
                     "sealed 140 numbers before comparison", build.scientific("1.3e-16"), "one event, 14 of 477 graphs",
                     "shared conventions and common origin of continuation code",
                     "one graph not blind", "graph list", "starting values", "normalisation",
                     "graph list, reduction, starts and normalisation", "five orders", "D386 has no poles",
                     "Direct integration without the shared program", build.scientific("5e-8"), build.scientific("3.5e-5"),
                     "one of seven non-planar groups", "361 integrals", build.scientific("4e-21"),
                     "Same equations and program", build.TERMS["eps4"], build.TERMS["eps3"], "contribute nothing",
                     "Two readers inferred missing conventions", "79 graphs numerically", "from memory",
                     "44 mass and field coefficients", "two loops through ε⁰, one loop through ε²", "strong-coupling matching constant", "not blind",
                     "missing symmetry factor", "only the constants", "D273", "blind direct integration",
                     "22:50 UTC", "Finite part pending"):
            self.assertIn(text, detail)
        for key in ("correction", "comparison", "nonplanar", "direct", "start_fix", "pole_limit", "pole_method",
                    "pole_record", "value_record", "conventions", "constants", "seal_notes", "starts", "start_detail",
                    "independent", "sum_plan", "schedule", "integrands", "remainder", "failure", "repeated",
                    "transport", "check_detail", "count_correction", "independent_products", "pending_checks",
                    "comparison_types", "check_result", "planted", "recount", "zero_lists", "mass_check", "check_summary",
                    "cost_parts", "retry", "count_review", "blind_rule", "shared_algebra", "count_rule",
                    "blind_limits", "count_audit", "sealed", "rerun_detail", "new_checks", "count_method", "count_now",
                    "nine", "alternatives", "audit_limits", "ratio_detail", "missing_graphs",
                    "open_gap", "open_status", "leading_summary", "leading_gap",
                    "leading_plan", "top_next"):
            self.refuses(("no_light", key), "")
        self.refuses(("no_light", "pole_time"), None, "22:54")
        self.refuses(("no_light", "inventory", "zero"), 0, True, 23)
        for key in ("total", "earlier"):
            self.refuses(("no_light", "inventory", key), 0, True, 1000)

    def test_independent_graph_recount(self):
        page = build.render(self.data, self.perf).split('id="underway"')[0]
        checked = page.split('<details id="starting">')[1].split("</details>")[0]
        self.assertEqual(checked.count('scope="row"'), 5)
        for totals in ((87, 87, 0), (477, 477, 0), (162, 162, 0), (443, 427, 16), (3313, 3265, 48)):
            self.assertIn("".join(f"<td>{n:,}</td>" for n in totals), checked)
        summary = checked.split("</summary>")[0]
        self.assertIn("64 incomparable graphs", summary)
        for text in ("64 incomparable graphs", "156 have exactly one", "Six have two", build.TERMS["h2"], "Feynman rules", "sealed before comparison",
                     "N = 3", "dimensions 6–9", "48 vanish", "come with the factor of the outer legs (settled on 1 January)", "renormalisation",
                     "overall normalisation"):
            self.assertIn(text, checked)
        self.refuses(("starting", "rows"), [], "wrong")
        for col in (1, 2, 3):
            self.refuses(("starting", "rows", 3, col), 1, -1, False)
        self.refuses(("starting", "rows", 4), ["gg", 3313, 3264, 49])

    def test_leading_colour_inventory(self):
        group = ("no_light", "progress")
        for key in ("groups", "finished", "second", "done"):
            self.refuses(group + (key,), -1, True, 16)
        self.refuses(group + ("second",), 14)
        for key in ("blind", "not_blind", "integrals", "zero"):
            self.refuses(("no_light", "second_values", key), -1, False, 5)
        self.refuses(("no_light", "parts", 2, 1), 101, True)
        self.refuses(("no_light", "parts", 2, 2), "", 14)
        self.refuses(("no_light", "closure", "gluon"), [13, 12, 63], [13, 66, 63], [0, 0, 0])
        self.refuses(("no_light", "closure", "quark"), [-1, 88, 88], [88, 88, True])

    def test_second_value_changes_only_provisional_counts(self):
        d = self.data["no_light"]
        inventory = build.coverage(self.data)
        d["second_values"].update(blind=197, integrals=2)
        build.validate(self.data, self.now)
        section = build.stored(d)
        self.assertIn("500 GeV, 208 calculated twice", section)
        self.assertIn("197 repeated without seeing the first value", section)
        self.assertEqual(build.coverage(self.data), inventory)

    def test_all_colours_by_day(self):
        counts = self.data["no_light"]["all_colours"]
        d = self.data["no_light"]
        fields = ("missing_graphs", "loop_test", "last_three")
        names = re.findall(r"D[0-9]+", " ".join(d[k] for k in fields))
        for first in (115, 116, 118, 125, 126):
            with self.subTest(first=first):
                counts["first"] = first
                missing = first - 115
                d["checks"]["missing"] = missing
                d["missing_graphs"] = ", ".join(names[:missing]) or "None."
                d["loop_test"] = "Test " + ", ".join(names[missing:])
                d["last_three"] = "Other graphs"
                before = deepcopy(self.data)
                page = build.render(self.data, self.perf)
                self.assertEqual(before, self.data)
                self.assertIn(build.words("Quarks · {n0} at 500 GeV · first complete finite number on 30 December, provisional."), build.render(self.page_of_last_night(), self.perf).split("</aside>")[0])
                self.assertIn(f'{first}/126 new graphs have first values and {126-first} lack a first value', page.split('id="log">')[1])
                self.assertIn(f'max="477" value="{327+first}"', page)
                self.assertIn(f'{327+first} <span>/477</span>', page)
                self.assertIn('<p>24 of the 477 graphs vanish exactly.</p>', page)
                self.assertIn(f'{126-first} lack a sealed first value.', page)
                self.assertEqual("Every graph with a sealed first value has an accepted second value." in page, missing == 0)
                self.assertEqual("No valid second value at 03:35 UTC" in page, missing > 0)
                if missing:
                    self.assertIn(f"Without a valid second value · {missing}.", page)
                self.assertEqual("lower poles need the remaining graphs" in page, first < 126)
                self.assertIn(f'<time>{counts["time"]}</time><span>We finished four more', page)
                self.assertNotIn('since 24 Dec.', page.split("Methods and costs")[1].split("</details>")[0])
                self.assertIn(f'>{327+first}<span><b style="width:{100*(327+first)/477:.3f}%', page)
        for phrase in ("mixed reduction rows", "D169 and D293", build.scientific("5e-14"), "13:02 UTC", "13:45",
                       build.scientific("2e-14"), "sum check"):
            self.assertIn(phrase, page)
        self.refuses(("no_light", "daily"), "Incomplete", "{complete} {inventory} {zero} {remaining}")
        history = build.history(self.data)
        self.assertIn("first values (" + build.TERMS["n0"] + ")", history)
        self.assertIn("FAIL · 24 Dec", history)
        for key in ("first", "total"):
            self.refuses(("no_light", "all_colours", key), -1, True, 0, 94, 127)
        self.refuses(("no_light", "all_colours", "date"), (self.as_of + timedelta(days=1)).date().isoformat(), None)
        self.refuses(("no_light", "all_colours", "time"), "24:00", "", None)
        self.refuses(("history", "all_colours"), {counts["date"]: 95}, {"2026-12-23": 127})

    def test_midnight_keeps_the_verdict_and_each_days_count(self):
        a = self.data["no_light"]["all_colours"]
        page = build.render(self.data, self.perf)
        for n in (434, 327 + a["first"]):
            self.assertIn(f'>{n}<span><b style="width:{100*n/477:.3f}%', page)
        self.assertIn(">Dec</th>", build.history(self.data))
        self.assertIn(">25</th>", build.history(self.data))
        self.assertIn("FAIL", page.split('id="log">')[1])
        self.assertIn("FAIL", page.split("<aside>")[1].split("</li>")[0])
        self.refuses(("history", "all_colours"), {}, {"2026-12-24": 106})

    def test_blind_repeats_are_separate_from_first_values(self):
        d = self.data["no_light"]
        history = build.history(self.data)
        for count, accuracy in ((109, "3e-12"), (127, "4e-13")):
            d["repeats"].update(graphs=count, agreeing=count - 1, accuracy=accuracy)
            page = build.render(self.data, self.perf)
            self.assertIn(f"Earlier blind repeats · {count - 1} of {count} agree through the finite part", page)
            self.assertNotIn(f"All {count} agree", page)
            self.assertIn("D382’s older first value was off by " + build.scientific("3.3e-6")
                          + ", within its stated error. A product check supports the repeat.", page)
            self.assertIn(build.scientific(accuracy) + " of graph size", page)
            self.assertIn(history, page)
            self.assertNotIn(f"{count} of 126", page)
            self.assertIn("Excludes other graphs, shared graph list and conventions, other events and any finite sum.", page)
            self.assertIn("Seven used identical ε values", page)
            self.assertIn("stricter test refused starts for five graphs", page)
        d["repeats"].update(graphs=109, agreeing=108, accuracy="3e-12")
        self.refuses(("no_light", "repeats", "graphs"), True, 108, 110, 391)
        self.refuses(("no_light", "repeats", "agreeing"), True, 107, 109, 110)
        self.refuses(("no_light", "repeated"), d["repeated"].replace("D382", "a graph"),
                     d["repeated"].replace("{agreeing}", "{graphs}"))
        self.refuses(("no_light", "repeats", "accuracy"), None, "2e-16x", "", "0")
        self.refuses(("no_light", "repeated"), "{graphs}", "{graphs} {families}")

    def test_second_values_have_their_own_counts_and_history(self):
        d = self.data["no_light"]
        before = build.history_counts(self.data)
        self.assertEqual(before["all_colours"], {"2026-12-24": 434, "2026-12-25": 442})
        self.assertEqual(before["checked"], {"2026-12-25": 431, "2026-12-26": 442})
        for k, values in (("graphs", [True, 432]), ("paired", [67, True]), ("grouped", [75, -1]),
                          ("individual", [288, 290]), ("time", ["25:00", "23:61"]),
                          ("reruns", [2, True]), ("missing", [9, -1]), ("unknown", [True, 425]), ("ratio", [-1, 440]),
                          ("signs", [True, 13, 70])):
            self.refuses(("no_light", "checks", k), *values)
        future = self.as_of + timedelta(minutes=1)
        self.refuses(("no_light", "checks"), d["checks"] | {"date": future.date().isoformat(), "time": future.strftime("%H:%M")})
        self.refuses(("history", "checked"), {"2026-12-26": 442}, {"2026-12-24": 443})
        for x in (dict(graphs=443, individual=301), dict(paired=67, grouped=75), dict(graphs=389, individual=247, missing=50)):
            self.refuses(("no_light", "checks"), d["checks"] | x)
        d["checks"].update(graphs=441, individual=299, missing=1)
        d["missing_graphs"] = "D471"
        page = build.render(self.data, self.perf)
        self.assertIn('max="453" value="441"', page)
        self.assertIn('max="477" value="442"', page)
        self.assertIn("441 of 453 nonzero graphs", finite_card(page))
        self.assertIn("08:17</time><span>385/453 quark second values (counted too generously, corrected 10:14).", page)
        self.assertIn("09:28</time><span>396/453 quark second values (counted too generously, corrected 10:14).", page)
        self.assertIn("10:30</time><span>Second values: 390/453 after 33 new independent calculations.", page)
        self.assertIn("12:04</time><span>423/453 quark second values under the stricter rule", page)
        self.assertIn("No valid second value at 03:35 UTC</strong> D471", page)
        self.assertIn("At 03:35 UTC on 26 Dec both counting programs selected the same 441 graphs", page)
        self.assertIn("299 individually, 68 only in pairs, 74 only in group sums", page)
        self.assertIn(f'>441<span><b style="width:{100*441/453:.3f}%', page)
        self.assertEqual(before["all_colours"], build.history_counts(self.data)["all_colours"])

    def test_count_correction_moves_to_audit_while_unknown_records_stay_visible(self):
        page = build.render(self.data, self.perf)
        card = finite_card(page)
        public, detail = card.split("<details")
        correction = "Correction: we said two of the 390 second values were not blind. For nine we had no blind second value on record."
        self.assertIn("No light loops · 500 GeV", public)
        self.assertNotIn("396", public)
        self.assertNotIn(correction, public)
        self.assertLess(detail.index(correction), detail.index("Which of the 390 were blind?"))
        counted = "442 of 453 nonzero graphs have two agreeing values."
        for bar in ("First values", "Second values"):
            self.assertLess(detail.index(counted), detail.index(bar))
            self.assertLess(detail.index("4 graphs lack a blind record for one power"), detail.index(bar))
        self.assertIn('max="453" value="442"', detail)
        for text in ("All colour powers, five orders in ε within " + build.scientific("1e-6"),
                     "03:35 UTC on 26 Dec", "300 individually, 68 only in pairs, 74 only in group sums",
                     "D386 compared individually has only a blind sum of ten",
                     "State of 26 December · Every graph with a sealed first value has an accepted second value.",
                     "Newest repeats", "blindness based only on forbidden-file lists", "Final record pending.", "The second program refused three more runs"):
            self.assertIn(text, detail)
        self.assertIn("25 Dec corrected", build.history(self.data))
        self.assertIn('aria-label="431 corrected">431<span><b style="width:95.143%', build.history(self.data))
        # The same count of another thing: gluon graphs with some small integrals calculated once.
        other = ("that in 396 only small contributions were calculated once", "calculated twice, in 396 only small contributions were calculated once")
        self.assertEqual([page.count(x) for x in other], [1, 1])
        self.assertEqual(len(re.findall(r"(?<!\d)396(?!\d)", page)), 2 + len(other))
        for phrase in ("251 compared", "60 in pairs", "85 in group sums", "57 lack one", "396 have a second"):
            self.assertNotIn(phrase, page)
        for i, entry in enumerate(self.data["log"]):
            if entry["date"] == "2026-12-25" and entry.get("time") in ("09:28", "08:17"):
                self.refuses(("log", i, "text"), entry["text"].split(" (")[0])

    def test_comparison_program_limits(self):
        section = finite_card(build.stored(self.data["no_light"]))
        public, detail = section.split("<details")
        self.assertIn("Errors can cancel in pairs or sums.", detail)
        self.assertIn("We miss errors both calculations share.", detail)
        self.assertNotIn("every planted error", section)
        for phrase in ("10:36 UTC on 25 Dec", "28 synthetic checks", "copies of 455 comparisons",
                       "In 28 of the 455, digits alone cannot reveal a rounded copy",
                       "in another convention", "Programs and files differ.",
                       "All planted faults found"):
            self.assertIn(phrase, detail)
        self.refuses(("no_light", "check_result"), "The program found every planted error.")
        self.refuses(("no_light", "planted"), "No errors.")

    def test_blind_correction_and_tighter_rule(self):
        page = build.render(self.data, self.perf)
        public, detail = finite_card(page).split("<details", 1)
        correction = "Correction: we said two of the 390 second values were not blind. For nine we had no blind second value on record."
        self.assertEqual(page.count(correction), 1)
        self.assertIn(correction, detail)
        self.assertNotIn(correction, page.split("</aside>")[0])
        self.assertIn("4 graphs lack a blind record for one power.", detail)
        self.assertIn("Two internal programs must select identical graphs from the same files.", detail)
        for phrase in ("D497 and D516 disputed", "Both programs agreed on all 453 verdicts and labels at 13:08 UTC",
                       "We exclude repeats by authors known to have seen earlier values", "11:50 UTC on 25 Dec",
                       "agreement graph by graph", "second program selects the values itself", "Different authors",
                       "same rules and statements", "Second author read the first program",
                       "D071, D072, D166 and D167", "For 20 graphs the blind check uses exact colour ratios",
                       "Two powers each for D652, D663, D705 and D725, one elsewhere",
                       "D516, excluded for prior calculation by its author",
                       "counts after a blind repeat (25 Dec, 13:26 UTC)", "All nine have agreeing blind values"):
            self.assertIn(phrase, detail)
        for stale in ("Two of the 390 were not calculated blind and are being repeated.",
                      "remaining 47 awaited", "They are not counted yet", "count as open under",
                      "Nobody else has reviewed", "being written to check this count", "388/453", "400/453"):
            self.assertNotIn(stale, page)
        rule = self.data["no_light"]["open_gap"]
        self.refuses(("no_light", "open_gap"), rule.replace("any disagreement", "a large disagreement"))
        for key, term in (("check_summary", "{unknown}"), ("ratio_detail", "{ratio}"),
                          ("count_method", "internal"), ("count_method", "same files"), ("count_rule", "selects the values itself")):
            self.refuses(("no_light", key), self.data["no_light"][key].replace(term, ""))

    def test_blind_records_are_distinct_from_the_calculations(self):
        d = self.data["no_light"]
        detail = build.stored(d).split("Which of the 390 were blind?")[1]
        for text in ("Two agents agreed on 570 cases", "344 blind at every power", "12 bubbles except for sign",
                     "four unknown and 30 not blind", "Of those 30", build.words("20 had blind {N2}"),
                     "D386 had a blind sum of ten",
                     "Those nine were", build.words("D383 and D384 only at {N0}"),
                     "first reported seven and nine", "D053 and D139 agree only as a blind pair",
                     "24 Dec at 08:12 UTC", "25 Dec at 11:46 UTC", "recorded only", "We require a record",
                     "D293 and D497 now count", "counts after a blind repeat (25 Dec, 13:26 UTC).",
                     "All nine have agreeing blind values.", "Same table, separate programs",
                     "corrected 12 labels", "Evidence for 137 graphs", "forbidden-file lists", "rely on author statements",
                     "We assigned D053 and D139", "48 graphs", "24 Dec at 03:51 UTC",
                     "Nobody read full session logs", "Two sums alone test 12 graphs", "D237, whose released value"):
            self.assertIn(text, detail)
        self.assertEqual(re.findall(r"D(\d+)", d["nine"].split(" (")[0]),
                         "053 139 272 293 383 384 497 516 559".split())
        self.assertEqual(re.findall(r"D(\d+)", d["rerun_detail"]), "293 497 516".split())

    def test_six_pairs_repeated_blind_including_the_sign(self):
        d = self.data["no_light"]
        public, detail = finite_card(build.stored(d)).split("<details")
        self.assertNotIn("sign", public)
        for text in ("12 graphs the first repeat corrected signs after comparison",
                     "Blind repeats including signs agree as pairs",
                     "D035+D105, D036+D104, D038+D109, D039+D108, D041+D113, D042+D112",
                     build.scientific("2e-15"), "Individual checks use older values",
                     "stated errors up to " + build.scientific("2e-4"), "Opposite colour factors",
                     "common sign constant on only three other graphs"):
            self.assertIn(text, detail)
        self.refuses(("no_light", "sign_check"), "", d["sign_check"].replace("{signs}", "12"))

    def test_named_graphs_match_count_and_are_distinct(self):
        d = self.data["no_light"]
        for field, name, other in (("sign_check", "D035", "D036"), ("blind_limits", "D071", "D072"),
                                   ("loop_test", "D325", "D320"), ("last_three", "D313", "D320")):
            self.refuses(("no_light", field), d[field].replace(name, other), d[field].replace(name, ""))
        self.refuses(("no_light", "pending_checks"), "D516")
        self.refuses(("no_light", "missing_graphs"), "D471")
        self.refuses(("no_light", "checks", "signs"), 10)
        self.refuses(("no_light", "checks", "unknown"), 3)

    def test_additions_and_shared_inputs(self):
        data = self.data["no_light"]
        detail = build.stored(data).split("Methods and costs")[1]
        self.assertIn("On 25 Dec at 12:04 UTC the count was 390 − 3 + 36 = 423.", data["new_checks"])
        self.assertIn("two programs by different authors", data["new_checks"])
        self.assertIn("{1.5e-12} of graph size", data["new_checks"])
        self.assertIn("Eight more in the 12:49 UTC sample brought the count to 431", data["new_checks"])
        groups = [("10:41", "169 189 329 332 351 385 388 657 671 707"),
                  ("11:01–11:30", "171 309 588 601"),
                  ("11:33 and 11:36", "143 151 157 238 247 258 431 432 442 443 459 460"),
                  ("11:37–11:39", "403 417 608 675 711"),
                  ("11:48 and 11:49", "054 055 140 141 421"),
                  ("11:58–12:02", "293 472 474 478 497 506 508 525")]
        self.assertEqual(len(data["additions"]), len(groups))
        for row, (when, graphs) in zip(data["additions"], groups):
            self.assertTrue(row.startswith(when))
            self.assertNotIn(row, detail)
            self.assertEqual(re.findall(r"D([0-9]+)", row), graphs.split())
        self.assertIn("D054, D055, D140 and D141 only in pairs.", detail)
        self.refuses(("no_light", "additions"), [], [""], None)
        for text in ("12:37 UTC", "571 cases", "graph × power of N", "through 11:12 UTC",
                     "Overlapping counts", "All share graph list and conventions", "excluding solver and final step",
                     "In 73 cases the two calculations share numerator algebra", "123 share equations, solver and long arithmetic",
                     "equations at one point per family", "no third numerator check for 28 bubble cases"):
            self.assertIn(text, detail)

    def test_gluon_authorship_and_shared_inputs(self):
        gg = self.data["work"]["gg"]
        card = build.gluon_card(gg, self.data["gluon_test"])
        self.assertEqual(re.findall(r"<h4>(.*?)</h4>", card), [
            "gg -&gt; t tbar H at two loops, part with one light-quark loop: the second blind test is INCOMPLETE",
            "Rehearsal before the draw", "Complete public events and timing", "Branch choices and audit", "Public trials", "Refusals and replacements", "Rules for the blind test", "Comparison programs",
            "Programs and checks", "Third calculation", "Authors and shared inputs", "Why the first test failed"])
        for phrase in ("Another agent on the same account", "128 bubble graphs", "sealed 110 before seeing older values",
                       "For 18 tests", "after calculation but before sealing",
                       "As far as the work orders show", "We did not ask most", "graph list, colour table",
                       "Feynman rules, loop normalisation", "builds its own numerators",
                       "wrong rules, normalisation, symmetry or colour factors",
                       "Four of 39 identical files affect results", "Shared arithmetic and zeta values",
                       "12 of 18 light-quark boxes", "saw older numbers",
                       "from two first programs at one event", "tested against the third"):
            self.assertIn(phrase, card)
        for key, term in (("shared", "Another agent"), ("authors", "work orders")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_blind_gluon_rules_and_limits(self):
        gg = self.data["work"]["gg"]
        detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")[1]
        self.assertIn("No approval or guarantee", gg["status"])
        for phrase in ("40 hours for the second draw and runs", "event types were fixed beforehand", "Preliminary check",
                       "The first blind test failed.",
                       "476–1320 GeV", "613–943 GeV", "1226–1320 GeV", "0.03–0.1", "0.005",
                       "very soft Higgs", "other masses", "other scales", "largest coefficient in ε",
                       "a tenth of twice the squared tree", "500 to 1500 of 4070", build.scientific("3e-4"),
                       "separate reader reproduced the draw", "duplicate line", "unknown word"):
            self.assertIn(phrase, detail)

    def test_distinct_refusal_samples_and_replacements(self):
        gg = self.data["work"]["gg"]
        public, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        box = detail.split("<h4>Refusals and replacements</h4>")[1].split("<h4>")[0]
        for term in ("Before repair", "3 refusals in 18 public events in range",
                     "2.9% at 638 GeV", "D0934", "912 GeV", "1263 GeV the frozen program now accepts",
                     "Stated errors exceeded limits", "2.5% at 912 GeV", "refused 2 of 22 public events in range",
                     "preselected sample of ten overlaps the 18", "refused 3 of 10",
                     "912, 1396 and 1413 GeV", "2 in 18 after",
                     "last two outside", "five replacements instead of three",
                     "at most two replacements", "Refusals alone can still leave the test INCOMPLETE",
                     "Before repair the program refused 3 of 10"):
            self.assertIn(term, box)
        self.assertNotIn("D0934", public)
        self.refuses(("work", "gg", "box_refusal"), gg["box_refusal"].replace("638 GeV", ""))
        self.refuses(("work", "gg", "pair_cut"), gg["pair_cut"].replace("every kind of event", "all draws"))
        self.refuses(("work", "gg", "box_refusal"), gg["box_refusal"].replace("D0934", ""))
        self.refuses(("work", "gg", "box_rate"), "", None)

    def test_angles_error_scales_and_control_limits(self):
        card = build.gluon_card(self.data["work"]["gg"], self.data["gluon_test"])
        for phrase in ("above 1100 GeV", "farther from beam and planes", "each graph’s scale",
                       "We expect this in 500 to 1500", "summed stated errors but did not count",
                       "even when the calculation met its error target", "First program near edges · errors above goal",
                       "checked path could differ from the one used", "Tests with planted errors have ended",
                       "immediately at ten more public events", "No further stop. Its frequency is unknown.",
                       "two replacements for first-program refusals", "No compared number failed"):
            self.assertIn(phrase, card)
        for stale in ("never recurred", "78 light-quark triangles are missing", "from all draws"):
            self.assertNotIn(stale, card)

    def test_superseded_audit_details_move_out_of_methods_but_log_keeps_errors(self):
        data = self.data["no_light"]
        methods = build.stored(data).split("Methods and costs")[1].split("</details>")[0]
        for key in ("sealed", "new_checks", "check_detail", "recount", "independent_products",
                    "correction", "seal_notes", "repair"):
            self.assertNotIn(build.words(data[key]), methods)
        log = build.render(self.data, self.perf).split('id="log">')[1]
        for term in ("11:22</time>", "18 of the 390 as not blind", "record for 39 more", "Several of the 18 labels were wrong",
                     "357/453 second values by our own rule, not 396", "47 graphs too generously", "Eight other graphs",
                     "390/453 after 33", "423/453 quark second values", "17:29 count of 70 missed D328, D558 and D472",
                     "corrected count was 73", "mixed reduction rows corrupted D169 and D293", "13:02 UTC", "sum check"):
            self.assertIn(term, log)

    def test_gluon_fault_before_second_test(self):
        gg = self.data["work"]["gg"]
        public, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        order = ("FAIL", "Second blind test", "INCOMPLETE", "no replacement was left",
                 "No compared number failed", "no agreement may be claimed", "FAILED", "No approval or guarantee")
        self.assertEqual(sorted(public.index(t) for t in order), [public.index(t) for t in order])
        self.assertIn("No compared number failed", public)
        self.assertIn("understates some box errors", public)
        for text in ("silent wrong branch fixed", "understates some box errors",
                     "Both frozen programs", "eight public events", "none blind", "407 graphs agree at seven",
                     "refused 638 GeV", "Timing condition met on 26 cores"):
            self.assertIn(text, detail)
        for text in ("D0934–D0939", "second program only", "1396 GeV (outside the test range)", "1263 GeV (inside)",
                     "0.06 and 0.11 of the limit", "21 other public runs",
                     "below about one part in a thousand", "one sample point each", "above 1100 GeV",
                     "at least two settings", "2 of 1,700 points", "All three settings use the same two further rules",
                     "an error can escape notice", "Only the former has failed in a real run so far",
                     "We replaced all three rules", "Author and auditor separately mapped every branch choice",
                     "changed only three sample points", "Shared errors, excluded regions, refusals and 16-digit accuracy",
                     "Limits, ranges and event types were fixed beforehand"):
            self.assertIn(text, detail)
        self.assertNotRegex(public, r"\b(?:node|kit|sheet|version)\b")
        for key, phrase in (("status", "No approval or guarantee"), ("event", "none blind"), ("timing", "26 cores")):
            self.refuses(("work", "gg", key), gg[key].replace(phrase, ""))

    def test_slow_pair_and_energy_cuts_followed_public_results(self):
        gg = self.data["work"]["gg"]
        card = build.gluon_card(gg, self.data["gluon_test"])
        pair = card.split("<h4>Rules for the blind test</h4>")[1].split("<h4>")[0]
        for term in ("476 GeV", "top pair almost at rest", "finest setting the stated errors for four of six pentagons",
                     "No disagreement was seen", "23:57 UTC on 25 Dec", "every kind of event",
                     build.words("1 − 4{mt}²/{stt}"), "below 0.0148, previously 0.01", "01:43 UTC on 26 Dec",
                     "1.66 times the stated-error limit at 1413 GeV", "1.13 at 1359 GeV", "0.63 at 1315 GeV",
                     "1415 to 1320 GeV", "Both cuts followed results", "second program’s stated errors alone",
                     "Ranges now fixed"):
            self.assertIn(term, pair)
        self.refuses(("work", "gg", "pair_rule"), gg["pair_rule"].replace("top pair almost at rest", ""))
        self.refuses(("work", "gg", "second_status"), "The program is cleared.")

    def test_public_refusal_log_follows_the_rule_and_leaves_the_visible_entries_intact(self):
        visible, other = build.logbook(self.data, self.as_of).split("<details")
        self.assertNotIn("<time>22:03</time>", visible)
        self.assertIn("22:03</time><span>The second gluon program refused the public 476 GeV event. "
                      "Four of six graphs still exceeded the limit for stated errors at the finest setting. "
                      "The rule excluding such slow top pairs now applies to every event type.", other)
        self.assertIn("20:25</time><span>We set the gluon rule for a top pair almost at rest.", other)
        self.assertLess(other.index("22:03</time>"), other.index("20:25</time>"))
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-25T22:11Z"))

    def test_repeated_gluon_checks_retain_their_exclusions(self):
        card = build.gluon_card(self.data["work"]["gg"], self.data["gluon_test"])
        for term in ("outside checks agreed on exchanges", "tree and one loop against MadLoop",
                     "signs and colours of 18 boxes", "definitions",
                     "12 versus 8 digits near the beam", "78 graphs with light-quark triangles",
                     "401 graphs with unchanged code and data", "graph list, colour factors and Feynman rules"):
            self.assertIn(term, card)

    def test_second_gluon_control_gap_and_public_rehearsal(self):
        gg = self.data["work"]["gg"]
        public, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        for phrase in ("six of 11 public trials", "Four hit a limit", "one a false alarm",
                       "Errors understated for two graphs", "1.7 times summed stated errors",
                       "checked path could differ", "control never finished", "32, 78 and 53 minutes",
                       "Two error estimates were too small by a factor of up to 1.3",
                       "without warning from the momenta", "withdrew the agreements", "fresh comparisons",
                       "First program cleared on 25 Dec", "blind comparison only, not for release or physics",
                       "excluding other formulas", "wrong finite part", "understated tenfold", "same wrong path",
                       "stopped without a verdict", "all 407 agreed at nine public events", "seven in range",
                       "older second program", "1382 and 1409 GeV outside", "Before repair",
                       "second program refused eight public events",
                       "Three were inside the final ranges (638, 912 and 1263 GeV)",
                       "five outside (476, 1359, 1396, 1413 and 1595 GeV)", "refused the event and we claim no agreement",
                       "The last pre-fix version met the limit for differences at the first seven",
                       "older second program’s blind results",
                       "FAIL on exactly the four known graphs", "2.25 times", "Doubling can fall short",
                       "three times the sum of the enlarged errors", "1595 GeV", "0.17 of the limit",
                       "Nine light-quark boxes", "exceeded the stated-error limit", "up to sixfold",
                       "ten with the added cut-off", "No term was lost."):
            self.assertIn(phrase, detail)
        for key, term in (("public_trials", "not a blind test"), ("refusal", "we claim no agreement"),
                          ("clearance", "not for release or physics"), ("public_trials", "older second program")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))
        self.refuses(("log", 0, "text"), "Not passed here, passed elsewhere.", "knot passed")

    def test_comparison_programs_have_two_specific_disagreements(self):
        page = build.render(self.data, self.perf)
        rules = page.split("<h4>Comparison programs</h4>")[1].split("<h4>")[0]
        for term in ("Verdicts and replacements matched in 1,317 simulated tests", "aligned them in simulations",
                     "Same written rules", "Both verdicts can still be wrong",
                     "matched 28 hand verdicts and one stop", "differed on an unrequested replacement and a run ending after 40 hours",
                     "15 ambiguities", "Both now give INCOMPLETE for the unrequested replacement", "Frozen version · identical verdicts in 717 simulated tests",
                     "rules and files only", "separate reader reproduced the draw",
                     "59 of 66 planted faults", "Seven changed no verdict"):
            self.assertIn(term, rules)
        self.assertNotIn("version 12", page.split("Other entries")[0].lower())
        self.assertIn("18:05</time><span>The tester froze version 12", page.split("Other entries")[1])

    def test_third_program_triangle_refusal_and_repeat(self):
        page = build.render(self.data, self.perf)
        trials = page.split("<h4>Third calculation</h4>")[1].split("<h4>")[0]
        for term in ("Public 831 GeV trial", "initially refused D1024",
                     "three triangles agreed",
                     "Integral halves differed by",
                     build.scientific("8e-9") + " of graph size against a " + build.scientific("1e-9") + " limit",
                     "After a program change"):
            self.assertIn(term, trials)
        for term in ("will judge all three", "Repeats with the changed program are under way."):
            self.assertNotIn(term, trials)
        self.assertIn("18:14</time><span>The third gluon calculation refused its first result for D1024",
                      page.split("Other entries")[1])

    def test_first_gluon_program_refusal(self):
        gg = self.data["work"]["gg"]
        public, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertNotIn("613 GeV", public)
        for term in ("03:02 UTC on 26 Dec", "3 refusals in 18 public events in range", "five outside"):
            self.assertIn(term, fold)
        for text in ("1/22 (19.8%)", "0/43 (6.7%)", "1/65 (7.1%)", "one-sided 95% upper limits",
                     "613 GeV", "without warning from the momenta",
                     "Singularity", build.scientific("5.4e-8"), build.scientific("1e-7"),
                     "The reference value was right", "returned no numbers", "at most two replacements",
                     "A third makes the test incomplete"):
            self.assertIn(text, fold)
        for term in ("returned no numbers", "at most two replacements"):
            self.refuses(("work", "gg", "safety"), gg["safety"].replace(term, ""))

    def test_gluon_event_geometry_correction(self):
        gg = self.data["work"]["gg"]
        page = build.render(self.data, self.perf)
        self.assertEqual(page.count("corrected 14:46"), 2)
        for text in ("plane sine 0.019", "0.92, 0.88 and 0.94"):
            self.assertIn(text, page)
        for source in (page, (build.ROOT / "status.json").read_text(), (build.ROOT / "DATA.md").read_text()):
            self.assertNotRegex(source, r"(?i)near(?: the |-)beam(?: corner)? at 1[.]6 TeV")
            self.assertNotIn("may lower the upper energy further", source)
            self.assertIn("1.6 TeV event lies close to a plane with the beam", source)
        self.refuses(("work", "gg", "refusal"), gg["refusal"].replace("close to a plane with the beam", "elsewhere"))

    def test_second_gluon_audit_scope_and_cutoff(self):
        gg = self.data["work"]["gg"]
        card = build.gluon_card(gg, self.data["gluon_test"])
        for text in ("Enlarged rounding errors planted at two events", "actual rounding for sampled graphs",
                     build.scientific("1.3e-11"), "No program comparison", "six boxes the cut-off omits",
                     "from value and stated error", "1.65 TeV away from beam and planes",
                     "14/18 boxes exceeded the stated-error limit", "one of six runs hit a cap",
                     "D0407 and D0408", "at the finest setting. Both met the limit immediately",
                     "ten more public events from 1179 to 1368 GeV", "frequency is unknown",
                     "1382 and 1409 GeV outside"):
            self.assertIn(text, card)
        for term in ("sampled", "no approval"):
            self.refuses(("work", "gg", "audit"), gg["audit"].replace(term, ""))

    def test_third_gluon_comparison_keeps_versions_and_scope(self):
        gg = self.data["work"]["gg"]
        detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")[1]
        for phrase in ("203 graphs at two public events (707 and 831 GeV",
                       "No light-quark triangles or boxes", "four known results agree with the corrected first",
                       "two of ten events in the second test", "six preselected light-quark triangles",
                       "56 other such triangles", "pentagons containing them",
                       "use the first program’s graph list", "proposed the fix",
                       "share Feynman rules, colour factors and normalisation",
                       "Shared errors escape", "reports independent algebra and integrals",
                       "earlier first program", "221 eligible", "211 per event", "ten rank-six pentagons", "Excludes 18",
                       "At each, at least five of the six triangles must agree at all orders.",
                       "With fewer the test is INCOMPLETE.",
                       "We name a missing or imprecise sixth.",
                       "On 25 Dec we discarded a rehearsal",
                       "two of four exact zeros",
                       "lost a term"):
            self.assertIn(phrase, detail)
        self.refuses(("work", "gg", "third"), gg["third"].replace("at least five of the six", "all six"),
                     gg["third"].replace("With fewer the test is INCOMPLETE.", ""))
        self.refuses(("work", "gg", "third_check"), gg["third_check"].replace("not a blind test", "blind"))

    def test_sum_rule_distinguishes_size_from_error(self):
        data = self.data["no_light"]
        section = finite_card(build.stored(data))
        self.assertNotIn("bounded exception", section)
        detail = section.split("<details")[1]
        for text in ("25 Dec, tightened 11:00 UTC", "all 48 pole tests required",
                     "another program or method", "no bound on its error."):
            self.assertIn(text, detail)
            self.refuses(("no_light", "sum_plan"), data["sum_plan"].replace(text, ""))
        for text in ("above 1% of the largest", "that agrees", "smaller exceptions", "any disagreement keeps the sum closed"):
            self.assertIn(text, detail)
            self.refuses(("no_light", "open_gap"), data["open_gap"].replace(text, ""))

    def test_retry_and_limits_of_new_checks(self):
        card = finite_card(build.stored(self.data["no_light"]))
        public, detail = card.split("<details")
        self.assertNotIn("Two of the 390 were not calculated blind and are being repeated.", public)
        for item in ("On 25 Dec both programs refused", "refused three more runs at 08:52 UTC",
                     "Extra digits failed too", "None counts.", "other faults",
                     "No all-colour finite call", "last two families",
                     "assembly with one exact event definition"):
            self.assertIn(item, detail)
        self.assertNotIn("other 53 groups", card)
        self.refuses(("work", "gg", "status"), "An audit is running.")

    def test_seal_cutoff_and_failed_loop_checks(self):
        page = build.render(self.data, self.perf)
        self.assertIn(f'datetime="{self.data["as_of"]}">{self.as_of:%d %b %Y · %H:%M} UTC', page)
        public, detail = finite_card(page).split("<details", 1)
        self.assertIn('max="453" value="442"', detail)
        for text in ("03:35 UTC on 26 Dec both counting programs selected the same 442 graphs from results sealed by 03:28 UTC",
                     "loop in auxiliary mass", "Both calculations failed to return to the start",
                     "unphysical solutions can amplify rounding", "Insufficient precision measured once",
                     "assumed for seven", "Only successful repeats could establish the cause",
                     "large-mass start", "Extra digits failed too",
                     "second calculation failed the same loop test", "up to 676 binary digits",
                     "Three finished but failed an accuracy test"):
            self.assertIn(text, detail)
        for field, names in (("missing_graphs", ""),
                             ("loop_test", "320 325 542 547 556 564 654 670"), ("last_three", "313 533 535")):
            self.assertEqual(re.findall(r"D(\d+)", self.data["no_light"][field]), names.split())
        for field in ("loop_test", "next_runs", "last_three"):
            self.refuses(("no_light", field), "", None)

    def test_quark_repeats_and_integral_check_are_conditional(self):
        data = self.data["no_light"]
        detail = finite_card(build.stored(data)).split("<details", 1)[1]
        for text in ("175–310 of 312 binary digits", "per stretch", "Sufficiency at the start remains unproved",
                     "Repeats used 468–572 binary digits", "D480 and D526 failed",
                     "last step dropped small terms", "large integrals", "first set", "all 323 integrals",
                     "both calculations with comments", "Errors may change", "changed no reported digit",
                     "Only the inner part reportedly dropped terms", "14 more entries", build.scientific("1.2e-18"),
                     "limit " + build.scientific("1e-9"), "nothing about the starting values",
                     "one unsafe rule", "33 runs", "No sealed result changed"):
            self.assertIn(text, detail)
        for key in ("integral_trial", "integral_summary", "integral_limits", "rechecks", "affected", "first_review"):
            self.refuses(("no_light", key), "", None)
        for key in ("open_status", "schedule", "loop_test", "last_three"):
            self.assertNotIn("26 Dec", data[key])
        for name in ("index.html", "status.json", "DATA.md"):
            source = (build.ROOT / name).read_text().lower()
            for stale in ("if a short test succeeds", "a short test is planned", "26 dec at the earliest",
                          "if it succeeds, the first calculation", "too few digits or added them in the wrong place"):
                self.assertNotIn(stale, source)

    def test_direct_integrals_count_distinct_cases_and_name_shared_inputs(self):
        card = build.stored(self.data["no_light"])
        trial = card.split("<strong>Direct check</strong>")[1].split("<strong>How we count</strong>")[0]
        for term in ("One 500 GeV point",
                     "agree with differential equations", "67 two-loop integrals and finite combinations",
                     "five families (5–7 lines)",
                     "66 agree", "within stated integration error", "about 99% coverage each",
                     "One six-line integral differed by 1.2 stated errors", "A repeat with more points",
                     "random error only", build.words("median about {2e-6}, largest {2.4e-4}"),
                     "No shared code for arithmetic, equations, elimination or series",
                     "definitions, event or choice of integrals", "Most slow integrals omitted",
                     "no eight-line integral or graph coefficient tested", "No graph values",
                     "Shared mistakes", "No digits beyond about four",
                     "four regulator values per integral are not independent"):
            self.assertIn(term, trial)
        for stale in ("48 two-loop integrals", "four families", "normalisation", "58 distinct"):
            self.assertNotIn(stale, trial)

    def test_agreeing_repeats_now_count(self):
        q = self.data["no_light"]
        card = finite_card(build.stored(q))
        public, detail = card.split("<details")
        self.assertIn('max="453" value="442"', detail)
        self.assertNotIn("No valid second value at", detail)
        for term in ("D480 and D526", "Both graphs now count",
                     "This cannot explain the eleven unsealed first values"):
            self.assertIn(term, detail)
        for stale in ("lack accepted second values", "still reads the repair", "Neither graph is counted yet",
                      "uncounted pending review", "outside the count", "1 other repeat", "29–30 Dec", "both sets sealed"):
            self.assertNotIn(stale, card)
        self.refuses(("no_light", "check_summary"), q["check_summary"].replace("{unknown}", "4"))
        shifted = deepcopy(q)
        shifted["checks"]["time"] = "03:36"
        self.assertIn("At 03:36 UTC on 26 Dec", build.stored(shifted))
    def test_warnings_remain_visible_beside_the_bars(self):
        card = finite_card(build.stored(self.data["no_light"]))
        public, detail = card.split("<details", 1)
        for term in ("11 lack a sealed first value", "shared code can hide the same error in both calculations.",
                     "4 graphs lack a blind record for one power",
                     "Older stated errors may change. Required agreement"):
            self.assertLess(detail.index(term), detail.index("First values"))
        self.assertNotIn("we’ll rerun", public)
        self.assertNotIn("afternoon of 25 Dec", detail)
        self.assertNotIn("For 28 bubble graphs", detail)
        self.assertIn("graph × power of N", detail)

    def test_late_blind_repeat_is_now_in_the_count(self):
        page = build.render(self.data, self.perf)
        self.assertNotIn("13:26", page.split('id="log">')[1])
        self.assertNotIn("432/453", page)
        self.assertIn("counts after a blind repeat (25 Dec, 13:26 UTC).", page)
        self.assertEqual(self.data["no_light"]["checks"]["time"], "03:35")

    def test_superseded_reports(self):
        page = build.render(self.data, self.perf)
        for source in (page, (build.ROOT / "status.json").read_text()):
            self.assertNotRegex(source, r"14:00[-–]17:00|18:00[-–]20:00|by 17:00")
            self.assertEqual(source.lower().count("at least six"), 1)
            self.assertIn("reworded 13:51; the first text said at least six", source)
            # The obsolete refusal count is distinct from 11/40 timing points.
            self.assertNotRegex(source, r"(?<!\d)1/40(?!\d)")
            for phrase in ("the author of the first program also wrote", "18:00 utc decision",
                           "the earliest draw is 26 dec", "1 of 40 public", "one refusal in 40",
                           "the tester is revising", "a patch is being released", "graph list and a library", "first program is not approved", "1/21",
                           "two programs agree at four public events", "no sum before 29 dec",
                           "there is no date for the first values", "no new run of the eight graphs has started",
                           "the review is unfinished", "two tests are unfinished", "nine were not calculated blind", "16 lack", "3 need repeats",
                           "we have ordered a blind repeat", "these eight are not counted yet", "after the count</strong>", "a blind repeat is running",
                           "the cause is not known. new start values", "we expect most of the 11",
                           "two events are complete", "two programs agree at two public events",
                           "four further checks are running", "we plan to finish second values by 28 dec",
                           "compare sums on 30 dec", "earliest result 27 dec", "the claim will name them"):
                self.assertNotIn(phrase, source.lower())
        self.assertNotRegex(page.split("Methods and costs")[0].replace("423 sample points", ""), r"(?<![\d.])423(?!\d)")

    def test_event_cost_and_limits(self):
        section = build.stored(self.data["no_light"])
        for stale in ("85,000 CPU s", "24 h on one core", "1.5 h on 16 cores", "2–40%"):
            self.assertNotIn(stale, section)
        for text in ("37 closed paths within limits", "three of eight ε values in one of two sets",
                     "2<sup>−60.6</sup>", "limit 2<sup>−60</sup>", "1,710 CPU s", "separate runs",
                     "500 to 693 GeV", "transport 971", "coefficients 521", "products and insertions 94", "six digits from the starts is under review",
                     "refuse requests for 16 digits", "nine groups", build.scientific("2e-19"),
                     "one ε only", "Shared program, equations and numerators"):
            self.assertIn(text, section)

    def test_follow_up_release_and_second_value_observation(self):
        page = build.render(self.data, self.perf)
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T03:35Z"))
        self.assertEqual(self.as_of.second, 0)
        release, detail = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for text in ("24 Dec 17:10 UTC", "/commit/c8dab662a56e"):
            self.assertIn(text, release)
        self.assertNotIn("09:39 UTC", release)
        for text in ("Python and tests", "Follow-up patch 25 Dec, 09:39 UTC, 42ea38a9047d.",
                     "It clarifies refusals and explains the printed rows. No number changed."):
            self.assertIn(text, detail)
        checks = self.data["no_light"]["checks"]
        self.assertEqual((checks["time"], checks["graphs"], checks["individual"]), ("03:35", 442, 300))
        self.assertIn("Earlier blind repeats · 108 of 109 agree through the finite part", page)
        self.assertNotIn("All 109 agree", page)
        self.assertIn("D168’s earlier direct integration missed " + build.scientific("1e-6")
                      + " with " + build.scientific("1.4e-6") + ", still unexplained despite later agreement.", page)

    def test_duplicate_precision_setting_and_patch(self):
        page = build.render(self.data, self.perf)
        chart = page.split("<figure")[1].split("<details")[0]
        self.assertIn("Use the 25 Dec release from 21:08 UTC or later.", chart)
        self.assertNotIn("Known limits", chart)
        self.assertNotIn("<code>digits</code>", chart)
        details = page.rsplit("Benchmark details", 1)[1].split("</details>")[0]
        for term in ("Give {digits} once at the top level", "beside {points}", "Before the 25 Dec 21:08 UTC patch",
                     "{source_digits} or {warm_digits}", "normal precision without a {digits} block",
                     "Inside {anchor}, {digits} is still silently ignored", "refuse duplicate entries",
                     "{digits} reader cannot parse", "without an anchor (exit 1)", "Two {--digits} options",
                     "{quark-nl1}", "{digits} or any other unknown name inside a point in {oneloop-live}", "exit 2"):
            self.assertIn(build.words(term), details)
        precision = page.split("Precision benchmarks")[1].split("</details>")[0]
        for term in ("Use the 25 Dec release from 21:08 UTC or later.", "Top-level {digits} requests",
                     "Inside {anchor}, {digits} is still silently ignored"):
            self.assertIn(build.words(term), precision)
        for term in ("second patch went public for both channels", "25 Dec at 21:08 UTC (98f451ad61b6)",
                     "138 + 4 + 4 + 3 + 1",
                     "50/50", "10 + 3", "91 page tests"):
            self.assertIn(term, page.split("Python and tests")[1].split("</details>")[0])
        self.refuses(("release", "patch_tests"), "", None)
        self.refuses(("request_errors",), "", None, "Only exit 1.")
        self.refuses(("duplicate_policy",), "Give {digits} once.")
        self.refuses(("duplicate_policy",), "", None)
        self.assertIn(build.words(self.data["release"]["patch"]), page.split("Python and tests")[1].split("</details>")[0])
        self.refuses(("duplicate_digits",), "", "Use once.")
        self.refuses(("release", "patch"), "", None)

    def test_errors_and_nonplanar_case(self):
        section = build.stored(self.data["no_light"])
        folded = " ".join(re.findall(r"<details.*?</summary>(.*?)</details>", section, re.S))
        for phrase in ("about 0.1%", "11-fold", "D272 and D279", "fixed 24 Dec",
                       "D328 had correct poles but a wrong finite part", "missed D169 and D293",
                       "D472 agrees from two starts",
                       "Shared reduction, numerator and routing", "refusal"):
            self.assertIn(phrase, folded)

    def test_family_survey_accounts_for_open_graphs(self):
        section = build.stored(self.data["no_light"])
        self.assertNotIn('class="survey"', section)
        self.assertNotIn("Earlier family survey", section)
        self.assertEqual(self.data["no_light"]["survey"]["groups"], [
            ["Starting terms available", 40, 36, 525], ["One more known integral", 31, 20, 350],
            ["Region with one soft loop", 12, 97, 254], ["Other formulas", 16, 35, 230]])
        field = ("no_light", "survey")
        self.refuses(field + ("total",), 100, False)
        self.refuses(field + ("groups",), [], "bad")
        self.refuses(field + ("groups", 0), ["bad", 1], [False, 40, 36, 525])
        self.refuses(field + ("groups", 0, 0), "", "Other formulas")
        for column in (1, 2, 3):
            self.refuses(field + ("groups", 0, column), 17, True, -1, 3.5)

    def test_open_graphs_and_costs(self):
        folded = finite_card(build.stored(self.data["no_light"])).split("<details")[1]
        for phrase in ("88 of 88 integral groups",
                       "13 of 63 further families tried", "50 untried", "111 graphs", "only for 87 graphs",
                       "4,800 CPU s",
                       "Four released graphs reproduced", "Shared numerators untested", "D1327",
                       build.scientific("3e-24"), build.scientific("5e-18")):
            self.assertIn(phrase, folded)

    def test_starting_integral_audit(self):
        section = build.stored(self.data["no_light"])
        for phrase in ("Starting integrals · audit accepted after instruction changes", "missing graph can escape all internal checks"):
            self.assertIn(phrase, section)

    def test_no_precision_table_in_research(self):
        page = build.render(self.data)
        works, research = page.split('id="underway">')
        self.assertEqual(works.count('class="requests"'), 1)
        self.assertNotIn('class="requests"', research)
        self.assertNotIn('class="precision"', research)
        self.assertNotIn('class="energies"', research)
        self.assertNotIn('class="digits"', research)

    def test_digits_require_complete_rows(self):
        self.refuses(("digits", "rows"), None, [[]], ["not a row"])
        self.refuses(("digits", "rows", 0), [], ["full_virtual", "quarks", 2])
        self.refuses(("digits", "notes"), [" "], [None])

    def test_top_loop_distinguishes_prior_errors_and_current_goal(self):
        q = self.data["no_light"]
        visible, fold = build.top_card(q).split("<details")
        doc = (build.ROOT / "DATA.md").read_text()
        self.assertIn("With the old error estimates, 8/9", fold)
        self.assertNotIn("8/9", visible)
        self.assertIn("new error rule", q["gluon_poles"]["raised"])
        self.assertNotIn("14% at the simple pole", q["gluon_poles"]["replacements"])
        checks = {
            "top_limit": ("Page 158", "earlier relative error estimates", "inherit errors", "missing types",
                          "{1.1e-8}", "recalculating", "published digits",
                          "cannot resolve", "{d33}"),
            "top_budget": ("500 GeV", "two families", "156 graphs", "{1e-11} GeV⁻²",
                           "3/2 on each integral error", "rounded event",
                           "rounding along the path in η. We have not measured this rounding. It could exceed the total."),
            "top_runs": ("no proof of accuracy", "no independent check", "measuring",
                         "No graph has a measurement of rounding along the path in η.",
                         "189 of the 205 entries in the error table", "at least part of the path", "about 94 digits",
                         "one graph and one colour power", "rounding error larger than the total above",
                         "even larger than our goal", "We have ordered repeats with longer numbers."),
            "top_goal": ("full finite quark result", "{6e-10} GeV⁻²", "factor of 3/2", "no single line above",
                         "{6e-11} GeV⁻²", "after seeing the sizes", "before opening any value",
                         "owner has yet to approve", "only to pole tests"),
        }
        for key, terms in checks.items():
            self.assertIn(build.words(q[key]), visible if key == "top_budget" else fold)
            for term in terms:
                self.refuses(("no_light", key), q[key].replace(term, ""))
        for text in (doc, build.render(self.data, self.perf), (build.ROOT / "status.json").read_text()):
            for stale in ("252 of 337", "252 of the 337", "85 still lack", "1e-6 GeV^-2", "{1e-6} GeV⁻²",
                          "10⁻⁶ GeV⁻²", build.scientific("1e-6") + " GeV⁻²", "1.4e-10", "1.4 × 10⁻¹⁰",
                          build.scientific("1.4e-10"), "14% at the simple pole", "79 charts", "17 old settings",
                          "throughout", "about 16 million", "again 3.2", "one step used fewer bits",
                          "14 entries provisional", "8/9 finite parts agree within", "12 of 205 runs",
                          "A check of single lines with a closed top loop"):
                self.assertNotIn(stale, text)

    def test_one_top_loop(self):
        card, folded = build.top_card(dict(self.data["no_light"], third_event=None)).split("<details")
        self.assertEqual(folded.count('scope="row"'), 6)
        for text in ("156 graphs", "arXiv:2402.03301", "no public call for a new event",
                     "Third event in calculation",
                     "5/6", "The cause is not known.", "differs by 3.1 summed errors.", "0.39", "0.81", "0.53",
                     build.TERMS["CF"], build.TERMS["CA"], build.TERMS["d33"]):
            self.assertIn(text, card + folded)
        self.assertNotIn("—", card)
        self.assertNotIn("≤ 3", card)
        for err in ("6.8e-5", "2.7e-4", "6.5e-5"):
            self.assertIn(build.scientific(err), folded)
        self.assertIn(build.scientific("1.1e-8"), folded)
        self.assertIn("published digits limit the comparison", folded)
        self.refuses(("no_light", "finite", 0), [1, "CF", None, None])
        for gap in ("2.0e-4", "3.3e-5", "3.9e-4", "1.2e-4"):
            self.assertIn(build.scientific(gap), folded)
        self.assertEqual(folded.count('class="differs"'), 1)
        differs = folded.split('class="differs"')[1].split("</tr>")[0]
        self.assertIn(build.TERMS["d33"], differs)
        self.assertIn("3.13", differs)
        for text in ("not seen the published values",
                     "independent weights", build.scientific("5e-10"), "16 graphs", "cannot resolve"):
            self.assertIn(text, folded)
        self.refuses(("no_light", "finite"), [], [None] * 6)
        self.refuses(("no_light", "finite", 2, 3), None, 2.9, 3.5, False)
        self.refuses(("no_light", "finite", 3, 2), None, "unknown")
        self.refuses(("no_light", "finite", 4, 1), "CF")
        self.refuses(("no_light", "finite", 5, 3), 4.0, -1, float("inf"))

    def test_third_event_is_complete_or_absent(self):
        rows = self.data["no_light"]["third_event"]
        self.refuses(("no_light", "third_event"), False, [], rows[:2], rows * 2, rows[::-1],
                     [*rows[:2], [2, "d33", "1e-4", 3.0, "1e-4"]])
        self.refuses(("no_light", "third_event", 2, 3), None, 3.1, True)
        self.refuses(("no_light", "third_event", 0, 4), None, "unknown", 0)
        self.refuses(("no_light", "third_time"), None, "26:10")
        self.refuses(("no_light", "third_news"), None, "")
        self.refuses(("no_light", "third_notes"), None, "")
        data = deepcopy(self.data)
        data["no_light"]["third_event"] = None
        page = build.render(data, self.perf)
        self.assertIn("Third event in calculation", page)
        for text in ("8/9 finite parts", "8/9", "21:39", "At event 3"):
            self.assertNotIn(text, page)

    def test_published_third_event(self):
        page = build.render(self.page_of_last_night(), self.perf)
        self.assertNotIn("Third event in calculation", page)
        latest = page.split("<aside>")[1].split("</aside>")[0].split("</li>")
        self.assertIn("FAIL", latest[0])
        self.assertIn(build.words("Gluon poles · {N5} (no closed top loop) · PASS at 500 and 693 GeV on 30 December."), latest[1])
        self.assertIn(build.words("Quarks · {n0} at 500 GeV · first complete finite number on 30 December, provisional."), latest[2])
        log = page.split('id="log">')[1]
        self.assertIn("<time>21:39</time><span>Eight of nine top-loop finite parts agree.", log)
        self.assertLess(log.index("21:39"), log.index("20:42"))
        self.assertLess(log.index("21:39"), log.index("21:26"))
        card, notes = build.top_card(self.data["no_light"]).split("<details")
        self.assertIn("Gap / summed errors", notes)
        self.assertIn("denotes the coefficient of that name in arXiv:2402.03301", notes)
        self.assertIn("The author of the second assembly had seen the published values but not our first sum.", notes)
        self.assertIn("With the old error estimates, 8/9 finite parts agreed within 3 summed errors across three published events.", notes)
        self.assertIn("On the size of our own errors see “Checks against published numbers”", notes)
        self.assertIn(build.words("Using the old errors at event 1, {d33} differs by 3.1 summed errors. The cause is not known."), card)
        for phrase in ("16 graphs", build.scientific("1.4e-9"), "a second assembly", "convention shared",
                       "21:36 UTC", "21:37–21:39", "cannot resolve it", "published digits"):
            self.assertIn(phrase, notes)
        expected = [
            ("2.1e-6", "6.8e-5", "0.03"), ("5.1e-5", "2.7e-4", "0.19"), ("2.0e-4", "6.5e-5", "3.13"),
            ("3.3e-5", "8.3e-5", "0.39"), ("3.9e-4", "4.8e-4", "0.81"), ("1.2e-4", "2.3e-4", "0.53"),
            ("1.2e-5", "2.4e-5", "0.49"), ("1.6e-4", "2.5e-4", "0.66"), ("3.3e-4", "3.2e-4", "1.03")]
        rows = notes.split('scope="row">')[1:]
        self.assertEqual(len(rows), 9)
        for row, (gap, error, ratio) in zip(rows, expected):
            self.assertIn(f'<td>{build.scientific(gap)}</td><td>{build.scientific(error)}</td><td>{ratio}</td>', row)

    def test_internal_build_update_is_absent_from_methods(self):
        self.assertNotIn("tools", self.data)
        self.assertNotIn("GammaLoop PR #471", build.stored(self.data["no_light"]))

    def test_log_order(self):
        morning = {"date": self.as_of.date().isoformat(), "period": "Morning"}
        early = {"date": morning["date"], "time": "00:53"}
        self.assertGreater(build.sort_time(morning), build.sort_time(early))
        self.assertLess(build.entry_time(morning), build.entry_time(early))
        log = build.logbook(self.data, self.as_of)
        visible, other = log.split("<details")
        self.assertEqual(visible.count("<li>"), 1)
        for group in (*visible.split("<h4>")[1:], other.split(">24 Dec 2026</h4>")[1].split(">23 Dec")[0]):
            times = [e.split("</time>")[0] for e in group.split("<time>")[1:]]
            self.assertEqual(times, sorted(times, reverse=True))
        self.assertIn(">22:30<", visible)
        self.assertIn(">11:14<", other)
        self.assertIn(">10:16<", other)
        self.assertIn(">09:23<", other)
        self.assertIn(">04:04<", other)
        self.assertIn(">12:00<", other)
        self.assertIn(">22:43<", other)
        for phrase in ("Two-loop poles released", "D472 repeated", "Gluon rehearsal complete",
                       "210 nonzero leading-colour graphs", "D169 and D293 corrected",
                       "18:02</time>", "10:07</time>", "09:46</time>", "stricter test failed",
                       "all 1,696 values agree", "stricter failure unexplained"):
            self.assertIn(phrase, other)
        self.assertIn("Quark package ready", other)
        self.assertIn("One loop released for new events", other)
        self.assertNotIn("No third test", log)
        self.refuses(("log", 0, "priority"), -1, "first")
        self.assertIn("No changes recorded", build.latest(self.data, self.now + timedelta(hours=24)))

    def test_failed_test_stays_in_the_headlines_after_a_day(self):
        for hours in (0, 12, 20):
            news = build.latest(self.data, self.now + timedelta(hours=hours))
            with self.subTest(hours=hours):
                self.assertIn('href="#gg">FAIL · 24 Dec blind gluon test. Second test: INCOMPLETE.', news.split("</li>")[0])
                self.assertEqual(news.count("FAIL ·"), 1)

    def test_first_screen_news(self):
        data = self.page_of_last_night()
        data["log"].insert(0, dict(date="2026-12-24", time="20:44", priority=2, highlight="Later", text="Later"))
        page = build.render(data, self.perf)
        latest = page.split("<aside>")[1].split("</aside>")[0]
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn('href="#gg">FAIL · 24 Dec blind gluon test. Second test: INCOMPLETE.', latest.split("</li>")[0])
        first = page.split('id="log">')[1].split("</li>")[0]
        self.assertIn("<time>20:42</time>", page)
        self.assertIn(build.words("Gluon poles · {N5} (no closed top loop) · PASS at 500 and 693 GeV on 30 December."), latest.split("</li>")[1])
        self.assertIn(build.words("Quarks · {n0} at 500 GeV · first complete finite number on 30 December, provisional."), latest.split("</li>")[2])
        self.assertNotIn("390 second values", latest)
        self.assertNotIn("Quarks", latest.split("</li>")[0])
        self.assertNotIn("gluon", latest.split("</li>")[2])
        self.assertNotIn("version 6.1", latest)
        self.assertEqual(page.count("2,035 graph values"), 1)
        self.assertEqual(page.count("2,879"), 1)
        self.assertIn("2,879 rows", self.data["work"]["gg"]["dress"])
        check = self.data["work"]["gg"]["public_check"]
        self.refuses(("work", "gg", "public_check"), "2,035 graph values agree.",
                     check.replace("2,035", "2,879"), check.replace("incomplete", "complete"))
        comparison = next(i for i, entry in enumerate(self.data["log"])
                          if entry["date"] == "2026-12-25" and entry.get("time") == "08:35")
        self.refuses(("log", comparison, "highlight"), "Three undecided.",
                     self.data["log"][comparison]["text"].replace("2,035", "2,879"))
        self.refuses(("log", comparison, "text"), "At a public event, three undecided.",
                     "Gluon programs agreed at a public event, not a blind test (3 undecided).")
        self.assertNotIn("Later", first)
        # These words stand only in the note of the new random events: their integrals are calculated, their sums are not formed.
        self.assertEqual(page.count("No sum yet"), sum((r["note"] or "").startswith("No sum yet") for r in build.read_left()["running"]) * 2)
        for stale in ("group calculation running", "Two of 214", "172 of 214", "14 of 15 done",
                      "Package planned", "D472 expected", "Phase two written", "Not yet public", "Not yet released",
                      "10 of 15 sealed", "last step for 11", "Final test running", "audit the package started"):
            self.assertNotIn(stale, page)

    def test_news_and_log_name_the_partial_results(self):
        page = build.render(self.data, self.perf)
        log = page.split('id="log">')[1]
        self.assertIn("FAIL · 24 Dec blind gluon test. Second test: INCOMPLETE.", page.split("<aside>")[1].split("</aside>")[0])
        # Headlines live 24 hours: that of the first quark number is read at the clock of 00:33 UTC.
        latest = build.render(self.page_of_last_night(), self.perf).split("<aside>")[1].split("</aside>")[0]
        self.assertIn("One event, not a cross section. 22 lines have no usable second value, and for 20 more it is too weak to count (state of 30 December, 11:10 UTC; since midnight, 31 December, all of these have an agreeing second value). The value is not shown.", latest)
        self.assertNotIn("16 entries missing", latest)
        self.assertIn("Leading colour · test conditions met, not public.", log)
        self.assertIn("20:03</time><span>All colours (500 GeV) · 93 of 126 quark graphs, first values.", log)
        self.assertIn("after stated errors had been seen.", log)
        visible = log.split("<details")[0]
        self.assertIn("<time>22:08</time><span>Second gluon program · 16-digit rounding error", log)
        self.assertIn("<time>22:55</time><span>The first pole test of the sum left 31 graphs open.", log)
        for time in ("00:04", "02:15", "02:41", "04:05", "04:17", "04:22", "04:30", "04:33", "04:58"):
            self.assertIn(f"<time>{time}</time>", log)
        for t in ("06:50", "06:55", "07:10"):
            self.assertIn(f"<time>{t}</time>", log)
        self.assertIn("05:00</time><span>We found the cause of the 25 Dec 04:33 UTC refusal. No accepted result was affected.", log)
        self.assertIn("04:33</time><span>We refused the last step for four quark graphs.", log)
        self.assertIn("05:15</time><span>We finished four more all-colour quark graphs. 115/126", log)
        self.assertIn("02:41</time><span>At 500 GeV, 111 of 126 new graphs had first values.", log)
        self.assertIn("05:28</time><span>All 40 blind quark repeats agreed.", log)
        self.assertEqual([v.split("</time>")[0] for v in visible.split("<time>")[1:]],
                         [e["time"] for e in self.data["log"] if not e.get("folded")][:2])
        self.assertIn("06:47</time><span>For gluons at 500 GeV, the two-loop part without a light-quark loop has its first complete number", log)
        self.assertIn("04:37</time><span>Gluons · 114 of the last 134 graphs at 500 GeV have arrived", log)
        self.assertIn("03:23</time><span>Gluons · 106 of the last 134 graphs at 500 GeV have arrived", log)
        self.assertIn("00:33</time><span>Gluons · 98 of the last 134 graphs at 500 GeV have arrived", log)
        self.assertIn("20:39</time><span>Gluons · 52 of the last 134 graphs at 500 GeV have arrived", log)
        self.assertIn("17:26</time><span>Correction, 30 December: this page said that in 1,727 of 2,063", log)
        self.assertIn("The numerators of 2,199 graphs were formed a second time, and all agree modulo two large prime numbers.", log)
        self.assertIn("13:08</time><span>Correction, 30 December: this page said that six of nine finite parts agree", log)
        self.assertIn("11:21</time><span>Correction, 30 December: one of the two programs", log)
        self.assertIn("07:16</time><span>Gluons · 2,911 of 3,077 graphs", log)
        self.assertIn("06:17</time><span>Gluons · New forecast", log)
        self.assertIn("06:00</time><span>Gluons · 2,909 of 3,077 graphs", log)
        self.assertIn("5 of 108 sums at 500 GeV are above it", log)
        self.assertIn("said too little", log)
        self.assertIn("04:27</time><span>Quarks · Correction: 541, not 553, of the 630 lines", log)
        self.assertIn("checked only afterwards or not one by one (sentence widened at 06:00 UTC)", log)
        self.assertIn("04:03</time><span>Quarks · corrected at 04:27 UTC, see there · 553 of 630 lines", log)
        other = log.split("<details")[1]
        self.assertIn("03:35</time><span>Quarks without closed loops · 442/453 graphs with two agreeing values, previously 431.", other)
        self.assertIn("02:27</time><span>Second gluon program · wrong logarithm branch at one sample point.", other)
        self.assertIn("23:12</time><span>Direct integration · 500 GeV. 66/67 two-loop integrals inside the stated error.", other)
        self.assertIn("One differed by 1.2 stated errors, prompting a repeat. It agrees, testing random error only.", other)
        self.assertIn("21:08</time><span>Second patch released.", other)
        self.assertIn("22:01</time><span>Quarks · 58 direct comparisons cover 55 distinct integrals "
                      "and combinations across five families.", other)
        self.assertIn("20:50</time><span>Quarks · second calculation’s last step agrees to 67 digits, "
                      "up from 21 (first set, 323 integrals).", other)
        self.assertIn("21:45</time><span>D480 and D526 had agreeing second values. The count stayed at 431 pending review.", other)
        self.assertNotIn("21:45</time>", visible)
        self.assertIn("21:36</time><span>In a rehearsal the second gluon program refused the event of the failed test. "
                      "One of 407 stated errors was 3 percent above the limit.", other)
        self.assertIn("17:25</time><span>Correction: we misattributed 128 graphs in the second gluon program "
                      "to the first’s author. Another agent wrote them.", other)
        self.assertIn("17:15</time><span>We set a provisional date for the second blind gluon draw. See 26 Dec, 05:02.", other)
        self.assertIn("15:28</time><span>Quarks · Insufficient precision measured in 1/8 runs. Eight repeats since 15:14 and 15:31. No result yet.", other)
        self.assertIn("13:08</time><span>431/453 quark second values (results sealed by 12:49). "
                      "Two internal counting programs name the same graphs.", other)
        self.assertIn("12:53</time><span>Correction after a full check: "
                      "for nine of the 390 second values no blind calculation was on record.", other)
        self.assertIn("10:14</time><span>Correction: 357/453 second values by our own rule, not 396.", other)
        self.assertEqual([v.split("</time>")[0] for v in other.split("<time>")[1:231]],
                         ["22:57", "22:42", "22:14", "20:48", "20:15", "19:50", "17:29", "16:59", "15:46", "14:36", "14:14", "14:10", "12:50", "12:46", "12:43", "11:35", "11:30", "11:05", "09:38", "09:26", "08:42", "08:32", "08:30", "07:02", "07:01", "06:10", "06:07", "05:29", "05:06", "05:02", "04:33", "03:59", "03:40", "03:22", "03:04", "02:57", "00:49", "00:10", "00:09", "23:58", "23:49", "23:30", "22:52", "22:49", "22:40", "22:40", "22:31", "22:31", "22:31", "19:59", "19:59", "19:59", "19:55", "19:45", "19:05", "18:16", "18:13", "18:00", "18:00", "18:00", "17:57", "17:30", "16:37", "16:17", "16:07", "15:52", "15:37", "15:16", "15:13", "14:32", "14:32", "14:00", "13:52", "13:51", "10:57", "10:29", "10:29", "06:47", "04:37", "03:23", "00:33", "20:39", "17:26", "13:08", "11:21", "07:16", "06:17", "06:00", "04:27", "04:03", "03:33", "02:11", "01:41", "22:30", "11:14", "10:16", "09:23", "04:04", "03:38", "20:30", "20:20", "19:55", "17:56", "13:30", "13:07", "12:49", "12:33", "12:15", "12:13", "12:13", "11:10", "08:03", "", "16:15", "16:10", "15:50", "12:00", "09:15", "23:21", "23:20", "22:43", "22:28", "22:20", "22:02", "21:56", "21:32",
                          "19:55", "18:00", "17:58", "17:12", "16:58", "16:55", "16:44", "16:26", "16:25", "16:12", "16:06", "15:56", "15:47", "13:19", "13:07", "12:51", "12:50", "12:33", "12:31", "12:14", "12:03", "11:43", "11:41", "11:12",
                          "10:51", "10:47", "10:36", "10:32", "10:10", "09:56", "09:48", "09:45", "09:26", "08:45", "08:43", "08:40", "08:38", "07:12", "06:55", "06:55", "06:33", "06:26", "06:11", "05:34", "05:28", "05:10", "05:02", "04:48", "04:42", "04:08", "03:47", "03:35", "02:43",
                          "02:27", "01:43", "01:04", "23:57", "23:36", "23:12", "22:35", "22:03", "22:01",
                          "21:45", "21:36", "21:08", "21:05", "20:50", "20:25", "20:25", "20:02", "19:49", "18:58",
                          "18:14", "18:05", "18:05", "17:46", "17:40", "17:25", "17:16", "17:15", "17:00",
                          "16:34", "16:10", "15:28", "15:03", "14:33", "14:21",
                          "14:13", "14:09", "14:08", "13:08", "13:02", "13:02", "12:53", "12:48", "12:04",
                          "12:04", "11:55", "11:35", "11:22", "11:00", "10:51", "10:30", "10:15"])
        for text in ("18:05</time><span>D480 and D526: the loss occurs in the last step at the physical point.",
                     "We are checking whether it affects accepted second values.", "39 source files", "At 17:40 the patch was under review. Released at 21:08.", "A repeat was requested", "blind comparison",
                     "D480 and D526", "refusal at 613 GeV explained", "203 graphs on its list",
                     "reworded 13:51; the first text said at least six of the 390 were not calculated blind"):
            self.assertIn(text, other)
        self.assertIn("14:33</time><span>Short test of the likely cause for eight of the last 11 quark graphs failed. "
                      "More digits in the series change nothing. Next test: longer numbers in the arithmetic "
                      "(that test succeeded, see 15:28). No date for first values.", other)
        self.assertIn("13:02</time><span>A quick repair of the failed test for eight of the last 11 quark graphs "
                      "did not work. Likely cause: too few digits on the path. New runs are planned after a short test "
                      "(that test failed, see 14:33; new measurement 15:28).", other)
        self.assertIn("13:02</time><span>Gluon rehearsal at 1.6 TeV close to a plane with the beam "
                      "(place corrected 14:46). The event was not passed.", other)
        self.assertIn("14:21</time><span>The corrected first gluon program refused a public event at 613 GeV "
                      "and returned no numbers.", other)
        self.assertIn("14:08</time><span>Audit of the second gluon program complete. No loss of digits found in sampled graphs. "
                      "Two gaps in stated errors. No approval.", other)
        self.assertIn("14:09</time><span>The planned blind gluon test ends at 1415 GeV, or 943 GeV near the beam", other)
        self.assertIn("14:13</time><span>The two gluon programs agree on all 407 graphs at a fourth public event, "
                      "with the Higgs near the beam at 885 GeV. Not a blind test.", other)
        self.assertIn("12:48</time><span>Blind repeat of twelve bubble graphs finished, sign included.", other)
        self.assertIn("(nine after the full check, 12:53)", other)
        self.assertIn("12:04</time><span>423/453 quark second values under the stricter rule, counted by two internal programs.", other)
        self.assertEqual(other.count("nine of these had no blind value on record, see 12:53"), 2)
        self.assertIn("(failed again, see 13:02)", other)
        self.assertIn("11:55</time><span>The corrected first gluon program completed two public events and agrees "
                      "with the second. A rehearsal, not a blind test. Not approved.", other)
        self.assertIn("11:35</time><span>Third gluon calculation agrees with the second program and the older "
                      "first program on 203 graphs at one public event. Not a blind test.", other)
        self.assertIn("11:00</time><span>Rule for opening the sum tightened after an independent check. "
                      "Two graphs must be repeated blind. (nine had no blind value on record after the full check, see 12:53)", other)
        self.assertIn("10:51</time><span>A second program confirms the count of 390/453.", other)
        self.assertEqual(page.count("confirms"), 1)
        self.assertIn("10:30</time><span>Second values: 390/453 after 33 new independent calculations.", other)
        self.assertIn("10:15</time><span>Second gap in the safety control of the first gluon program. No wrong number found.", other)
        self.assertIn("follow-up patch. No number changed.", other)
        self.assertIn("09:28</time><span>396/453 quark second values (counted too generously, corrected 10:14).", other)
        self.assertIn("Safety control gap in corrected first gluon program. No wrong number found.", other)
        for time in ("08:52", "08:35", "08:17", "08:01", "07:37"):
            self.assertIn(f"<time>{time}</time>", other)
        self.assertIn("08:17</time><span>385/453 quark second values (counted too generously, corrected 10:14).", other)
        self.assertIn("They are being repeated with more digits.", other)
        self.assertIn("Older first and v7.0 gluon programs showed no disagreement", other)
        self.assertIn("2,035 graph values at a public near-beam event, not a blind test. "
                      "Three undecided, so the event counts as incomplete.", other)
        self.assertNotIn("04:58", visible)
        self.assertIn("04:58</time><span>Second values: 27 of 27 graphs agree.", log.split("<details")[1])
        self.assertIn("All 62 starting values agree to more than 40 digits. This tests only the starting values.", log)
        limit = "We know of no accepted result that a wrong branch moved beyond its stated error."
        self.assertEqual(page.count(limit), 1)
        # Keep the old branch claim out. Allow only these two scoped cautions.
        remaining = page.replace("So far the exact check has found no wrong value in our real integrals. That is no proof.", "", 1)
        remaining = remaining.replace("These are estimates, not bounds or evidence of wrong values.", "", 1)
        # Wrong values in the second event, found before anything was built on them.
        found = "Three groups had wrong values at first, were calculated again and are in these counts."
        self.assertEqual(remaining.count(found), 1)
        remaining = remaining.replace(found, "")
        self.assertNotIn("wrong value", remaining.lower())
        # The sentence on the direct program stands in the log only.
        self.assertEqual(page.count(build.LOST_TERMS), 1)
        page = page.replace(build.LOST_TERMS, "")
        for phrase in ("repaired", "05:05", "may slip", "rerunning that step", "13 faulty sets"):
            self.assertNotIn(phrase, page.lower())
        constants = log.split("<time>23:35</time>")[1].split("</li>")[0]
        for phrase in ("top mass, field and strong-coupling constants from scratch",
                       "All coefficients agree with the literature", "strong-coupling check was not blind",
                       "This tests only the constants. No amplitude claim follows"):
            self.assertIn(phrase, constants)
        self.assertIn("<time>21:26</time><span>Blind third calculation agrees with the first", log)
        self.assertLess(log.index("<time>21:26"), log.index("<time>20:42"))
        self.assertIn("contradicts the second on four graphs at one event.", log)
        self.assertIn("<time>14:11</time><span>" + build.words(
            "Two-loop poles released with 1–130 digits (gg HV and {qq} {n1}; not full {qq})."), log)
        groups = build.words("Quark {n0} leading colour · 15 groups (102 of 214 graphs) in one call at new events, unreleased.")
        self.assertIn("<time>14:50</time><span>" + groups, log)

    def test_detail_entries_across_midnight(self):
        log = build.render(self.data, self.perf).split('id="log">')[1]
        visible, folded = log.split("<details")
        self.assertIn("Other entries", folded)
        self.assertNotIn("<time>00:04", visible)
        self.assertNotIn("<time>23:17", visible)
        today, yesterday = folded.split("25 Dec 2026</h4>")[1].split("24 Dec 2026</h4>")
        for phrase in ("00:04", "eleven starting values of the last two families", "separate programs",
                       "45 digits", "Six of them are tested by no equation", "One value of ε, one starting mass"):
            self.assertIn(phrase, today)
        self.assertIn("<time>23:17</time><span>All colours · five graphs sealed in the largest open family "
                      "(separate program). Control D724 matches its public value to 30 digits.", yesterday)
        for retired in ("Cores back", "Second quark graph generator in work", "Joining both leading-colour parts",
                        "second session"):
            self.assertNotIn(retired, log)
        self.refuses(("log", 0, "folded"), 1, "true", None)
        self.refuses(("log", 0, "time"), "24:00", "00:60")

    def test_new_day_headlines_and_dated_observations(self):
        page = build.render(self.page_of_last_night(), self.perf)
        latest = page.split("<aside>")[1].split("</aside>")[0]
        self.assertIn("Latest developments", latest)
        self.assertNotIn("Last 24 hours", latest)
        self.assertIn("Second test: INCOMPLETE", latest)
        self.assertIn("FAIL · 24 Dec blind gluon test", latest)
        self.assertIn(build.words("Gluon poles · {N5} (no closed top loop) · PASS at 500 and 693 GeV on 30 December."), latest)
        self.assertNotIn("16 entries missing", latest)
        self.assertIn("first complete finite number on 30 December, provisional", latest)
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T06:34Z"))
        visible, folded = page.split('id="log">')[1].split("<details")
        self.assertIn("Last 24 hours", visible)
        self.assertEqual(visible.count('aria-label="Last 24 hours"'), 2)
        self.assertIn("30 Dec 2026", visible)
        self.assertIn("29 Dec 2026", folded)
        self.assertIn("22:30</time><span>Our stated errors were too small.", folded)
        self.assertIn("26 Dec 2026", folded)
        self.assertNotIn("25 Dec 2026", visible)
        self.assertNotIn("<time>03:32</time>", folded)
        for clock, line in (("03:47", "Two further rules"), ("02:43", "A newcomer scored 30 tests by hand"),
                            ("01:43", "upper energy limit falls from 1415 to 1320 GeV"),
                            ("01:04", "earlier simulation. See 05:34"), ("23:57", "limit 0.0148"),
                            ("23:36", "ninth public event, 477 GeV"), ("22:35", "Three light-quark triangles")):
            entry = folded.split(f"<time>{clock}</time>")[1].split("</li>")[0]
            self.assertIn(line, entry)
            self.assertNotIn(f"<time>{clock}</time>", visible)
        for key in ("further_rules", "fault", "repairs"):
            self.assertNotRegex(self.data["work"]["gg"][key], r"\b(?:kit|sheet|node|dilogarithm|square root)\b")

    def test_steward_qualifications_match_the_earlier_review(self):
        public, methods = finite_card(build.stored(self.data["no_light"])).split("<details")
        self.assertIn("shared code can hide the same error in both calculations.", methods)
        self.assertIn("Both calculations share equations", methods)
        self.assertIn("In 73 cases the two calculations share numerator algebra", methods)
        self.assertIn("123 share equations", methods)
        direct = methods.split("<strong>Direct check</strong>")[1].split("<strong>How we count</strong>")[0]
        gg = self.data["work"]["gg"]
        card, trials = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertIn("no agreement may be claimed", card)
        self.refuses(("work", "gg", "deadlines"), gg["deadlines"].replace("40 hours for the second draw and runs", ""))
        doc = (build.ROOT / "DATA.md").read_text()
        self.assertIn("For many graphs both calculations share code", doc)
        self.assertIn("40 hours for the second draw and runs", doc)
        for text in (direct, doc):
            self.assertIn("The largest open family still awaits comparison.", text)
        for text in (trials, doc):
            self.assertIn("all planned public events and all three settings", text)
            self.assertIn("cannot rule out faults at other events", text)
        self.assertNotIn("<time>04:26</time>", build.logbook(self.data, self.as_of))

    def test_accepted_trial_has_a_branch_failure_and_a_measured_effect(self):
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T04:49Z"))
        gg = self.data["work"]["gg"]
        card, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        doc = (build.ROOT / "DATA.md").read_text()
        for text in (fold, doc):
            self.assertIn("We know of no accepted result that a wrong branch moved beyond its stated error.", text)
            self.assertNotIn("no incorrect result that was accepted", text)
            self.assertNotIn("no accepted wrong value", text)
        for text in (fold, doc):
            for phrase in ("smoothness check for", "21 other public runs",
                           "below about one part in a thousand, including the one at 1220 GeV",
                           "At 1220 GeV, inside the test range", "Only the former has failed in a real run so far",
                           "3 and 5 integration nodes of two sample points in the first setting", "stated error gave no warning",
                           "all planned public events", "changed only three sample points", "two at 1220 GeV",
                           "1220 GeV", "mistakes common to both versions"):
                self.assertIn(phrase, text)
            self.assertNotIn("Neither is known to have failed in a real run", text)
            for stale in ("No other point among the 141", "3 of 10,818", "direct calculation is under way", "one estimated at 1220 GeV"):
                self.assertNotIn(stale, text)
        self.assertNotIn("estimate", gg["further_rules"].lower())
        self.assertIn(build.words("about {2e-16} of graph size (limit for differences {1e-6})"), fold)
        self.assertIn("about 2 × 10⁻¹⁶ of graph size (limit for differences 10⁻⁶)", doc)
        visible, folded = build.logbook(self.data, self.as_of).split("<details")
        self.assertNotIn("<time>04:42</time>", visible)
        update = folded.split("<time>04:42</time>")[1].split("</li>")[0]
        self.assertIn("One of the two further rules also failed in an accepted public trial (1220 GeV), "
                      "at two sample points. At 04:49 UTC we measured an effect of at most about " + build.scientific("2e-16")
                      + " of graph size.", update)
        earlier = folded.split("<time>03:47</time>")[1].split("</li>")[0]
        self.assertIn("at artificial sample points. Neither was known to have failed in a real run. See 04:42.", earlier)

    def test_draw_and_earlier_error_scales(self):
        gg = self.data["work"]["gg"]
        public, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertNotIn("0/20 on 26 Dec", public)
        self.assertNotRegex(public.replace("(24 December)", ""), r"[()\[\]]")
        for term in ("60.0 minutes", "Preliminary check",
                     "08:00 UTC on 30 Dec", "changed only three sample points",
                     "refuses energies above 3.5 times", "D0407 and D0408 the second program’s stated errors",
                     build.scientific("3e-3") + " to " + build.scientific("3e-4"), "both too large",
                     "below " + build.scientific("1e-10") + " at the finest setting",
                     "D1032, D1035, D1036 and D1037", "1.4 to 1.9 times the limit for stated errors",
                     "The estimates may be too large or the calculation imprecise"):
            self.assertIn(term, detail)
        for key, term in (("fault", "second program only"), ("reruns", "no accepted result that a wrong branch moved beyond its stated error"),
                          ("status", "No approval or guarantee"),
                          ("timing", "26 cores"), ("event", "407 graphs agree"),
                          ("further_rules", "3 and 5 integration nodes"), ("reruns", "{2e-16}"),
                          ("further_rules", "stated error gave no warning"),
                          ("reruns", "all planned public events"), ("reruns", "mistakes common to both versions"), ("open_repair", "finite distance"),
                          ("needed", "not a pass"), ("next", "No compared number failed"), ("deadlines", "40 hours for the second draw and runs"),
                          ("box_refusal", "2.5%"), ("cross_check", "rules and files only"),
                          ("public_818", "not a blind test"), ("public_818", "all 64 tested graphs")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_public_818_is_a_rehearsal_and_stays_in_the_folded_log(self):
        gg = self.data["work"]["gg"]
        public, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertNotIn("818 GeV", public)
        rehearsal = detail.split("<h4>Third calculation</h4>")[1].split("<h4>")[0]
        for term in ("Public 818 GeV rehearsal", "16 drawn, 48 extra", "agreed on all 64 tested graphs",
                     "at every order in ε", "not a blind test"):
            self.assertIn(term, rehearsal)
        visible, folded = build.logbook(self.data, self.as_of).split("<details")
        self.assertNotIn("04:08</time>", visible)
        self.assertIn("04:08</time><span>Third gluon calculation · all 16 drawn graphs at a public 818 GeV event", folded)
        self.assertIn("Both are being fixed or checked for the planned version.", folded)
        self.assertNotIn("The repair covers both.", folded)

    def test_dates_on_prior_trials_and_limit_on_selective_repeat(self):
        page = build.render(self.data, self.perf)
        for term in ("refused three more runs at 08:52 UTC", "11:50 UTC on 25 Dec",
                     "10:36 UTC on 25 Dec", "21:36 UTC on 24 Dec", "19:05 UTC on 24 Dec",
                     "At " + self.data["gluon_test"]["follow_up"] + " UTC on 24 Dec",
                     "Three finished but failed an accuracy test"):
            self.assertIn(term, page)
        self.assertNotIn("with the same limit", self.data["no_light"]["retry"])
        card = finite_card(build.stored(self.data["no_light"])).split("<details")[0]
        self.assertNotIn("Direct integration", card)
        self.assertIn("One six-line integral differed by 1.2 stated errors", page)

    def test_branch_review_scope_and_unfinished_work(self):
        gg = self.data["work"]["gg"]
        card, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        doc = (build.ROOT / "DATA.md").read_text()
        self.assertNotIn("nine directions", card)
        for text in (fold, doc):
            for phrase in ("all three rules", "One follows the path", "three check every step and refuse on failure",
                           "nine directions suffice", "slightly different paths", "4,567,277 paths at 423 sample points",
                           "three public events (912, 1220 and 1263 GeV)", "After the counter fix",
                           "constant replaced the integrand", "Five disagreements",
                           "three unanswered paths", "50-digit code", "only the four points with disagreements were rechecked",
                           "auditor ran no complete event", "Sampling gives no proof",
                           "square root’s cut only to a finite distance", "checked both on sampled paths",
                           "rated the full package good with remarks",
                           "13-core trial failed. We set four timing limits", "1315 GeV on 20 cores",
                           "56 light-quark triangles near the beam", "4/6 ordinary, 4/4 chosen near corners",
                           "both the limit for differences and three times the stated errors", "alone cannot tell which step is right"):
                self.assertIn(phrase, text)
        for key, term in (("repairs", "every step"), ("review", "all eight paths"),
                          ("open_repair", "silently flip the sign"), ("reruns", "all three settings"),
                          ("clock", "four timing limits"), ("sensitivity", "cannot tell"), ("review", "counter fix"),
                          ("records", "Same written rules"), ("box_rate", "3 refusals in 18 public events in range"),
                          ("rehearsal", "19.8%"), ("rehearsal", "7.1%")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_sealed_quark_values_await_first_values(self):
        d = self.data["no_light"]
        public, fold = finite_card(build.stored(d)).split("<details", 1)
        self.assertEqual((d["checks"]["graphs"], d["checks"]["time"]), (442, "03:35"))
        self.assertIn("11 lack a sealed first value", fold)
        self.assertNotIn("D478", public)
        for phrase in ("05:07 to 06:55 UTC", "All eleven second values", "None counts",
                       "nine groups covering 17 graphs", "D618 counts once across two groups",
                       "within the old stated errors", "Only five covered the whole last step",
                       "no second reader had checked the repeats"):
            self.assertIn(phrase, fold)
        self.assertIn("D313 and D533 at 06:55 UTC", (build.ROOT / "DATA.md").read_text())

    def test_updated_package_scope_and_timing(self):
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T06:55Z"))
        gg = self.data["work"]["gg"]
        card, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertIn("no agreement may be claimed", card)
        self.assertIn("no replacement was left", card)
        self.assertIn("3 refusals in 18 public events in range", fold)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("Limits, ranges and event types were fixed beforehand.", "every branch choice in this part", "angle remains sampled",
                         "No approval or physics test", "auditor’s external counter caught",
                         "real zeros can exceed", "silently flip the sign", "does not check for jumps between path segments",
                         "Neither fault appeared", "good with remarks", "none about the numbers",
                         "3.5 times the threshold (about 1.65 TeV), also after the repair", "changed only three sample points",
                         "all 64 tested graphs", "572, 600, 707 and 818 GeV",
                         "half-share estimates", "cannot be split", "Each program must finish within two hours",
                         "Preliminary check", "all accepted as before",
                         "For the 24 Dec rounding failure", "old 16-digit step and its replacement",
                         "Stated errors exceeded limits", "The last pre-fix version met the limit for differences at the first seven",
                         "15 ambiguities", "Both verdicts can still be wrong"):
                self.assertIn(term, text)
        for key, term in (("next", "Second blind test"), ("deadlines", "Limits, ranges and event types were fixed beforehand"), ("package", "good with remarks"),
                          ("repairs", "in this part"), ("repairs", "angle remains sampled"), ("review", "external counter"),
                          ("package", "No approval"), ("open_repair", "does not check for jumps"),
                          ("run", "also after the repair"), ("public_818", "16 drawn, 48 extra"), ("clock", "within two hours"),
                          ("clock", "90 and 115.4"), ("box_refusal", "2 of 22"), ("records", "can still be wrong"),
                          ("sensitivity", "old 16-digit step")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_last_step_failure_and_both_seals_stay_out_of_count(self):
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        self.assertNotIn("<time>06:55</time>", visible)
        additions = [e.split("</li>")[0] for e in older.split("<time>06:55</time>")[1:3]]
        self.assertIn("all eleven graphs still missing a first value", additions[0])
        self.assertIn("The auditor began the review", additions[1])
        public, fold = finite_card(build.stored(self.data["no_light"])).split("<details", 1)
        self.assertIn("State of 26 December · 442 of 453 nonzero graphs have two agreeing values", fold)
        self.assertIn("11 second values sealed, none compared", fold)
        self.assertNotIn("D534", public)
        self.assertIn("All 453 nonzero graphs now have at least one sealed value. Only 442 have two that agree.",
                      (build.ROOT / "DATA.md").read_text())
        for term in ("Checks can still fail", "D618 counts once across two groups", "06:51 UTC",
                     "D534 missed its stricter limit twofold", "about 1% of the stated error",
                     "preset second round met it at 07:06", "No third round", "26 of 74 groups"):
            self.assertIn(term, fold)
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T07:06Z"))
        self.assertIn(build.words("{2e-14} against {1e-10}"), fold)
        self.assertIn("2 × 10⁻¹⁴ against 10⁻¹⁰", (build.ROOT / "DATA.md").read_text())
        self.assertNotIn("second round is running", fold.lower())
        for name in ("index.html", "status.json", "DATA.md"):
            source = (build.ROOT / name).read_text()
            for stale in ("for 9 of these 11", "D313 and D533 are still running", "12/141 points",
                          "full package still awaits review", "Full package pending", "target 13:00", "77–101 minutes",
                          "Present versions agree", "judged this part sound", "Neither saw one"):
                self.assertNotIn(stale, source)

    def test_second_program_freeze_and_remaining_checks(self):
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T07:12Z"))
        gg = self.data["work"]["gg"]
        closed, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertIn("no replacement was left", closed)
        self.assertIn("no agreement may be claimed", closed)
        self.assertIn("No compared number failed", closed)
        self.assertIn("No compared number failed", (build.ROOT / "DATA.md").read_text())
        older = build.logbook(self.data, self.as_of).split("<details")[1]
        self.assertIn("07:12</time><span>Second gluon program frozen. Audit · good with non-numerical remarks. No approval.", older)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for phrase in ("We froze the second program at 07:12 UTC on 26 Dec", "two larger planted shifts",
                           "accepted a smaller one", "No approval or physics test", "erratum", "real failure at 1220 GeV",
                           "without changing files", "123 of 1,228,138", "135 points", "742 the sum would refuse",
                           "auditor found none wrong"):
                self.assertIn(phrase, text)
        self.refuses(("work", "gg", "status"), "All faults repaired. " + gg["status"])
        self.refuses(("work", "gg", "review"), gg["review"] + " All faults repaired.")
        for key, term in (("clock", "60.0 minutes"), ("package", "07:12"), ("package", "No approval"),
                          ("erratum", "without changing files"), ("erratum", "742"), ("erratum", "123")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_known_500_gev_values_have_limited_precision(self):
        gg = self.data["work"]["gg"]
        closed, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertNotIn("401 graphs", closed)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("At 500 GeV", "older results cover", "401 graphs with unchanged code and data",
                         "50 top-loop graphs only as one sum", "Errors understated for five graphs",
                         "Unresolved finite terms for six light-quark triangles",
                         "frozen program’s six boxes agreed within limits", "Known values, not a blind test"):
                self.assertIn(term, text)
        for term in ("only as one sum", "five graphs", "six light-quark triangles", "not a blind test"):
            self.refuses(("work", "gg", "repeat_scope"), gg["repeat_scope"].replace(term, ""))
        for name in ("index.html", "status.json", "DATA.md"):
            text = (build.ROOT / name).read_text()
            for stale in ("remains unchecked here", "second program remains open", "Second program freeze target",
                          "The auditor is reviewing", "full package is being reviewed", "after freezing.",
                          "06:00 UTC on 27 Dec", "07:13 UTC on 26 Dec"):
                self.assertNotIn(stale, text)

    def test_pole_predictions_do_not_test_the_finite_sum(self):
        d = self.data["no_light"]
        public, fold = finite_card(build.stored(d)).split("<details", 1)
        self.assertIn("One sum of 12/453 graphs", fold)
        self.assertIn("Total energy only", fold)
        self.assertIn("No finite sum", public)
        self.assertNotIn("71 digits", public)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("four poles and finite infrared subtraction", "16 CPU seconds", "own estimate 71 digits",
                         "agrees to 24 digits", "same published infrared constants",
                         "Leading power agrees at seven events", "own tests missed three of 16 planted faults",
                         "two smaller powers we must compare our graph sums", "Tests no finite two-loop part",
                         "last two families (11 graphs)", "one exact event definition", "written rule"):
                self.assertIn(term, text)
        for k, term in (("formula_news", "Total energy only"), ("pole_result", "same published infrared constants"),
                        ("pole_result", "compare our graph sums"), ("event_gap", "last two families")):
            self.refuses(("no_light", k), d[k].replace(term, ""))

    def test_integral_coverage_and_two_missed_limits(self):
        d = self.data["no_light"]
        fold = finite_card(build.stored(d)).split("<details")[1]
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("twelve groups of integrals reached 693 GeV by two paths", "Only eleven are distinct", "reuses",
                         "Two groups in one family missed the closed-path limit", "closed path cannot fail",
                         "17 of 34 starts", "46 of 71 charts", "other 25", "Neither 500 GeV starts nor regulator set B tested"):
                self.assertIn(term.lower(), text.lower())
        for term in ("1e-22", "1e-18", "3e-24", "8e-28"):
            self.assertIn(build.scientific(term), fold)
            self.refuses(("no_light", "new_groups"), d["new_groups"].replace("{" + term + "}", ""))
        self.refuses(("no_light", "paths_693"), d["paths_693"].replace("46 of 71 charts", "71 of 71 charts"))

    def test_correction_distinguishes_partial_repeats_and_error_growth(self):
        d = self.data["no_light"]
        fold = finite_card(build.stored(d)).split("<details")[1]
        for term in ("Correction · We overstated full repeats for nine groups", "resumed halfway",
                     "26 of 74 groups", "Only five covered the whole last step", "other 21 resumed halfway",
                     "Outer checks", "no second reader had checked the repeats",
                     "D237, D248, D336 and D342", "D336 and D342 repeated along a second path from the start",
                     "rule fixed in advance", "Counting still requires"):
            self.assertIn(term, fold)
        for k, term in (("correction_scope", "Correction"), ("correction_scope", "Only five"),
                        ("repeat_review", "no second reader"), ("error_growth", "second path")):
            self.refuses(("no_light", k), d[k].replace(term, ""))

    def test_complete_event_and_four_timing_conditions(self):
        gg = self.data["work"]["gg"]
        closed, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertIn("Timing condition met on 26 cores", fold)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("1315 GeV on 20 cores", "1220", "1263",
                         "9.6%", "63% of the limit for stated errors, half the limit for differences",
                         "first pass took 60.0 minutes", "Including idle time, half-share estimates",
                         "90 and 115.4 minutes", "105 better, 115 worse, 115 worst case", "118 (corrected from 117)",
                         "1263 GeV on 26 cores", "51.2 minutes", "34,494 CPU s", "95–103", "101–106",
                         "All four met at 11:12 UTC", "Every event type gets 26 cores", "stop mid-pass",
                         "same command finished on 13 cores",
                         "13 cores without manual repair", "No switch before a third pass"):
                self.assertIn(term, text)
        for k, term in (("comparison", "half the limit for differences"), ("clock", "idle time"), ("gate", "two cores"),
                        ("timing", "26 cores"), ("clock", "118 (corrected from 117)")):
            self.refuses(("work", "gg", k), gg[k].replace(term, ""))

    def test_box_error_scales_and_scope(self):
        gg = self.data["work"]["gg"]
        fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")[1]
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("all six boxes accepted", "67% of the limit for stated errors", "Only the first setting used the frozen program",
                         "2.9% at 638 GeV", "2.5% at 912 GeV", "three boxes were too small by up to a factor of 1.4",
                         "Of 21 in range", "11 predate repair", "none inconclusive",
                         "19/126 cases across four boxes at 9/21 events", "1.72 to 1.89 at 600 GeV",
                         "largest ratio was 0.32", "No fix before the test"):
                self.assertIn(term, text)
        for k, term in (("tables", "{1e-16}"), ("box_errors", "{8.4e-8}"), ("box_errors", "{2e-7}"),
                        ("box_errors", "28 public events"), ("box_errors", "No fix before the test")):
            self.refuses(("work", "gg", k), gg[k].replace(term, ""))

    def test_daily_log_retains_correction_and_folds_earlier_trials(self):
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T09:48Z"))
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        for t, term in (("11:12", "26 cores"), ("11:43", "three sample points"), ("11:41", "407 graphs"),
                        ("09:48", "Two missed")):
            day = older.split(">26 Dec 2026</h4>")[1].split("</ul>")[0]
            self.assertIn(term, day.split(f"<time>{t}</time>")[1].split("</li>")[0])
        self.assertIn("717 simulated tests", older)
        self.assertIn("six gluon boxes agreed with older results", older)
        self.assertNotIn("08:48</time>", visible)
        for name in ("index.html", "status.json", "DATA.md"):
            text = (build.ROOT / name).read_text()
            for stale in ("No complete event yet with this version", "Neither has been timed", "Whole events are running",
                          "At freeze only", "a fault planted, the program refused", "Pre-repair versions agreed",
                          "Repeats may fail again", "18 untested groups", "Tests continue for 18 of 55",
                          "Another 65 sets", "repeated only the last step for nine sets", "82–106 minutes",
                          "We’ll remake the table", "We’re timing the Preliminary check"):
                self.assertNotIn(stale, text)

    def test_repeat_decision_and_screening_have_different_denominators(self):
        q = self.data["no_light"]
        card, fold = finite_card(build.stored(q)).split("<details", 1)
        self.assertIn("5/47 integral sets missed our limit", fold)
        self.assertNotIn("The first calculation’s repeats ended", card)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("32 of 74 groups", "39 to 47", "162 graphs", "151 have first values",
                         "Programs, starts and paths differ", "cannot detect shared errors",
                         "Both agree far below", "only 6 of 75 groups", "16 are not covered",
                         "13 are open and 40 undecidable", "only where first values exist", "estimates, not bounds"):
                self.assertIn(term, text)
            self.assertNotIn("7 of 75 groups", text)
        for value in ("1e-11", "7e-12", "6e-12", "1.4e-14"):
            self.assertIn(build.scientific(value), fold)
        for key, term in (("repeat_reason", "151"), ("repeat_review", "32 of 74"), ("outer", "{1.4e-14}"),
                          ("error_screen", "only 6 of 75"), ("error_screen", "estimates, not bounds")):
            self.refuses(("no_light", key), q[key].replace(term, ""))
        self.refuses(("no_light", "error_screen"), "The bounds are proven. " + q["error_screen"])
        self.refuses(("no_light", "open_status"), q["open_status"] + " Proven.")

    def test_folded_audit_retains_qualifications(self):
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        audit = older.split("08:38</time>")[1].split("</li>")[0]
        for term in ("4.6 million constant-integrand paths", "Partial recheck", "no complete event", "No proof"):
            self.assertIn(term, audit)
        self.assertIn("No wrong branch found after the repair", audit)
        self.assertIn("10:10</time><span>Repeats of second quark values ended, 32 of 74 groups", older)
        self.assertIn("09:56</time><span>Four quark graphs from new starting values", older)
        self.assertIn(build.scientific("1e-11"), older.split("10:10</time>")[1].split("</li>")[0])

    def test_audit_recheck_and_error_scales(self):
        gg = self.data["work"]["gg"]
        fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")[1]
        self.assertNotIn("allowance", fold.split("</section>", 1)[1])
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("three old faults and planted faults", "real integrand", "15 random points",
                         "four points where the older version had failed", "eight near limits",
                         "five pending", "Three paths retain only the 50-digit check",
                         "including the late run", "We aligned them in simulations", "Earlier comparison code accepted",
                         "59 of 66 planted faults in earlier comparison code", "Before the branch fault came to light",
                         "near the beam in the first program", "preset factor of 3", "500, 912 and 1315 GeV",
                         "638 and 1220 GeV", "summed stated errors", "1/42",
                         "sample-point bound", "51.2 minutes", "101–106 worst case"):
                self.assertIn(term, text)
        for key, term in (("review", "real integrand"), ("review", "three unanswered paths"),
                          ("tables", "{2e-16}"), ("box_errors", "1/42"), ("clock", "51.2 minutes"),
                          ("judges", "Earlier comparison code accepted"), ("reader", "including the late run")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_published_formula_checks_one_sum_at_two_energies(self):
        q = self.data["no_light"]
        public, fold = finite_card(build.stored(q)).split("<details", 1)
        for text in ("One sum of 12/453 graphs", "through the finite part",
                     "500 and 693 GeV", "Total energy only"):
            self.assertIn(text, fold)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("light quark line", "squared tree", "massless two-loop quark form factor",
                         "arXiv:1004.3653", "10:31 UTC before summing", "earlier", "neither individual graphs nor angles",
                         "boxes or top loops", "missed a swap of incoming momenta", "wrong sign",
                         "two interchanged lines", "barely detected"):
                self.assertIn(term, text)
        for val in ("2.8e-15", "5e-17"):
            self.assertIn(build.scientific(val), fold)
        for k, term in (("formula_news", "12/453"), ("formula_news", "{Nm2}"), ("formula", "{5e-17}"),
                        ("formula_limits", "swap of incoming momenta")):
            self.refuses(("no_light", k), q[k].replace(term, ""))

    def test_products_and_inventory_are_not_finished_runs(self):
        q = self.data["no_light"]
        fold = build.stored(q).split("Methods and costs")[1]
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("35 graphs from the product calculation", "all agree individually", "older stated error",
                         "Eight graphs do not factorise", "All 52 repeats agree", "84 have one-loop insertions",
                         "90 graphs are products", "19 also enter an integral group", "174 distinct graphs",
                         "442 graphs", "transport 971", "coefficients 521"):
                self.assertIn(term, text)
            self.assertNotIn("programs for 61 graphs", text)
        for k, term in (("inventory_news", "174 distinct graphs"),
                        ("products", "{1.4e-7}"), ("cost_parts", "coefficients 521"), ("event_gap", "one exact event definition")):
            self.refuses(("no_light", k), q[k].replace(term, ""))

    def test_auxiliary_sets_and_public_file_disclosure(self):
        q = self.data["no_light"]
        fold = build.stored(q).split("Methods and costs")[1]
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("up to two sets of auxiliary values per group", "39 to 47 sets", "For one of the four",
                         "47 compared, 42 met", "five missed it", "first run cut a series short", "other three may share",
                         "All 17 graphs of this family", "No repeat planned.", "did not compare 36 groups", "one of 705 integrals", "D313 and D533",
                         "D657 and D707 remain counted", "loaded a public file", "neither value was printed or seen"):
                self.assertIn(term, text)
        for term in ("{7e-46}", "{3e-39}", "{1.3e-45}", "untested"):
            self.refuses(("no_light", "outer"), q["outer"].replace(term, ""))
        self.refuses(("no_light", "blind_rule"), q["blind_rule"].replace("D657 and D707", ""))

    def test_accepted_gluon_event_and_whole_pass_estimate(self):
        gg = self.data["work"]["gg"]
        card, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        order = ["FAIL", "Second blind test", "INCOMPLETE", "No compared number failed", "no agreement may be claimed"]
        self.assertEqual(sorted(card.index(t) for t in order), [card.index(t) for t in order])
        for term in ("silent wrong branch fixed", "two 1220 GeV sample points", "second program still understates",
                     "eight public events", "none blind", "Timing condition met on 26 cores"):
            self.assertIn(term, fold)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("refused 2 of 22 public events in range", "1263 GeV the frozen program now accepts", "75% of its limit",
                         "1263", "10.7%",
                         "whole first pass with the slowest known graph pair", "72–78 minutes better case"):
                self.assertIn(term, text)
        for k, term in (("branch_news", "silent wrong branch"), ("clock", "whole first pass"),
                        ("plan", "stop mid-pass"), ("box_refusal", "75%")):
            self.refuses(("work", "gg", k), gg[k].replace(term, ""))
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        self.assertNotIn("allowance", older)
        self.assertIn("10:47</time><span>Quarks · all 35 graphs", older)
        self.assertIn("10:32</time><span>At 500 GeV one sum of 12", older)

    def test_update_24_log_and_public_trials(self):
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        for clock, phrase in (("07:12", "Second gluon program frozen"), ("05:02", "28 Dec, 16:00 UTC"),
                              ("06:33", "auditor rated the branch changes good with remarks"),
                              ("06:26", "139 of 141"), ("06:11", "eight of ten"),
                              ("05:34", "1,317 simulated"), ("05:28", "five weak points"),
                              ("05:10", "not passed on 13 cores"), ("04:48", "all 64 tested graphs")):
            # An entry of today can carry the same clock time: one of them is meant.
            self.assertTrue(any(phrase in x.split("</li>")[0] for x in older.split(f"<time>{clock}</time>")[1:]), (clock, phrase))
        for name in ("index.html", "status.json", "DATA.md"):
            text = (build.ROOT / name).read_text()
            self.assertNotIn("draw on 27 Dec", text)
            for phrase in ("No compared number failed.", "0.13 and 0.16 at 1382 and 1409 GeV",
                           "0.17 of the limit for differences, but the second program refused the event and we claim no agreement"):
                self.assertIn(phrase, text)
            for stale in ("987 simulated", "687 simulated", "28 Dec is more likely", "must fix or check all three rules",
                          "at the main setting", "further graphs are running", "still awaits the fix", "None is known",
                          "auditor checks the repair by a different method", "claim only a refusal", "a negligible effect",
                          "no accepted result that is wrong beyond its stated error", "It is trying a second path"):
                self.assertNotIn(stale.lower(), text.lower())

    def test_update_23_retired_claims_and_boundaries(self):
        page = build.render(self.data, self.perf)
        current = page.split('class="diary"')[0]
        for text in (current, (build.ROOT / "DATA.md").read_text(), (build.ROOT / "README.md").read_text()):
            # The retired count must not match the last digits of a larger sample.
            self.assertNotRegex(text.lower(), r"(?<!\d)0 of 33(?!\d)")
            for stale in ("859 GeV run continues", "3 of 16 public", "three refusals in 16", "still reads the repair", "1 of 55", "8.3%", "one other repeat",
                          "476–1415", "1226–1415", "largest difference in range", "measuring the box refusal rate",
                          "uncounted pending review", "1 other repeat", "29–30 Dec", "agree at eight public events",
                          "55 distinct", "58 comparisons", "573 simulated", "waiting for a second set",
                          "independently confirmed", "all 67 agree", "outlier", "gluon issue solved",
                          "the first program is approved", "the two comparison programs agree everywhere"):
                self.assertNotIn(stale.lower(), text.lower())
        missing = "Two placements, one per ε set</th><td>193</td><td>238</td><td>431</td>"
        self.assertEqual(current.count(missing), 1)
        self.assertNotRegex(current.replace(missing, ""), r"(?<![D0-9])431(?![0-9])")
        self.assertIn("25 Dec corrected", page)
        self.assertIn('aria-label="431 corrected"', page)
        self.assertIn(f'>442<span><b style="width:{100*442/453:.3f}%', page)

    def test_update_22_retired_claims_and_new_entries(self):
        page = build.render(self.data, self.perf)
        for source in (page, *(build.ROOT.joinpath(n).read_text() for n in ("README.md", "DATA.md", "status.json"))):
            self.assertNotRegex(source, r"(?<!\d)1/45(?!\d)")
            for stale in ("1 of 45 public", "0 of 27", "10.1%", "103–105 more digits", "(same account)",
                          "(g3)", "unexplained last-step", "not public yet", "may take until about 21:30",
                          "running a full public event at 1382", "runs may take 36 hours"):
                self.assertNotIn(stale, source.lower())
        other = page.split("Other entries")[1]
        for time, text in (("21:05", "The second blind gluon test now allows 40 hours"),
                           ("20:25", "Both final comparison programs"), ("20:25", "We set the gluon rule"),
                           ("20:02", "The first quark calculation also had an unsafe rule"),
                           ("19:49", "Both gluon programs agree on all 407 graphs"),
                           ("18:58", "We traced the lost digits")):
            self.assertIn(f"{time}</time><span>{text}", other)

    def test_disclosure_scope_and_cuts(self):
        page = build.render(self.data, self.perf)
        self.assertIn(build.words("Covered pole channels as listed above. Square and {n2} sum through the finite part (HV)."), page)
        for retired in ("JSON · contribution names", "pole rows identify timed channels",
                        "pip install ./python", "Four earlier events agree", "summation program accepted",
                        "188 quark and 1,359 gluon graphs", "Overnight runs", "No blocker reported at noon",
                        "Larger errors left values unchanged", "2.22 to 5.75 CPU s"):
            self.assertNotIn(retired, page)

    def test_replaced_claims_and_duplicates(self):
        page = build.render(self.data, self.perf)
        for retired in ("08:23", "Repairs complete.", "None refused.", "No unknown integrals remain.",
                        "Both derivations agree on 87", "Final release tests in progress", "running since 08:40",
                        "7 new comparisons", "stricter limit is possible", "due at 13:00"):
            self.assertNotIn(retired, page)
        self.assertEqual(page.count("One refusal stops either batch"), 1)

    def test_log_selection_is_bounded_even_with_ties(self):
        entry = {"date": self.as_of.date().isoformat(), "time": "00:00", "text": "Same minute"}
        for highlight in ({}, {"highlight": "Important"}):
            self.data["log"] = [dict(entry, **highlight) for _ in range(10)]
            log = build.logbook(self.data, self.as_of)
            self.assertEqual(log.split("<details")[0].count("<li>"), 2)
            self.assertEqual(log.count("Same minute"), 10)

    def measurements(self):
        row = dict(id="born_poles", channel="qqbar", setting="default", call="loaded library",
                   points=2, refused=0, cpu_s=dict(median=0.003, p95=0.004, max=0.005),
                   wall_s=None, peak_ram_MB=dict(median=7, max=9), stated_rel_error=None,
                   setup_cpu_s=None, setup_what="Prepared once.", cpu_samples_s=[0.001, 0.005],
                   energies_TeV=[1, 2], note="")
        perf = dict(schema="pp-tth-performance-v1", measured_utc=self.data["as_of"],
                    machine="Test fixture", points=dict(count=2, energy_TeV=[1, 2], how="Test.", seed=1),
                    rows=[row])
        return perf

    def test_optional_measurements(self):
        perf = self.measurements()
        row = perf["rows"][0]
        html = build.render(self.data, perf)
        self.assertIn("9.00 MB", html)
        self.assertIn("3.00 ms", html)
        self.assertIn("Prepared once.", html)
        self.assertNotIn("4.60 µs", html)
        self.assertNotIn("31.0 µs", html)
        self.assertNotIn("Setup CPU time —", html)
        self.assertNotIn(">Peak RAM</th>", build.render(self.data))
        row["setup_cpu_s"] = row["cpu_s"]["median"]
        row["refused"] = 1
        page = build.render(self.data, perf)
        self.assertIn("One-time setup", page.split("</figure>")[0])
        self.assertIn("refused 1 of 3 events", page)
        row["note"] = "token=example"
        with self.assertRaises(ValueError):
            build.render(self.data, perf)

    def test_performance_guardrails(self):
        perf = self.measurements()
        for field in ("cpu_samples_s", "energies_TeV"):
            for values in ([1], [1, -1], [1, "x"], [1, float("nan")], [1, float("inf")], None):
                with self.subTest(field=field, values=values), self.assertRaises(ValueError):
                    altered = deepcopy(perf)
                    altered["rows"][0][field] = values
                    build.render(self.data, altered)
        perf["measured_utc"] = (self.now + timedelta(days=1)).strftime("%Y-%m-%dT%H:%M:%SZ")
        with self.assertRaises(ValueError):
            build.render(self.data, perf, now=self.now)

    def test_completed_box_repeats_and_limits_of_the_public_sample(self):
        gg = self.data["work"]["gg"]
        card, detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertIn("no replacement was left", card)
        for text in (detail, (build.ROOT / "DATA.md").read_text()):
            for term in ("six boxes at all planned public events", "two at 1220 GeV and one at 1263 GeV",
                         "changed only three sample points",
                         "other events or mistakes common to both versions", "11 predate repair",
                         "even with its preset factor of 3 the second program understates errors", "Both versions match",
                         "1263 GeV values match", "six excessive stated errors changed",
                         "1396 GeV table remains inconclusive", "earlier figure", "10.7%",
                         "26 processes reproduced the 13-process table letter for letter", "above 115, corrected from 114.8",
                         "Calculated at half share (not measured)", "72–78 minutes better case", "95–103 worse case",
                         "101–106 worst case", "same answers from both programs", "stop mid-pass"):
                self.assertIn(term, text)
            for stale in ("Comparison with the first program still pending", "Repeats continue", "Until repeats finish",
                          "finish repeats", "13 predate the fix", "90 and 114.8", "branch fault makes one inconclusive"):
                self.assertNotIn(stale, text)
        self.assertIn("In-range maximum · " + build.scientific("1.1e-7"), detail)
        self.assertIn("08:39 UTC fix on 25 Dec", detail)
        for key, term in (("box_errors", "{1.1e-7}"), ("box_errors", "11 predate"), ("clock", "72–78"),
                          ("reruns", "changed only three sample points"), ("first_limits", "08:39 UTC"), ("gate", "13-process"),
                          ("branch_news", "26 Dec"), ("comparison", "10.7%"), ("timing", "met")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))

    def test_new_programs_do_not_increase_the_graph_count(self):
        q = self.data["no_light"]
        card, detail = finite_card(build.stored(q)).split("<details", 1)
        self.assertIn("442 of 453 nonzero graphs", detail)
        self.assertNotIn("program test", card.lower())
        self.assertIn(build.TERMS["Nm2"] + ", lowest colour power", detail)
        self.assertEqual(q["checks"]["graphs"], 442)
        for text in (detail, (build.ROOT / "DATA.md").read_text()):
            for term in ("matched 442 graphs at 500 GeV", "658 results",
                         "374 individually", "first for 47 of 71 groups",
                         "No third calculation or sum", "Eleven graphs untested",
                         "one more order four still missed", "made or widened both acceptance rules after the misses",
                         "another group’s integrals", "the rest met every internal test", "match by content",
                         "142 input files at each energy", "Planted wrong files are refused",
                         "68 only as 34 sums of two",
                         "forming 402 lines 124", "transport 971", "coefficients 521",
                         "Integral checks do not test coefficients, numerators or any finite sum",
                         "separate code", "only integrals contributing to those graphs"):
                self.assertIn(term, text)
        for value in ("1e-22", "1e-10", "4e-8", "1.3e-9"):
            self.assertIn(build.scientific(value), detail.split("Program test at 500 GeV")[1])
        for key, term in (("formula_news", "{Nm2}"), ("shared_method", "elimination"), ("chain_500", "442"), ("chain_500", "658"),
                          ("chain_limits", "D643"), ("chain_limits", "D479"), ("chain_limits", "after the misses"),
                          ("chain_guard", "met every internal test"), ("stored_693", "16:06 UTC"),
                          ("cost_parts", "transport 971"), ("new_groups", "Four 500 GeV matches")):
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_last_step_coverage_and_review_are_scoped(self):
        q = self.data["no_light"]
        detail = build.stored(q).split("Methods and costs")[1]
        self.assertLess(detail.index("First calculation</strong>"), detail.index("A separate reviewer accepted"))
        for phrase in ("468–572 binary digits", "between two directions", "all 323 integrals",
                       "Most covered only the inner part", "checked all programs", "changed no reported digit"):
            self.assertIn(phrase, detail)
        for text in (detail, (build.ROOT / "DATA.md").read_text()):
            for phrase in ("468–572 binary digits", "between two directions", "all 323 integrals",
                           "Of 47 compared, 42 met", "did not compare 36 groups", "67 graphs with agreeing first values",
                           "no further comparisons planned", "By analogy alone", "two untested groups (five graphs)",
                           "other 34", "New set pending for D313 and D533", "much smaller differences"):
                self.assertIn(phrase, text)
        for key, term in (("outer", "36 groups"), ("outer", "67 graphs"), ("outer", "New set pending"),
                          ("affected", "changed no reported digit"), ("first_review", "author"), ("next_runs", "468"),
                          ("rechecks", "323"), ("repeat_review", "Most covered")):
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_latest_program_test_replaces_the_intermediate_update(self):
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        self.assertIn("407 graphs agree at 1263 GeV. Public, not blind", older.split("11:41</time>")[1])
        self.assertEqual(older.count("11:41</time>"), 1)
        latest = older.split("12:03</time>")[1].split("</li>")[0]
        self.assertIn("374 graphs compared individually and 68 only in 34 pairs.", latest)
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T12:03Z"))
        for name in ("index.html", "status.json", "DATA.md"):
            text = (build.ROOT / name).read_text()
            self.assertNotIn("438 of 453", text)
            self.assertNotIn("438/453", text)
            self.assertNotIn("654 combinations", text)
            self.assertNotIn("Four graphs remain to calculate", text)
        self.assertIn("5/46 sets exceeded the limit then, 5/47 at completion", older)
        line = older.split("10:36</time>")[1].split("</li>")[0]
        self.assertIn(build.TERMS["Nm2"], line)
        self.assertIn("finite part at 500 and 693 GeV", line)
        self.assertNotIn("also", line)


    def test_refusal_correction_and_public_trials(self):
        g = self.data["work"]["gg"]
        public, detail = build.gluon_card(g, self.data["gluon_test"]).split("<details")
        self.assertIn("<p>Timing condition met on 26 cores.</p>", detail)
        self.assertNotIn("632", public)
        for term in ("Correction", "omitted the accepted 500 GeV event", "3 refusals in 18", "2 in 18",
                     "407 graphs agreed at 1220, 1263 and 1315 GeV", "6.7%", "1177 GeV", "gave no numbers",
                     "two at 1220 GeV and one at 1263 GeV", "same events given the same answers from both programs"):
            self.assertIn(term, detail)
        for number in ("1.1e-7", "8.4e-8", "8.3e-8", "1.7e-7"):
            self.assertIn(build.scientific(number), detail)
        for key, term in (("event", "638"), ("plan", "deliberate stop"), ("trials", "same answers from both programs"),
                          ("box_rate", "500 GeV"), ("box_rate", "18"), ("box_errors", "1413 GeV"),
                          ("plan", "1177 GeV"), ("reruns", "common to both versions"), ("branch_news", "understates some box errors")):
            self.refuses(("work", "gg", key), g[key].replace(term, ""))

    def test_stored_values_are_not_second_calculations(self):
        q = self.data["no_light"]
        public, detail = finite_card(build.stored(q)).split("<details", 1)
        for term in ("693 GeV", "1,710 CPU s across four separate runs",
                     "One run on a shared machine", "No finite sum"):
            self.assertIn(term, detail)
        for term in ("22 of the 378 tested", "378 of 402", "D471, D473 and D481", "Shared errors", "46 of 71 charts",
                     "each singularity", "2⁻⁶⁶", "Neither 500 GeV starts nor regulator set B tested", "Three of nine integral groups",
                     "16:06 UTC", "numerical tests missed a planted wrong event", build.scientific("4e-5"),
                     "file checks added before the first run reject it", "nine from the 500 GeV list plus D651"):
            self.assertIn(term, detail)
        for key, term in (("exchange", "22 of the 378 tested"), ("paths_693", "regulator set B"), ("chain_500", "34 sums of two"),
                          ("wrong_event", "reject it"), ("second_event", "No value enters the amplitude sum"), ("stored_693", "16:06 UTC"), ("chain_guard", "142"), ("formula", "{3e-17}")):
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_corrected_log_and_retired_estimates(self):
        self.assertGreaterEqual(self.as_of, build.instant("2026-12-26T13:07Z"))
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        self.assertIn("previously 2/17", older)
        self.assertIn("2/18 in range", older)
        for t, term in (("12:50", "1220 GeV"), ("12:33", "47 graphs"), ("12:31", "No second calculation"),
                        ("12:14", "same answers from both programs")):
            day = older.split(">26 Dec 2026</h4>")[1].split("</ul>")[0]
            self.assertIn(term, day.split(f"<time>{t}</time>")[1].split("</li>")[0])
        for name in ("status.json", "index.html", "DATA.md"):
            text = (build.ROOT / name).read_text()
            for stale in ("67,000 CPU", "18,500 CPU", "being measured", "reproduced all 442", "78/80", "138/138",
                          "3 of 17 public events", "two of the 17", "Restart trial since", "used the preceding version"):
                self.assertNotIn(stale, text)


    def test_completed_blind_comparison_and_hold_at_693(self):
        q = self.data["no_light"]
        public, fold = finite_card(build.stored(q)).split("<details", 1)
        for part in (fold, (build.ROOT / "DATA.md").read_text()):
            self.assertIn("No value enters the amplitude sum", part)
            self.assertNotIn("No outside graph-by-graph check", part)
        self.assertIn("374 individually, 68 only as 34 sums of two", fold)
        self.assertIn("Second calculations agree for 52/442 graphs (chosen, not random)", fold)
        for text in ("All 52 repeats agree", "13:12–16:06 UTC", "Three of nine integral groups",
                     "Five more met the rule on repeat", "Shared code, graph list and conventions",
                     "earlier leading-colour reports", build.words("A search of the author's log"), "six or more digits"):
            self.assertIn(text, fold)
        for key, term in (("stored_693", "All 52 repeats agree"), ("second_event", "No value enters the amplitude sum"),
                          ("repeat_693", "other forms could escape"), ("repeat_693", "42%"),
                          ("stored_693", "{4.3e-17}"), ("angle", "{8e-18}")):
            self.refuses(("no_light", key), q[key].replace(term, ""))
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        self.assertIn("13:19</time><span>Quarks · 693 GeV repeats, first 7/47 agree.", older)
        self.assertIn("13:07</time><span>Gluons · six boxes repeated", older)

    def test_repeat_protocol_and_input_attribution(self):
        q = self.data["no_light"]
        fold = build.stored(q).split("Methods and costs")[1]
        correction = "For nine we had no blind second value on record."
        self.assertEqual(fold.count(correction), 1)
        self.refuses(("no_light", "nine"), correction + " " + q["nine"])
        for part in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("Overlapping counts · 389 share none of numerator algebra", "In 73 cases",
                         "123 share equations", "different AI model", "sealed 140 numbers before comparison",
                         "one graph not blind", "run’s 500 GeV input differed from the record in the 16th digit"):
                self.assertIn(term, part)
        for key, term in (("shared_algebra", "Overlapping"), ("shared_algebra", "389"),
                          ("comparison", "different AI model"), ("comparison", "before comparison"),
                          ("products", "from the record")):
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_stated_errors_by_event_and_mid_pass_restart(self):
        gg = self.data["work"]["gg"]
        self.assertIn("At 1315 GeV the second program reached 63%", gg["comparison"])
        self.assertIn("1220 GeV all six boxes accepted (67%", gg["tables"])
        self.assertIn("1263 GeV the frozen program now accepts the event (maximum stated error 75%", gg["box_refusal"])
        for key, term in (("comparison", "At 1315 GeV the second program"), ("plan", "stop mid-pass"),
                          ("plan", "first pass restarted from scratch"), ("plan", "finished without manual repair")):
            self.refuses(("work", "gg", key), gg[key].replace(term, ""))


    def test_new_event_timings_are_distinct_from_released_calls(self):
        q = self.data["no_light"]
        card, fold = finite_card(build.stored(q)).split("<details", 1)
        block = fold.split('<dl class="event-cost"')[1].split("</dl>")[0]
        self.assertEqual(block.count("<dt>"), 3)
        self.assertIn("<dt>Measured</dt><dd>1,710 CPU s across four separate runs", block)
        self.assertIn("<dt>Transport</dt><dd>971 CPU s, down from 42,100", block)
        self.assertIn("<dt>Status</dt><dd>Transport approved for internal use under conditions.", block)
        for term in ("one new event", "442 graphs, 500 to 693 GeV", "One run on a shared machine",
                     "251 s elapsed on four cores", "Unreleased", "No public call or full-event run"):
            self.assertIn(term, block)
        self.assertNotIn("1,710 CPU s", build.render(self.data, self.perf).split('id="underway"')[0])
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("transport 971", "coefficients 521", "forming 402 lines 124", "products and insertions 94",
                         "3 × 10¹²", "median 100", "36–37 starting digits", "unavailable at 693 GeV"):
                self.assertIn(term, text)
        for key, term in (("today", "442"), ("today", "four separate runs"), ("missing_runtime", "No public call or full-event run"),
                          ("missing_runtime", "under conditions"), ("transport_time", "shared machine"),
                          ("last_news", "No finite sum"), ("missing_runtime", "Unreleased"), ("growth", "36–37")):
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_693_selection_internal_misses_and_sum_rehearsal(self):
        q = self.data["no_light"]
        fold = build.stored(q).split("Methods and costs")[1]
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("cost and size, not randomly", "42% of total graph size", "Second draft of the written rule ready",
                         "Three of nine integral groups", "too coarse", "another angle by direct calculation under a rule fixed before any result",
                         "All three met the limit", "M183 (eight graphs)", "still calculating the remaining integrals", "Mea3 (three)",
                         "invented inputs only", "20 commands, both checks required", "Nothing detects the same wrong finite part",
                         "agreeing sums are no proof", "Both checks also passed faults that preserve the total",
                         "1000 times too small", "wrong event in a file header", "13,121 reduction rows",
                         "108,556 planted changes", "One point modulo one prime", "22 of the 378 tested", "D651"):
                self.assertIn(term, text)
        for key, term in (("event_gap", "written rule"), ("angle", "{8e-4}"), ("angle", "too coarse"),
                          ("last_paths", "M183"), ("dry_run", "{5e-7}"), ("equations", "one prime"),
                          ("chain_limits", "D651"), ("shared_algebra", "own numerators")):
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_rehearsal_refusal_and_wrong_draw_ranges(self):
        g = self.data["work"]["gg"]
        card, fold = build.gluon_card(g, self.data["gluon_test"]).split("<details")
        self.assertIn("407 graphs agree at seven", fold)
        self.assertIn("the second program refused 638 GeV", fold)
        self.assertLess(fold.index("obsolete draw ranges"), fold.index("16:12 UTC"))
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for term in ("Two readers independently", "before sealing or opening", "A mismatch blocks the draw",
                         "21–29 minutes on 26 cores", "2,298 of 2,299 rows", "below 1% of the limit",
                         "reserve at 707 GeV", "7.9%", "10.7%", "85% of its limit",
                         "26 Dec, 12:51 UTC", "10 of 28 public events", "1.72 to 1.89 at 600 GeV"):
                self.assertIn(term, text)
        for key, term in (("freeze_list", "manual checks"), ("six", "refusals"), ("six", "no timeout"),
                          ("box_errors", "1.89"), ("opening", "17,354 and 5,758 rows"), ("plan", "85%")):
            self.refuses(("work", "gg", key), g[key].replace(term, ""))

    def test_latest_rehearsal_log_and_superseded_claims(self):
        visible, older = build.logbook(self.data, self.as_of).split("<details")
        for phrase in ("12:00", "D556 in final checks"):
            self.assertIn(phrase, older)
        self.assertIn("22:43</time><span>Transport audit · HOLD", older)
        for phrase in ("17:12", "16:58", "47/47 repeats agreed then", "after missing the indirect check", "11 times faster",
                       "16:55", "16:44", "16:26", "16:25", "16:12", "16:06", "15:56", "15:47", "In 73 cases the first two calculations",
                       "third uses its own and agrees"):
            self.assertIn(phrase, older)
        for name in ("DATA.md", "status.json", "index.html"):
            text = (build.ROOT / name).read_text()
            for stale in ("3.6–4.9", "395 have one calculation", "47/442", "No full event run", "22 of 658", "40 running", "until all 47 agree",
                          "Still running at 13:29", "Rerunning after mid-pass stop", "no complete run here",
                          "Pending · complete rehearsal folder", "15/108 cases", "across 25 public events"):
                self.assertNotIn(stale, text)

    def test_frozen_refusal_sample_is_not_the_error_sample(self):
        gg = self.data["work"]["gg"]
        card, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for phrase in ("refused 2 of 22 public events in range", "1/13 refused", "1/9",
                           "not a measured blind refusal rate", "10 of 28 public events",
                           "572, 600 and 818 GeV complete", "1177 GeV six boxes only"):
                self.assertIn(phrase, text)
        self.assertNotIn("2/18", card)
        for term in ("2 of 22", "1/13", "1/9", "not a measured"):
            self.refuses(("work", "gg", "box_refusal"), gg["box_refusal"].replace(term, ""))

    def test_both_public_openings_and_outstanding_draw_conditions(self):
        gg = self.data["work"]["gg"]
        card, fold = build.gluon_card(gg, self.data["gluon_test"]).split("<details")
        self.assertIn("not a pass", card)
        self.assertIn("no agreement may be claimed", card)
        for key, phrase in (("opening", "17,354 and 5,758 rows"), ("opening", "INCOMPLETE as predicted"),
                            ("opening", "nine rows at six events"), ("opening", "1.9 times summed stated errors"),
                            ("folder", "132 files"), ("folder", "nine checks unmet"), ("folder", "no program fault"),
                            ("folder", "ten events together"), ("repairs_trial", "regenerated run list"),
                            ("repairs_trial", "public trial seed"), ("repairs_trial", "left processes running"),
                            ("needed", "no agreement may be claimed")):
            self.assertIn(phrase, card if key == "needed" else fold)
            self.assertIn(phrase, (build.ROOT / "DATA.md").read_text())
            self.refuses(("work", "gg", key), gg[key].replace(phrase, ""))

    def test_693_angle_rechecks_and_transport(self):
        q = self.data["no_light"]
        second = build.stored(q).split("<strong>Second event</strong>")[1].split("<strong>Still missing")[0]
        checks = ("All 52 repeats agree", "Three of nine", "All three met the limit", "24 entries agree",
                  build.scientific("8e-18"), "Five more", "one in the full test", "not tested by this", "cost and size")
        self.assertEqual([second.index(p) for p in checks], sorted(second.index(p) for p in checks))
        for key, term in (("angle", "numerators and signs"), ("angle", "24 entries"), ("angle", "All nine"),
                          ("transport_check", "20,228"), ("transport_check", "Shared starts"),
                          ("transport_time", "elapsed"), ("today", "442 graphs")):
            self.refuses(("no_light", key), q[key].replace(term, ""))
        for name in ("DATA.md", "status.json", "index.html"):
            text = (build.ROOT / name).read_text()
            for stale in ("Pre-fix public trials", "two are running", "Sealing rehearsal under way",
                          "442/453 second values. No finite sum.", "rehearse sealing and opening"):
                self.assertNotIn(stale, text)

    def test_review_preserves_limits_of_the_693_checks(self):
        q = self.data["no_light"]
        closed, fold = finite_card(build.stored(q)).split("<details", 1)
        self.assertIn("52/442 graphs (chosen, not random)", fold)
        self.assertIn("Four results are sealed, with no comparison reported.", fold)
        self.assertIn(build.scientific("5e-7") + " of its graph", fold)
        self.assertNotIn("found no sign of prior access", fold)
        for text in (fold, (build.ROOT / "DATA.md").read_text()):
            for phrase in ("fixed before any result", "Starts, paths, reduction, numerators and signs",
                           "same at both angles", "All nine checked at two angles",
                           "even when values agree", "other forms could escape",
                           "better starting values and assembly", "No complete sum at any energy",
                           "No repeat planned. By analogy alone"):
                self.assertIn(phrase, text)
        for key, phrase in (("second_event", "chosen, not random"), ("event_gap", "better starting values"),
                            ("event_gap", "No complete sum"), ("outer", "No repeat planned."),
                            ("angle", "same at both angles"), ("repeat_693", "even when values agree"),
                            ("dry_run", "wrong event in a file header")):
            self.refuses(("no_light", key), q[key].replace(phrase, ""))
        self.refuses(("no_light", "dry_run"), q["dry_run"] + " The test passed.")
        self.refuses(("log", 0, "text"), q["dry_run"].split("Both checks also ")[-1])

    def test_transport_conditional_approval_precedes_historical_audit(self):
        q = self.data["no_light"]
        card, detail = finite_card(build.stored(q)).split("<details", 1)
        self.assertNotIn("RustFlow", card)
        self.assertNotIn("253 s", card)
        self.assertIn("starting values were too imprecise for a usable stated error", detail)
        self.assertLess(detail.index("Transport version 3.1"), detail.index("Pre-fix build"))
        order = ["28 Dec, 12:33 UTC", "Transport version 3 cleared the audit for internal use under conditions", "Independent audit", "HOLD", "13 tests still awaited a rerun then", "34 of 402 lines", "368 met both", "Measured costs",
                 "20,228 integrals", "Second event"]
        self.assertEqual([detail.index(t) for t in order], sorted(detail.index(t) for t in order))
        for key, terms in {
            "transport_approval": ("internal use under conditions", "before and after", "another start",
                                   "paths are excluded", "one fewer digit"),
            "transport_audit": ("Seven ways to understate errors", "four aborts or silent acceptances",
                                "two wrong refusals", "seven interim fixes", "28,850 random cases",
                                "One understated error remained", "13 tests still awaited a rerun then"),
            "line_check": ("34 of 402 lines", "368 met both", "D471, D473, D479, D481", "within sealed stated errors",
                           "{3e-12} to {9e-11}", "limit {1e-12}", "{eps3}", "28 lines exceeded the sum of both stated errors",
                           "1.3 to 17", "two among the eight", "{3e-21}", "four times the printed error plus {1e-30}",
                           "555 values from the 693 GeV repeats", "not used to choose it", "none outside",
                           "At 500 GeV that test was inconclusive", "No sealed number changed", "Errors shared by all runs stay invisible"),
            "transport_check": ("Measured before the interim audit fixes", "slowed small systems", "28 to 57",
                                "20,228 integrals", "71 charts", "{5.3e-19}", "{1e-18}", "146 missed the stated-error limit",
                                "all below {1e-20}", "14/142 met 24 digits", "Shared starts can hide start errors", "did not verify the error estimates"),
        }.items():
            self.assertIn(build.words(q[key]), detail)
            for term in terms:
                self.assertIn(term, q[key])
                self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_rehearsal_scope_deadlines_and_independent_draw(self):
        g = self.data["work"]["gg"]
        card, detail = build.gluon_card(g, self.data["gluon_test"]).split("<details")
        self.assertLess(card.index("FAIL"), card.index("Second blind test"))
        self.assertLess(card.index("Second blind test"), card.index("no replacement was left"))
        for key, term in (("next", "No compared number failed"), ("next", "no replacement was left"),
                          ("needed", "no agreement may be claimed"), ("needed", "not a pass")):
            self.assertIn(term, card)
            self.refuses(("work", "gg", key), g[key].replace(term, ""))
        for key, terms in {
            "dress": ("Public rehearsal, not a blind test", "Two draws agreed", "30 events accepted", "88 minutes",
                      "one of ten", "34 minutes", "INCOMPLETE as expected",
                      "2,879 rows", "7.9% of the limit", "No failed gate, reserve, refusal or cut-off run"),
            "texts": ("same model", "118 text issues", "No limit, range or program changed"),
            "draw_trial": ("25/25", "23/23 common events", "Planned stop untested"),
            "madloop": ("first program", "tree and one loop", "Colour sums only"),
            "folder": ("Unrehearsed then", "multiple replacements"),
        }.items():
            self.assertIn(build.words(g[key]), detail)
            for term in terms:
                self.assertIn(term, g[key])
                self.refuses(("work", "gg", key), g[key].replace(term, ""))

    def test_chosen_repeats_and_subtraction_are_not_a_sum(self):
        q = self.data["no_light"]
        card, detail = finite_card(build.stored(q)).split("<details", 1)
        self.assertNotIn("Blind repeats of 52", card)
        self.assertIn("52/442 graphs (chosen, not random)", detail)
        self.assertIn("25 more graphs", detail)
        self.assertIn("No physical value adopted", detail)
        self.assertEqual(re.findall(r"D[0-9]+", q["stored_693"]), ["D171", "D274", "D290", "D540", "D585"])
        for key, term in (("stored_693", "{7.4e-18}"), ("stored_693", "no comparison reported"),
                          ("paths_693", "2⁻⁶⁶"), ("paths_693", "2⁻⁶⁰"), ("paths_693", "each singularity"),
                          ("subtraction", "15 numbers"), ("subtraction", "{2e-37}"), ("subtraction", "{4e-48}"),
                          ("subtraction", "No graph tested"), ("schedule", "does not count"),
                          ("last_paths", "Mea3 (three)"), ("event_gap", "No physical value adopted")):
            self.assertIn(build.words(q[key]), detail)
            self.refuses(("no_light", key), q[key].replace(term, ""))

    def test_reports_keep_correction_and_measurement_times_separate(self):
        entries = {(e["date"], e.get("time")): e["text"] for e in self.data["log"]}
        for clock, term in (("17:58", "Corrected on the page"), ("17:58", "wrongly said the third checks"),
                            ("21:56", "971 CPU s"), ("22:02", "521 CPU s in a separate run"),
                            ("22:28", "report"), ("22:43", "HOLD"), ("23:20", "remaining eight"),
                            ("23:21", "28 exceeded stated errors")):
            self.assertIn(term, entries["2026-12-26", clock])
        pause = entries["2026-12-27", "15:50"]
        for term in ("expired sign-in", "23:00 on 26 Dec", "15:50 on 27 Dec", "except in two sessions"):
            self.assertIn(term, pause)
        self.assertIn("Corrected on the page at 17:58 UTC on 26 Dec", self.data["no_light"]["shared_algebra"])

    def test_review_preserves_counter_and_energy_cut_evidence(self):
        gg = self.data["work"]["gg"]
        detail = build.gluon_card(gg, self.data["gluon_test"]).split("<details")[1]
        self.assertNotIn("At 707, 827 and 885 GeV", detail)
        for key, phrase in (("review", "slightly different paths"), ("review", "912, 1220 and 1263 GeV"),
                            ("pair_cut", "1.66"), ("pair_cut", "1.13"), ("pair_cut", "0.63")):
            self.assertIn(phrase, detail)
            self.refuses(("work", "gg", key), gg[key].replace(phrase, ""))

    def test_page_152_timing_note_is_folded_and_its_cutoff_expired(self):
        update = next(e for e in self.data["log"] if "highlights_as_of" in e)
        self.assertLess(build.entry_time(update), self.as_of)
        self.assertEqual(update["text"], "Timing table · accuracy setting of every row named.")
        self.assertTrue(update["folded"])
        self.assertEqual(update["highlights_as_of"], "2026-12-27T16:20:00Z")
        page = build.render(self.data, self.perf)
        self.assertNotIn("An audit put it on hold.", page)
        self.assertNotIn("An audit put it on hold.", (build.ROOT / "DATA.md").read_text())
        visible, folded = page.split("Other entries")
        self.assertNotIn(update["text"], visible)
        self.assertIn(update["text"], folded)
        self.assertNotIn("transport fell", page.split("</aside>")[0])
        self.data["log"].append(dict(update, date=self.as_of.date().isoformat(), time=self.as_of.strftime("%H:%M")))
        future = self.as_of + timedelta(minutes=1)
        self.refuses(("log", -1, "highlights_as_of"), future.strftime("%Y-%m-%dT%H:%M:%SZ"))

    def test_december_27_corrections_stay_folded(self):
        entries = [e for e in self.data["log"] if e["date"] == "2026-12-27"][:2]
        self.assertEqual([(i["date"], i["time"], i["folded"]) for i in entries],
                         [("2026-12-27", "16:15", True), ("2026-12-27", "16:10", True)])
        card, fold = build.logbook(self.data, self.as_of).split("<details", 1)
        for phrase in ("Gluons · two checking programs corrected before the freeze.",
                       "Quarks · stricter error rule for fitted lines. No sealed number changed."):
            self.assertNotIn(phrase, card)
            self.assertIn(phrase, fold)

    def test_repeated_steps_checkers_and_missing_signatures(self):
        g = self.data["work"]["gg"]
        card, fold = build.gluon_card(g, self.data["gluon_test"]).split("<details", 1)
        self.assertNotIn("95 planted faults", card)
        self.assertIn(build.words(g["texts"]), fold)
        for phrase in ("Two small checking programs rejected a correct result", "interrupted step", "Both corrected",
                       "48 correct made-up cases pass", "95 planted faults", "author's check",
                       "no later report",
                       "16 issues", "one number was too good", "two of the 20 checks rested on incomplete work",
                       "No limit, range, amplitude program or comparison rule changed"):
            self.assertIn(phrase, g["texts"])
            self.refuses(("work", "gg", "texts"), g["texts"].replace(phrase, ""))

    def test_upper_bound_and_scope_of_checks(self):
        for group, fields in [(("work", "gg"), {"reruns": ("at most about {2e-16}",), "six": ("first pass",)}),
                              (("no_light",), {"integral_trial": ("median about {2e-6}", "largest {2.4e-4}", "random error only"),
                                              "pending_checks": ("blindness",), "paths_693": ("return or alternate paths",),
                                              "equations": ("across four groups",)})]:
            data = self.data["work"]["gg"] if group[0] == "work" else self.data["no_light"]
            for key, phrases in fields.items():
                for phrase in phrases:
                    self.assertIn(phrase, data[key])
                    self.refuses(group + (key,), data[key].replace(phrase, ""))

    def test_channel_replacement(self):
        perf = self.measurements()
        row = perf["rows"][0]
        row.update(id="two_light", setting="normal")
        perf["rows"].append(dict(row, channel="gg", call="fresh process"))
        rows = build.measurements(self.data, perf)
        self.assertEqual([r["channel"] for r in rows if r["id"] == "two_light"], ["qqbar", "gg"])
        self.assertEqual(rows[0 if self.data["quark_released"] else -1]["id"], "quark_nl1")
        table = build.table(build.validate(self.data, self.now), rows, self.data["work"]["qqbar"])
        self.assertIn("loaded · normal", table)
        self.assertIn("fresh · normal", table)
        self.assertIn("max 9×10<sup>−8</sup>", table)


if __name__ == "__main__":
    unittest.main()
