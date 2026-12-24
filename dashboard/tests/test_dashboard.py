"""Run from dashboard with python -B -m unittest discover -s tests."""
from copy import deepcopy
from datetime import timedelta
from html.parser import HTMLParser
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import build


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

    def test_repeatable_and_current(self):
        page = build.render(self.data, self.perf)
        self.assertEqual(page, build.render(*build.read_inputs()))
        self.assertEqual(page.encode(), (build.ROOT / "index.html").read_bytes())

    def test_targets(self):
        links = Links()
        links.feed(build.render(self.data, self.perf))
        self.assertEqual(len(links.ids), len(set(links.ids)))
        self.assertEqual(links.links.count(build.ARCHIVE), 1)
        for url in links.links:
            if url.startswith("#"):
                self.assertIn(url[1:], links.ids)
            elif url not in (build.REPO, build.REPO + "#full-virtual-at-any-event",
                             build.REPO + "#all-gluon-poles-in-one-call", build.ARCHIVE, build.RUSTRED, "data:,"):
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
                    build.render(d, now=self.as_of)

    def test_sums_and_stages(self):
        self.refuses(("work", "qqbar", "groups", 0, 1), 97)
        self.refuses(("work", "gg", "groups", 0, 3), 0, "Complete")
        self.refuses(("work", "gg", "listed"), 1)
        self.refuses(("work", "qqbar", "independent", "remaining"), -1)
        self.refuses(("no_light", "gg", "open"), -1)

    def test_dates_and_last_day(self):
        future = self.as_of + timedelta(days=1)
        self.refuses(("as_of",), future.strftime("%Y-%m-%dT%H:%M:%SZ"))
        self.refuses(("log", 0, "date"), future.date().isoformat())
        self.refuses(("history", "gg"), {future.date().isoformat(): self.data["work"]["gg"]["calculated"]})
        for minutes, expected in ((1439, True), (1440, False), (-1, False)):
            when = self.as_of - timedelta(minutes=minutes)
            e = {"date": when.date().isoformat(), "time": when.strftime("%H:%M")}
            self.assertEqual(build.recent(e, self.as_of), expected)

    def test_states_and_checks(self):
        self.refuses(("amplitudes", 0, "state"), "Almost")
        self.refuses(("map", "gg", "n1"), "Almost", "Released")
        self.refuses(("amplitudes", 0, "check"), None, "", " ", "pending")
        self.refuses(("work", "qqbar", "missing"), "Proven", "Certified", "Validated", "Guaranteed")
        self.refuses(("work", "gg", "summary"), "Confirmed")
        self.refuses(("amplitudes", 0, "check"), "incomplete", "not yet", "untested", "tbd", "none", "n/a",
                     "First new-event test incomplete.", "Still pending")
        quark = next(a for a in self.data["amplitudes"] if a["id"] == "quark_nl1")
        quark["state"] = self.data["map"]["qqbar"]["n1"] = "Released"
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
                           "Internal checks on every call", "MadLoop · 15 " + build.Q, "12 distinct gg events",
                           "0.49–1.2 TeV", build.scientific("1.1e-12"), "helicity sum"):
                self.assertIn(phrase, row)
            self.assertIn("one loop through the finite part", page.split("</header>")[0])
            self.assertIn("pp_tth.full_virtual(", page)
            self.assertNotIn("FullVirtualCalculator", page)
            self.assertNotIn(">n/a<", row)
        self.assertIn("Independent audit and clean installation", page)
        self.assertIn("40 random points per channel", page)
        self.assertIn("No refusals", page)
        self.assertIn("stored boundary tables", page)
        self.assertIn(build.scientific("1.7e-15"), page)

    def test_open_call_and_limits(self):
        page = build.render(self.data, self.perf)
        before, call = page.split('<div id="call" class="calls">')
        self.assertIn('href="#call"', before)
        self.assertEqual(before.count("<details"), before.count("</details>"))
        limits = before.split('class="limits"')[1].split("</p>")[0]
        for phrase in ("15–16 digits", "Stated errors are numerical only", "Momentum rounding", build.scientific("1.7e-15"), "stored boundary"):
            self.assertIn(phrase, limits)
        snippet = call.split("<pre><code>")[1].split("</code>")[0]
        compile(snippet, "example", "exec")
        for phrase in ('"gg", momenta', "mt**2", "n_light=5", "last_epsilon_power=0"):
            self.assertIn(phrase, snippet)
        poles = call.split("<pre><code>")[2].split("</code>")[0]
        compile(poles, "poles", "exec")
        self.assertEqual("".join(poles.split()), "poles=pp_tth.full_gluon_poles(momenta,mt,mh,mt**2)")
        for phrase in ('"qqbar"</code> put the quark first', "five four-vectors in GeV",
                       "computes its own one-loop input", "1/(16π²)", "unit vertex couplings",
                       "no initial-state average", "One refused event stops the whole batch",
                       "#full-virtual-at-any-event"):
            self.assertIn(phrase, call)
        one, four = call.split("All four HV poles in gg")
        self.assertIn(build.REPO + "#full-virtual-at-any-event", one)
        self.assertNotIn("#full-virtual-at-any-event", four)
        for phrase in (build.REPO + "#all-gluon-poles-in-one-call", "tree_poles_only=True",
                       "changed from 2 poles (ms) to all 4 HV poles (seconds)",
                       "One refused event stops the whole batch"):
            self.assertIn(phrase, four)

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

    def test_median_in_intro_tracks_fresh_default(self):
        rows = build.measurements(self.data, self.perf)
        intro = build.introduction(self.data, rows)
        self.assertIn("all four HV two-loop poles by default", intro)
        self.assertIn(build.duration(2.55103), intro)
        for row in rows:
            if row.get("scope") == "4 HV" and row["call"] == "Fresh":
                row["median"] = 4
        self.assertIn(build.duration(4), build.introduction(self.data, rows))
        self.assertNotIn("median", build.introduction(self.data, []))
        self.assertNotIn("{pole_time}", build.render(self.data))

    def test_timing_selection_and_statistics(self):
        page = build.render(self.data, self.perf)
        chart = page.split("<figure")[1].split("</figure>")[0]
        records = build.measurements(self.data, self.perf)
        self.assertEqual(len(records), 18)
        self.assertEqual(chart.count('class="reading '), 18)
        self.assertEqual(page.split('class="wall"')[1].split("</table>")[0].count('<th scope="row">'), 18)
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
            self.assertEqual(r["source"]["points"], 10 if r["call"].endswith("fine") else 40)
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
        self.assertIn("4 HV poles by default", chart)
        self.assertIn("AMD EPYC 9754", page)
        self.assertIn("0.501–5.39 TeV", page)
        self.assertIn("7.71 MB", page)
        self.assertIn("14.8 MB", page)

    def test_pole_scope_and_harder_sample(self):
        html = build.render(self.data, self.perf)
        chart = html.split("<figure")[1].split("</figure>")[0]
        poles = html.split(">Two-loop poles<small>")[1].split("</tbody>")[0]
        for key in ("eps4", "eps3"):
            self.assertIn(build.TERMS[key], chart)
        self.assertLess(chart.index("Two-loop poles · all 4"), chart.index("Two-loop poles · 2 of 4"))
        self.assertIn("CDR still lacks 1/ε", poles)
        self.assertIn(build.Q + " · Internal second program", poles)
        for phrase in ("’t Hooft–Veltman", "10 events from 1.01 to 15 T", "0.39 of the stated error",
                       build.error(2.06348e-14), build.error(3.68338e-14), "17.0 MB", "29.9 MB"):
            self.assertIn(phrase, poles)
        for phrase in ("40 of 40 new points", "Numerical error for 1/ε only", "1,000 ordinary events"):
            self.assertIn(phrase, html)
        for obsolete in ("last_epsilon_power=1", "through ε¹", "A single call is in work", "Two calls"):
            self.assertNotIn(obsolete, html)
        for phrase in ("tree_poles_only", "25–51 CPU s", "near −z", "top or antitop",
                       "Helicity sums can partly hide the loss", "24 Dec", "Fresh · default", "Loaded · default"):
            self.assertIn(phrase, chart)
        self.assertEqual(chart.count(" · default</div>"), 2)
        warning = chart.split("<strong>Precision fix</strong>")[1].split("</p>")[0]
        self.assertIn(build.words("Born and poles, {n2} and two-loop poles"), warning)
        self.assertIn("silently lost digits", warning)
        self.assertIn(build.words("At |{pz}| = 200 GeV, Born helicity errors were {4e-7} at {pt} = 1 MeV "
                                  "and 1% at 0.01 MeV."), warning)
        self.refuses(("fix",), "")
        self.refuses(("beam_error",), "")
        self.refuses(("amplitudes", 3, "state"), "Under test")
        self.assertEqual(chart.count("Two-loop poles · all 4"), 2)
        self.assertEqual(chart.count("Two-loop poles · 2 of 4"), 2)
        self.assertNotIn("1/e", html)
        perf = self.measurements()
        perf["rows"][0].update(id="two_loop_poles", channel="gg", setting="fine")
        with self.assertRaises(ValueError):
            build.render(self.data, perf)
        limits = html.split('class="limits"')[1].split("</p>")[0]
        for phrase in ("8 extreme events out of 120", "112", "95%", "37 CPU s", "173 s",
                       build.scientific("2e-12"), build.scientific("9e-8"), "Fine · median 60 CPU s", "slowest 322 s"):
            self.assertIn(phrase, limits)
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
        self.assertIn(f'Updated <time id="as-of" datetime="{self.data["as_of"]}">{label}</time>', page)
        self.assertIn(build.words("Quark {n1} sample · 40 normal · 10 fine"), page)
        self.assertNotIn("Quark test events", page)
        self.assertIn("Stated errors are relative estimates (median and maximum), not bounds.", page)
        for duplicate in ("Median times per calculation", "MB shows peak RAM", "“Both” in one call.", "No preparation."):
            self.assertNotIn(duplicate, page)
        self.assertIn("Separate stability run without a reference", page)

    def test_digits_on_request_unreleased(self):
        page = build.render(self.data, self.perf)
        works, research = page.split('<section id="underway">')
        self.assertNotIn("Digits on request", works)
        self.assertIn("Double precision in and out (15–16 digits)", works)
        self.assertIn("Double precision. No general error guarantee", works)
        self.assertEqual(research.count("<h3>Digits on request"), 1)
        plan = research.split('class="digits">')[1].split("</article>")[0]
        public, more = plan.split("<details")
        for phrase in ("Unreleased", "at least 16 digits of numerical convergence", "No proof of the formulas",
                       "Written, in audit",
                       "1.0–1.5 CPU s", "5.2–5.5 CPU s", "Audited on full events",
                       "About 1 CPU min for 16 digits, 5 for 30 and 12–14 for 40",
                       "At 600 GeV · 64 digits in 88 CPU min, 50 checked against a higher request",
                       "Two-loop poles", "In work. Planned after the new-event test"):
            self.assertIn(phrase, public)
        for phrase in ("refusal or the digit count reached", "requests for 1–130", "60 requests for 16–50",
                       "5 events per channel", "Above 50 digits", "126 of 130", "12 CPU s", "40 for gg",
                       "3.9–5.7", "14–17 CPU s", "56–73 CPU s", "193", "1,092 comparisons", "outside the audit",
                       "reached 16 digits", "Estimated 800–1,300 CPU s", "estimated 8,600", "hardest measured event"):
            self.assertIn(phrase, more)
        self.assertNotIn("1–130 correct", research)
        self.assertNotIn("126 of 130", public)
        self.refuses(("digits", "poles"), "")
        self.refuses(("digits", "notes"), [], [""])
        self.refuses(("digits", "state"), "Released", "In use")
        self.refuses(("digits", "one"), "", "token=private")

    def test_gluon_difference_and_error_columns(self):
        table = build.precision_table(self.data["work"]["gg"])
        self.assertIn("Relative to each graph’s largest coefficient.", table)
        self.assertIn("Some errors were understated", table)
        self.assertLess(table.index("Largest difference"), table.index("Largest stated error"))
        rows = table.split("<tbody>")[1].split("</tbody>")[0].split("</tr>")[:-1]
        expected = (
            ("16 pentagons · all 4 energies", "3.1e-11", "3.1e-9"),
            ("56 light triangles · 520, 600 GeV", "2.1e-7", "4.0e-7"),
            ("6 light triangles · all 4 energies", "6.8e-11", "6.5e-9"),
            ("12 light boxes · 500 GeV", "2.5e-8", "≤1.7e-7"),
            ("12 light boxes · 520 GeV", "2.9e-8", None),
            ("12 light boxes · 600 GeV", "3.4e-8", None),
            ("12 light boxes · 1,000 GeV", "5.9e-8", "≤1.7e-7"),
            ("6 light boxes · 500, 520, 600 GeV", "2.6e-8", "5.8e-8"),
            ("6 light boxes · 1 TeV · coarse", "2.3e-6", "2.4e-6"),
            ("33 products and 50 top loops", "≤1e-11", None),
        )
        for row, (label, diff, error) in zip(rows, expected, strict=True):
            name, first, second = row.split("<td>")
            self.assertIn(label, name)
            for value, cell in ((diff, first), (error, second)):
                if value:
                    self.assertEqual(cell, ("≤" if value.startswith("≤") else "")
                                     + build.scientific(value.removeprefix("≤")) + "</td>")
                else:
                    self.assertIn("No number reported", cell)
        self.assertIn("Blind box checks only at 1 TeV (12) and 520 GeV (6)", table)
        self.assertIn("no error of its own at 520 or 600 GeV", table)
        self.assertIn("Top loops at 520 GeV were not blind", table)
        self.refuses(("work", "gg", "precision", 0, 1), "typo", "1e-0")
        self.refuses(("work", "gg", "precision", 3, 2), "unknown", "≤0", "≤1e-0", 0)

    def test_gluon_limits_and_correction(self):
        page = build.render(self.data, self.perf)
        public, detail = page.split('id="gg">')[1].split("</article>")[0].split("<details")
        order = ("Test at new events still ahead", "first rehearsal failed", "accepted for the test under two conditions",
                 "64 public events", "Calculated twice", 'max="407" value="407"', "<strong>Missing",
                 "1.96 TeV", "Four light boxes", "Six light triangles", "<strong>Next")
        offsets = [public.index(text) for text in order]
        self.assertEqual(offsets, sorted(offsets))
        self.assertIn("agree (known)", build.history(self.data))
        for key in ("verdict", "rehearsal", "repair", "complete", "risk", "rules", "missing",
                    "fast", "boxes", "triangles", "next"):
            self.refuses(("work", "gg", key), "")
        for phrase in ("4 refusals, 2 allowed", "without refusal", "Repeat not blind", "Poles cancelled within errors",
                       "Libraries shared for 116 graphs", "summation and subtraction", "planted finite error",
                       "399 of 407 graphs", "missing 8", "wrong path in 31 of 200 trials", "New path frozen",
                       build.scientific("4e-8"), "outside review caught a wrong first new path in one trial",
                       "Revised and frozen again", "Review complete", "correct side of every zero at 31 events",
                       "about 1,800 paths", "none wrong", "No proof for all events", "All 8 controls succeeded at 08:10",
                       "Freeze the second calculation, rehearse, then draw events", "Earliest freeze · 24 Dec evening",
                       "stretch target per independent review", "No result before 25 Dec"):
            self.assertIn(phrase, public)
        for phrase in ("52 of the 64", "initially incomplete", "conflicting instructions", "No objection on retry",
                       "7 new comparisons", "52 fast runs", "restarts the test", "3 events", build.scientific("1.3e-2"),
                       "No bound", "both errors and test limits", "68 rehearsal events", "Relaxed limits resolved 2",
                       "Limits relaxed before any draw", "32 of 60 values are zeros", "In 2 trials",
                       "silently returned values", "within stated errors", "follows the zeros",
                       "Within the relaxed", "above the earlier", "13,000–17,000 CPU s", "39–52 min on 6–7 cores"):
            self.assertIn(phrase, detail)
        for obsolete in ("405 of 407", "effect unknown", "200/200", "Package 6.1", "due 09:30",
                         "Written report pending", "19 trial events", "1,100 paths", "run 8 controls"):
            self.assertNotIn(obsolete, public + detail)
        for value in ("1e-6", "1e-4", "1e-3"):
            self.assertIn(build.scientific(value), detail)
        self.assertIn(build.scientific("1e-8"), detail)
        self.refuses(("work", "gg", "estimates", 0, "error"), "unknown")
        self.refuses(("history", "agreement", "2026-12-24"), 311)

    def test_second_gluon_values_by_energy(self):
        g = self.data["work"]["gg"]
        card = build.work_card("gg", g)
        self.assertIn('max="407" value="407"', card)
        self.assertIn("Calculated twice at 4 known energies", card)
        self.assertEqual([(e["gev"], e["compared"], e["missing"]) for e in g["estimates"]],
                         [(v, 407, {}) for v in (500, 520, 600, 1000)])
        table = build.energy_checks(g)
        self.assertIn("Estimates relative to the squared tree", table)
        self.assertIn(build.words("Within the relaxed {1e-3} limit, above the earlier {1e-8} target at 500 and 520 GeV"), table)
        self.assertIn("".join(f'<th scope="col">{n}</th>' for n in ("500", "520", "600", "1,000")), table)
        self.assertIn("".join(f"<td>{build.scientific(n)}</td>"
                              for n in ("3.0e-8", "1.2e-8", "4.3e-9", "3.2e-9")), table)
        field = ("work", "gg", "estimates", 0)
        self.refuses(field + ("gev",), 520, 0, -1)
        self.refuses(field + ("compared",), 385, 408, True)
        self.refuses(field + ("missing",), {"boxes": 1}, {"boxes": -1}, {"boxes": False})
        g["estimates"][1].update(compared=401, missing={"boxes": 6})
        partial = build.render(self.data, self.perf)
        self.assertNotIn("Calculated twice at 4 known energies", partial)
        self.assertIn("Graphs compared / 407", partial)
        self.assertIn("<td>401</td>", partial)

    def test_release_scope_and_published_comparison(self):
        page = build.render(self.data, self.perf)
        self.assertIn(build.words("No complete finite {n1} or {n0} term is released."),
                      page.split("</header>")[0])
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for phrase in ("Separate check", "Higgs mass", "14 of 15 published values",
                       "3 summed errors", "3.6 for an unknown reason"):
            self.assertIn(phrase, folded)
            self.assertNotIn(phrase, visible)
        for phrase in ("arXiv:2402.03301", "0.3%", "one colour component"):
            self.assertIn(phrase, folded)

    def test_quark_verdict_and_independent_counts(self):
        page = build.render(self.data, self.perf)
        check = "Two calculations agree at 4 known events. Final test at 8 new events running."
        self.assertIn(check, page.split('class="amplitudes"')[1].split("</table>")[0])
        self.assertIn(build.badge("Final test running"), build.coverage(self.data))
        self.assertEqual(build.MAP["Final test running"], build.STATES["Under test"])
        self.assertNotIn("No third test", page)
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        self.assertTrue(visible.split("</h3>")[1].strip().startswith(
            '<div class="explain"><p><strong class="verdict">Final test running</strong> · started 24 Dec 08:23.'))
        for phrase in ("Eight new random events, all 87 graphs and the sum, two programs each",
                       build.words("Limit set before the draw · {1e-6} of each value’s natural size"),
                       "No known error in our program", "Result expected 24 Dec afternoon",
                       "Earlier test failed under its much stricter rule", "highest energy", "8 one-loop values",
                       build.words("by up to {7e-13} relative to an old reference"), "third program agrees with us on all 8",
                       "likely lost digits", "No repaired run shows this",
                       "Independent program · final coverage", 'max="85" value="37"', "Full comparison at new events",
                       "Shared graph list, finite-part definition and subtractions untested",
                       "If it passes, audit the package started at 08:23",
                       "then release one call for 1–64 digits on request"):
            self.assertIn(phrase, visible)
        for old in ("Second test did not pass", "Round 1 failed", "Round 2 opened", "120 stayed closed"):
            self.assertNotIn(old, visible)
            self.assertIn(old, folded)
        for phrase in ("Round 2 incomplete", "All 8 from one effect", "4.7 to 16 times", "limit 3", "integer format",
                       "Round 2 opened 3 of 9 events", "new reference", "Judged groups agreed at 2",
                       "blocked the third", "3 of 9 in all", "Exact printed matches", "full set closed",
                       "Larger errors", "The failure stands", "changed no values", "only 1 of 9",
                       "double pole", build.scientific("5e-13"), build.scientific("1e-18"), "3 of 9 judged",
                       "6 lacked precise references", "Beyond the 37, the other 50 graphs (48 plus 2 exact zeros)",
                       "each have a separately written program",
                       "before reading new values", "41 one-loop rows", "On rerun", "8 disputed rows", build.words("μ = {mt}"),
                       "all 9 events covered 477 values", "5 of 8 groups", "173 printed matches", "Only the normal setting", "Renormalisation and infrared",
                       "squares lacked direct references at 3 events", "unexplained",
                       "new program’s author", "18 of 477 cases", "9.4 times", "6 unopened events",
                       "20 of 46 two-loop", "all 12 one-loop blocks", "inconclusive", "10 of 276",
                       "Across all 9", "one group at 3 events and one loop at 4"):
            self.assertIn(phrase, folded)
        self.refuses(("map", "qqbar", "n1"), "Under test", "Released", "Second test did not pass")
        self.refuses(("work", "qqbar", "verdict"), "Released", "Second test did not pass")
        for key in ("final_test", "missing", "next"):
            self.refuses(("work", "qqbar", key), "", None)
        self.refuses(("work", "qqbar", "second"), {})
        self.refuses(("work", "qqbar", "second", "rounds"), "Incomplete")
        self.refuses(("work", "qqbar", "independent", "by_group", 1), 10, 12)
        self.refuses(("history", "independent", "2026-12-24"), 25)
        self.refuses(("log", 0, "text"), "Test passed after correction", "Gluon sums passed")

    def test_second_quark_test_needs_failure_and_context(self):
        for key in ("failure", "limits", "cause", "incomplete", "later", "coverage", "notes"):
            self.refuses(("work", "qqbar", "second", key), "", None)

    def test_release_and_deadlines(self):
        page = build.render(self.data, self.perf)
        for phrase in ("before release.", "20:00 UTC", "20:15 UTC", "20:30 UTC", "20:45 UTC",
                       "21:15 UTC", "21:30 UTC", "under heavy load", "still refuses 1", "59 of 63",
                       "138 s CPU", "500 GeV Missing", "graph values below 1 TeV", "independent one is due"):
            self.assertNotIn(phrase, page)
        for word in ("validated", "confirmed", "proven", "passed"):
            self.assertNotIn(word, page.lower())
        current = page.split('id="underway">')[1].split('class="diary"')[0]
        self.assertNotRegex(current, r"(?i)\b(?:due|by|planned for) (?:0\d|1[0-7]):\d\d\b")
        for obsolete in ("06:50", "07:30", "08:30", "09:00", "09:30", "11:00", "13:00", "14:00", "16:00"):
            self.assertNotIn(obsolete, current)
        for obsolete in ("9-digit target", "missing integrals", "no precise second value", "67 of 68",
                         "5,000 cpu s", "3,000 per further", "graph still unsummed",
                         "two calls give", "without a finished method", "the repair awaits audit"):
            self.assertNotIn(obsolete, page.lower())
        self.assertTrue(all("repair" not in a and "research" not in a for a in self.data["amplitudes"]))

    def test_retired_claims(self):
        page = build.render(self.data, self.perf)
        for stale in ("first part of the second test", "is being finalised", "876 numbers", "45 CPU hours", "44–53 CPU s",
                      "420–1,500", "389 graphs", "16:45 UTC", "18:30 UTC", "0.084 s", "0.42 s",
                      "2 pentagons lack", build.scientific("8e-2"), "16:48", "19:00 UTC"):
            self.assertNotIn(stale, page)

    def test_provisional_graphs_keep_release_counts(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        coverage = build.coverage(self.data)
        for text in ("451 of 639 released", "1,954 of 3,313 released"):
            self.assertIn(text, coverage)
        for text in ("155 of 214", "18 unreleased graphs (196 released)", "94 released, 62 open", "all 156 quark graphs"):
            self.assertIn(text, section)
        for key in ("remainder", "error", "combined", "sum", "summary", "missing", "energy", "event", "cost", "method",
                    "pilots", "gluon", "top_plan", "software_next"):
            self.refuses(("no_light", key), "")
        for key in ("notes", "method_notes", "gluon_notes", "top_notes"):
            self.refuses(("no_light", key), [], [""], "string")
        self.refuses(("no_light", "sum"), "passed", "Proven", "Validated", "Confirmed", "{unknown}")
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))
        self.refuses(("no_light", "without_blind"), False, -1, 3, 204, "155")

    def test_audit_applies_to_reassembly_only(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, details = section.split("<details", 1)
        order = ("Internal check, not an approved result", "One 500 GeV event", "two people assembled",
                 build.words("finite quark remainder at leading colour ({N2}) without closed quark loops"),
                 "same 214 graph values", "Both agree after replacing five older graph values",
                 "Stated graph errors give about 0.1% for both real and imaginary parts",
                 build.words("Poles {eps4} to 1/ε of the first 214-graph sum agree with predictions within stated errors"),
                 "They do not test the finite part",
                 build.words("Adding {Nnl} and {n2} completes the generalised leading-colour two-loop term here"),
                 "No outside comparison", "Unreleased", "Not a cross section",
                 "155 of 214 lack a blind second finite value",
                 "18 unreleased graphs (196 released)", "11 have blind second values", "3 have caveats (D168, D328, D558)",
                 "4 have none (D271, D280, D464, D465)", "D328 once had correct poles and a wrong finite part",
                 "More second finite values, subleading colours and sums at other events", "New event · 693.2 GeV")
        offsets = [visible.index(t) for t in order]
        self.assertEqual(offsets, sorted(offsets))
        for phrase in ("Initial reassembly with separate one-loop input and term list",
                       build.words("agreed to {2e-4}, not blind"), "counterterms and infrared subtraction",
                       "Two counterterm constants untested by poles agree on recalculation",
                       "real and imaginary pole checks", "Five light flavours",
                       build.words("agreement to {1e-8} on both added terms"), "shared released graph values",
                       "arXiv:2610.40266 covers phase space with slightly different masses and gives no single-event value"):
            self.assertIn(phrase, details)

        for old in ("about 5% real", "7% imaginary", "0.1% expected", "checking the better values"):
            self.assertNotIn(old, section)

    def test_second_event_separates_finite_and_pole_checks(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, details = section.split("<details", 1)
        for phrase in ("Two programs agree on finite parts for D272 and D279", "Only 2 of 214, no sum or release",
                       "D464, D465 and D516 match only the predicted highest pole", "No second finite values for those three"):
            self.assertIn(phrase, visible)
        for phrase in ("693.2 GeV · Both methods sealed first", build.words("D272 {1.7e-9}, D279 {3.1e-9}"),
                       "Poles agree more closely", "D464’s first run failed a pole check and was refused",
                       build.words("D464 {8.4e-12}, D465 {4.2e-12}, D516 {1e-11}"), "relative, both sealed"):
            self.assertIn(phrase, details)

    def test_new_method_and_limits(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, details = section.split("<details", 1)
        for phrase in ("factor error in a starting term", "several per cent", "No internal check saw it",
                       "Only a second integral calculation catches it", "One is running",
                       "No finite value counts as checked without one"):
            self.assertIn(phrase, visible)
        for phrase in ("estimated 1,000–2,500 CPU s per chart and event", "family and crossing",
                       "6,000 CPU s measured once at 500 GeV", "2,800 CPU s expected per further graph",
                       "audit succeeded after fixes", "162 D464 integrals", "mass on other lines", "31 were blind",
                       "different family, 500 GeV · 6 released graphs", "First finite values for D271 and D280",
                       "auxiliary-mass line", "None used", "Fix planned"):
            self.assertIn(phrase, details)
        for value in ("2.5e-27", "1e-24", "3e-11", "8e-13", "1.5e-7", "5e-7", "8e-7"):
            self.assertIn(build.scientific(value), details)
        self.assertNotIn(build.words("D296 to {4e-9}"), section)

    def test_leading_colour_inventory(self):
        field = ("no_light", "leading_work")
        self.refuses(field + ("blind",), [], [169, 169], "559")
        self.refuses(field + ("blind", 0), True, 0, -1, 171, 168, 271)
        self.refuses(field + ("qualified", 0), [168], [168, " "], [168, False], [271, "after repair"])
        self.refuses(field + ("no_second",), [271, 271, 464, 465], [271], [True], "558")
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("D168 (convention fixed after first comparison)", "D328 (not blind)", "D558 (after repair)",
                       "Different methods sealed before comparison", "relative to each graph’s largest order",
                       build.words("D272 {1.1e-6} (direct error too small, corrected afterwards)"),
                       build.words("D279 {1.3e-7} (within original error)")):
            self.assertIn(phrase, section)

    def test_second_value_changes_only_provisional_counts(self):
        before = build.coverage(self.data)
        d = self.data["no_light"]
        work = d["leading_work"]
        work["blind"].append(work["no_second"].pop())
        page = build.render(self.data, self.perf)
        self.assertIn("12 have blind second values, 3 have caveats (D168, D328, D558) and 3 have none (D271, D280, D464)", page)
        self.assertNotIn("blind second", page.split("</header>")[0])
        self.assertIn(before, page)
        self.assertIn("18 unreleased graphs (196 released)", page)

    def test_family_survey_accounts_for_open_graphs(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        table = section.split('class="survey"')[1].split("</table>")[0]
        self.assertIn("Family survey · counts only", section)
        self.assertEqual(table.count('scope="row"'), 5)
        for label, families, q, g in (("Starting terms available", 40, 36, 525),
                                      ("One more known integral", 31, 20, 350),
                                      ("Region with one soft loop", 12, 97, 254),
                                      ("Other formulas", 16, 35, 230)):
            self.assertIn(f"{label}</th><td>{families}</td><td>{q}</td><td>{g}</td>", table)
        self.assertIn("Total</th><td>99</td><td>188</td><td>1,359</td>", "".join(table.split()))
        field = ("no_light", "survey")
        self.refuses(field + ("total",), 100, False)
        self.refuses(field + ("groups",), [], "bad")
        self.refuses(field + ("groups", 0), ["bad", 1], [False, 40, 36, 525])
        self.refuses(field + ("groups", 0, 0), "", "Other formulas")
        for column in (1, 2, 3):
            self.refuses(field + ("groups", 0, column), 17, True, -1, 3.5)

    def test_first_gluon_family_and_limits(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, details = section.split("Open graphs")[1].split("<details", 1)
        for phrase in ("Non-planar quark pilot running", "Gluon pilot complete at 08:19",
                       "reproduced all four released graphs at 500 GeV", build.words("to {5e-18} or better"),
                       build.words("two mass placements agree to {3e-24} for unreleased D1327"),
                       "its numerator is untested"):
            self.assertIn(phrase, visible)
        for phrase in ("D3192, D3202, D5273 and D5297 sealed", "Both higher poles vanish",
                       build.words("Differences from {eps2} through the finite part are relative to the largest order"),
                       "reduction, starting values, flow and assembly", "63 of 102", "D1327 has 8 lines",
                       "Shared numerators are untested"):
            self.assertIn(phrase, details)
        for obsolete in ("Pilots running", "D1327 is open, unchecked", "39 of 98 integrals", "Second method in work"):
            self.assertNotIn(obsolete, section)

    def test_one_top_loop(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, details = section.split("Open graphs")[1].split("<details", 1)
        for phrase in ("Over half the groups calculated", "first published event", "arXiv:2402.03301",
                       "Another person sealed the predicted poles beforehand", "Comparison code frozen",
                       "Sum of all 156 quark graphs expected 24 Dec evening"):
            self.assertIn(phrase, visible)
        for phrase in ("28 of 29 products", build.scientific("2e-12"), "Two programs sealed separately",
                       "Finite differences for three open graphs relative to the largest order",
                       build.words("D626 {4e-12}, D697 {3e-13}, D719 {1e-11}")):
            self.assertIn(phrase, details)
        self.assertNotIn("predicted poles", details)
        self.assertNotIn("14 quark graphs", section)

    def test_library_schedule(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("pull request 45", build.RUSTRED, "public Symbolica Community", "pull request 42",
                       "Phase two written, audit in progress", "Reduction program still to move", "unreleased"):
            self.assertIn(phrase, section)

    def test_log_order(self):
        morning = {"date": self.as_of.date().isoformat(), "period": "Morning"}
        early = {"date": morning["date"], "time": "00:53"}
        self.assertGreater(build.sort_time(morning), build.sort_time(early))
        self.assertLess(build.entry_time(morning), build.entry_time(early))
        log = build.logbook(self.data, self.as_of)
        visible, other = log.split("<details")
        self.assertLessEqual(visible.count("<li>"), 8)
        for group in (visible, other.split(">23 Dec")[0]):
            times = [e.split("</time>")[0] for e in group.split("<time>")[1:]]
            self.assertEqual(times, sorted(times, reverse=True))
        for t in ("08:23", "08:09", "07:54", "07:41", "07:30", "07:25", "07:22", "07:06", "06:55", "06:28", "06:21", "06:04",
                  "05:24", "02:06", "01:18", "21:08", "20:17", "18:02"):
            self.assertEqual(log.count(">" + t + "<"), 1)
        for phrase in ("six objections, table changed", "failed · 4 refusals, 2 allowed",
                       "Second quark test did not pass", "One loop released for new events",
                       "D272 and D279", "direct error too small, corrected afterwards", "formed at 07:29",
                       "Audit at 07:51 upheld the assembly with changes", "complete with light loops",
                       "Stated error down from about 5% to 0.1%",
                       "Repeated by a second person", "Internal check, not an approved result", "No finite-part test",
                       "Two hardest leading-colour graphs", "First try failed and was refused", "Not blind. First rehearsal failed",
                       build.scientific("1.1e-6"), build.scientific("1.3e-7"), "Shared numerators untested", "Second integral values now required",
                       "precision requests audited to 40 digits. Unreleased."):
            self.assertIn(phrase, log)
        latest = build.latest(self.data, self.as_of)
        self.assertIn("Quark, one light loop · final test ordered at 8 new events, all 87 graphs, two programs.", visible)
        self.assertIn("Earlier test failed.", visible)
        self.assertIn("Second quark test did not pass.", other)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn("Quark, one light loop · final test running at 8 new events. Preparing release.", latest)
        self.assertLess(latest.index("Quark, one light loop"), latest.index("500 GeV"))
        self.assertLess(latest.index("500 GeV"), latest.index("693.2 GeV"))
        for phrase in ("First finite comparisons at a second event", build.scientific("3e-9"), "two leading-colour graphs",
                       "Three more match only the predicted highest pole",
                       "Complete leading-colour two-loop quark term at one event", "Two people used the same graph values",
                       "Stated error about 0.1%", "No outside comparison of finite parts", "Unreleased"):
            self.assertIn(phrase, latest)
        for time in ("08:23", "08:09", "07:54"):
            self.assertIn(f">{time}<", visible)
        for time in ("07:41", "07:30", "07:25", "07:22", "06:28"):
            self.assertIn(f">{time}<", other)
        for entry in build.highlights(self.data, self.as_of):
            self.assertIn(build.words(entry["text"]), visible)
            self.assertIn(build.words(entry["highlight"], build.leading_counts(self.data["no_light"])), latest)
        self.refuses(("log", 0, "priority"), -1, "first")
        self.assertIn("No changes recorded", build.latest(self.data, self.as_of + timedelta(hours=24)))

    def test_log_selection_is_bounded_even_with_ties(self):
        entry = {"date": self.as_of.date().isoformat(), "time": "00:00", "text": "Same minute"}
        for highlight in ({}, {"highlight": "Important"}):
            self.data["log"] = [dict(entry, **highlight) for _ in range(10)]
            log = build.logbook(self.data, self.as_of)
            self.assertEqual(log.split("<details")[0].count("<li>"), 4)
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
        perf["measured_utc"] = (self.as_of + timedelta(days=1)).strftime("%Y-%m-%dT%H:%M:%SZ")
        with self.assertRaises(ValueError):
            build.render(self.data, perf, now=self.as_of)

    def test_channel_replacement(self):
        perf = self.measurements()
        row = perf["rows"][0]
        row.update(id="two_light", setting="normal")
        perf["rows"].append(dict(row, channel="gg", call="fresh process"))
        rows = build.measurements(self.data, perf)
        self.assertEqual([r["channel"] for r in rows if r["id"] == "two_light"], ["qqbar", "gg"])
        self.assertEqual(rows[-1]["id"], "quark_nl1")
        table = build.table(build.validate(self.data, self.as_of), rows)
        self.assertIn("loaded · normal", table)
        self.assertIn("fresh · normal", table)
        self.assertIn("max 9×10<sup>−8</sup>", table)


if __name__ == "__main__":
    unittest.main()
