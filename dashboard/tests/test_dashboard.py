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
                       "Helicity sums can partly hide it", "24 Dec", "Fresh · default", "Loaded · default"):
            self.assertIn(phrase, chart)
        self.assertEqual(chart.count(" · default</div>"), 2)
        warning = chart.split("<strong>Precision fix</strong>")[1].split("</p>")[0]
        self.assertIn(build.words("Born and poles, {n2} and two-loop poles"), warning)
        self.assertIn("silently lost digits", warning)
        self.refuses(("fix",), "")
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
        self.assertEqual(public.count("<p>"), 5)
        for phrase in ("Unreleased", "16 digits of numerical convergence", "09:00", "pass after two small fixes",
                       "Both made, final review due 06:50", "No proof of the formulas", "hardest measured event",
                       "1.0–1.5 s", "5.2–5.5 s", "56–73 s", "193 s",
                       "Two-loop poles", "In work, due 11:00", "No run reached 16 digits",
                       "Estimated 800–1,300 CPU s", "estimated 8,600", "after the new-event test"):
            self.assertIn(phrase, public)
        self.assertEqual(public.count("Written, in audit"), 1)
        for phrase in ("Quark fixes made at 05:36 UTC", "Author’s tests succeeded",
                       "refusal or the digit count reached", "requests for 1–130", "60 requests for 16–50", "7 other events", "1,092 comparisons",
                       "16 against 26 digits", "30 against 40", "old fine setting", "outside the audit",
                       "All 7 initial events", "55–63 s", "67–145 s", "output unchanged",
                       "5 events per channel", "Above 50 digits", "126 of 130", "12 CPU s", "40 for gg",
                       "3.9–5.7", "14–17 CPU s", "20 and 30 digits", "2–4 CPU s", "fixed error floor",
                       "nearby singular line", "too few nodes"):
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
        order = ("Test at new events still ahead", "failed its rehearsal", "accepted for the test",
                 "Calculated twice", 'max="407" value="407"', "<strong>Missing", "<strong>Next")
        offsets = [public.index(text) for text in order]
        self.assertEqual(offsets, sorted(offsets))
        self.assertIn("agree (known)", build.history(self.data))
        for key in ("verdict", "rehearsal", "repair", "complete", "risk", "rules", "missing", "next"):
            self.refuses(("work", "gg", key), "")
        for phrase in ("68 public events", "4 refusals, 2 allowed", "under two conditions", "repeat is not blind",
                       "68-event repeat", "Due 09:30 UTC", "8 of 12 fine runs were missed",
                       "Earlier spot check", "no refusals in 13", "Relaxed limits resolved 2", "third step near threshold",
                       "Poles cancelled within errors", "13,000–17,000 CPU s", "39–52 min on 6–7 cores",
                       "share libraries for 116 graphs", "At these four known energies", "summation and subtraction",
                       "planted transverse finite error", "3 events", build.scientific("1.3e-2"), "no bound",
                       "graph-by-graph check", "both programs’ errors", "Within the relaxed", "above the earlier",
                       "7 new comparisons", "52 fast", "four light boxes", "effect unknown", "known energies unaffected",
                       "08:30 UTC", "Six high-energy light triangles", "Package 6.1", "Both fixes by 08:30 UTC", "09:30 UTC",
                       "24 Dec at 18:00 UTC", "latest 21:00", "No result before 25 Dec", "25 Dec 12:00 UTC"):
            self.assertIn(phrase, public)
        self.assertLess(public.index("68-event repeat"), public.index("Earlier spot check"))
        self.assertIn("Second calculation · wrong path", public)
        self.assertIn("outside check found another wrong path", public)
        self.assertIn("Code halted before output", public)
        self.assertNotIn("07:00 UTC", public)
        self.assertNotIn("independent path check under way", public)
        for phrase in ("Limits relaxed before any draw", "32 of 60 values are zeros", "8 events outside",
                       "25 of 25", "Repair audit", "without a planted fault at 7 events",
                       "separate 7-event blind test has yet to start", "72 light triangles",
                       "about 2,200 sampled events", "up to 2.4 TeV", "600 GeV tables byte for byte",
                       "dimension dependence", "D0943, D0945, D0949 and D0951",
                       "wrong side of a singularity", "Before any draw", "9/68 trials and one public event",
                       "both public events previously missing two", build.scientific("4e-7"),
                       "200/200 trials", "All six triangles now run",
                       "Version 6 of the judging program audited", "6 of 8 new planted faults"):
            self.assertIn(phrase, detail)
        self.assertNotIn("405 of 407", public)
        self.assertNotIn("No such error", detail)
        for value in ("1e-6", "1e-4", "1e-3"):
            self.assertIn(build.scientific(value), detail)
        self.assertIn(build.scientific("1e-3"), public)
        self.assertIn(build.scientific("1e-8"), public)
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
        self.assertIn("4 earlier events agree. First test incomplete. Second test did not pass. No third test now.", page)
        self.assertIn("Second test did not pass", page.split('class="map"')[1].split("</table>")[0])
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        self.assertTrue(visible.split("</h3>")[1].strip().startswith(
            '<div class="explain"><p><strong class="verdict">Second test did not pass</strong> '
            'The first round failed. The second is incomplete.'))
        for phrase in ("highest", "8 one-loop", "one effect", build.scientific("7e-13"),
                       "4.7 to 16 times", "limit was 3", "double pole", build.scientific("5e-13"),
                       build.scientific("1e-18"), "Digit loss is likely", "No repaired run", "integer format",
                       "Round 2 opened 3 of 9 events", "new reference", "Judged groups agreed at 2",
                       "blocked the third", "3 of 9 in all", "every digit we print", "full set closed",
                       "Larger errors", "The failure stands", "changed no values", "only 1 of 9",
                       "120 stayed closed", "subtractions", "No third test planned", 'max="85" value="37"'):
            self.assertIn(phrase, visible)
        for phrase in ("3 of 9 judged", "6 lacked precise references", "omits 48 graphs and the 2 zeros",
                       "before reading new values", "41 one-loop rows", "On rerun", "8 disputed rows", build.words("μ = {mt}"),
                       "all 9 events covered 477 values", "5 of 8 groups", "173 printed matches", "Only the normal setting", "Renormalisation and infrared",
                       "squares lacked direct references at 3 events", "unexplained",
                       "new program’s author", "18 of 477 cases", "9.4 times", "6 unopened events",
                       "20 of 46 two-loop", "all 12 one-loop blocks", "inconclusive", "10 of 276",
                       "Across all 9", "one group at 3 events and one loop at 4"):
            self.assertIn(phrase, folded)
        self.refuses(("map", "qqbar", "n1"), "Under test", "Released")
        self.refuses(("work", "qqbar", "second"), {})
        self.refuses(("work", "qqbar", "second", "rounds"), "Incomplete")
        self.refuses(("work", "qqbar", "independent", "by_group", 1), 10, 12)
        self.refuses(("history", "independent", "2026-12-24"), 25)
        self.refuses(("log", 0, "text"), "Test passed after correction", "Gluon sums passed")

    def test_second_quark_test_needs_failure_and_context(self):
        for key in ("failure", "cause", "incomplete", "later", "notes"):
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
        self.assertNotRegex(current, r"(?i)\b(?:due|by|planned for) (?:0[0-5]:[0-5]|06:[0-2])\d\b")
        self.assertNotIn("07:30", current)
        self.assertNotIn("10:00 UTC", current)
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
        for row in ((451, 188, 639), (196, 18, 214), (94, 62, 156), (1954, 1359, 3313)):
            self.assertIn("".join(f"<td>{v:,}</td>" for v in row), section)
        self.assertLess(section.index("D464 and D465 had no method until tonight"), section.index("<table>"))
        self.assertLess(section.index("</table>"), section.index("16 of 18"))
        for phrase in ("measured on one graph at 500 GeV", "6,000 CPU s", "family and crossing",
                       "Expected per further graph · about 2,800 CPU s", "known 500 GeV event",
                       "No graphs yet at a new event of our choice", "first new-event values by 14:00",
                       "2 of 135 families so far", "188 quark and 1,359 gluon graphs",
                       "693.2 GeV", "First new event in work · D464", "1,307 and 1,824 CPU s", "232 integrals", "129 with stored values", build.scientific("5e-10"),
                       "Both reports are interim and unaudited", "0.75 GiB", "8 values of the dimension", "110 stored",
                       "84 lack references", "interim, unaudited", "72 integrals lack a second value", "restoring an omitted colour factor", build.scientific("7e-8"), "139–777 CPU s",
                       "0.5 GB", "450 GB", "16 of 18", "12 of 16 have an independent second finite value",
                       "No finite sum", "D271 and D280 have poles only", "colour factor fixed before sealing",
                       "blind check excludes the finite part", "checks the code only",
                       "36 quark and 99 gluon", "13:00", "14:00", "16:00", "16-graph",
                       "D293, D559, D385, D169, D328, D296, D303, D497, D516", "D558, D168, D171, D272",
                       "First value, unaudited</strong> D279, D464, D465",
                       "No second finite value</strong> D272, D279, D464, D465.",
                       "D272 and D279 each use two settings", "missing threshold", "without changing any pole",
                       "D558 agrees after repair", "D516 at 05:43 UTC · second value by direct integration sealed",
                       "highest pole through finite part", build.scientific("3.7e-8")):
            self.assertIn(phrase, section)
        for value in ("3.4e-9", "2.7e-7", "2.1e-7", "2.5e-9", "4.9e-8", "8.1e-7", "2.2e-6", "1.3e-4", "8e-8", "2e-18"):
            self.assertIn(build.scientific(value), section)
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))
        self.refuses(("no_light", "next"), "{unknown}")
        for key in ("method", "measured", "solutions", "summary", "missing", "next", "top_plan"):
            self.refuses(("no_light", key), "")

    def test_new_method_and_failed_first_try(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        details = section.split("<summary>Integral checks in two families</summary>")[1].split("</details>")[0]
        for phrase in ("Independent audit since 05:20 UTC, due 13:00", "No missing boundary term",
                       "D464 or D465 (interim, 05:24)", "First 693.2 GeV run failed at 05:45",
                       "pole that should vanish", "adequate at 500 GeV but too small here",
                       "No value issued", "Automatic stop added", "Retrying"):
            self.assertIn(phrase, details)
        self.assertIn("1,954 of 3,313", build.coverage(self.data))
        self.assertNotIn("1954 of 3313", build.coverage(self.data))

    def test_leading_colour_inventory(self):
        field = ("no_light", "leading_work")
        self.refuses(field + ("direct",), [558, 168, 171], [558, 168, 171, 293], [False, 168, 171, 272])
        self.refuses(field + ("first",), [], [272], [279, 279])
        self.refuses(field + ("poles",), [271, 279, 464])
        self.refuses(field + ("pending",), [464], [465, 271])
        self.refuses(field + ("no_second",), [558, 558], [271], [280], [0], [True], "558")

    def test_second_value_changes_only_provisional_counts(self):
        d = self.data["no_light"]
        d["leading_work"]["no_second"].remove(272)
        section = build.stored(d, self.data["tools"])
        self.assertIn("13 of 16 have an independent second finite value", section)
        self.assertIn("<td>196</td><td>18</td><td>214</td>", section)

    def test_one_top_loop(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("45 of 62 open graphs at 500 GeV", "12 top bubbles by two programs",
                       "33 triangles or boxes by one", "No value for 17 boxes", "All 62 remain open",
                       "500, 600 and 1,000 GeV", build.scientific("4.8e-10"), "largest coefficient",
                       "Feynman rules, graph list", "gluon mass integration", "Interim, unaudited",
                       "matched 12 known graphs blind through the finite part", build.scientific("9e-11"),
                       "14 quark graphs at the published event", "arXiv:2402.03301",
                       "All 156 being summed for 18:00 UTC", "Comparison rule set before summing"):
            self.assertIn(phrase, section)
        for stale in ("No graph run there yet", "6 triangles and 18 boxes", "26 graphs", "Plan due 10:00"):
            self.assertNotIn(stale, section)

    def test_library_schedule(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("pull request 45", build.RUSTRED, "public Symbolica Community audited and merged",
                       "pull request 42", "155 repository tests succeeded", "11 identical tables",
                       "Phase two complete at 05:19 UTC", "Reduction program still to move",
                       "Audit since 05:34 UTC, due 14:00 UTC", "unreleased", "RustRed and GammaLoop",
                       "1,996 groups against 1,977", "five graphs", build.scientific("1.1e-13"), build.scientific("1e-14")):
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
        for t in ("05:39", "05:34", "05:24", "05:20", "05:12", "04:58", "04:30", "04:26", "03:55", "03:48", "03:30", "03:21", "02:39", "02:06",
                  "02:05", "02:02", "01:33", "01:18", "23:50", "21:08", "20:17", "18:02"):
            self.assertEqual(log.count(">" + t + "<"), 1)
        for phrase in ("six objections, table changed", "failed · 4 refusals, 2 allowed", "45 of 62 at 500 GeV", "closed top loop",
                       "Second quark test did not pass", "One loop released for new events", "audit requests two fixes"):
            self.assertIn(phrase, log)
        self.assertIn("relaxed before any draw", log)
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 4)
        self.assertIn("<ul><li>One call for all four gluon poles", latest)
        self.assertNotIn("D465", latest)
        self.assertIn("Second gluon calculation", latest)
        self.assertIn("leading-colour graphs at 500 GeV", latest)
        self.assertIn(">05:24<", visible)
        self.assertEqual(self.data["as_of"], "2026-12-24T05:45:00Z")
        for entry in build.highlights(self.data, self.as_of):
            self.assertIn(build.words(entry["text"]), visible)
            self.assertIn(build.words(entry["highlight"]), latest)
        self.assertIn(">02:06<", visible)
        self.assertIn(">05:12<", visible)
        self.assertIn(">05:20<", visible)
        self.assertIn("Wrong path in four boxes of the second gluon calculation", visible)
        self.assertNotIn(">04:43<", log)
        self.assertIn("pole check was blind", latest)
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
