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
                             build.REPO + "/blob/main/oneloop_live/README.md#a-chosen-number-of-correct-digits",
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
        self.refuses(("work", "qqbar", "limits"), "Proven", "Certified", "Validated", "Guaranteed")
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
                           "Checks every call", "MadLoop · 15 " + build.Q, "12 gg events",
                           "0.49–1.2 TeV", build.scientific("1.1e-12"), "helicity sum"):
                self.assertIn(phrase, row)
            self.assertIn("one loop through the finite part", page.split("</header>")[0])
            self.assertIn("pp_tth.full_virtual(", page)
            self.assertNotIn("FullVirtualCalculator", page)
            self.assertNotIn(">n/a<", row)
        self.assertIn("Independent audit", page)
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
        for phrase in ("Default 15–16 digits", "Momentum rounding", build.scientific("1.7e-15")):
            self.assertIn(phrase, limits)
        snippet, poles = [block.split("</code>")[0] for block in call.split("<pre><code>")[1:]]
        compile(snippet, "example", "exec")
        compile(poles, "poles", "exec")
        for phrase in ('"gg", momenta', '"173.3", 125, "30625"', "last_epsilon_power=2", 'digits=30)["digits"]'):
            self.assertIn(phrase, snippet)
        self.assertEqual("".join(poles.split()), "poles=pp_tth.full_gluon_poles(momenta,173.3,125,173.3**2)")
        for phrase in ('"qqbar"</code> put the quark first', "Five four-vectors in GeV",
                       "Includes its own one-loop input", "1/(16π²)", "unit vertex couplings",
                       "no initial-state average", "One refused event stops the whole batch in either call.",
                       "#full-virtual-at-any-event", "#all-gluon-poles-in-one-call", "tree_poles_only=True",
                       "full virtual is unchanged", "decimal strings for momenta", "reached_digits", "CLI exit 4"):
            self.assertIn(phrase, call)
        self.assertEqual(call.count("One refused event"), 1)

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
        for obsolete in ("last_epsilon_power=1", "A single call is in work", "Two calls"):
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
        self.assertIn(f'Updated <time id="as-of" datetime="{self.data["as_of"]}">{label}</time>', page)
        self.assertIn(build.words("Quark {n1} · 40 default · 10 at 16 digits"), page)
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
        self.assertIn("package under audit", chart)
        self.assertNotIn("internal use only", chart)
        for r in rows:
            self.assertEqual(r["source"]["refused"], 0)
            for field in ("median", "p95", "max"):
                self.assertIn(build.duration(r[field]), chart)
        for text in ("24 Dec 2026, 11:43 UTC", "40 random events at 0.550–5.49 TeV",
                     "differed mainly in machine load", "Startup below 0.1 s", "Loaded RAM includes Python"):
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
        self.perf["quark_sample"]["measured_utc"] = (self.as_of + timedelta(days=1)).strftime("%Y-%m-%dT%H:%M:%SZ")
        with self.assertRaises(ValueError):
            build.render(self.data, self.perf, now=self.as_of)

    def test_digits_by_program(self):
        works, research = build.render(self.data, self.perf).split('<section id="underway">')
        square = works.split(">One-loop square<small>")[1].split("</tbody>")[0]
        self.assertIn(build.badge("Released"), square)
        self.assertIn("5 events per channel", square)
        self.assertNotIn("Fixed points only", square)
        self.refuses(("amplitudes", 2, "state"), "Fixed points only", "Under test")
        self.refuses(("amplitudes", 2, "check"), "pending", "")
        call = works.split('id="call"')[1]
        for text in ("digits on request", build.badge("Released"), "1–130 digits", "full virtual amplitude",
                     build.words("one-loop square and {n2} double virtual (HV)"), "Normal events through ε¹",
                     "1.0–2.3 and 3.9–8.3", "5.1–6.9 and 14–22", "Numerical convergence only, no proof"):
            self.assertIn(text, call)
        public, more = research.split('class="digits">')[1].split("</article>")[0].split("<details")
        for text in ("1–64 digits, in audit", "two-loop poles</strong> 1–130 digits",
                     self.data["digits"]["poles"], "In development"):
            self.assertIn(text, public)
        for text in ("55–75 digits for 30 requested", "36 tests succeeded", "64 digits in 88 CPU min",
                     "60 requests for 16–50", "126 of 130", "no run reached 16 digits", "Estimated 800–1,300 CPU s"):
            self.assertIn(text, more)
        for key in ("poles", "audit", "one", "timing", "gluon", "quark"):
            self.refuses(("digits", key), "", "token=private")
        self.refuses(("digits", "notes"), [], [""])
        self.refuses(("digits", "one_state"), "Unknown", "", "Not yet public")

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

    def test_gluon_controls_and_deadline(self):
        public, detail = build.work_card("gg", self.data["work"]["gg"]).split("<details")
        self.assertNotIn("<progress", public)
        self.assertIn("Calculated twice at 4 known energies", detail)
        for phrase in ("Test at new events has not started", "407 graphs at each of 4 public controls",
                       "no refusals", "Another person accepted all 4", "missing path checks for 6 and 56 graphs",
                       "Both settings now checked at every event", "Stress and higher-precision runs",
                       "64 public events", "26 of 570 path checks", "one differing point",
                       "Higher precision cleared 9 paths", "rounding in the check", "17 unexamined",
                       "Code unchanged, events flagged without refusal", "Freeze planned 24 Dec 18:06 UTC",
                       "Last signature by 21:06, otherwise no draw this round", "25 Dec 14:06 UTC"):
            self.assertIn(phrase, public)
        for phrase in ("600, 520, 1,000 and 500 GeV", "Path rule fixed before the draw",
                       "first rehearsal failed", "4 refusals, 2 allowed", "64 public events",
                       "8 new events for comparison", "deliberately wrong path returned a normal result",
                       "7.7 times its stated error", "sum by about twice its own at most", "Sharper check planned",
                       "52 fast runs", "shared inputs", "summation and subtraction", "planted finite error",
                       "Libraries shared for 116 graphs", "wrong path in 31 of 200", "about 1,800 paths",
                       "No general proof", "Within the relaxed", "above the earlier",
                       build.scientific("4e-8"), build.scientific("1.3e-2")):
            self.assertIn(phrase, detail)
        for key in ("first", "forced", "timing", "control", "verdict", "run", "next", "risk", "rules", "triangles", "boxes"):
            self.refuses(("work", "gg", key), "")
        self.refuses(("work", "gg", "verdict"), "Second calculation frozen", "Test complete")
        self.refuses(("history", "agreement", "2026-12-24"), 311)

    def test_unexamined_paths_and_blind_repeat_scope(self):
        page = build.render(self.data, self.perf)
        self.assertIn("Blind repeats cover 195 of 214", page)
        for stale in ("independent second finite values", "172 independent", "all nine flagged paths",
                      "After 21:06, no draw", "all nine were right"):
            self.assertNotIn(stale, page)
        root = ("work", "gg", "path_checks")
        for key in self.data["work"]["gg"]["path_checks"]:
            self.refuses(root + (key,), 0, False, -1)
        self.refuses(root + ("unexamined",), 9, 26)
        self.refuses(root + ("total",), 25)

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
        for phrase in ("Separate check at another Higgs mass", "14 of 15 published values",
                       "3 summed errors", "3.6 for an unknown reason"):
            self.assertIn(phrase, folded)
            self.assertNotIn(phrase, visible)
        for phrase in ("arXiv:2402.03301", "0.3%", "one colour component"):
            self.assertIn(phrase, folded)

    def test_quark_verdict_and_independent_counts(self):
        page = build.render(self.data, self.perf)
        works, research = page.split('<section id="works">')[1].split('<section id="underway">')
        self.assertIn("1,696 values agree at 8 new events. Earlier stricter test failed. "
                      "Package under audit.", works)
        self.assertIn(build.badge("In audit"), build.coverage(self.data))
        self.assertEqual(build.MAP["In audit"], build.STATES["Under test"])
        visible, folded = research.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for phrase in ("All 1,696 values agree at 8 new random events", "87 graphs and sum", "No refusals",
                       "“Independent” · one program, 5 groups", "37 of 85 nonzero graphs",
                       "Separate programs cover 3 groups", "48 nonzero and 2 zeros",
                       "Earlier stricter test failed", "Still unexplained", "Shared graph list",
                       "finite-part definition and subtractions", "173.3 GeV", "Higgs mass 125 GeV",
                       "Independent audit since 12:34", "Release planned this evening"):
            self.assertIn(phrase, visible)
        for phrase in ("476, 619, 639, 714, 978, 1254, 3079, 3320 GeV", "1,696 of 1,696", "8 graph groups",
                       "tree, one loop and full finite remainder", "Rules and programs fixed before the draw",
                       "28 package outputs matched", "highest energy", "Default and 16 requested digits",
                       build.scientific("2e-10"), build.scientific("6e-12"), build.scientific("1e-6"),
                       "raw outputs with separate code", "Second test did not pass", "Round 1 failed",
                       "Round 2 incomplete", "8 one-loop values", build.scientific("7e-13"), "4.7 to 16 times", "Integer format", "Increasing errors changed no values",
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
        for key in ("limits", "scope", "next", "comparison", "final_test"):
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
            build.validate(self.data, self.as_of)

    def test_second_quark_test_needs_failure_and_context(self):
        for key in ("failure", "limits", "cause", "incomplete", "later", "coverage", "notes"):
            self.refuses(("work", "qqbar", "second", key), "", None)

    def test_release_and_deadlines(self):
        page = build.render(self.data, self.perf)
        for phrase in ("before release.", "20:00 UTC", "20:15 UTC", "20:30 UTC", "20:45 UTC",
                       "21:15 UTC", "21:30 UTC", "under heavy load", "still refuses 1", "59 of 63",
                       "138 s CPU", "500 GeV Missing", "graph values below 1 TeV", "independent one is due"):
            self.assertNotIn(phrase, page)
        self.assertEqual(page.count("independent audit passed, small text fixes under way"), 1)
        for word in ("validated", "confirmed", "proven", "passed"):
            self.assertNotIn(word, page.lower().replace("independent audit passed", "", 1))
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
        coverage = build.coverage(self.data)
        for text in ("451 of 639 released", "1,954 of 3,313 released"):
            self.assertIn(text, coverage)
        for key in ("overview", "any_event", "next", "su3", "family", "cost", "method", "pilots", "subleading", "gluon",
                    "top_plan", "software_next"):
            self.refuses(("no_light", key), "")
        for key in ("notes", "repeat", "method_notes", "gluon_notes", "top_notes"):
            self.refuses(("no_light", key), [], [""], "string")
        self.refuses(("no_light", "overview"), "passed", "Proven", "Validated", "Confirmed", "{unknown}")
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))

    def test_leading_colour_by_event(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        public, details = section.split("Open graphs")[0].split("<details")
        for text in ("leading colour", "Unreleased", "poles agree at 500 GeV and cancel at 693.2 GeV",
                     "Poles cannot test the finite part", "No outside finite comparison at either event",
                     "planted finite error", "several per cent", "second integral calculation is required",
                     "Any event</strong>", "Part 1 · 28–52 CPU s", "Part 2 · about 50 CPU s",
                     "Gluon or ghost</th><td>53", "Products</th><td>55", "3–5 · 15 groups</th><td>102",
                     "15 of 15 done", "15 done, 1 repeated", "second calculation under way", "our count, unaudited",
                     "Blind repeats cover 195 of 214", "96 individually", "73 in group sums only",
                     "26 in pairs only (ghost + gluon loop)", "11 recalculated but not blind",
                     "4 with only integrals repeated", "210 nonzero calculated twice + 4 exact zeros"):
            self.assertIn(text, public)
        self.assertEqual(public.count("<td>Twice</td><td>Twice</td>"), 2)
        self.assertLess(public.index('class="parts"'), public.index("195 of 214"))
        for text in ("a second person sealed parts 1 and 2", "largest order per row", "integration over a gluon mass",
                     "Shared integral engine", "partial total for 33 graphs", "no individual values",
                     "same 214 graph values", "matched 15 of 15 groups’ numerators", "last step for 12 groups",
                     "3 groups at a new event", "shared numerator, reduction and coefficients",
                     "8 signs were corrected", "3 values already known", "last two-graph group"):
            self.assertIn(text, details)
        for v in ("2e-10", "3e-11", "1.3e-14", "2.9e-15", "4e-13", "7e-12", "1.7e-14"):
            self.assertIn(build.scientific(v), details)

    def test_integral_repeats_and_method_audit(self):
        d = self.data["no_light"]
        details = build.stored(d, self.data["tools"]).split("Open graphs")[0].split("<details")[1]
        for text in ("D271, D280, D464, D465", "all finite-part integrals recalculated",
                     "same numerators and reduction", "One person, second check pending",
                     "differential equations", "104 integrals of one gluon group", "72 CPU s versus about 640",
                     "from 500 to 693.2 GeV", build.scientific("1.3e-34"), "D464 integrals matched at both energies",
                     "Mixed event files", "After five repairs, the ongoing third audit found",
                     "the summation program accepts an invalid number", "No affected result found"):
            self.assertIn(text, details)
        self.refuses(("no_light", "audit"), "", None)

    def test_leading_colour_inventory(self):
        root = ("no_light",)
        for key in self.data["no_light"]["second_values"]:
            self.refuses(root + ("second_values", key), True, 0, -1, 0.5)
        self.refuses(root + ("integral_graphs",), [], ["D1"] * 4, ["D1", "D2", "D3", "bad"])
        for key in self.data["no_light"]["blind_coverage"]:
            self.refuses(root + ("blind_coverage", key), -1, True, 173)
        self.refuses(root + ("blind_coverage",), dict(individual=72, sums_only=73, pairs_only=27))
        self.refuses(root + ("parts",), [], "bad")
        self.refuses(root + ("parts", 0, 1), 54, False)
        self.refuses(root + ("parts", 1, 2), "")
        self.refuses(root + ("progress", "groups"), 14, 0, -1, False)
        for key in ("done", "finished", "numerators", "last_step", "second"):
            self.refuses(root + ("progress", key), 16, -1, False)
        self.refuses(root + ("progress", "finished"), 10)

    def test_second_value_changes_only_provisional_counts(self):
        d = self.data["no_light"]
        old = build.coverage(self.data)
        d["second_values"].update(blind=174, not_blind=32)
        d["blind_coverage"].update(individual=75)
        d["progress"].update(done=15, finished=13, numerators=14, last_step=12, second=2)
        section = build.stored(d, self.data["tools"])
        self.assertIn("174 of 214", section)
        self.assertIn("15 of 15 done", section)
        self.assertIn("13 done, 2 repeated", section)
        self.assertIn("last step for 12 groups", section)
        self.assertEqual(build.coverage(self.data), old)
        build.validate(self.data, self.as_of)
        self.refuses(("no_light", "progress", "second"), 14)

    def test_all_colours_and_costs(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        public = section.split("Open graphs")[1].split("<details")[0]
        for text in ("188 quark and 1,359 gluon graphs in 99 integral families", "88 of 88 integral groups",
                     "13 of 63 further families tried, 13 close, 50 untried", "11 groups (111 graphs) summed in SU(3)",
                     "Highest poles agree with released values and sealed predictions", "Finite comparison only for 87 graphs"):
            self.assertIn(text, public)
        self.assertLess(public.index("Still open"), public.index("88 of 88"))
        for text in ("16 graphs", "D274, D277, D290 and D307", "in preparation", "D466 and D467",
                     "17 digits", "D472 · first 500 GeV value", "Finite part awaits a second calculation",
                     "D328 and D558", "6 groups agree", build.scientific("2.5e-16"), build.scientific("1.2e-8"),
                     build.scientific("1.1e-15"), "4,800 CPU s", "Estimate for 1,359 graphs",
                     "1.4 million CPU s", "2.4 million"):
            self.assertIn(text, section)
        for channel in ("quark", "gluon"):
            self.refuses(("no_light", "closure", channel), [2, 1, 3], [1, 3, 2], [1, True, 2], [])

    def test_family_survey_accounts_for_open_graphs(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        table = section.split('class="survey"')[1].split("</table>")[0]
        self.assertIn("Earlier family survey · counts only", section)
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
        public = build.stored(self.data["no_light"], self.data["tools"]).split("Open graphs")[1].split("<details")[0]
        for phrase in ("Four released graphs reproduced at 500 GeV", build.words("to {5e-18} or better"),
                       "Shared numerators untested"):
            self.assertIn(phrase, public)
        details = build.stored(self.data["no_light"], self.data["tools"]).split("Open graphs")[1].split("<details")[1]
        for phrase in (build.words("Two mass placements agree to {3e-24}"), "unreleased D1327", "Its numerator is untested"):
            self.assertIn(phrase, details)

    def test_one_top_loop(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("Separate programs agree on 20 finite parts", "112 graphs, rest by symmetry",
                       "102 of 156 done", "expected this afternoon, then comparison", "most without prior values",
                       "94 released, 62 open", "D571 needed repair with the other value visible",
                       "arXiv:2402.03301", "poles predicted and sealed", "comparison code frozen"):
            self.assertIn(phrase, section)

    def test_library_schedule(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("pull request 45", build.RUSTRED, "public Symbolica Community", "pull request 42",
                       "RustFlow, RustRed and GammaLoop", "independent audit passed, small text fixes under way",
                       "last-digit changes, no slowdown", "Merge planned after the quark release"):
            self.assertIn(phrase, section)

    def test_audit_wording_only_for_pp_tth(self):
        i = next(i for i, (name, _) in enumerate(self.data["tools"]) if name == "pp_tth")
        note = self.data["tools"][i][1]
        self.refuses(("tools", i, 0), "RustFlow")
        self.refuses(("tools", i, 1), "Tests passed", note + " Test passed.", note + " token=private")
        self.refuses(("log", 0, "text"), note)
        self.refuses(("work", "gg", "control"), note)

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
        for t in ("12:36", "12:32", "12:31", "12:28", "12:00"):
            self.assertIn(">" + t + "<", visible)
        for phrase in ("53 gluon or ghost graphs", "Quark package ready", "1–130 digits released",
                       "Library move", "Two people formed the finite sum from the same graph values"):
            self.assertIn(phrase, visible)
        self.assertIn("Seven gluon controls restarted", other)
        self.assertIn("Second quark test did not pass.", other)
        self.assertIn("One loop released for new events", other)
        self.assertNotIn("No third test", log)
        self.refuses(("log", 0, "priority"), -1, "first")
        self.assertIn("No changes recorded", build.latest(self.data, self.as_of + timedelta(hours=24)))

    def test_first_screen_news(self):
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertLess(latest.index("1–130 digits released"), latest.index("one light loop, package in audit"))
        self.assertIn("693.2 GeV · leading-colour sum, poles cancel", latest)
        page = build.render(self.data, self.perf)
        for stale in ("No sum yet", "group calculation running", "Two of 214", "172 of 214", "14 of 15 done",
                      "Package planned", "D472 expected", "Phase two written", "Not yet public", "Not yet released",
                      "10 of 15 sealed", "last step for 11", "Final test running", "audit the package started"):
            self.assertNotIn(stale, page)

    def test_replaced_claims_and_duplicates(self):
        page = build.render(self.data, self.perf)
        for retired in ("08:23", "Repairs complete.", "None refused.", "No unknown integrals remain.",
                        "Both derivations agree on 87", "Final release tests in progress", "running since 08:40",
                        "7 new comparisons", "stricter limit is possible", "due at 13:00"):
            self.assertNotIn(retired, page)
        self.assertEqual(page.count("One refused event stops the whole batch"), 1)

    def test_log_selection_is_bounded_even_with_ties(self):
        entry = {"date": self.as_of.date().isoformat(), "time": "00:00", "text": "Same minute"}
        for highlight in ({}, {"highlight": "Important"}):
            self.data["log"] = [dict(entry, **highlight) for _ in range(10)]
            log = build.logbook(self.data, self.as_of)
            self.assertEqual(log.split("<details")[0].count("<li>"), 5)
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
