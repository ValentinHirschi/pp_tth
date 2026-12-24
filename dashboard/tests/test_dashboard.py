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
                             build.REPO + "#all-gluon-poles-in-one-call", build.ARCHIVE, "data:,"):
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
        self.refuses(("work", "gg", "groups", 0, 2), 0, "Complete")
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
        self.refuses(("work", "gg", "rehearsal"), "Confirmed")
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
        self.assertIn("Independent audit of one loop", page)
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
                       "decimal strings for momenta", "reached_digits", "CLI exit 4"):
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
        self.assertIn('CDR still lacks <span class="pole">1/ε</span> at new events.', poles)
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
                     "Machine load explains the change from 2.22 to 5.75 CPU s", "Startup below 0.1 s", "Loaded RAM includes Python"):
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
        self.assertIn('</table>\n      <p>' + build.words(self.data["digits"]["missing"]), calls)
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

    def test_gluon_rehearsal_and_schedule(self):
        public, detail = build.work_card("gg", self.data["work"]["gg"]).split("<details")
        self.assertIn('<div class="explain"><p><strong>Test at new events has not started.</strong> '
                      'Rehearsal complete: both programs ran 8 rehearsal events, 3 again at finer settings.', public)
        self.refuses(("work", "gg", "verdict"), "Rehearsal complete.")
        for text in ("scoring program was run on both rehearsal outputs", "17 of 17", "hidden error", "107,000",
                     "Freeze programs, rules and limits", "draw 8 events", "Planned for 24 Dec",
                     "18:00 UTC", "21:06", "afternoon of 25 Dec"):
            self.assertIn(text, public)
        for text in ("separate script", "all 8 events",
                     "3,160 path checks", "200 trial events", "no proof", "identical file",
                     "443 listed graphs", "36 vanish", 'max="407" value="407"'):
            self.assertIn(text, detail)
        for key in ("verdict", "rehearsal", "faults", "paths", "repeat", "next"):
            self.refuses(("work", "gg", key), "")

    def test_no_gluon_program_comparisons(self):
        gg = self.data["work"]["gg"]
        for key in ("precision", "estimates", "agree", "agreement_scope", "complete", "summary"):
            self.refuses(("work", "gg", key), "obsolete")
        self.refuses(("work", "gg", "groups", 0), [*gg["groups"][0], 134])
        self.refuses(("history", "agreement"), {"2026-12-24": 407})
        card = build.work_card("gg", gg)
        self.assertNotRegex(card.lower(), "agree|difference|numerical comparison|finite sum error")
        self.assertNotIn("agree", build.history(self.data))
        self.assertNotRegex(build.logbook(self.data, self.as_of).lower(), r"gluon[^<]*(?:agree|differ)")
        self.assertEqual(card.count("<dt>"), 6)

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
                       "Audit until 17:00 UTC, no blocking fault so far (15:08).", "Release planned for 24 Dec evening if the audit succeeds"):
            self.assertIn(phrase, visible)
        for phrase in ("476, 619, 639, 714, 978, 1254, 3079, 3320 GeV", "64 digits in 88 CPU min",
                       "“Independent” · one program, 5 groups", "37 of 85 nonzero graphs",
                       "Separate programs cover 3 groups", "48 nonzero and 2 zeros",
                       "Rules and programs fixed before the random draw",
                       "All 28 package outputs matched the program used in the final test.", "Highest energy", "Default and 16 requested digits",
                       "raw outputs with separate code", "Second test did not pass", "Round 1 failed",
                       "Round 2 incomplete", "8 one-loop values", build.scientific("7e-13"), "4.7 to 16 times", "Integer format", "Larger errors left values unchanged",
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
        for word in ("validated", "confirmed", "proven", "passed", "this afternoon", "this evening", "tonight"):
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
        coverage = build.coverage(self.data)
        for text in ("451 of 639 released", "1,954 of 3,313 released"):
            self.assertIn(text, coverage)
        for key in ("overview", "any_event", "next", "su3", "cost", "pilots", "gluon",
                    "top_plan", "shared", "errors", "prediction", "repair", "audit", "top_notes"):
            self.refuses(("no_light", key), "")
        for key in ("repeat", "gluon_notes"):
            self.refuses(("no_light", key), [], [""], "string")
        self.refuses(("no_light", "overview"), "passed", "Proven", "Validated", "Confirmed", "{unknown}")
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))

    def test_leading_colour_by_event(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, folded = section.split("All colours")[0].split("<details")
        for phrase in ("693.2 GeV · all 210 nonzero leading-colour graphs calculated twice (unreleased, unaudited):",
                       "the last 102 agree only as sums of 15 groups, and the finite part has no outside number.",
                       "starting integrals at 500 GeV",
                       "graph list (checked with a second generator)",
                       "momentum routing, Feynman rules and numerators (all three unchecked by that test)",
                       "integral lists for five families",
                       "Shared errors may go unseen",
                       "500 GeV · 207 calculated twice", "196 of 214 blind",
                       "pair or group sums", "Both counts unaudited"):
            self.assertIn(phrase, visible)
        for phrase in ("At one phase-space point at 693.2 GeV", "finite part awaits independent confirmation",
                       "Two assemblies of the same 214 values", build.TERMS["eps4"], "to 1/ε",
                       "carried over from 500 GeV for 102 graphs", "sealed before opening",
                       "Parts 3–5 compared only as sums of 15 groups · 13 agree",
                       "Compared by the coordinator, unaudited.", build.scientific("3e-14"), build.scientific("6e-8"), build.scientific("9e-7"),
                       "within stated errors", "Leading-colour quark groups", "72 CPU s against about 640",
                       "15 of 15 with a value, 15 of 15 repeated", "196 repeated without seeing the first value",
                       "11 nonblind repeats", "3 integral checks only", "4 exact zeros"):
            self.assertIn(phrase, folded)
        self.assertNotIn("104 integrals", section)

    def test_unreleased_new_event_costs(self):
        section = build.stored(self.data["no_light"], self.data["tools"]).split("All colours")[0]
        public, detail = section.split("<details")
        for phrase in ("One call per new event · 15 groups (102 of 214 graphs)", "480 GeV · 2,933 CPU s",
                       "1 TeV · 5,155 CPU s", "three cores", "18 min", "estimated 30 min",
                       "about 27,000 CPU s", "Unreleased, unaudited", "Neither sum has a second value",
                       "2 groups use one point set", build.scientific("5e-6"), "largest group coefficient",
                       "In work", "112 graphs", "2 min on one core", "finite remainder from five momenta"):
            self.assertIn(phrase, public)
        self.assertLess(public.index("One call per new event"), public.index("693.2 GeV"))
        for phrase in ("integrals from 500 GeV", "No physical event crosses", "3,333 CPU s",
                       "known 693.2 GeV point", "pole cancellation at 480 GeV and 1 TeV"):
            self.assertIn(phrase, detail)
        self.assertNotIn("Timing expected", section)
        for key in ("limit", "method", "join", "excluded", "colours"):
            self.refuses(("no_light", key), "")

    def test_colour_inventory_and_fit_exclusions(self):
        section = build.stored(self.data["no_light"], self.data["tools"]).split("All colours")[1]
        public, detail = section.split("<details")
        for text in ("Of the 35, 9 nonzero highest poles", build.scientific("1e-14"),
                     "relative or better", "zeros and bounds hold", "D168, D171 and D277",
                     "fit limit", "Excluded pending finer runs"):
            self.assertIn(text, public)
        for text in ("351 finished earlier + 126 remaining.", "477 factors and signs", "Exactly 214 have leading colour"):
            self.assertIn(text, detail)
        for key in ("total", "earlier"):
            self.refuses(("no_light", "inventory", key), 0, True, 1000)

    def test_independent_graph_recount(self):
        d = self.data["no_light"]
        work = self.data["work"]
        totals = d["qqbar"]["total"], work["qqbar"]["total"], d["gg"]["total"], work["gg"]["listed"]
        self.assertEqual(totals, (639, 87, 3313, 443))
        self.assertEqual(sum(totals), 4482)
        detail = build.stored(d, self.data["tools"]).split("All colours")[1].split("<details")[1]
        self.assertIn("An independent generator finds no graph missing in any of the four lists "
                      "(639, 87, 3,313 and 443 graphs). All 4,482 symmetry numbers agree.", detail)
        for stale in ("Completeness untested", "A second is in work"):
            self.assertNotIn(stale, detail)
        news = "Independent generator · no graph missing in the four two-loop lists."
        log = build.logbook(self.data, self.as_of)
        self.assertTrue(log.split("<li>", 1)[1].startswith("<time>15:30</time><span>" + news + "</span>"))
        self.assertIn(news, build.latest(self.data, self.as_of))

    def test_leading_colour_inventory(self):
        group = ("no_light", "progress")
        for key in ("groups", "finished", "second", "done", "single_set"):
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
        build.validate(self.data, self.as_of)
        section = build.stored(d, self.data["tools"])
        self.assertIn("500 GeV · 208 calculated twice", section)
        self.assertIn("197 of 214", section)
        self.assertEqual(build.coverage(self.data), inventory)

    def test_all_colours_by_day(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        card = section.split("All colours")[1].split("<details")[0]
        for phrase in ('max="126" value="46"', "beyond leading colour", "500 GeV", "No closed quark loop",
                       "11 first finite values before noon", "35 since noon UTC", "predictions from lower orders",
                       "No second calculation yet", "mixed reduction rows", "D169 and D293",
                       build.scientific("5e-14"), "13:02 UTC", "13:45", build.scientific("2e-14"), "sum check"):
            self.assertIn(phrase, card)
        self.refuses(("no_light", "daily"), "Incomplete", "{morning}", "{since_noon}")
        history = build.history(self.data)
        self.assertIn("first values · " + build.TERMS["n0"], history)
        self.assertIn('>46<span><b style="width:36.508%', history)
        for key in ("morning", "since_noon", "total"):
            self.refuses(("no_light", "all_colours", key), -1, True, 0)
        self.refuses(("history", "all_colours", "2026-12-24"), 11, 32, 35)
        self.data["no_light"]["all_colours"]["since_noon"] += 1
        self.data["history"]["all_colours"]["2026-12-24"] += 1
        self.assertIn('max="126" value="47"', build.render(self.data))
        self.data["history"]["all_colours"]["2026-12-24"] = 127
        self.refuses(("no_light", "all_colours", "since_noon"), 116)

    def test_errors_and_nonplanar_case(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        folded = " ".join(column.split("<details")[1] for column in section.split("All colours"))
        for phrase in ("about 0.1%", "11-fold", "D272 and D279", "fixed 24 Dec",
                       "D328 had correct poles but a wrong finite part", "missed D169 and D293",
                       "D472 at 500 GeV", "282 common integrals", build.scientific("3e-26"),
                       build.scientific("1e-19"), "Shared reduction, numerator and routing", "refusal"):
            self.assertIn(phrase, folded)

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

    def test_open_graphs_and_costs(self):
        folded = build.stored(self.data["no_light"], self.data["tools"]).split("All colours")[1].split("<details")[1]
        for phrase in ("88 of 88 integral groups",
                       "13 of 63 further families tried", "50 untried", "111 graphs", "only for 87 graphs",
                       "4,800 CPU s", "Estimate for 1,359 graphs", "1.4 million", "2.4 million",
                       "Four released graphs reproduced", "Shared numerators untested", "D1327",
                       build.scientific("3e-24"), build.scientific("5e-18")):
            self.assertIn(phrase, folded)

    def test_starting_integral_audit(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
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

    def test_one_top_loop(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("112 graphs, rest by symmetry", "Computing the second published event",
                       "Sum expected 24 Dec evening UTC", "94 released, 62 open",
                       "D571 needed repair."):
            self.assertIn(phrase, section)
        for stale in ("102 of 156", "then comparison", "comparison code", "arXiv", "published values",
                      "Separate programs agree on 20 finite parts", "other value visible"):
            self.assertNotIn(stale, section)

    def test_library_schedule(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        self.assertEqual(section.count("Library phase"), 1)
        self.assertIn("phase 3 done in main code.</p>", section)
        self.refuses(("tools",), "", [], "independent audit passed, small text fixes under way.", "token=private")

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
        for t in ("15:30", "14:54", "14:52", "14:50", "14:11"):
            self.assertIn(">" + t + "<", visible)
        for phrase in ("Two-loop poles released", "Second quark graph generator",
                       "Joining both leading-colour parts"):
            self.assertIn(phrase, visible)
        for phrase in ("D472 repeated", "Gluon rehearsal complete", "210 nonzero leading-colour graphs", "D169 and D293 repaired"):
            self.assertIn(phrase, other)
        self.assertIn("Quark package ready", other)
        self.assertIn("One loop released for new events", other)
        self.assertNotIn("No third test", log)
        self.refuses(("log", 0, "priority"), -1, "first")
        self.assertIn("No changes recorded", build.latest(self.data, self.as_of + timedelta(hours=24)))

    def test_first_screen_news(self):
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertLess(latest.index("1–130 digits released"), latest.index("Independent generator"))
        self.assertNotIn("693.2 GeV", latest)
        page = build.render(self.data, self.perf)
        for stale in ("No sum yet", "group calculation running", "Two of 214", "172 of 214", "14 of 15 done",
                      "Package planned", "D472 expected", "Phase two written", "Not yet public", "Not yet released",
                      "10 of 15 sealed", "last step for 11", "Final test running", "audit the package started"):
            self.assertNotIn(stale, page)

    def test_news_and_log_name_the_partial_results(self):
        latest = build.latest(self.data, self.as_of)
        log = build.logbook(self.data, self.as_of).split("<details")[0]
        self.assertIn(build.words("Two-loop poles · 1–130 digits released (gg HV, {qq} {n1}; not full {qq})."), latest)
        self.assertIn("<time>14:11</time><span>" + build.words(
            "Two-loop poles released with 1–130 digits (gg HV and {qq} {n1}; not full {qq})."), log)
        groups = build.words("Quark {n0} leading colour · 15 groups (102 of 214 graphs) in one call at new events, unreleased.")
        self.assertIn(groups, latest)
        self.assertIn("<time>14:50</time><span>" + groups, log)

    def test_disclosure_scope_and_cuts(self):
        page = build.render(self.data, self.perf)
        self.assertIn(build.words("Covered pole channels as listed above. Square and {n2} sum through the finite part (HV)."), page)
        for retired in ("JSON · contribution names", "pole rows identify timed channels",
                        "pip install ./python", "Four earlier events agree", "summation program accepted",
                        "188 quark and 1,359 gluon graphs", "Overnight runs", "No blocker reported at noon"):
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
        table = build.table(build.validate(self.data, self.as_of), rows, self.data["work"]["qqbar"])
        self.assertIn("loaded · normal", table)
        self.assertIn("fresh · normal", table)
        self.assertIn("max 9×10<sup>−8</sup>", table)


if __name__ == "__main__":
    unittest.main()
