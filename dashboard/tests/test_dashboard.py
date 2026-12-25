"""Run from dashboard with python -B -m unittest discover -s tests."""
from copy import deepcopy
from datetime import timedelta
from html.parser import HTMLParser
from pathlib import Path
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
        self.refuses(("work", "gg", "calculated"), 0, "Complete")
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
        self.refuses(("work", "gg", "draw"), "Confirmed")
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
        for phrase in ('"qqbar"</code> put the quark first', "five four-vectors in GeV",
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
        self.assertIn("four ’t Hooft–Veltman (HV) gluon poles", chart)
        self.assertIn("AMD EPYC 9754", page)
        self.assertIn("0.501–5.39 TeV", page)
        self.assertIn("7.71 MB", page)
        self.assertIn("14.8 MB", page)

    def test_chart_units_and_pairing(self):
        rows = build.measurements(self.data, self.perf)
        amps = build.validate(self.data, self.as_of)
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
        for phrase in ("25–51 CPU s", "near −z", "top or antitop",
                       "Helicity sums can partly hide the loss", "24 Dec", "Fresh", "Loaded"):
            self.assertIn(phrase, chart)
        self.assertIn("all four HV two-loop poles by default", html)
        self.assertIn('id="series-14"><span>Two-loop poles · ' + build.TERMS["n1"], chart)
        warning = chart.split("<strong>Precision fix</strong>")[1].split("</p>")[0]
        self.assertIn(build.words("Born and poles, {n2} and two-loop poles"), warning)
        self.assertIn("silently lost digits", warning)
        self.assertIn(build.words("At |{pz}| = 200 GeV, Born helicity errors were {4e-7} at {pt} = 1 MeV "
                                  "and 1% at 0.01 MeV."), chart.split("Benchmark details")[1])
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
        self.assertIn(build.words("For quark {n1}, we timed 40 events at default precision and 10 events at 16 digits"), page)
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
        note = chart.split("Benchmark details")[1].split("</p>")[0]
        self.assertIn("Server load explains the Fresh–Loaded gap (startup &lt; 0.1 s)", note)
        self.assertGreater(chart.index(note), chart.index('class="plot"'))
        for r in rows:
            self.assertEqual(r["source"]["refused"], 0)
            for field in ("median", "p95", "max"):
                self.assertIn(build.duration(r[field]), chart)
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
        for text in ("In audit", "Under test", "not drawn yet", "evening", "overnight", "starting calculations",
                     "Package under audit", "No complete finite", "accepted with conditions", "both calculations running",
                     "No result before", "reserved for the gluon", "14:06 UTC", "21:00 UTC", "independent test"):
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
                                 "finite remainder released, reviewed", "at 600 GeV"):
                        self.assertEqual(item in page, released, item)
                    for stale in ("Package under audit.", "No complete finite", "if the audit succeeds"):
                        self.assertEqual(stale in page, not released)
                    top = research.split('id="top-loop">')[1].split("</article>")[0]
                    self.assertEqual("Third event in calculation" in top, third is None)
                    self.assertIn("5 of 6" if third is None else "eight of nine", top)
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
        self.assertNotIn("UTC", release)

    def test_released_quark_call_and_limits(self):
        page = build.render(dict(self.data, quark_released=True), self.perf)
        visible, detail = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for item in ("two_loop_light_finite", build.TERMS["mixed"], "five momenta or exact invariants",
                     "Becher–Neubert", build.scientific("1e-7"), "Request 1–64 digits",
                     "At 600 GeV only 50 of 64 were checked", "without a value", "173.3 GeV",
                     "125 GeV", "phase-space edge", "no cross section",
                     "final test included a near-beam antitop", "12 more near-beam events are unfinished",
                     "first test was incomplete", "stricter second test failed"):
            self.assertIn(item, visible)
        for item in ("interference", "one-loop square linear in", "Summed over spins and colours",
                     "without the initial-state average", "quark-nl1 define", "individual graphs", "subtractions", "other masses and scales", "higher energies"):
            self.assertIn(item, detail)
        for gap in ("2e-10", "6e-12"):
            self.assertIn(build.scientific(gap), detail)
        self.assertIn("Review found no program error, but formulas were not rederived.", visible)
        self.assertIn("Graphs and final test are separate from the gluon test, though some numerical libraries are shared.", visible)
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
        self.assertLess(public.index("FAIL"), public.index("finer setting"))
        for phrase in ("1 of 8 events failed and 1 went untested", "verdict stands", "No second round",
                       "first program is not approved", "no call, number or claim",
                       "1.9 TeV", "finer setting underestimated one error", "will refuse the highest energies",
                       "24 Dec blind test", "revised second program is unfinished", "expected 25 Dec, 12:00–16:00 UTC",
                       "then a separate check", "A blind draw of ten new events", "extreme regions to exclude before the draw",
                       "The claim will name them.",
                       "planned for 26 Dec around 16:00 UTC at the earliest", "planned around 27 Dec"):
            self.assertIn(phrase, public)
        for phrase in ("24 Dec at 20:42 UTC", "16-digit step", "second program", "amplified rounding errors",
                       "5 numbers of 4 graphs", build.TERMS["eps1"], "finite part", "limit 3 summed errors",
                       "2 other graphs", "refused 6 graphs", "6 met all limits", "5 met the tighter goal",
                       "Higher precision decides each graph", "Rotated events are a second look",
                       "blind third calculation", "4 of 407 graphs at one event", "25 more graphs",
                       "trial at a known event", "18 light-quark boxes", "52 of 94 vertex graphs",
                       "Near some edges the first program states errors above the goal.",
                       "A newer version with a better error estimate is being tried and checked",
                       "(since 25 Dec, 05:22 UTC). It is not approved.", "highest energy", build.scientific("2e-6"), "up to 1.3",
                       "first finer setting failed", "04:05 UTC", "05:15 UTC", "factor of 1.6", "1.9 TeV",
                       "triples its stated errors for all six graphs", "amplified rounding near the beam",
                       "12:00 and 16:00 UTC", "separate check", "measuring the cutoff",
                       "refuse the highest energies", "405 graphs", build.scientific("2e-5"),
                       "Three of the ten events are close to the beam, one is close to a plane with the beam.",
                       "Which extreme corners are left out is decided before the events are drawn, "
                       "and the claim will name them."):
            self.assertIn(phrase, detail)
        for stale in ("2.6°", "most near-beam events", "about half", "milder", "estimate from trial draws",
                      "will exclude the first program", "harder than the one"):
            self.assertNotIn(stale, card.lower())
        self.assertNotIn("may need to refuse", card)
        self.assertIn("First blind test failed", detail.split("</summary>")[0])
        for phrase in ("22:08 UTC", "light-quark triangle", "twice by the inverse Gram matrix",
                       "external momenta", "66,000", "5 at an ordinary event", build.scientific("1e-6"),
                       build.scientific("2e-5"), "All error settings shared", "56 graphs", "only one of the eight",
                       "D0995, D1021, D1023 and D1024", "more digits", "finest setting", build.scientific("2e-11"),
                       "only four graphs at one event", "does not test the full fix",
                       build.words("At one event, one rotation about the beam missed 4 of the 37 graphs "
                                   "that the second program before the fix got wrong by more than {1e-7} of graph size."),
                       "ten new events", "sample of graphs",
                       "Two readers independently", "one event per region", "freezing both programs"):
            self.assertIn(phrase, detail)
        for phrase in ("four refusals by the first program, two allowed", "relaxed before the draw", "128 of the 407",
                       "133 others", "same closed formulas", "same library for one-loop integrals",
                       "same AI model wrote both programs", "no outside value for the two-loop part",
                       "19:05 UTC", "before any comparison", "new factor", "stated errors at the failed event",
                       "four graphs were not in these runs",
                       "MadLoop", "all eight events (80 numbers)", "nothing about two loops",
                       "worked on neither calculation", "another method", "sealed all 20 numbers",
                       "four graphs, five orders", "before seeing either result", "author wrote some of the tools",
                       "five failed numbers and one more", "among the 13 below", "agrees with the first on all 20 numbers"):
            self.assertIn(phrase, detail)
        for phrase in (build.scientific("1e-6"), "set before the draw", "13 numbers at the failed event",
                       "six at three other events", "three times", "We forgot a required check", "known integrals",
                       "final version of the second program", "afterwards at 21:01 UTC", "within their limits",
                       "condition was not met", "Two parts", "12 graphs", "cannot be checked in this way",
                       "This does not change the FAIL verdict.", "below the floor",
                       "understates errors beyond the four graphs"):
            self.assertIn(phrase, detail)
        self.assertNotIn(build.scientific("1.4e-5"), card)
        self.assertNotIn("MadLoop", public)
        for obsolete in ("locating the fault", "No detailed plan", "We name the graphs", "only a rounding error",
                         build.scientific("2.4e-5"), "3.1–8.7"):
            self.assertNotIn(obsolete, card)
        for key in ("limits", "shared", "procedure", "floor", "late_check", "outside", "discrepancy",
                    "finding", "method", "next", "future", "news", "record", "cause", "cause_record",
                    "precision", "mechanism", "repeat", "status", "first_limits", "plan"):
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
                     "before noon", "since noon", "116 graphs"):
            self.assertNotIn(text, page)
            self.assertNotIn(text, (build.ROOT / "status.json").read_text())
        self.assertEqual(page.count("Poles cannot detect finite errors or missing graphs"), 1)
        self.assertEqual(page.count("Server load explains"), 1)
        self.assertIn("Two assemblies of the same 214 values", page)
        self.assertEqual(self.data["no_light"]["all_colours"]["total"], 126)

    def test_release_scope_and_published_comparison(self):
        page = build.render(snapshot(self.data, released=False), self.perf)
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
            build.validate(self.data, self.as_of)

    def test_second_quark_test_needs_failure_and_context(self):
        for key in ("failure", "limits", "cause", "incomplete", "coverage", "notes"):
            self.refuses(("work", "qqbar", "second", key), "", None)

    def test_release_and_deadlines(self):
        page = build.render(self.data, self.perf)
        for phrase in ("before release.", "20:00 UTC", "20:15 UTC", "20:30 UTC", "20:45 UTC",
                       "21:15 UTC", "21:30 UTC", "under heavy load", "still refuses 1", "59 of 63",
                       "138 s CPU", "500 GeV Missing", "graph values below 1 TeV", "independent one is due"):
            self.assertNotIn(phrase, page)
        for word in ("validated", "confirmed", "proven", "repaired", "passed", "this afternoon", "this evening", "tonight"):
            self.assertNotIn(word, page.lower())
        current = page.split('id="underway">')[1].split('class="diary"')[0]
        self.assertNotRegex(current, r"(?i)\b(?:due|by|planned for) (?:0\d|1[0-7]):\d\d\b")
        for obsolete in ("06:50", "07:30", "08:30", "09:00", "09:30", "11:00", "13:00", "14:00"):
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
        for text in (build.badge("Unreleased"), "At 500 GeV,",
                     "Public tables cover 451/639 overall", "No public call",
                     "We claim no result", "1,954 of 3,313 released", "In progress", "FAIL · 24 Dec"):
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
        section = build.stored(self.data["no_light"], self.data["tools"])
        visible, folded = section.split("All colours")[0].split("<details")
        for phrase in ("693.2 GeV · all 210 nonzero graphs calculated twice", "last 102 agree only as sums of 15 groups",
                       "starting integrals at 500 GeV", "graph list, routing, Feynman rules", "numerators",
                       "integral lists for five families", "Shared errors may go unseen",
                       "500 GeV, 207 calculated twice", "pair or group sums", "Both counts unaudited"):
            self.assertIn(phrase, folded)
        for phrase in ("Two assemblies of the same 214 values", build.TERMS["eps4"], build.TERMS["eps1"],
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
        for phrase in ("internal program takes five momenta to the leading-colour two-loop remainder",
                       "seven points from 480 GeV to 1 TeV", "Three used one complete call of the current version",
                       "14–24 min on four cores", "2,940–5,240 CPU s", "refused 472 GeV (just above threshold)",
                       "Two planted test faults remain undetected", "Poles cannot detect finite errors or missing graphs",
                       "No outside finite check exists, even at 500 GeV", "independent audit",
                       "at least 16 digits on request", "No date is set"):
            self.assertIn(phrase, public)
        for phrase in ("One call takes five momenta to the leading-colour", "cost of 16 digits",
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
        public, detail = build.stored(self.data["no_light"], self.data["tools"]).split("All colours")[1].split("<details")
        for text in ("First values come from one program", "Blind repeats by a second program agree",
                     "no finite sum", "second program is repeating the four graphs refused at 04:33",
                     "Cost estimates", "25 Dec at 18:00 UTC", "planned for 29 Dec at the earliest"):
            self.assertIn(text, public)
        for text in ("without closed quark loops", "24 vanish exactly", "all four", build.TERMS["N2"],
                     build.TERMS["N0"], build.TERMS["Nm2"], "two highest", "independent predictions",
                     "24 Dec 22:55 UTC, 31 open", "First pole check of the sum", "Poles say nothing about the finite part",
                     build.words("({eps4} to {eps1})"), build.words("({eps4}, {eps3})"), "1% finite error",
                     "A first value alone gives no independent check", "all 126 first values", "48 pole tests",
                     "30 Dec at the earliest", "Planted faults", "04:33 UTC", "same graph",
                     "05:00 UTC", "an incomplete list", "dropped nonzero terms", "integrals were unaffected",
                     "No accepted result had used the incomplete list", "first values come from one program",
                     "second program is calculating the same family", "met every test at 05:15 UTC", "including the one it failed", "113 graphs", "40 digits at three points",
                     "168 graph and colour-power pairs", "every graph then calculated only once",
                     "moment", "same AI model", "does not test the integrals", "all five orders in ε",
                     "one graph per family is planned by 27 Dec", "62 of these", "more than 40 digits",
                     "36 groups", "14 integrals without external momenta", "nothing about the path to 500 GeV",
                     "mass, field, coupling and infrared subtraction", build.scientific("6e-15"),
                     build.scientific("3e-14"), "anomalous dimensions and beta function", "04:25 UTC",
                     "05:23 UTC all 38 integral groups", "3,800 relations, none failed",
                     "an error of the starting values or of the way to 500 GeV",
                     "only the subtraction step, not the graphs, the graph sum or those shared inputs"):
            self.assertIn(text, detail)
        for stale in ("05:05", "tracing the cause", "may slip", "29 of 32", "Three starts need", "largest 18", "all newly sealed", "old program"):
            self.assertNotIn(stale, detail)
        self.assertNotIn("Earlier start rule", public)
        self.assertNotIn("Actual count 73", detail)
        self.assertEqual(detail.count("own Feynman rules"), 1)
        for text in ("cancellations", "three families", "limits unchanged", "four graphs) met the start test",
                     "17:29 count of 70 missed", "D328, D558 and D472",
                     "351 finished earlier + 126 in this set.", "477 factors and signs", "Exactly 214 have leading colour",
                     "A family of 14 graphs", "own Feynman rules, graph list, reduction",
                     "140 numbers agree", build.scientific("1.3e-16"), "one event, 14 of 477 graphs",
                     "shared conventions and a common origin of the program for integral continuation",
                     "one graph not blind", "different AI model", "graph list", "starting values", "normalisation",
                     "sealed before comparison", "25 colour-power values", "three sums", "five orders", "D386 has no poles",
                     "Direct integration without the shared program", build.scientific("5e-8"), build.scientific("3.5e-5"),
                     "At 05:15 UTC on 25 Dec the two open families contained 8 and 3 graphs",
                     "For the five graphs sealed on 24 Dec at 23:17 UTC, the two highest poles behave as predicted",
                     "All 14 non-planar graphs have values at 500 GeV (24 Dec 23:57 UTC)", "seven integral groups",
                     "361 integrals", "added mass on other lines", build.scientific("4e-21"),
                     "relative or better", "Same equations and program in both",
                     "independently of the graphs", build.TERMS["eps4"], build.TERMS["eps3"], "contribute nothing",
                     "Two readers", "numerical tests", "79 older graphs", "from memory",
                     "44 mass and field coefficients", "two loops through ε⁰, one loop through ε²", "strong-coupling matching constant", "not blind",
                     "missing symmetry factor", "only the constants", "D273", "blind direct integration",
                     "22:50 UTC", "finite part is not finished"):
            self.assertIn(text, detail)
        for key in ("correction", "comparison", "nonplanar", "direct", "start_fix", "pole_limit", "pole_method",
                    "pole_record", "value_news", "value_record", "conventions", "constants", "seal_notes", "starts", "start_detail",
                    "independent", "sum_plan", "schedule", "integrands", "remainder", "failure", "repeated",
                    "transport", "repeat_record", "open_gap", "open_status", "leading_summary", "leading_gap",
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
                     "N = 3", "dimensions 6–9", "48 vanish", "external-leg term is open", "renormalisation",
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
        build.validate(self.data, self.as_of)
        section = build.stored(d, self.data["tools"])
        self.assertIn("500 GeV, 208 calculated twice", section)
        self.assertIn("197 repeated without seeing the first value", section)
        self.assertEqual(build.coverage(self.data), inventory)

    def test_all_colours_by_day(self):
        counts = self.data["no_light"]["all_colours"]
        for first in (115, 116, 118, 125, 126):
            with self.subTest(first=first):
                counts["first"] = first
                before = deepcopy(self.data)
                page = build.render(self.data, self.perf)
                self.assertEqual(before, self.data)
                self.assertIn(f'Quark channel without light loops, at 500 GeV: {327+first} of 477 graphs have values, 24 are exactly zero and {126-first} are open.', page.split("</aside>")[0])
                self.assertIn(f'{first}/126 new graphs have first values and {126-first} remain open', page.split('id="log">')[1])
                self.assertIn(f'max="126" value="{first}"', page)
                self.assertIn(f'{327+first} of 477 graphs without closed quark loops have values through the finite part.', page)
                self.assertIn(f'At 500 GeV, {327+first}/477 graphs without closed quark loops have values.', build.coverage(self.data))
                self.assertIn(f'24 vanish exactly and {126-first} remain open', page)
                self.assertIn(f'graphs, and {126-first} remain open.', page)
                self.assertEqual("lower poles need the remaining graphs" in page, first < 126)
                self.assertIn(f'{first} of 126 at {counts["time"]} UTC', page)
                self.assertIn(f'rose by {first-107} from 107 on 24 Dec', page)
                self.assertIn(f'>{first}<span><b style="width:{100*first/126:.3f}%', page)
        for phrase in ("mixed reduction rows", "D169 and D293", build.scientific("5e-14"), "13:02 UTC", "13:45",
                       build.scientific("2e-14"), "sum check"):
            self.assertIn(phrase, page)
        self.refuses(("no_light", "daily_count"), "Incomplete", "{first}", "{total}")
        self.refuses(("no_light", "daily"), "Incomplete", "{complete} {inventory} {zero} {remaining}")
        history = build.history(self.data)
        self.assertIn("first values (" + build.TERMS["n0"] + ")", history)
        self.assertIn("FAIL · 24 Dec", history)
        for key in ("first", "total"):
            self.refuses(("no_light", "all_colours", key), -1, True, 0, 94, 127)
        self.refuses(("no_light", "all_colours", "date"), "2026-12-26", None)
        self.refuses(("no_light", "all_colours", "time"), "24:00", "", None)
        self.refuses(("history", "all_colours"), {counts["date"]: 95}, {"2026-12-23": 127})

    def test_midnight_keeps_the_verdict_and_each_days_count(self):
        a = self.data["no_light"]["all_colours"]
        page = build.render(self.data, self.perf)
        for n in (107, a["first"]):
            self.assertIn(f'>{n}<span><b style="width:{100*n/126:.3f}%', page)
        self.assertIn(">Dec</th>", build.history(self.data))
        self.assertIn(">25</th>", build.history(self.data))
        self.assertIn("FAIL", page.split('id="log">')[1])
        self.assertIn("FAIL", page.split("<aside>")[1].split("</li>")[0])
        self.refuses(("history", "all_colours"), {}, {"2026-12-24": 106})

    def test_blind_repeats_are_separate_from_first_values(self):
        d = self.data["no_light"]
        history = build.history(self.data)
        for count, families, accuracy in ((40, 11, "3e-12"), (61, 18, "1e-14"), (127, 19, "4e-13")):
            d["repeats"].update(graphs=count, families=families, accuracy=accuracy)
            page = build.render(self.data, self.perf)
            self.assertIn(f"Blind repeats by a second program agree for {count} graphs", page)
            self.assertIn(f"Second values: {count} of {count} graphs agree.", page)
            self.assertIn(f"cover {families} of 19 integral families", page)
            self.assertIn(build.scientific(accuracy) + " of graph size or better", page)
            self.assertIn(history, page)
            self.assertIn({11: "Eight of the 19 families have no repeat yet.",
                           18: "One of the 19 families has no repeat yet.",
                           19: "All 19 families have at least one repeat."}[families], page)
            self.assertNotIn(f"{count} of 126", page)
            self.assertIn("These include older graphs.", page)
            self.assertIn("The repeats do not test the other graphs, the shared graph list and conventions, other events or any finite sum.", page)
        for key, bad in (("graphs", [True, 39, 443]), ("families", [True, 10, 20]),
                         ("time", ["05:27", "05:31", "25:00"]), ("date", ["2026-12-26"]),
                         ("accuracy", [None, "2e-16x", "", "0"])):
            self.refuses(("no_light", "repeats", key), *bad)
        self.refuses(("no_light", "repeated"), "{graphs}", "{graphs} {families}")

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
        card, folded = build.top_card(dict(self.data["no_light"], third_event=None)).split("<details")
        self.assertEqual(folded.count('scope="row"'), 6)
        for text in ("156 graphs", "arXiv:2402.03301", "no public call for a new event",
                     "Third event in calculation",
                     "5 of 6", "The cause is not known.", "differs by 3.1 summed errors.", "0.39", "0.81", "0.53",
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
        for text in ("At each event the 24 poles agree with our own predictions made from one-loop amplitudes", build.scientific("2e-14"), "not seen the published values",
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
        for text in ("8/9 finite parts", "Eight of nine", "21:39", "At event 3"):
            self.assertNotIn(text, page)

    def test_published_third_event(self):
        page = build.render(self.data, self.perf)
        self.assertNotIn("Third event in calculation", page)
        latest = page.split("<aside>")[1].split("</aside>")[0].split("</li>")
        self.assertIn("FAIL", latest[0])
        self.assertIn("442 of 477 graphs have values", latest[1])
        log = page.split('id="log">')[1]
        self.assertIn("<time>21:39</time><span>Eight of nine top-loop finite parts agree.", log)
        self.assertLess(log.index("21:39"), log.index("20:42"))
        self.assertLess(log.index("21:39"), log.index("21:26"))
        card, notes = build.top_card(self.data["no_light"]).split("<details")
        self.assertIn("Gap / summed errors", notes)
        self.assertIn("denotes the coefficient of that name in arXiv:2402.03301", notes)
        self.assertIn("The author of the second assembly had seen the published values but not our first sum.", notes)
        self.assertIn("At three published events (arXiv:2402.03301), eight of nine finite parts agree within 3 summed errors.", card)
        self.assertIn(build.words("At event 1, the colour coefficient {d33} differs by 3.1 summed errors. The cause is not known."), card)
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

    def test_library_schedule(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        self.assertEqual(section.count(self.data["tools"]), 1)
        for item in ("GammaLoop PR #471", "18:20", "Final review pending"):
            self.assertIn(item, section)
        self.refuses(("tools",), "", [], "independent audit passed, small text fixes under way.", "token=private")

    def test_log_order(self):
        morning = {"date": self.as_of.date().isoformat(), "period": "Morning"}
        early = {"date": morning["date"], "time": "00:53"}
        self.assertGreater(build.sort_time(morning), build.sort_time(early))
        self.assertLess(build.entry_time(morning), build.entry_time(early))
        log = build.logbook(self.data, self.as_of)
        visible, other = log.split("<details")
        self.assertEqual(visible.count("<li>"), 4)
        for group in (visible, other.split(">24 Dec 2026</h4>")[1].split(">23 Dec")[0]):
            times = [e.split("</time>")[0] for e in group.split("<time>")[1:]]
            self.assertEqual(times, sorted(times, reverse=True))
        for t in ("05:00", "04:33", "04:30"):
            self.assertIn(">" + t + "<", visible)
        for phrase in ("Two-loop poles released", "D472 repeated", "Gluon rehearsal complete",
                       "210 nonzero leading-colour graphs", "D169 and D293 corrected",
                       "18:02</time>", "10:07</time>", "09:46</time>", "stricter test failed",
                       "all 1,696 values agree", "stricter failure unexplained"):
            self.assertIn(phrase, other)
        self.assertIn("Quark package ready", other)
        self.assertIn("One loop released for new events", other)
        self.assertNotIn("No third test", log)
        self.refuses(("log", 0, "priority"), -1, "first")
        self.assertIn("No changes recorded", build.latest(self.data, self.as_of + timedelta(hours=24)))

    def test_first_screen_news(self):
        data = deepcopy(self.data)
        data["log"].insert(0, dict(date="2026-12-24", time="20:44", priority=0, highlight="Later", text="Later"))
        page = build.render(data, self.perf)
        latest = page.split("<aside>")[1].split("</aside>")[0]
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn('href="#gg">FAIL · The blind gluon test failed', latest.split("</li>")[0])
        first = page.split('id="log">')[1].split("</li>")[0]
        self.assertIn("<time>20:42</time>", page)
        self.assertIn("The first program is not approved. We claim no result.", latest.split("</li>")[0])
        self.assertNotIn("Later", first)
        for stale in ("No sum yet", "group calculation running", "Two of 214", "172 of 214", "14 of 15 done",
                      "Package planned", "D472 expected", "Phase two written", "Not yet public", "Not yet released",
                      "10 of 15 sealed", "last step for 11", "Final test running", "audit the package started"):
            self.assertNotIn(stale, page)

    def test_news_and_log_name_the_partial_results(self):
        page = build.render(self.data, self.perf)
        latest = page.split("<aside>")[1].split("</aside>")[0]
        log = page.split('id="log">')[1]
        self.assertIn("FAIL · The blind gluon test failed", latest)
        self.assertIn("There is no finite sum.", latest)
        self.assertIn("Leading colour · test conditions met, not public.", log)
        self.assertIn("20:03</time><span>All colours (500 GeV) · 93 of 126 quark graphs, first values.", log)
        self.assertIn("after stated errors had been seen.", log)
        visible = log.split("<details")[0]
        self.assertIn("<time>22:08</time><span>Second gluon program · 16-digit rounding error", log)
        self.assertIn("<time>22:55</time><span>The first pole test of the sum left 31 graphs open.", log)
        for time in ("00:04", "02:15", "02:41", "04:05", "04:17", "04:22", "04:30", "04:33", "04:58"):
            self.assertIn(f"<time>{time}</time>", log)
        self.assertIn("05:00</time><span>Cause of the 04:33 refusal found. No accepted result was affected.", visible)
        self.assertIn("04:33</time><span>We refused the last step for four quark graphs.", visible)
        self.assertIn("05:15</time><span>We finished four more all-colour quark graphs. 115/126", visible)
        self.assertIn("02:41</time><span>At 500 GeV, 111 of 126 new graphs had first values.", log)
        self.assertIn("One family of 4 quark graphs was refused at 04:33 because of a fault in the last step. "
                      "After the correction it passes all tests. These are first values from one program.", latest)
        self.assertIn("05:28</time><span>Second values: 40 of 40 graphs agree.", visible)
        self.assertNotIn("04:58", visible)
        self.assertIn("04:58</time><span>Second values: 27 of 27 graphs agree.", log.split("<details")[1])
        self.assertIn("All 62 starting values agree to more than 40 digits. This tests only the starting values.", log)
        for phrase in ("wrong value", "repaired", "05:05", "may slip", "rerunning that step", "13 faulty sets"):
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
        self.assertEqual(rows[0 if self.data["quark_released"] else -1]["id"], "quark_nl1")
        table = build.table(build.validate(self.data, self.as_of), rows, self.data["work"]["qqbar"])
        self.assertIn("loaded · normal", table)
        self.assertIn("fresh · normal", table)
        self.assertIn("max 9×10<sup>−8</sup>", table)


if __name__ == "__main__":
    unittest.main()
