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
            elif url not in (build.REPO, build.REPO + "#readme", build.ARCHIVE, build.RUSTRED, "data:,"):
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
                           "checked on every call", "Independent audit", "clean installation"):
                self.assertIn(phrase, row)
            self.assertIn("one loop through the finite part", page.split("</header>")[0])
            self.assertIn("pp_tth.full_virtual(", page)
            self.assertNotIn("FullVirtualCalculator", page)
            self.assertNotIn(">n/a<", row)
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
        for phrase in ("numerical only", "Momentum rounding", build.scientific("1.7e-15"), "stored boundary"):
            self.assertIn(phrase, limits)
        snippet = call.split("<pre><code>")[1].split("</code>")[0]
        compile(snippet, "example", "exec")
        for phrase in ('"qqbar" (quark first)', '"gg", momenta', "mt**2", "n_light=5", "last_epsilon_power=0"):
            self.assertIn(phrase, snippet)
        for phrase in ("last_epsilon_power=1", "five four-vectors in GeV", "coplanar with the beams",
                       "exact thresholds", "failed precision checks"):
            self.assertIn(phrase, call.split("Common call")[0])

    def test_timing_precision_and_batches(self):
        self.assertEqual([build.fmt(n) for n in (1.6, 2.5, 5, 125)], ["1.60", "2.50", "5.00", "125"])
        page = build.render(self.data, self.perf)
        self.assertIn("21:19 UTC (earlier unchanged rows 12:48 UTC)", page)
        self.assertNotIn("earlier unchanged rows", build.render(self.data, self.measurements()))
        for i in (17, 19):
            row = self.perf["rows"][i]
            self.assertEqual((row["id"], row["channel"], row["setting"]), ("two_loop_poles", "gg", "default"))
            self.assertIn("only the poles 1/e^4 and 1/e^3 in one call", row["note"])
            self.assertIn("all four HV poles take two calls", row["note"])
            self.assertTrue(row["note"].endswith("Measured 2026-12-23T12:48:02Z."))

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
            ("two_loop_poles", "gg", "Fresh", 2.20854, 2.51971, 2.74817),
            ("two_loop_poles", "gg", "Loaded", 2.08244, 2.47584, 2.50473),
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
        self.assertIn("in one call, all 4 HV poles in two", chart)
        self.assertIn("AMD EPYC 9754", page)
        self.assertIn("0.501–5.39 TeV", page)
        self.assertIn("7.71 MB", page)
        self.assertIn("14.8 MB", page)

    def test_pole_scope_and_harder_sample(self):
        html = build.render(self.data, self.perf)
        chart = html.split("<figure")[1].split("</figure>")[0]
        poles = html.split(">Two-loop poles<small>")[1].split("</tbody>")[0]
        for location in (chart, poles):
            self.assertIn(build.TERMS["eps4"], location)
            self.assertIn(build.TERMS["eps3"], location)
        self.assertIn("CDR still lacks 1/ε", poles)
        self.assertIn(build.Q + " · Internal second program", poles)
        self.assertIn("All four gg poles compared with published values", poles)
        self.assertIn("40 of 40 new gg points", html)
        self.assertIn("through ε¹", html)
        self.assertIn("16π²", html)
        self.assertIn("A single call is planned", html)
        self.assertEqual(chart.count("Two loops · 4 HV"), 2)
        self.assertEqual(chart.count("Two loops · 2 poles"), 2)
        self.assertNotIn("1/e", html)
        perf = self.measurements()
        perf["rows"][0].update(id="two_loop_poles", channel="gg", setting="fine")
        with self.assertRaises(ValueError):
            build.render(self.data, perf)
        limits = html.split('class="limits"')[1].split("</p>")[0]
        for phrase in ("8 extreme events out of 120", "112", "95%", "37 s", "173 s", "9×10<sup>−8",
                       "Fine setting in that test", "median 60 s CPU", "slowest 322 s"):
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
        self.assertIn(build.words("Timing events for quark {n1} · 40 normal · 10 fine"), page)
        self.assertNotIn("Quark test events", page)
        self.assertIn("In a separate run for time and stability, without a reference", page)

    def test_gluon_difference_and_error_columns(self):
        table = build.precision_table(self.data["work"]["gg"])
        self.assertIn("Relative to the largest coefficient of each graph.", table)
        self.assertIn("Stated errors are estimates, not bounds.", table)
        self.assertLess(table.index("Largest difference"), table.index("Largest stated error"))
        rows = table.split("<tbody>")[1].split("</tbody>")[0].split("</tr>")[:-1]
        self.assertEqual(len(rows), 6)
        for row, (label, diff, error) in zip(rows, (
                ("16 pentagons · all 4 energies", "3.1e-11", "3.1e-9"),
                ("56 light triangles · 520, 600 GeV", "2.1e-7", "4.0e-7"),
                ("6 light triangles · all 4 energies", "6.8e-11", "6.5e-9"),
                ("12 light boxes · 500, 520, 600 GeV", "4.1e-7", "5.0e-7"),
                ("6 light boxes · 500, 600, 1,000 GeV", "5.8e-5", "5.3e-4"),
                ("33 products and 50 top loops", "1e-11", None)), strict=True):
            name, first, second = row.split("<td>")
            self.assertIn(label, name)
            self.assertIn(build.scientific(diff) if diff else "No number reported", first)
            self.assertIn(build.scientific(error) if error else "No number reported", second)
        self.assertIn("≤" + build.scientific("1e-11"), rows[-1])
        self.assertIn("228 light bubbles", table)
        self.assertIn("520 GeV top-loop checks were not blind", table)
        self.refuses(("work", "gg", "precision", 0, 1), "typo", "1e-0")
        self.refuses(("work", "gg", "precision", 4, 2), "unknown", 0)

    def test_gluon_limits_and_correction(self):
        page = build.render(self.data, self.perf)
        public, detail = page.split('id="gg">')[1].split("</article>")[0].split("<details")
        self.assertIn('max="407" value="407"', public)
        for phrase in ("Calculated · second calculation agrees", "At least one energy per graph",
                       "3 times the summed stated errors", "understated", "same graph, tree and one-loop",
                       "only sums and subtractions", "transverse finite error", "only 600 GeV was blind",
                       "6 opposite-corner light boxes at 520 GeV", "Only 4 of 12", "9-digit target",
                       "01:00", "24 Dec 02:00", "23:00 UTC", "corrected judging program by 23:30",
                       "repeat audit by 24 Dec 02:15", "No result unless", "24 Dec 14:00 UTC", "25 Dec noon UTC", "7 new events plus 52", "Earliest result 25 Dec",
                       "49 planted faults, 16 changed the result without a refusal"):
            self.assertIn(phrase, public)
        for phrase in ("18 runs reported success", "8 requested changes", "170–250", "370–890",
                       "68 public events", "00:15", "02:30", "too few nodes", "corrected after comparison",
                       "sealed before comparison", "Shared constants", "MadLoop",
                       "higher orders and two-loop graphs", "Gamma functions", "library functions", "01:30",
                       "88 cases", "5 outside checks", "748 successful", "6 objections", "2 more gaps",
                       "judging program’s wording table", "Only the fast program", "24 Dec 01:30 UTC"):
            self.assertIn(phrase, detail)
        for number in ("7.9e-6", "3.1e-6", "7e-6", "7.3e-9", "7e-15", "1.2e-14", "1.8e-11"):
            self.assertIn(build.scientific(number), detail)
        self.refuses(("work", "gg", "estimates", 0, "error"), "unknown")
        self.refuses(("history", "agreement", "2026-12-23"), 311)

    def test_independent_gluon_values_by_energy(self):
        page = build.render(self.data, self.perf)
        visible, folded = page.split('id="gg">')[1].split("</article>")[0].split("<details")
        table = visible.split('class="groups energies">')[1].split("</table>")[0]
        self.assertEqual(table.count('<th scope="row">'), 2)
        self.assertIn("Graphs with an independent second value, and stated error of the finite sum</caption>", table)
        self.assertIn('scope="row">Stated finite error</th>', table)
        self.assertIn("Stated finite errors are estimates relative to the squared tree amplitude", visible)
        self.assertIn("Graphs compared / 407", table)
        self.assertIn(build.words("target of {1e-8} is not reached at 500 and 520 GeV"), visible)
        energies = ("500", "520", "600", "1,000")
        self.assertIn("".join(f'<th scope="col">{n}</th>' for n in energies), table)
        self.assertIn("".join(f"<td>{n}</td>" for n in (407, 401, 407, 407)), table)
        self.assertIn("".join(f"<td>{build.scientific(n)}</td>"
                              for n in ("3.0e-8", "1.2e-8", "4.3e-9", "3.2e-9")), table)
        field = ("work", "gg", "estimates", 0)
        self.refuses(field + ("gev",), 520, 0, -1)
        self.refuses(field + ("compared",), 385, 408, True)
        self.refuses(("work", "gg", "estimates", 1, "missing", "light boxes"), 7, -1, False)

    def test_release_scope_and_published_comparison(self):
        page = build.render(self.data, self.perf)
        self.assertIn(build.words("No complete finite {n1} or {n0} term is released."),
                      page.split("</header>")[0])
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        for phrase in ("separate earlier check", "Higgs mass", "14 of 15 published values",
                       "3 summed errors", "3.6 for an unknown reason"):
            self.assertIn(phrase, visible)
            self.assertNotIn(phrase, folded)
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
        self.assertEqual(visible.count("opened 3 of 9 events"), 2)
        for phrase in ("highest energy", "8 one-loop", build.scientific("7e-13"),
                       "single effect", "4.7 to 16 times", "limit was 3", "double pole",
                       build.scientific("5e-13"), build.scientific("1e-18"), "unaware of",
                       "likely lost digits", "no repaired run", "No calculated value",
                       "integer format", "every printed digit", "1 of 8 groups throughout",
                       "full set of 9 closed", "rule forbids", "no new verdict", "stated errors were enlarged, under a general rule we issued knowing the result",
                       "Only 1 of 9 events", build.scientific("7e-6"), "120 further events",
                       "subtraction formulas", "No third test now", "Only a new test at new events",
                       "may follow the gluon test", 'max="85" value="37"'):
            self.assertIn(phrase, visible)
        for phrase in ("3 of 9 judged", "6 lacked precise references", "omits 48 graphs and the 2 zeros",
                       "before anyone read new values", "outside the verdict", "All 41 one-loop values",
                       "20 digits at 2 events", "24 at the highest energy", "on rerun",
                       build.words("μ = {mt}"), "normal setting", "lack direct references at 3 events"):
            self.assertIn(phrase, folded)
        self.refuses(("map", "qqbar", "n1"), "Under test", "Released")
        self.refuses(("work", "qqbar", "second"), {})
        self.refuses(("work", "qqbar", "second", "rounds"), "Incomplete")
        self.refuses(("work", "qqbar", "independent", "by_group", 1), 10, 12)
        self.refuses(("history", "independent", "2026-12-23"), 25)
        self.refuses(("log", 0, "text"), "Test passed after correction", "Gluon sums passed")

    def test_later_comparisons_keep_limits(self):
        page = build.render(self.data, self.perf)
        comparisons = page.split('class="groups comparisons">')[1].split("</details>")[0]
        for label, events, values, factor in (("New program, 5 of 8 groups and one loop", 9, 477, 1), ("Old · two loops", 6, 276, 3),
                                              ("Old · one loop", 3, 123, 3)):
            self.assertIn(f'{label}</th><td>{events}</td><td>{values}</td><td>{factor}×</td><td>0</td>',
                          comparisons)
        for phrase in ("no new verdict", "0.28", "1.3 for the old", "exclude the 3 events",
                       "8 failed values", "173 match", "unexplained", "72, one side prints an exact zero",
                       "unaware of the result", "18 values", "9.4 times", "10 of 276", "one loop at 4",
                       "error enlarged after the failure", "20 of 46", "all 12 one-loop blocks inconclusive",
                       "36, 8 and 6 graphs including the 2 zeros", "all 9 events",
                       build.scientific("1e-12"), build.scientific("1e-11")):
            self.assertIn(phrase, comparisons)
        self.assertNotIn(build.scientific("1e-13"), comparisons)
        second = ("work", "qqbar", "second")
        self.refuses(second + ("comparisons", 0, 3), 3, True)
        self.refuses(second + ("comparisons", 1, 2), 275)
        self.refuses(second + ("comparisons", 2, 4), 1)
        self.refuses(second + ("limits",), [], ["Partial"])

    def test_release_and_deadlines(self):
        page = build.render(self.data, self.perf)
        for phrase in ("before release.", "20:00 UTC", "20:15 UTC", "20:30 UTC", "20:45 UTC",
                       "21:15 UTC", "21:30 UTC", "under heavy load", "still refuses 1", "59 of 63",
                       "138 s CPU", "500 GeV Missing", "graph values below 1 TeV", "independent one is due"):
            self.assertNotIn(phrase, page)
        for word in ("validated", "confirmed", "proven", "passed"):
            self.assertNotIn(word, page.lower())
        self.assertIn("21:00", page.split("9-digit target")[1].split("</p>")[0])
        self.assertIn("through ε¹", page.split('id="call"')[1])
        self.assertTrue(all("repair" not in a and "research" not in a for a in self.data["amplitudes"]))

    def test_retired_claims(self):
        page = build.render(self.data, self.perf)
        for stale in ("first part of the second test", "is being finalised", "876 numbers", "45 CPU hours", "44–53 CPU s",
                      "420–1,500", "389 graphs", "16:45 UTC", "18:30 UTC", "0.084 s", "0.42 s",
                      "2 pentagons lack", build.scientific("8e-2"), "16:48", "19:00 UTC"):
            self.assertNotIn(stale, page)

    def test_no_light_and_library_schedule(self):
        page = build.render(self.data, self.perf).split('class="stored">')[1]
        for phrase in ("No finite sum", "second person", "largest pole coefficient", "24 Dec 05:30 UTC",
                       "18 open leading-colour quark graphs", "23:15 UTC", "00:45", "05:30", "48 have two settings",
                       "500 GeV and 1 TeV", "01:30 UTC", "Five more", "24 Dec 06:00 UTC", "12 bubbles and 50",
                       "14 controls", "600 CPU s", "coarse outside checks", "pull request 45", build.RUSTRED,
                       "Phase 1 closed at 20:52 UTC", "147 tests", "old build still runs",
                       "RustFlow tests by 23:30 UTC", "morning of 24 Dec"):
            self.assertIn(phrase, page)
        for value in ("2e-12", "2.4e-10", "1.3e-10", "7.6e-13", "1.3e-14", "1e-10", "6.6e-11",
                      "2.4e-12", "1.4e-15", "2e-4", "5e-4"):
            self.assertIn(build.scientific(value), page)
        for row in ((451, 188, 639), (196, 18, 214), (94, 62, 156), (1954, 1359, 3313)):
            self.assertIn("".join(f"<td>{v:,}</td>" for v in row), page)
        self.refuses(("no_light", "integrals", "done"), 61, 64, -1)
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))
        self.refuses(("no_light", "next"), "{unknown}")

    def test_open_gaps_and_log(self):
        page = build.render(self.data, self.perf)
        detail = page.split('class="stored">')[1]
        public = detail.split("</details>", 1)[1].split("<details", 1)[0]
        for phrase in ("Two of the 5", "no precise second value yet", "50 open top triangles or boxes", "No box yet",
                       "24 Dec 00:45"):
            self.assertIn(phrase, public)
        for phrase in ("all 3 poles from one-loop quantities", "Sealed before comparison",
                       "finite part still has no second value", "Code reading found no fault before tests ran"):
            self.assertIn(phrase, detail)
        for phrase in ("Only its highest pole", "Other poles due", "196-graph sum", "constant colour factors"):
            self.assertNotIn(phrase, page)
        entries = {e["time"]: e["text"] for e in self.data["log"] if e.get("date") == "2026-12-23" and "time" in e}
        for phrase in ("gluon judging program", "All 6 objections were accepted", "separate audit", "21:13"):
            self.assertIn(phrase, entries["21:08"])
        self.assertIn("All 3 poles agree", entries["21:48"])
        self.assertIn("finite part lacks a second value", entries["21:48"])

    def test_top_triangles(self):
        page = build.render(self.data, self.perf)
        text = page.split("One top loop</summary>")[1].split("</details>")[0]
        for phrase in ("5 top triangles at 500 GeV", "2 also at 600 GeV and 1 TeV", "All 50 stay open",
                       "Both test the same vertex", "two gluons and the Higgs lacks an outside value",
                       "A second calculation has started", "first and second settings"):
            self.assertIn(phrase, text)
        for value in ("4.3e-10", "3.4e-9", "1.0e-11"):
            self.assertIn(build.scientific(value), text)
        self.assertNotIn("03:00 UTC", page)
        self.assertIn("Other top triangles at 500 GeV and first box by 24 Dec 06:00 UTC", page)
        self.assertIn("First values for 5 top triangles", build.logbook(self.data, self.as_of))

    def test_log_order(self):
        morning = {"date": self.as_of.date().isoformat(), "period": "Morning"}
        early = {"date": morning["date"], "time": "00:53"}
        self.assertGreater(build.sort_time(morning), build.sort_time(early))
        self.assertLess(build.entry_time(morning), build.entry_time(early))
        log = build.logbook(self.data, self.as_of)
        times = ["21:56", "21:48", "21:20", "21:12", "21:08", "21:04", "20:54", "20:49", "20:47",
                 "20:26", "20:17", "19:38", "19:35", "19:34", "18:35", "18:02", "17:08"]
        positions = [log.index(">" + t + "<") for t in times]
        self.assertEqual(positions, sorted(positions))
        self.assertIn("Second quark test did not pass", log)
        self.assertIn("One loop released for new events", log)
        self.assertIn("48 of 63 missing integrals", log)
        self.assertIn('datetime="2026-12-20"', log)
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn("Second quark test did not pass", latest.split("</li>")[0])
        self.assertIn("One loop released", latest.split("</li>")[1])
        self.refuses(("log", 0, "priority"), -1, "first")
        self.assertIn("No changes recorded", build.latest(self.data, self.as_of + timedelta(hours=24)))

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
