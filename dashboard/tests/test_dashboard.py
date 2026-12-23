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

    def test_one_loop_unavailable(self):
        self.refuses(("amplitudes", 1, "state"), "Released", "Under test")
        self.refuses(("amplitudes", 1, "repair"), "")
        self.refuses(("older", 0, "id"), "one_loop")
        perf = self.measurements()
        perf["rows"][0]["id"] = "one_loop"
        with self.assertRaises(ValueError):
            build.render(self.data, perf)
        for source in (None, self.perf):
            page = build.render(self.data, source)
            row = page.split(">One loop<small>")[1].split("</tbody>")[0]
            self.assertIn("Being replaced", row)
            self.assertIn("No new events", row)
            self.assertIn("1,224 values at 6 events per channel with OneLOop integrals", row)
            self.assertIn(">n/a<", row)
            self.assertNotIn("Prepared", page)
            self.assertNotIn("21–22", page)
            self.assertNotIn(">One loop<", page.split("</figure>")[0])
            self.assertIn("release cannot evaluate the full one-loop amplitude", page.split("</header>")[0])
            works, underway = page.split('id="underway"')
            for text in ("no stored integrals", "checks through the finite part", "refused none of 236 difficult events",
                         "clean installation", "20:00 UTC", "0.27 s", "1.3 s", "0.48 s", "2.2 s",
                         "without processor-specific options"):
                self.assertIn(text, underway)
                self.assertNotIn(text, works)

    def test_pole_scope_and_harder_sample(self):
        perf = self.measurements()
        row = perf["rows"][0]
        row.update(id="two_loop_poles", channel="gg", note="1/e^4 and 1/e^3 down to 1/e.")
        perf["rows"].append(dict(row, id="quark_nl1", channel="qqbar", setting="fine"))
        html = build.render(self.data, perf)
        chart = html.split("<figure")[1].split("</figure>")[0]
        poles = html.split(">Two-loop poles<small>")[1].split("</tbody>")[0]
        for location in (chart, poles, html.split('id="call"')[1]):
            self.assertIn(build.TERMS["eps4"], location)
            self.assertIn(build.TERMS["eps3"], location)
        self.assertIn("lower two need the finite one-loop", poles)
        self.assertIn(build.Q + " · Internal second program", poles)
        self.assertIn("All four gg poles compared with published values", poles)
        self.assertNotIn("1/e", html)
        self.assertIn("down to 1/ε.", html)
        self.assertIn("2 fine", chart)
        limits = html.split('class="limits"')[1].split("</p>")[0]
        for phrase in ("8 extreme events out of 120", "112", "95%", "37 s", "173 s", "9×10<sup>−8",
                       "Fine setting in that test", "median 60 s CPU", "slowest 322 s"):
            self.assertIn(phrase, limits)
        self.assertNotIn("3.4 s", chart)

    def test_grouped_setup(self):
        perf = self.measurements()
        row = perf["rows"][0]
        row.update(setup_cpu_s=0.012, setup_what="Loading of the Python module.")
        perf["rows"].append(dict(row, channel="gg", setup_cpu_s=0.002))
        page = build.render(self.data, perf)
        chart = page.split("</figure>")[0]
        self.assertEqual(chart.count("One-time setup"), 1)
        self.assertEqual(chart.count("Python import"), 1)
        self.assertIn("2 ms–12 ms", chart)
        self.assertNotIn("Library", chart)
        self.assertIn("Setup 12 ms CPU", page)
        self.assertIn("Setup 2 ms CPU", page)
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
        self.assertEqual(len(rows), 7)
        for row, (label, diff, error) in zip(rows, (
                ("16 pentagons · all 4 energies", "3.1e-11", "3.1e-9"),
                ("56 light triangles · 520, 600 GeV", "2.1e-7", "4.0e-7"),
                ("4 light triangles · 500, 520, 600 GeV", "2.2e-5", "5.5e-5"),
                ("2 light triangles · 500, 520, 600 GeV", "2.4e-3", "1.2e-2"),
                ("12 light boxes · 500, 520, 600 GeV", "6.7e-7", "4.0e-6"),
                ("6 light boxes · 1 TeV only", None, "5.6e-4"),
                ("33 products and 50 top loops", "1e-11", None)), strict=True):
            name, first, second = row.split("<td>")
            self.assertIn(label, name)
            self.assertIn(build.scientific(diff) if diff else "No number reported", first)
            self.assertIn(build.scientific(error) if error else "No number reported", second)
        self.assertIn("≤" + build.scientific("1e-11"), rows[-1])
        self.assertIn("other 228 graphs", table)
        self.assertIn("520 GeV top-loop check was not blind", table)
        self.refuses(("work", "gg", "precision", 0, 1), "typo", "1e-0")
        self.refuses(("work", "gg", "precision", 5, 2), None, "unknown", 0)

    def test_gluon_limits_and_correction(self):
        page = build.render(self.data, self.perf)
        public, detail = page.split('id="gg">')[1].split("</article>")[0].split("<details")
        self.assertIn('max="407" value="407"', public)
        for phrase in ("Calculated · second calculation agrees", "At least one energy per graph",
                       "below 3 times the summed stated errors", "understated",
                       "Shared graph, tree and one-loop inputs", "sums and subtractions",
                       "transverse finite part", "6 light boxes below 1 TeV",
                       "second calculation by 21:00 UTC", "7 new events plus 52",
                       "Earliest result 25 Dec, if every check is ready", "407 graphs from momenta",
                       "median 138 s CPU", "still refuses 1 of 12 original test events"):
            self.assertIn(phrase, public)
        for phrase in ("25 of 27 planted faults", "9 digits", "6 weakest triangles",
                       "8 were calculated", "constant colour factor", "one core under heavy load",
                       "3 of 12 random events", "median 298 s, maximum 629 s CPU", "after 1,592 s",
                       "none of 12 further random events", "median 138 s, maximum 450 s",
                       "130 s median, 143 s maximum", "light box’s transverse finite part",
                       build.scientific("1e-4") + " without a refusal", "20:15 UTC", "audit by 20:45",
                       "18:00 UTC before event selection", "5 outside checks",
                       "Two independent programs that draw the events agree in every trial.", "loop measure", "21:15", "A fourth person"):
            self.assertIn(phrase, detail)
        for stale in ("order ε²", "Missing 6 light boxes", "Where compared, products"):
            self.assertNotIn(stale, detail)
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
        self.assertIn("".join(f"<td>{n}</td>" for n in (401, 401, 401, 407)), table)
        self.assertIn("".join(f"<td>{build.scientific(n)}</td>"
                              for n in ("3.0e-8", "1.2e-8", "4.3e-9", "3.2e-9")), table)
        field = ("work", "gg", "estimates", 0)
        self.refuses(field + ("gev",), 520, 0, -1)
        self.refuses(field + ("compared",), 385, 408, True)
        self.refuses(field + ("missing", "light boxes"), 7, -1, False)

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
        self.assertIn("4 earlier events agree. First test incomplete, second test not passed.", page)
        self.assertIn("Second test not passed", page.split('class="map"')[1].split("</table>")[0])
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        self.assertTrue(visible.split("</h3>")[1].strip().startswith(
            '<div class="explain"><p><strong class="verdict">Second test not passed</strong> '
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

    def test_retired_claims(self):
        page = build.render(self.data, self.perf)
        for stale in ("first part of the second test", "is being finalised", "876 numbers", "45 CPU hours", "44–53 CPU s",
                      "420–1,500", "389 graphs", "16:45 UTC", "18:30 UTC", "0.084 s", "0.42 s",
                      "2 pentagons lack", build.scientific("8e-2"), "16:48", "19:00 UTC"):
            self.assertNotIn(stale, page)

    def test_no_light_and_library_schedule(self):
        page = build.render(self.data, self.perf).split('class="stored">')[1]
        for phrase in ("196 leading-colour", "prior pole count", build.TERMS["eps4"],
                       build.words("{6e-13}"), "Few graphs", "No finite sum",
                       "18 open leading-colour quark graphs", "21:30 UTC", "59 of 63", "20:30 UTC",
                       "23:15 UTC", "Direct integration without reduction", "500 GeV and 1 TeV",
                       build.scientific("2e-9"), "An independent check is missing", "including 2 of those 3",
                       build.scientific("3e-3"), "10 s to 11 min CPU", "including both unfinished ones",
                       "750–1,080 CPU s", "omits 4 integrals", "pull request 45", build.RUSTRED,
                       "16,219 graph records", "15:30 UTC", "18:17 UTC", "20:15 UTC, then phase 2",
                       "Symbolica Community update merged at 14:35 UTC", "RustFlow audit by 20:45 UTC"):
            self.assertIn(phrase, page)
        self.assertIn("451</td><td>188", page)
        self.assertIn("196</td><td>18", page)
        self.assertNotIn("remains open", page)
        self.refuses(("no_light", "integrals", "planned"), 61)
        self.refuses(("no_light", "integrals", "trial"), 64)
        self.refuses(("no_light", "next"), "{unknown}")

    def test_log_order(self):
        morning = {"date": self.as_of.date().isoformat(), "period": "Morning"}
        early = {"date": morning["date"], "time": "00:53"}
        self.assertGreater(build.sort_time(morning), build.sort_time(early))
        self.assertLess(build.entry_time(morning), build.entry_time(early))
        log = build.logbook(self.data, self.as_of)
        self.assertIn("RustRed", log.split(">14:35<")[1].split("</li>")[0])
        self.assertIn("loop measure", log.split(">14:46<")[1].split("</li>")[0])
        times = ["18:37", "18:34", "18:17", "18:12", "18:02", "17:08", "16:58", "16:31", "16:17", "14:46", "14:35",
                 "13:51"]
        positions = [log.index(">" + t + "<") for t in times]
        self.assertEqual(positions, sorted(positions))
        self.assertIn("Second quark test not passed. The first round failed, the second is incomplete.", log)
        self.assertIn("First values for 3 of the 18 open leading-colour graphs", log)
        self.assertIn("Two independent programs draw the same new gluon events in every trial.", log)
        self.assertIn("pp_tth phase 1 corrected, second audit started.", log)
        self.assertIn("All 16 pentagons agree", log)
        self.assertIn('datetime="2026-12-20"', log)
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn("Second quark test not passed", latest.split("</li>")[0])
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
        self.assertIn("9 MB", html)
        self.assertIn("3 ms", html)
        self.assertIn("Prepared once.", html)
        self.assertNotIn("4.6 µs", html)
        self.assertNotIn("31 µs", html)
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
