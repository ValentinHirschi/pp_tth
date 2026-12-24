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
            elif url not in (build.REPO, build.REPO + "#full-virtual-at-any-event", build.ARCHIVE, build.RUSTRED, "data:,"):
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
        for phrase in ('"qqbar" (quark first)', '"gg", momenta', "mt**2", "n_light=5", "last_epsilon_power=0"):
            self.assertIn(phrase, snippet)
        for phrase in ("last_epsilon_power=1", "five four-vectors in GeV", "1/(16π²)", "unit vertex couplings",
                       "no initial-state average", "One refused event stops the whole batch",
                       "#full-virtual-at-any-event"):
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
        self.assertIn("A single call is in work. Audit and release follow.", html)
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
        self.assertIn(build.words("Timing events for quark {n1} · 40 normal · 10 fine"), page)
        self.assertNotIn("Quark test events", page)
        self.assertIn("Separate stability run without a reference", page)

    def test_digits_on_request_is_planned(self):
        page = build.render(self.data, self.perf)
        works, research = page.split('<section id="underway">')
        self.assertNotIn("Digits on request", works)
        self.assertIn("Double precision in and out (15–16 digits)", works)
        self.assertIn("Double precision. No general error guarantee", works)
        self.assertEqual(research.count("Digits on request"), 1)
        plan = research.split('class="digits">')[1].split("</article>")[0]
        public, more = plan.split("<details")
        self.assertEqual(public.count("<p>"), 5)
        for phrase in ("Planned", "at least 16", "state its error or refuse", "Code review and stated errors at normal events, not tested",
                       "Digit count and decimal input and output in work", "24 Dec 09:30 UTC", "6 light triangles",
                       "24 Dec 08:30 UTC", build.scientific("2.7e-14"), "18 light boxes and 6 triangles",
                       build.scientific("2e-12"), "after test freeze", "No new events at any precision",
                       "10–20 digits, some 47 or 85"):
            self.assertIn(phrase, public)
        for phrase in ("second reader", "We plan one common event in exact fractions", build.scientific("3e-16"),
                       "70 digits internally", "Double precision", "Audit next", "finest settings", "finite part",
                       "407 gluon graphs", "hardest", "near the beam and at thresholds is unknown", "24 Dec 07:30 UTC"):
            self.assertIn(phrase, more)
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
        warning = '<strong class="verdict">Not yet tested at new events</strong>'
        self.assertLess(public.index(warning), public.index("fast program failed rehearsal"))
        self.assertLess(public.index("fast program failed rehearsal"), public.index('max="407" value="407"'))
        self.assertEqual(public.count("rehearsal"), 1)
        self.assertIn("agree (known)", build.history(self.data))
        self.refuses(("work", "gg", "rehearsal"), "")
        self.refuses(("work", "gg", "verdict"), "")
        for phrase in ("known energies cannot establish a new sum", "Sums agree at all 4",
                       "Shared graph, tree and one-loop inputs", "sums and subtractions", "planted transverse finite error",
                       "01:15 UTC", "67 of 68 public events", "one still running", "4 refusals", "only 2",
                       "Limits relaxed before any draw", "final programs for all 18 boxes", "24 Dec 04:00 UTC", "24 Dec 08:00 UTC",
                       "No result unless", "14:00", "25 Dec 12:00 UTC", "Earliest result 25 Dec"):
            self.assertIn(phrase, public)
        for phrase in ("1.7–2.4 TeV", "two near the top–Higgs threshold", "graphs and error", "No wrong pole",
                       "16 of 49 planted faults", "170–250", "370–890", "11 attempts", "1 of 4 events",
                       "fourth refusal", "The new limits allow it", "72 light triangles", "exact sign checks",
                       "cannot detect a wrong side", "repair awaits audit", "0 of 90", "0 of 60", "228 bubbles",
                       "sealed before comparison", "Shared constants", "MadLoop",
                       "407 graphs at 600 GeV", "34 min on 12 cores", "Poles cancelled within errors",
                       "No comparison with the first program", "Gamma functions",
                       "10 of 11 programs of the second calculation", "1,372 of 1,372 synthetic tests",
                       "Version 6", "3 stricter rules", "One author", "Independent audit under way",
                       "No real event judged yet", "7 new events", "52"):
            self.assertIn(phrase, detail)
        for value in ("1.2e-8", "5.8e-8", "7e-15", "1.2e-14", "1e-11", "1e-9", "5e-5", "4.7e-8", "1e-6", "1e-4", "1e-3"):
            self.assertIn(build.scientific(value), detail)
        self.refuses(("work", "gg", "estimates", 0, "error"), "unknown")
        self.refuses(("history", "agreement", "2026-12-24"), 311)

    def test_independent_gluon_values_by_energy(self):
        g = self.data["work"]["gg"]
        card = build.work_card("gg", g)
        self.assertIn('max="407" value="407"', card)
        self.assertIn("Independent values at 4 known energies", card)
        self.assertEqual([(e["gev"], e["compared"], e["missing"]) for e in g["estimates"]],
                         [(v, 407, {}) for v in (500, 520, 600, 1000)])
        table = build.energy_checks(g)
        self.assertIn("Estimates relative to the squared tree", table)
        self.assertIn(build.words("Above the {1e-8} target at 500 and 520 GeV"), table)
        self.assertIn("".join(f'<th scope="col">{n}</th>' for n in ("500", "520", "600", "1,000")), table)
        self.assertIn("".join(f"<td>{build.scientific(n)}</td>"
                              for n in ("3.0e-8", "1.2e-8", "4.3e-9", "3.2e-9")), table)
        field = ("work", "gg", "estimates", 0)
        self.refuses(field + ("gev",), 520, 0, -1)
        self.refuses(field + ("compared",), 385, 408, True)
        self.refuses(field + ("missing",), {"boxes": 1}, {"boxes": -1}, {"boxes": False})
        g["estimates"][1].update(compared=401, missing={"boxes": 6})
        partial = build.render(self.data, self.perf)
        self.assertNotIn("Independent values at 4 known energies", partial)
        self.assertIn("Graphs compared / 407", partial)
        self.assertIn("<td>401</td>", partial)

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
        for phrase in ("highest", "8 one-loop", "single effect", build.scientific("7e-13"),
                       "4.7 to 16 times", "limit was 3", "double pole", build.scientific("5e-13"),
                       build.scientific("1e-18"), "likely lost digits", "No repaired run", "integer format",
                       "Round 2 opened 3 of 9 events", "new independent program", "Judged groups agreed at 2",
                       "blocked the third (3 of 9 in all)", "every digit we print", "full set of 9 closed", "used larger errors", "The failure stands",
                       "calculated value", "Only 1 of 9", "120 stayed closed", "subtraction formulas",
                       "No third test now", 'max="85" value="37"'):
            self.assertIn(phrase, visible)
        for phrase in ("3 of 9 judged", "6 lacked precise references", "omits 48 graphs and the 2 zeros",
                       "before reading new values", "41 one-loop rows", "On rerun", "8 disputed rows", build.words("μ = {mt}"),
                       "all 9 events covered 477 values", "5 of 8 groups", "173 cases", "unexplained",
                       "new program’s author", "18 of 477 cases", "9.4 times", "6 unopened events",
                       "20 of 46 two-loop blocks", "all 12 one-loop blocks", "inconclusive", "10 of 276",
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
        self.assertIn("24 Dec 2026 · 01:16 UTC", page)
        self.assertNotRegex(current.replace("At 01:15 UTC", ""), r"\b0[0-3]:[0-5]\d\b")
        for obsolete in ("9-digit target", "too few nodes", "missing integrals", "no precise second value"):
            self.assertNotIn(obsolete, page)
        self.assertIn("through ε¹", page.split('id="call"')[1])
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
        for phrase in ("18 open leading-colour graphs, 13", "No finite sum", "D271 and D280 by 06:15",
                       "D279 by 09:00", "D464 and D465", "5 remaining leading-colour graphs",
                       "D293, D559, D385, D169, D328, D296, D303, D497, D516", "D558, D168, D171, D272",
                       "No second finite value</strong> D272, D293, D296, D497, D516, D558",
                       "13 calculated leading-colour graphs, 6 lack a second finite value", "D303 at 500 GeV", build.scientific("2.7e-7"), "report due 24 Dec 09:00 UTC",
                       "For D272", "highest pole", build.scientific("2e-7"), "D328", "highest power", build.scientific("2e-9"), build.scientific("2.3e-5")):
            self.assertIn(phrase, section)
        self.refuses(("no_light", "top", "done"), 95, 0)
        self.refuses(("no_light", "top"), dict(total=640, done=94, open=546))
        self.refuses(("no_light", "next"), "{unknown}")

    def test_leading_colour_inventory(self):
        field = ("no_light", "leading_work")
        self.refuses(field + ("direct",), [558, 168, 171], [558, 168, 171, 293], [False, 168, 171, 272])
        self.refuses(field + ("in_work",), [271, 279, 464])
        self.refuses(field + ("no_second",), [558, 558], [271], [464], [0], [True], "558")

    def test_second_value_changes_only_provisional_counts(self):
        d = self.data["no_light"]
        d["leading_work"]["no_second"].remove(272)
        section = build.stored(d, self.data["tools"])
        self.assertIn("13 calculated leading-colour graphs, 5 lack a second finite value", section)
        self.assertIn("<td>196</td><td>18</td><td>214</td>", section)

    def test_one_top_loop(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("12 top bubbles have two values", "50 top triangles or boxes", "05:30 and 06:00",
                       "500, 600 and 1,000 GeV", build.scientific("4.8e-10"), "largest coefficient",
                       "same Feynman rules, graph list", "integrating over a gluon mass", "5 triangles at 500 GeV",
                       "fewer than 5 independent results", "fixed fraction", "All 62 still count as open"):
            self.assertIn(phrase, section)

    def test_library_schedule(self):
        section = build.stored(self.data["no_light"], self.data["tools"])
        for phrase in ("pull request 45", build.RUSTRED, "public Symbolica Community audited and merged",
                       "pull request 42", "147 tests", "Old build still usable", "24 Dec 07:30 UTC",
                       "Unreleased pp_tth move", "RustRed and GammaLoop", "11 graph lists match one to one",
                       "exact numerators", "Two checks missed their limit", "Remaining proofs due 24 Dec 07:30 UTC, then audit"):
            self.assertIn(phrase, section)

    def test_log_order(self):
        morning = {"date": self.as_of.date().isoformat(), "period": "Morning"}
        early = {"date": morning["date"], "time": "00:53"}
        self.assertGreater(build.sort_time(morning), build.sort_time(early))
        self.assertLess(build.entry_time(morning), build.entry_time(early))
        log = build.logbook(self.data, self.as_of)
        times = ["01:06", "00:50", "00:48", "00:36", "00:31", "00:14", "00:11", "00:07", "23:54", "23:50", "23:05", "22:56",
                 "22:40", "21:48", "21:20", "21:08", "20:17", "19:34", "18:35", "18:02"]
        positions = [log.index(">" + t + "<") for t in times]
        self.assertEqual(positions, sorted(positions))
        self.assertEqual(log.count(">23:54<"), 2)
        for phrase in ("Library move", "two checks missed their limit", "Second quark test did not pass", "One loop released for new events", "Third fast gluon",
                       "10 of 18", "12 of 18", "13 of 18", "all final box programs", "at least 16 digits", "All 407 gluon graphs",
                       "relaxed before any draw", "12 top bubbles", "in one command", "RustFlow moved"):
            self.assertIn(phrase, log)
        self.assertIn('datetime="2026-12-20"', log)
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn("Second quark test did not pass", latest.split("</li>")[0])
        self.assertIn("One loop released", latest.split("</li>")[1])
        self.assertIn("13 of 18 open leading-colour graphs computed at 500 GeV", latest.split("</li>")[2])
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
