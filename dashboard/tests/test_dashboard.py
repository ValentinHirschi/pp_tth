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
            for text in ("without stored integrals", "unaudited and unreleased", "18:30 UTC",
                         "0.084 s", "0.42 s", build.words("{1.1e-12}"), build.words("{1.7e-10}")):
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

    def test_gluon_limits_and_correction(self):
        page = build.render(self.data, self.perf)
        public, detail = page.split('id="gg">')[1].split("</article>")[0].split("<details")
        self.assertEqual(public.count('value="407"'), 2)
        for phrase in ("Second calculation agrees", "At least one energy per graph",
                       "share graph values, tree and one-loop inputs", "only sums and subtractions",
                       "transverse finite part", "2 pentagons lack a second value", "22 graphs",
                       "6 light triangles", "For one pair the second value has an error",
                       "this evening", "Seal both results before comparison at new events",
                       "Computing independent values", "Products and top loops by 16:45 UTC",
                       "Third calculations of 22 graphs and faster box code"):
            self.assertIn(phrase, public)
        for value in ("1e-9", "3e-6", "1e-5", "1.2e-3", "5e-6", "6e-3", "8e-2", "1e-7", "4e-6",
                      "1.7e-4", "5.6e-4", "1e-8", "3.0e-8", "1.2e-8", "4.3e-9", "3.2e-9"):
            self.assertIn(build.words("{" + value + "}"), public)
        for text in ("In the check of the second program, 25 of 27 planted faults were found.",
                     "“quick”", "57 of 57", "44–53 CPU s", "420–1,500 CPU s",
                     "144 box and 48 pentagon", "9 events", "swapping the gluons",
                     "16 pentagons and 6 boxes", "late pentagon runs", "neither program",
                     "no difference in the shared constants", "still lack an outside test",
                     "light-quark one-loop term at order ε²", "published formula"):
            self.assertIn(text, detail)
        self.assertNotIn("16:20 UTC", page)
        for text in ("26 await", "block the finite part", "10–20 CPU minutes", "within errors", build.scientific("2e-2")):
            self.assertNotIn(text, public + detail)
        self.refuses(("work", "gg", "precision", 0, 1), "1e-1", "typo")
        self.refuses(("work", "gg", "estimates", 0, "error"), "unknown")
        self.refuses(("history", "agreement", "2026-12-23"), 311)

    def test_independent_gluon_values_by_energy(self):
        page = build.render(self.data, self.perf)
        visible, folded = page.split('id="gg">')[1].split("</article>")[0].split("<details")
        table = visible.split('class="groups energies">')[1].split("</table>")[0]
        self.assertEqual(table.count('<th scope="row">'), 2)
        self.assertIn("Independent complex values compared and stated finite errors</caption>", table)
        self.assertIn('scope="row">Stated finite error</th>', table)
        self.assertIn("Stated finite error relative to the squared tree amplitude", visible)
        self.assertIn("Compared / 407", table)
        energies = ("500", "520", "600", "1,000")
        self.assertIn("".join(f'<th scope="col">{n}</th>' for n in energies), table)
        self.assertIn("".join(f"<td>{n}</td>" for n in (342, 278, 311, 396)), table)
        self.assertIn("".join(f"<td>{build.scientific(n)}</td>"
                              for n in ("3.0e-8", "1.2e-8", "4.3e-9", "3.2e-9")), table)
        for energy, missing in zip(energies, ("31 products, 16 pentagons, 18 light boxes",
                                              "33 products, 78 light triangles, 18 light boxes",
                                              "78 light triangles, 18 light boxes", "9 products, 2 pentagons")):
            self.assertIn(f"<dt>{energy} GeV</dt><dd>{missing}</dd>", folded)
        field = ("work", "gg", "estimates", 0)
        self.refuses(field + ("gev",), 520, 0, -1)
        self.refuses(field + ("compared",), 341, 408, True)
        self.refuses(field + ("missing", "products"), 32, -1, False)

    def test_release_scope_and_published_comparison(self):
        page = build.render(self.data, self.perf)
        self.assertIn(build.words("No complete finite {n1} or {n0} term is released."),
                      page.split("</header>")[0])
        visible, folded = page.split('id="qqbar">')[1].split("</article>")[0].split("<details")
        self.assertIn("One of 15 published values differs by 3.6 summed errors for an unknown reason.", visible)
        self.assertNotIn("3.6 summed errors", folded)
        for phrase in ("arXiv:2402.03301", "different Higgs mass", "0.3%", "14 lie within 3 summed errors"):
            self.assertIn(phrase, folded)

    def test_quark_notice_and_independent_counts(self):
        page = build.render(self.data, self.perf)
        notice = ("A first part of the second test has been opened. Its result will be published "
                  "together with the rest, whatever it is.")
        self.assertEqual(page.count(notice), 1)
        self.assertIn(notice, page.split('id="qqbar">')[1].split("<details")[0])
        self.assertNotRegex(page.replace(notice, "").lower(), r"second (quark )?test|stability points")
        self.refuses(("work", "qqbar", "notice"), notice + " Extra.")
        self.refuses(("work", "qqbar", "second"), {})
        self.refuses(("log", 0, "text"), "Second quark test")
        self.assertIn('max="85" value="37"', page)
        self.assertIn("other 48 graphs", page)
        self.refuses(("work", "qqbar", "independent", "by_group", 1), 10, 12)
        self.refuses(("history", "independent", "2026-12-23"), 25)

    def test_no_light_and_library_schedule(self):
        page = build.render(self.data, self.perf).split('class="stored">')[1]
        for phrase in ("196 leading-colour", "prior pole count", build.TERMS["eps4"],
                       build.words("{6e-13}"), "Only a few graphs", "No finite sum",
                       "5 of the 18", "59 of the 63", "20:30 UTC", "750–1,080 CPU s",
                       "omits 4 integrals", "pull request 45", build.RUSTRED, "19:00 UTC",
                       "Symbolica Community update merged at 14:35 UTC", "RustFlow’s update is due at 18:00"):
            self.assertIn(phrase, page)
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
        times = ["14:46", "14:35", "14:22", "14:19", "14:05", "14:02", "13:59", "13:51", "13:18", "13:04", "12:52", "08:33"]
        positions = [log.index(">" + t + "<") for t in times]
        self.assertEqual(positions, sorted(positions))
        self.assertIn("13:43 to 14:05", log)
        self.assertIn("rejects the stored quark integrals", log)
        self.assertIn("None failed.", log)
        latest = build.latest(self.data, self.as_of)
        self.assertEqual(latest.count("<li>"), 3)
        self.assertIn("same graph values", latest.split("</li>")[0])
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
