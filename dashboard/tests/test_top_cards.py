"""Cross-check the current projection, source links and page entry points."""
from copy import deepcopy
from hashlib import sha256
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import unittest
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import current  # noqa: E402


class Page(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.anchors, self.labels, self.resources = [], [], [], []
        self.views = {"data-event": [], "data-route": []}

    def handle_starttag(self, tag, attributes):
        attrs = dict(attributes)
        if "id" in attrs:
            self.ids.append(attrs["id"])
        if tag == "a":
            self.anchors.append(attrs["href"])
        for key in ("aria-controls", "aria-labelledby", "aria-describedby"):
            self.labels.extend(attrs.get(key, "").split())
        if tag == "script":
            self.resources.append(attrs["src"])
        if tag == "link" and attrs["rel"] in {"preload", "stylesheet"}:
            self.resources.append(attrs["href"])
        for key, values in self.views.items():
            if key in attrs:
                values.append(attrs[key])


class CurrentProjection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()
        cls.script = (ROOT / "dashboard.js").read_text()
        cls.page = Page()
        cls.page.feed(cls.html)
        cls.data = json.loads((ROOT / "data.json").read_bytes())
        cls.evidence = json.loads((ROOT / "evidence/current.json").read_bytes())
        cls.setup = json.loads((ROOT / "evidence/setup.json").read_bytes())

    def test_generated_bytes_and_public_schema(self):
        self.assertEqual(current.encode(current.project()), (ROOT / "data.json").read_bytes())
        self.assertEqual(set(self.data), set("schema coefficients snapshot refusal point_costs joint components lower sources "
                                             "methods programme census families integrals priority drawingsSha256".split()))
        self.assertEqual(self.data["schema"], 4)
        self.assertEqual(self.data["snapshot"], {
            "revision": "70e5c43cb5b2d108ef881b18839710bfb5376c7e",
            "latest_science": "e2930e396b1d469234ac588443145b99c392e3b4",
            "timestamp": "2026-12-18T04:37:07Z", "date": "2026-12-18"})

    def test_anchors_resources_and_sections(self):
        ids = self.page.ids
        self.assertEqual(len(ids), len(set(ids)))
        for anchor in self.page.anchors:
            self.assertTrue(anchor.startswith("#") and anchor[1:] in ids)
        for target in self.page.labels:
            self.assertIn(target, ids)
        for resource in self.page.resources:
            self.assertRegex(resource, r"^/[\w./-]+$")
            self.assertTrue((ROOT / resource[1:]).is_file())
        sections = "held fixed-count results setup cost graphs atlas sources".split()
        self.assertEqual(sorted(sections, key=ids.index), sections)
        self.assertEqual(self.page.views["data-event"], ["fresh", "reference", "published"])
        self.assertEqual(self.page.views["data-route"], ["qqbar", "gg", "other", "square"])
        self.assertEqual(set(re.findall(r'request\("([^"]+)"\)', self.script)), {"/data.json", "/drawings.json"})

    def test_no_history_or_local_information(self):
        # The harness disclosure is public. Keep any other private provenance out.
        data = deepcopy(self.data)
        self.assertEqual(data["point_costs"].pop("harness"), "private")
        text = (self.html.replace("private harness", "") + self.script.replace('harness: "private"', "")
                + json.dumps(data, ensure_ascii=False))
        self.assertNotRegex(text, r"(?i)\b(archive|timeline|news|history|timing_history|milestones|grant|"
                                  r"tasks?|tokens?|private|legacy|CHF)\b|/(?:home|shared|tmp)/|"
                                  r"https?://[^/\s]+@|[?&]\w*(?:key|secret|token)=")
        self.assertNotRegex(text, r"\d+(?:\.\d+)?\s*%")
        self.assertNotIn("innerHTML", self.script)
        self.assertNotRegex(self.script, r"\b(?:sessionStorage|indexedDB|cookie)\b")
        self.assertEqual(re.findall(r"\blocalStorage\b[^;\n]*", self.script), [
            "localStorage.getItem(themeKey)", "localStorage.setItem(themeKey, preference)"])

    def test_public_sources_at_exact_snapshot(self):
        sources = current.SOURCES | current.MEASURED_SOURCES
        self.assertEqual(set(self.data["sources"]), set(sources))
        self.assertEqual(len(sources), 12)
        self.assertEqual(sources["Gluon error erratum"], "light_squared_double_virtual/HARD_ERROR_ERRATUM.md")
        self.assertEqual(set(current.MEASURED_SOURCES), {"500 GeV event", "1 TeV event", "Public calculation"})
        for title, url in self.data["sources"].items():
            parts = urlsplit(url)
            self.assertEqual((parts.scheme, parts.netloc, parts.query, parts.fragment), ("https", "github.com", "", ""))
            path = sources[title]
            rev = current.MEASURED if title in current.MEASURED_SOURCES else current.BASE
            self.assertEqual(url, f"{current.audit.REPOSITORY}/blob/{rev}/{path}")
            raw = current.audit.git("cat-file", "blob", f"{rev}:{path}")
            self.assertEqual(sha256(raw).hexdigest(), (self.evidence["basis"] | self.setup["basis"])[path])

    def test_reject_indirect_inputs_and_changed_hashes(self):
        for path in ("../dashboard/catalogue.json", "/catalogue.json", "./catalogue.json", "evidence/current.json"):
            with self.assertRaises(ValueError):
                current.pinned(ROOT, path, "0" * 64)

    def test_reference_event_does_not_close_the_sum(self):
        rows = self.data["coefficients"]
        self.assertEqual([r["fresh"][2] for r in rows], ["refused", "open", "ready", "ready", "open", "open"])
        self.assertEqual([r["reference"][2] for r in rows],
                         ["qualified", "qualified", "complete", "complete", "open", "open"])
        self.assertEqual([r["published"][2] for r in rows],
                         ["open", "open", "complete", "complete", "open", "open"])
        self.assertTrue(all(r["reference"][1] == r["published"][1] == "complete" for r in rows))
        self.assertTrue(all("one_core_point" not in r for r in rows))

    def test_fresh_process_medians(self):
        costs = self.data["point_costs"]
        self.assertEqual(costs, self.evidence["point_costs"])
        self.assertEqual(costs["revision"], "90353ff34376667fb352df4ebaadd2c52432a732")
        self.assertNotEqual(costs["revision"], self.data["snapshot"]["revision"])
        self.assertEqual(costs["reviewed_utc"], "2026-12-18")
        self.assertEqual((costs["power"], costs["observable"], costs["launches_per_cell"]), (2, "double_virtual", 11))
        self.assertIsNone(costs["peak_rss_bytes"])
        events = costs["events"]
        self.assertEqual([e["energy_GeV"] for e in events], [500, 1000])
        self.assertEqual([(e[ch]["wall_ns"], e[ch]["worker_cpu_us"]) for e in events
                          for ch in ("qqbar", "gg", "both")],
                         [(5558104, 5145), (6104345, 5680), (7475162, 7056),
                          (5661564, 5174), (6064325, 5641), (7802733, 7351)])
        for event in events:
            for metric in ("wall_ns", "worker_cpu_us"):
                self.assertNotEqual(event["both"][metric], event["gg"][metric] + event["qqbar"][metric])

    def test_reject_wrong_scope_and_invalid_medians(self):
        for mutate in (lambda d: d.update(revision=current.BASE), lambda d: d.update(peak_rss_bytes=1),
                       lambda d: d.update(pinned_logical_cpus=True), lambda d: d.update(power=1),
                       lambda d: d.update(launches_per_cell=10), lambda d: d.update(statistic="mean"),
                       lambda d: d.update(harness="public"), lambda d: d.update(cpu="supervisor"),
                       lambda d: d.update(independent_ir_check="included"), lambda d: d["events"].reverse(),
                       lambda d: d["events"].pop(), lambda d: d["events"][0].pop("gg"),
                       lambda d: d["events"][0]["both"].update(wall_ns=False),
                       lambda d: d["events"][0]["gg"].update(worker_cpu_us=-1),
                       lambda d: d["events"][1]["qqbar"].update(wall_ns=1.5),
                       lambda d: d["events"][1]["both"].update(peak_rss_bytes=4096)):
            wrong = deepcopy(self.evidence["point_costs"])
            mutate(wrong)
            with self.assertRaises(ValueError):
                current.point_measurements(wrong, {})

    def test_reject_mismatched_public_event(self):
        raw = {p: (ROOT.parent / p).read_bytes() for p in self.evidence["basis"]}
        raw[current.MEASURED_SOURCES["500 GeV event"]] = raw[current.MEASURED_SOURCES["1 TeV event"]]
        with self.assertRaisesRegex(ValueError, "Measurement input changed"):
            current.point_measurements(self.data["point_costs"], raw)

    def test_setup_is_partitioned_and_covers_both_terms(self):
        rows = self.data["programme"]
        methods = {r["id"]: r for r in self.data["methods"]}
        self.assertEqual(len(rows), 12)
        self.assertEqual({(r["channel"], r["power"], r["term"]) for r in rows},
                         {(ch, p, t) for ch in ("qqbar", "gg") for p in range(3) for t in ("born", "square")})
        for ch, expected in [("qqbar", [44, 14, 11, 8, 6, 4]), ("gg", [38, 80, 16, 12, 142, 155])]:
            row = next(r for r in rows if (r["channel"], r["power"], r["term"]) == (ch, 1, "born"))
            self.assertEqual([methods[k]["count"] for k in row["rows"]], expected)
        for key in ("quark_triangles", "quark_pentagons"):
            self.assertEqual(methods[key]["steps"][3][0], "missing")
        self.assertIn("47 T1 masters", methods["quark_triangles"]["steps"][1][1])
        self.assertIn("four lower equations only", methods["quark_pentagons"]["steps"][1][1])
        for text in (methods["two_light"]["steps"][3][1], self.script):
            self.assertIn("signed sum", text)
            self.assertIn("no general enclosure guarantee", text)
            self.assertIn("Central values are unchanged", text)

    def test_no_unsupported_eligibility_or_incomplete_programme(self):
        for mutate in (lambda d: d["programme"].pop(),
                       lambda d: d["programme"][0].update(evidence="event_method"),
                       lambda d: d["methods"]["quark_triangles"]["steps"].pop(),
                       lambda d: d["methods"]["quark_pentagons"]["steps"][2].__setitem__(0, "invented")):
            wrong = deepcopy(self.setup)
            mutate(wrong)
            with self.assertRaises(ValueError):
                current.methods_for_graphs(wrong)

    def test_asset_identity(self):
        raw = (ROOT / "drawings.json").read_bytes()
        self.assertEqual(sha256(raw).hexdigest(), self.data["drawingsSha256"])
        self.assertEqual(len(self.data["priority"]), 2)
        assets = json.loads(raw)["drawings"]
        self.assertEqual(len(assets), 214)
        for pos, svg in self.data["priority"].items():
            self.assertEqual(assets[sorted(assets)[int(pos)]], svg)

    @unittest.skipUnless(shutil.which("node"), "Node is required for the browser logic checks")
    def test_client_logic(self):
        for name in ("top_cards_logic", "clarity_logic", "gallery_logic", "render_check"):
            with self.subTest(name=name):
                result = subprocess.run(["node", str(ROOT / "tests" / (name + ".mjs"))],
                                        cwd=ROOT, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
