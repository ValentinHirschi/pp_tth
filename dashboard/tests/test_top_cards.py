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
        self.assertEqual(set(self.data), set("schema coefficients snapshot refusal joint components lower sources "
                                             "methods programme census families integrals priority drawingsSha256".split()))
        self.assertEqual(self.data["schema"], 3)
        self.assertEqual(self.data["snapshot"], {
            "revision": "90353ff34376667fb352df4ebaadd2c52432a732",
            "latest_science": "e2930e396b1d469234ac588443145b99c392e3b4",
            "timestamp": "2026-12-17T23:44:28Z", "date": "2026-12-17"})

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
        text = self.html + self.script + json.dumps(self.data, ensure_ascii=False)
        self.assertNotRegex(text, r"(?i)\b(archive|timeline|news|history|timing_history|milestones|grant|"
                                  r"tasks?|tokens?|private|legacy|CHF)\b|/(?:home|shared|tmp)/|"
                                  r"https?://[^/\s]+@|[?&]\w*(?:key|secret|token)=")
        self.assertNotRegex(text, r"\d+(?:\.\d+)?\s*%")
        self.assertNotIn("innerHTML", self.script)
        self.assertNotRegex(self.script, r"\b(?:sessionStorage|indexedDB|cookie)\b")
        self.assertEqual(re.findall(r"\blocalStorage\b[^;\n]*", self.script), [
            "localStorage.getItem(themeKey)", "localStorage.setItem(themeKey, preference)"])

    def test_public_sources_at_exact_snapshot(self):
        self.assertEqual(set(self.data["sources"]), set(current.SOURCES))
        self.assertEqual(len(current.SOURCES), 8)
        for title, url in self.data["sources"].items():
            parts = urlsplit(url)
            self.assertEqual((parts.scheme, parts.netloc, parts.query, parts.fragment), ("https", "github.com", "", ""))
            path = current.SOURCES[title]
            self.assertEqual(url, f"{current.audit.REPOSITORY}/blob/{current.BASE}/{path}")
            raw = current.audit.git("cat-file", "blob", f"{current.BASE}:{path}")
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
        self.assertTrue(all(set(r["one_core_point"].values()) == {None} for r in rows))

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
        self.assertIn("after subtraction", methods["two_light"]["steps"][3][1])
        self.assertIn("after subtraction", self.script)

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
