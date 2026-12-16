"""Owner request (16 Dec 2026): the two coverage cards open the page under a compact header.

Static checks of index.html and dashboard.js, plus the DOM-free derivation check top_cards_logic.mjs (needs Node).
Run with ``python3 -B -m unittest dashboard/tests/test_top_cards.py``.
"""

import html.parser
import json
import re
import shutil
import subprocess
import unittest
from pathlib import Path

DASHBOARD = Path(__file__).resolve().parents[1]


class _Sections(html.parser.HTMLParser):
    def __init__(self):
        super().__init__()
        self.depth = 0
        self.results_depth = None
        self.sections = []
        self.ids = []
        self.nav = []
        self.in_nav = False
        self.masthead = ""

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "header" and "masthead" in (attrs.get("class") or ""):
            self.masthead = attrs.get("class")
        if tag == "nav":
            self.in_nav = True
        if self.in_nav and tag == "a":
            self.nav.append(attrs.get("href"))
        if attrs.get("id"):
            self.ids.append(attrs["id"])
        if tag in ("br", "meta", "link", "input", "img"):
            return
        self.depth += 1
        if attrs.get("id") == "results":
            self.results_depth = self.depth
        elif tag == "section" and self.results_depth is not None and self.depth == self.results_depth + 1:
            self.sections.append(attrs.get("id"))

    def handle_endtag(self, tag):
        if tag == "nav":
            self.in_nav = False
        if tag in ("br", "meta", "link", "input", "img"):
            return
        if self.results_depth is not None and self.depth == self.results_depth and tag == "div":
            self.results_depth = None
        self.depth -= 1


class TopCards(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parser = _Sections()
        cls.parser.feed((DASHBOARD / "index.html").read_text())
        cls.script = (DASHBOARD / "dashboard.js").read_text()

    def test_coverage_is_first_section(self):
        sections = self.parser.sections
        self.assertEqual(sections[0], "coverage", sections)
        for later in ("programme-progress", "livered", "remaining", "closing-path", "archive"):
            self.assertIn(later, sections)
            self.assertLess(sections.index("coverage"), sections.index(later))

    def test_cards_before_summary_and_detail_inside_coverage(self):
        ids = self.parser.ids
        # Layout pass of 16 Dec 2026: the workflow strip sits below both matrices and the tracker legend.
        order = ["coverage-controls", "matrices", "tracker-legend", "workflow-strip", "coefficient-detail", "remaining-pointer", "summary-cards"]
        positions = [ids.index(name) for name in order]
        self.assertEqual(positions, sorted(positions))
        self.assertLess(ids.index("summary-cards"), ids.index("programme-progress"))

    def test_compact_header_and_navigation(self):
        self.assertIn("masthead-compact", self.parser.masthead)
        self.assertEqual(self.parser.nav[0], "#coverage")
        for target in self.parser.nav:
            self.assertIn(target.lstrip("#"), self.parser.ids + ["top"])

    def test_no_live_framing_for_a_static_snapshot(self):
        page = (DASHBOARD / "index.html").read_text()
        self.assertNotIn("Live Progress", page)
        self.assertNotIn("Live Programme Pulse", page)
        self.assertNotIn("Live four-pillar", self.script)

    def test_archived_view_is_default_and_ledger_kept(self):
        self.assertRegex(self.script, r'let coverageView = "archived";')
        self.assertIn('ledger: {label: "Two-event ledger"', self.script)
        # The catalogue status is never rewritten: the ledger value is the record's own status.
        self.assertIn("const ledger = statusNames[record.status] ? record.status : \"unknown\";", self.script)
        self.assertNotRegex(self.script, r"record\.status\s*=[^=]")

    def test_catalogue_statuses_untouched(self):
        data = json.loads((DASHBOARD / "data.json").read_text())
        status = {row["id"]: row["status"] for row in data["milestones"]}
        for channel in ("gg", "qqbar"):
            self.assertEqual(status[f"{channel}-two_loop_born-1"], "partial")
            self.assertEqual(status[f"{channel}-double_virtual-1"], "open")
            self.assertEqual(status[f"{channel}-double_virtual-0"], "open")
            self.assertEqual(status[f"{channel}-two_loop_born-0"], "partial")
        cells = {cell["cell"]: cell for cell in data["remaining"]["cells"]}
        self.assertEqual((cells["gg-two_loop_born-0"]["tally"]["complete"], cells["gg-two_loop_born-0"]["total"]["count"],
                          cells["gg-two_loop_born-0"]["tally"]["partial"]), (1954, 3313, 1))
        self.assertEqual((cells["qqbar-two_loop_born-0"]["tally"]["complete"], cells["qqbar-two_loop_born-0"]["total"]["count"]), (451, 639))

    def test_no_point_beyond_the_archived_event_marked_complete(self):
        self.assertNotRegex(self.script, r"683\.28")
        self.assertIn("the 1 TeV event and fresh phase-space points stay open; each needs its own evaluation there", self.script)
        self.assertNotIn("arbitrary-point", self.script)

    @unittest.skipUnless(shutil.which("node"), "Node is not installed")
    def test_derivations_and_timings(self):
        result = subprocess.run(["node", str(DASHBOARD / "tests" / "top_cards_logic.mjs"), str(DASHBOARD)],
                                capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 0, result.stdout[-4000:] + result.stderr[-4000:])
        report = json.loads(result.stdout)
        self.assertEqual(report["failures"], [])
        self.assertEqual(report["cells"]["gg-double_virtual-1"]["event"], "complete")
        self.assertTrue(report["cells"]["gg-double_virtual-1"]["qualified"])
        self.assertTrue(re.fullmatch(r"e2e-gg", report["timing"]["gg"][-1]["id"]))

    @unittest.skipUnless(shutil.which("node"), "Node is not installed")
    def test_clarity_derivations(self):
        """Owner clarity pass (16 Dec 2026): B2, B4, B5, B6 and timing scope, derived from data.json (clarity_logic.mjs)."""
        result = subprocess.run(["node", str(DASHBOARD / "tests" / "clarity_logic.mjs"), str(DASHBOARD)],
                                capture_output=True, text=True, timeout=300)
        self.assertEqual(result.returncode, 0, result.stdout[-4000:] + result.stderr[-4000:])
        report = json.loads(result.stdout)
        self.assertEqual(report["failures"], [])
        self.assertEqual(report["census"]["open"], 1547)
        self.assertNotIn("D0937", report["kpiNote"])
        self.assertEqual(report["stages"]["contradicting"], 0)
        self.assertEqual(report["stages"]["upgraded"], 0)
        self.assertEqual(report["classes"]["planar-two-loop-boxes"]["lead"], "232 of 558 complete · 326 open (326 not started)")

    def test_science_revision_label_and_no_stale_literals(self):
        self.assertNotIn("Public HEAD", self.script)
        self.assertIn('"Science revision · "', self.script)
        self.assertNotIn("Only D0937 = D0939 open", self.script)
        # Catalogue prose is shown verbatim (as dated history), never rewritten in place.
        self.assertNotRegex(self.script, r"family\.remains\s*=[^=]")
        self.assertNotRegex(self.script, r"\.replaceAll\(")


if __name__ == "__main__":
    unittest.main()
