"""Guard the dated engineering progress at changing momenta and its timing scope.

The panel reports implementation status only. It must keep the science counts,
dates and channels apart, and it must never add nested graph counts.
"""
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]
VOID = {"meta", "link", "br", "img", "input", "hr", "source", "wbr"}


class Sections(HTMLParser):
    """Collect the visible text of selected elements by id."""

    def __init__(self, wanted):
        super().__init__()
        self.wanted, self.text, self.stack, self.order = set(wanted), {}, [], []

    def handle_starttag(self, tag, attributes):
        attrs = dict(attributes)
        if attrs.get("id"):
            self.order.append(attrs["id"])
        if tag in VOID:
            return
        self.stack.append(attrs.get("id") if attrs.get("id") in self.wanted else None)
        if self.stack[-1]:
            self.text.setdefault(self.stack[-1], [])

    def handle_endtag(self, tag):
        if tag not in VOID and self.stack:
            self.stack.pop()

    def handle_data(self, data):
        for key in filter(None, self.stack):
            self.text[key].append(data)

    def joined(self, key):
        return re.sub(r"\s+", " ", "".join(self.text.get(key, []))).strip()


class EngineeringProgress(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()
        cls.page = Sections(["progress", "engineering-timing", "reduction-example", "fresh-title", "fixed-title"])
        cls.page.feed(cls.html)
        cls.progress = cls.page.joined("progress")
        cls.timing = cls.page.joined("engineering-timing")
        cls.example = cls.page.joined("reduction-example")
        cls.data = json.loads((ROOT / "data.json").read_bytes())

    def test_panel_follows_science_cards_in_first_screen_flow(self):
        order = self.page.order
        self.assertTrue(self.progress, "engineering progress panel is missing")
        for before in ("held", "fixed-count", "quick-open"):
            self.assertLess(order.index(before), order.index("progress"))
        self.assertLess(order.index("progress"), order.index("results"))
        self.assertLess(order.index("diagnostics"), order.index("engineering-timing"))
        self.assertLess(order.index("engineering-timing"), order.index("reduction-example"))
        self.assertLess(order.index("reduction-example"), order.index("graphs"))

    def test_dates_are_current_and_separate(self):
        self.assertIn('<time datetime="2026-12-18T23:37Z" id="progress-time">'
                      "Engineering evidence · 18 Dec 2026, 23:37 UTC</time>", self.html)
        self.assertIn("Science snapshot · 18 Dec 2026, 04:37 UTC · unchanged", self.progress)
        self.assertEqual(self.data["snapshot"]["timestamp"], "2026-12-18T04:37:07Z")
        self.assertIn("18 Dec 2026, 23:37 UTC", self.timing)
        # Older engineering dates must not reappear as the current status.
        self.assertNotRegex(self.progress + self.timing, r"\b(?:1[0-7]|0?\d) Dec 2026\b")

    def test_nested_counts_are_never_added(self):
        steps = re.findall(r"<li class=\"step-(\w+)\"><strong>(\d+) <span>([^<]+)</span>", self.html)
        self.assertEqual(steps, [("event", "44", "of the 77"), ("source", "77", "/ 87"), ("gap", "10", "/ 87")])
        self.assertIn("These 77 include the 44.", self.progress)
        self.assertIn("Two groups of 36 and 8 graphs", self.progress)
        self.assertIn("Six triangle and four pentabubble graphs", self.progress)
        for total in ("121", "131", "141", "54 /", "44 / 87", "44 + 77", "77 + 44"):
            self.assertNotIn(total, self.progress)
        self.assertNotRegex(self.progress + self.timing + self.example, r"\d\s*%|percent|complete(?:d|ness)? share")
        # The nested bar must keep the 44 inside the 77 and the 10 outside.
        self.assertIn('<span class="nest-source"><span class="nest-event"></span></span><span class="nest-gap"></span>', self.html)

    def test_named_scopes_keep_fixed_event_and_channels_apart(self):
        for phrase in ("530 / 530", "one fixed 500 GeV event", "87 quark and 443 gluon graphs",
                       "Graph totals stay at 2,935 / 4,482", "one known public event", "synthetic test cases only",
                       "Their numbers are unchecked", "14 top-line and top-side graphs", "already have a source",
                       "Lower orders on the same event", "Final checks", "General gg coverage of 443 graphs",
                       "Unverified", "Next decisive test", "independent review", "no new accepted graphs",
                       "no fully renormalized event", "tracked separately"):
            self.assertIn(phrase.lower(), self.progress.lower())
        self.assertEqual(self.progress.count("Pending"), 2)
        self.assertNotRegex(self.progress, r"(?i)\b(validated|accepted 77|real 77|speed-?up|faster|estimated|by (?:jan|feb|q[1-4]))\b")

    def test_timing_scope_is_one_first_pair_without_comparison(self):
        for value in ("1.947 s", "user 1.799 s + system 0.054 s", "1.853 s", "15.00 MiB", "wait4",
                      "only the first two groups", "Application setup, the build, independent validation and a full event",
                      "no numerical validation", "six and five ε orders", "No speedup can be stated"):
            self.assertIn(value, self.timing)
        for value in ("657 right-hand sides", "one fixed input", "one of five probes", "0.606 s", "0.725 s",
                      "0.634 s", "0.656 s", "0.596 s", "3.615 s", "includes other work",
                      "standalone reduction prototype", "no RustRed benchmark", "not comparable"):
            self.assertIn(value, self.example)
        self.assertNotRegex(self.timing + self.example, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×|times)\b|\bratio\b")

    def test_plain_public_wording(self):
        text = self.progress + " " + self.timing + " " + self.example
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:q36|mixed8|topline8|topside6|SP\d\d|A\d{3}|[KN]{2}\d{3}|debug=0|"
                                  r"opus|claude|astra|neon|private|grant|task|token|milestones?|history)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/")


if __name__ == "__main__":
    unittest.main()
