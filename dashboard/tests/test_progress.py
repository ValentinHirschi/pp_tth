"""Guard the dated engineering progress at changing momenta and its timing scope.

The panel reports implementation status only. It must keep the science counts,
dates and channels apart, and it must never add nested graph counts. The first
screen shortcut repeats one count from the panel, so both must agree.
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
        self.wanted, self.text, self.stack, self.order, self.attrs = set(wanted), {}, [], [], {}

    def handle_starttag(self, tag, attributes):
        attrs = dict(attributes)
        if attrs.get("id"):
            self.order.append(attrs["id"])
            self.attrs[attrs["id"]] = attrs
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
        cls.page = Sections(["progress", "progress-jump", "progress-notes", "engineering-timing",
                             "reduction-example", "solver-example", "fresh-title", "fixed-title"])
        cls.page.feed(cls.html)
        cls.progress = cls.page.joined("progress")
        cls.jump = cls.page.joined("progress-jump")
        cls.notes = cls.page.joined("progress-notes")
        cls.timing = cls.page.joined("engineering-timing")
        cls.example = cls.page.joined("reduction-example")
        cls.solver = cls.page.joined("solver-example")
        cls.data = json.loads((ROOT / "data.json").read_bytes())

    def test_panel_follows_science_cards_in_first_screen_flow(self):
        order = self.page.order
        self.assertTrue(self.progress, "engineering progress panel is missing")
        for before in ("held", "fixed-count", "quick-open"):
            self.assertLess(order.index(before), order.index("progress"))
        self.assertLess(order.index("progress"), order.index("results"))
        self.assertLess(order.index("diagnostics"), order.index("engineering-timing"))
        self.assertLess(order.index("engineering-timing"), order.index("reduction-example"))
        self.assertLess(order.index("reduction-example"), order.index("solver-example"))
        self.assertLess(order.index("solver-example"), order.index("graphs"))

    def test_shortcut_precedes_overview_and_repeats_the_panel_count(self):
        order = self.page.order
        jump = self.page.attrs["progress-jump"]
        self.assertEqual(jump.get("href"), "#progress")
        self.assertEqual(jump.get("class"), "progress-jump")
        self.assertLess(order.index("content"), order.index("progress-jump"))
        self.assertLess(order.index("progress-jump"), order.index("fresh-title"))
        first = re.search(r'<li class="step-event"><strong>(\d+) <span>of the (\d+)</span>', self.html).groups()
        self.assertEqual(re.search(r"<strong>(\d+)</strong> of (\d+) graphs returned on one event", self.html).groups(), first)
        self.assertIn("Changing momenta", self.jump)
        self.assertIn("Progress", self.jump)
        # Internal links resolve to elements on this page.
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, order, target)

    def test_dates_are_current_and_separate(self):
        self.assertIn('<time datetime="2026-12-19T01:30Z" id="progress-time">'
                      "Engineering evidence · 19 Dec 2026, 01:30 UTC</time>", self.html)
        self.assertIn("Joined run · 18 Dec 2026, 23:37 UTC", self.progress)
        self.assertIn("Science snapshot · 18 Dec 2026, 04:37 UTC · unchanged", self.progress)
        self.assertEqual(self.data["snapshot"]["timestamp"], "2026-12-18T04:37:07Z")
        self.assertIn("18 Dec 2026, 23:37 UTC", self.timing)
        self.assertIn("to 19 Dec 2026, 01:30 UTC", self.notes)
        # The v89 evidence time must not remain the current engineering date.
        self.assertNotIn("Engineering evidence · 18 Dec 2026", self.html)
        # Older engineering dates must not reappear as the current status.
        self.assertNotRegex(self.progress + self.timing + self.solver, r"\b(?:1[0-7]|0?\d) Dec 2026\b")
        self.assertNotRegex(self.progress + self.solver, r"\b(?:2[0-9]|3[01]) Dec 2026\b")

    def test_nested_counts_are_never_added(self):
        steps = re.findall(r"<li class=\"step-(\w+)\"><strong>(\d+) <span>([^<]+)</span>", self.html)
        self.assertEqual(steps, [("event", "44", "of the 77"), ("source", "77", "/ 87"), ("gap", "10", "/ 87")])
        self.assertIn("These 77 include the 44.", self.progress)
        self.assertIn("Two groups of 36 and 8 graphs", self.progress)
        self.assertIn("Six triangle and four pentabubble graphs", self.progress)
        self.assertIn("these 11 are not added to the 44", self.progress)
        self.assertIn("already one of the four", self.progress)
        for total in ("121", "131", "141", "54 /", "44 / 87", "44 + 77", "77 + 44", "55", "88", "44 + 11", "11 + 44"):
            self.assertNotIn(total, self.progress + " " + self.jump)
        self.assertNotRegex(self.progress + self.jump + self.timing + self.example + self.solver,
                            r"\d\s*%|percent|complete(?:d|ness)? share")
        # The nested bar must keep the 44 inside the 77 and the 10 outside.
        self.assertIn('<span class="nest-source"><span class="nest-event"></span></span><span class="nest-gap"></span>', self.html)

    def test_named_scopes_keep_fixed_event_and_channels_apart(self):
        for phrase in ("530 / 530", "one fixed 500 GeV event", "87 quark and 443 gluon graphs",
                       "Graph totals stay at 2,935 / 4,482", "one known public event", "synthetic test cases only",
                       "Their numbers are unchecked", "Still needed for a complete quark result",
                       "Working producers at changing momenta for the 10 graphs", "All four suppliers on one real event",
                       "Lower orders on the same event", "Their program is built", "Final checks",
                       "General gg coverage of 443 graphs", "Unverified", "Next decisive test",
                       "no new accepted graphs", "no fully renormalized event", "tracked separately"):
            self.assertIn(phrase.lower(), self.progress.lower())
        self.assertEqual(self.progress.count("Pending"), 3)
        self.assertNotRegex(self.progress, r"(?i)\b(validated|accepted 77|real 77|speed-?up|faster|estimated|by (?:jan|feb|q[1-4]))\b")

    def test_new_checks_keep_their_scope(self):
        for phrase in ("byte for byte identical", "built alone and inside the joined driver", "checks no numbers"):
            self.assertIn(phrase, self.progress)
        for phrase in ("all orders from ε⁻⁴ to ε⁰", "stopped as planned", "14 top-line and top-side graphs",
                       "already have a source", "No subtotal was formed",
                       "five ε orders in 2,915 bytes", "one case", "rebuilt the committed event and the captured packets",
                       "no separate numerical reference", "no independent attestation of the draw", "ran once on one core",
                       "helper thread", "17.27 s and 17.37 s wall time", "not compared or added",
                       "two examples", "one reduced pentabubble sector", "add no physical graph",
                       "one fixed leading sector", "same reduced input", "All 32 signed interval comparisons overlap",
                       "four are equal structural zeros", "does not validate any pentabubble graph"):
            self.assertIn(phrase, self.notes)
        # Packet timing is reported alone, never as a ratio or a projection.
        self.assertNotRegex(self.notes, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×)\b|\bratio\b|\bfaster\b|\bslower\b|extrapolat")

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

    def test_grouped_solve_note_is_separately_scoped(self):
        for value in ("reviewed separately", "one CPU", "compiled on its own against the older standalone benchmark",
                      "One fixed modular triangle fixture with 657 right-hand sides", "0.561 to 0.619 s", "0.203 to 0.270 s",
                      "438,816 to 439,348 KiB", "542,812 to 549,880 KiB", "measured medians",
                      "grouped solve alone ran about 2.6 times faster", "signed master outputs matched",
                      "one of five paired runs with fixed order the prototype was slower overall",
                      "whole program, reconstruction or an event", "no native RustRed comparison",
                      "no transfer to the full amplitude", "separate from the single leg above"):
            self.assertIn(value, self.solver)
        self.assertEqual(len(re.findall(r"(?i)\btimes faster\b", self.html)), 1)
        self.assertNotIn("2.6", self.progress + self.timing + self.example + self.jump)

    def test_plain_public_wording(self):
        text = " ".join((self.progress, self.jump, self.timing, self.example, self.solver))
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:q36|q11|q44|l3j|mixed8|topline8|topside6|SP\d\d|A\d{2,3}|[KN]{2}\d{3}|debug=0|"
                                  r"opus|claude|astra|neon|private|grant|task|token|milestones?|history|seed|receipt)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:")


if __name__ == "__main__":
    unittest.main()
