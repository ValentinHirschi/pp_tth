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
                             "reduction-example", "solver-example", "fresh-title", "fixed-title",
                             "joined-timing", "solver-followup", "progress-figure"])
        cls.page.feed(cls.html)
        cls.progress = cls.page.joined("progress")
        cls.jump = cls.page.joined("progress-jump")
        cls.notes = cls.page.joined("progress-notes")
        cls.timing = cls.page.joined("engineering-timing")
        cls.example = cls.page.joined("reduction-example")
        cls.solver = cls.page.joined("solver-example")
        cls.joined_cost = cls.page.joined("joined-timing")
        cls.followup = cls.page.joined("solver-followup")
        cls.figure = cls.page.joined("progress-figure")
        cls.data = json.loads((ROOT / "data.json").read_bytes())

    def test_panel_follows_science_cards_in_first_screen_flow(self):
        order = self.page.order
        self.assertTrue(self.progress, "engineering progress panel is missing")
        for before in ("held", "fixed-count", "quick-open"):
            self.assertLess(order.index(before), order.index("progress"))
        self.assertLess(order.index("progress"), order.index("results"))
        self.assertLess(order.index("diagnostics"), order.index("joined-timing"))
        self.assertLess(order.index("joined-timing"), order.index("engineering-timing"))
        self.assertLess(order.index("engineering-timing"), order.index("reduction-example"))
        self.assertLess(order.index("reduction-example"), order.index("solver-example"))
        self.assertLess(order.index("solver-example"), order.index("solver-followup"))
        self.assertLess(order.index("solver-followup"), order.index("graphs"))

    def test_shortcut_precedes_overview_and_repeats_the_panel_count(self):
        order = self.page.order
        jump = self.page.attrs["progress-jump"]
        self.assertEqual(jump.get("href"), "#progress")
        self.assertEqual(jump.get("class"), "progress-jump")
        self.assertLess(order.index("content"), order.index("progress-jump"))
        self.assertLess(order.index("progress-jump"), order.index("fresh-title"))
        first = re.search(r'<li class="step-event"><strong>(\d+) <span>/ (\d+)</span>', self.html).groups()
        self.assertEqual(first, ("77", "87"))
        self.assertEqual(re.search(r"<strong>(\d+)</strong> of (\d+) quark graphs returned together on one known event",
                                   self.html).groups(), first)
        self.assertIn("Changing momenta", self.jump)
        self.assertIn("Progress", self.jump)
        self.assertIn("Diagnostic only", self.jump)
        self.assertIn("19 Dec 2026, 02:39 UTC", self.jump)
        # The accessible name uses plain words with separators and repeats the same facts.
        name = jump.get("aria-label")
        for phrase in ("77 of 87 quark graphs returned together on one known event", "Diagnostic only",
                       "19 Dec 2026, 02:39 UTC", "Go to progress"):
            self.assertIn(phrase, name)
        self.assertNotRegex(name, r"[·;↓]|\w\.\w")
        # Internal links resolve to elements on this page.
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, order, target)

    def test_dates_are_current_and_separate(self):
        self.assertIn('<time datetime="2026-12-19T02:39Z" id="progress-time">'
                      "Engineering evidence · 19 Dec 2026, 02:39 UTC</time>", self.html)
        self.assertIn('<time datetime="2026-12-19T02:39Z">19 Dec 2026, 02:39 UTC</time>', self.html)
        self.assertIn("Joined run · 19 Dec 2026, 02:33 to 02:35 UTC", self.progress)
        self.assertIn("19 Dec 2026, 02:33 to 02:35 UTC", self.joined_cost)
        # The first run keeps its own date in its own timing note.
        self.assertIn("First joined run on 18 Dec", self.notes)
        self.assertNotIn("Joined run · 18 Dec 2026, 23:37 UTC", self.progress)
        self.assertIn("Science snapshot · 18 Dec 2026, 04:37 UTC · unchanged", self.progress)
        self.assertEqual(self.data["snapshot"]["timestamp"], "2026-12-18T04:37:07Z")
        self.assertIn("18 Dec 2026, 23:37 UTC", self.timing)
        # Both statements about the first run keep its exact date next to the same public event.
        self.assertIn("The first joined run, 18 Dec 2026, 23:37 UTC, returned only these on the same public event", self.progress)
        self.assertIn("The first run below, 18 Dec 2026, 23:37 UTC, used the same public event", self.joined_cost)
        self.assertIn("19 Dec 2026, 03:05 UTC", self.joined_cost)
        self.assertIn("to 19 Dec 2026, 02:39 UTC", self.notes)
        # The v89 and v90 evidence times must not remain the current engineering date.
        self.assertNotIn("Engineering evidence · 18 Dec 2026", self.html)
        self.assertNotIn("01:30 UTC", self.html)
        # Older engineering dates must not reappear as the current status.
        self.assertNotRegex(self.progress + self.timing + self.solver + self.joined_cost + self.followup + self.jump,
                            r"\b(?:1[0-7]|0?\d) Dec 2026\b")
        self.assertNotRegex(self.progress + self.solver + self.joined_cost + self.followup + self.jump,
                            r"\b(?:2[0-9]|3[01]) Dec 2026\b")

    def test_nested_counts_are_never_added(self):
        steps = re.findall(r"<li class=\"step-(\w+)\"><strong>(\d+) <span>([^<]+)</span>", self.html)
        self.assertEqual(steps, [("event", "77", "/ 87"), ("first", "44", "of the 77"), ("added", "33", "of the 77"),
                                 ("gap", "10", "/ 87")])
        # The first 44 and the new 33 partition the 77, and the 77 and the 10 partition the 87.
        self.assertEqual(44 + 33, 77)
        self.assertEqual(77 + 10, 87)
        self.assertEqual(36 + 8, 44)
        self.assertEqual(14 + 11 + 8, 33)
        self.assertEqual((8 + 6) + 11 + 8, 33)
        self.assertIn("These 77 are counted once and include the 44.", self.progress)
        self.assertIn("Driver report. Two groups of 36 and 8 graphs", self.progress)
        self.assertIn("Driver report. Groups of 14, 11 and 8 graphs from the other three providers", self.progress)
        self.assertIn("36 and 8, 8 and 6, 11, and 8 graphs, with 77 distinct graph IDs", self.notes)
        self.assertIn("Six triangle and four pentabubble graphs", self.progress)
        self.assertIn("not counted in either joined run", self.notes)
        self.assertIn("No partial sum was formed", self.progress)
        for total in ("121", "131", "141", "54 /", "44 / 87", "44 + 77", "77 + 44", "55", "88", "44 + 11", "11 + 44"):
            self.assertNotIn(total, self.progress + " " + self.jump)
        for total in ("110", "121", "44 + 77", "77 + 44", "77 + 11", "88 /", "98", "77 + 33", "33 + 77"):
            self.assertNotIn(total, self.progress + " " + self.jump + " " + self.joined_cost)
        self.assertNotRegex(self.progress + self.jump + self.timing + self.example + self.solver + self.joined_cost,
                            r"\d\s*%|percent|complete(?:d|ness)? share")
        # One common denominator of 87 split into three disjoint segments.
        self.assertIn('<span class="nest-first"></span><span class="nest-added"></span><span class="nest-gap"></span>', self.html)
        self.assertIn("out of 87", self.figure)
        label = re.search(r'<div class="nest" role="img" aria-label="([^"]+)"', self.html).group(1)
        for phrase in ("Out of 87 quark graphs", "44 returned in the first joined run and again in the new run",
                       "33 more returned in the new run", "Together 77", "10 still need live producers"):
            self.assertIn(phrase, label)
        css = (ROOT / "dashboard.css").read_text()
        flexes = {name: int(re.search(r"\.nest-%s \{ flex: (\d+) 1 0" % name, css).group(1))
                  for name in ("first", "added", "gap")}
        self.assertEqual(flexes, {"first": 44, "added": 33, "gap": 10})
        self.assertEqual(sum(flexes.values()), 87)

    def test_named_scopes_keep_fixed_event_and_channels_apart(self):
        for phrase in ("530 / 530", "one fixed 500 GeV event", "87 quark and 443 gluon graphs",
                       "Graph totals stay at 2,935 / 4,482", "one known event", "six diagnostic packets",
                       "Their numbers are unchecked", "Still needed for a complete quark result",
                       "Live producers at changing momenta for the 10 graphs, six triangles and four pentabubbles",
                       "Independent check of the six returned packets and physical validation of their coefficients",
                       "The same run at changed momenta",
                       "Lower orders and one-loop squares on the same event", "Final checks",
                       "uncertainty, renormalization, poles and finite terms",
                       "General gg coverage of 443 graphs", "Unverified", "Next decisive test",
                       "Repeat the joined run at changed momenta, keep the exact returned packets and check them "
                       "independently, first against a second one-loop provider",
                       "observations from the driver", "two missing groups were not requested by this driver",
                       "lower orders were not part of this run", "No reference or physical accuracy was checked",
                       "no new accepted graphs", "no fully renormalized event", "tracked separately"):
            self.assertIn(phrase.lower(), self.progress.lower())
        self.assertEqual(self.progress.count("Pending"), 4)
        # The independent packet check is listed before the rerun at changed momenta.
        self.assertLess(self.progress.index("Independent check of the six returned packets"),
                        self.progress.index("The same run at changed momenta"))
        self.assertNotRegex(self.progress, r"(?i)\b(validated|accepted 77|real 77|speed-?up|faster|estimated|by (?:jan|feb|q[1-4]))\b")

    def test_new_checks_keep_their_scope(self):
        for phrase in ("byte for byte identical", "built alone and inside the joined driver", "checks no numbers"):
            self.assertIn(phrase, self.progress)
        for phrase in ("All 17 protocol steps were acknowledged", "five ε orders",
                       "missing return record and delivered no packets", "goes through the actual callback",
                       "six directed triangle structures without calculating their coefficients",
                       "physical signs are not inferred", "two-row leading Euclidean test in one primary sector",
                       "exact derivative check is conditional", "precision question for the 11-graph group remains open",
                       "on a different input"):
            self.assertIn(phrase, self.progress)
        for phrase in ("all orders from ε⁻⁴ to ε⁰", "stopped as planned", "14 top-line and top-side graphs",
                       "Those 14 returned in the 19 Dec run", "No subtotal was formed",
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

    def test_joined_run_cost_keeps_its_own_scope(self):
        for value in ("full 77-graph run on one known event", "observation and waiting", "146.9 s", "139.4 s",
                      "CPU · target process", "Highest sampled RSS", "231,280 KiB", "about 226 MiB",
                      "sampled, not a kernel peak", "2 peak · 0", "about 122.1 s of CPU for polling outside the target",
                      "not included above", "Builds, separate launches and earlier runs are also excluded",
                      "No time per graph, reduction cost or full amplitude estimate follows", "no gain can be stated",
                      "Wall · whole runner with setup and checks", "Target process · start to exit", "141.9 s",
                      "Peak RSS · reported by the kernel", "235,808 KiB", "about 230 MiB",
                      "These figures overlap and cannot be added",
                      "Four time intervals around the providers", "Each includes the observer handshakes",
                      "There is no CPU split by group", "44 graphs · groups of 36 and 8", "0.844 s",
                      "14 graphs · groups of 8 and 6", "95.438 s", "11 graphs · one group", "17.234 s",
                      "8 graphs · one group", "28.374 s",
                      "confirmed the six diagnostic records with all 77 graph IDs on this same public event",
                      "The start-to-exit time, the interval times and the kernel figure come from that check",
                      "It checked structure only and validates no numbers",
                      "The original provider return bytes were not kept, only their hashes and the parsed fields",
                      "no separate program has checked each raw return yet",
                      "used the same public event with different code and much less work",
                      "Both runs are diagnostic"):
            self.assertIn(value, self.joined_cost)
        self.assertNotIn("231 MiB", self.html)
        self.assertNotRegex(self.joined_cost, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×|times)\b|\bratio\b|per graph\s*\d|"
                                              r"\bfaster\b|\bslower\b|261\.5|286")
        # The polling CPU stays outside the target figure and the first-run cost stays separate.
        self.assertNotIn("1.947", self.joined_cost)
        self.assertNotIn("146.9", self.timing + self.progress + self.jump)
        self.assertEqual(self.html.count("146.9 s"), 1)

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
        self.assertNotIn("2.6", self.progress + self.timing + self.example + self.jump + self.joined_cost + self.followup)

    def test_balanced_follow_up_is_separate_and_exact(self):
        for value in ("same triangle fixture and machine", "11 of 12 blocks", "1.18 s wall out of the original 17.33 s median",
                      "five-leg diagnostic including its checks", "11.5 MiB higher", "All 3,930 projected records matched",
                      "the median of the 12 differences in peak memory within each block",
                      "not a difference between two medians",
                      "three search counters", "about 90 MiB less peak memory", "18 more controls",
                      "about 0.31 s more wall and CPU", "no native RustRed whole-program benchmark", "no full event",
                      "separate from the fixed-order runs above"):
            self.assertIn(value, self.followup)
        self.assertNotIn("1.18 s", self.progress + self.solver + self.joined_cost + self.timing + self.jump)
        self.assertNotRegex(self.followup, r"(?i)\btimes faster\b|amplitude|extrapolat")

    def test_plain_public_wording(self):
        text = " ".join((self.progress, self.jump, self.timing, self.example, self.solver, self.joined_cost,
                         self.followup, self.page.attrs["progress-jump"]["aria-label"]))
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:q36|q11|q44|l3j|mixed8|topline8|topside6|SP\d\d|A\d{2,3}|[KN]{2}\d{3}|debug=0|"
                                  r"opus|claude|astra|neon|private|grant|task|token|milestones?|history|seed|receipt)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:")


class StaleV90Guard(unittest.TestCase):
    """Fail on the v90 page and pass on the page with the 19 Dec joined run."""

    def test_page_is_not_the_v90_status(self):
        html = (ROOT / "index.html").read_text()
        for stale in ("<strong>44</strong> of 77 graphs returned on one event", "01:30 UTC",
                      "Joined run · 18 Dec 2026, 23:37 UTC", "All four suppliers on one real event",
                      'class="nest-source"', 'class="nest-event"', 'class="step-source"',
                      "these 11 are not added to the 44", "Those 14 already have a source"):
            self.assertNotIn(stale, html)
        self.assertIn("<strong>77</strong> of 87 quark graphs returned together on one known event", html)
        self.assertIn("Engineering evidence · 19 Dec 2026, 02:39 UTC", html)
        self.assertIn("Science snapshot · 18 Dec 2026, 04:37 UTC · unchanged", html)
        data = json.loads((ROOT / "data.json").read_bytes())
        self.assertEqual(data["snapshot"]["timestamp"], "2026-12-18T04:37:07Z")


class StaleV91Guard(unittest.TestCase):
    """Fail on the v91 page and pass on the page with the same-event correction and measured costs."""

    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()
        cls.css = (ROOT / "dashboard.css").read_text()
        page = Sections(["progress", "progress-notes", "joined-timing", "engineering-timing", "solver-followup"])
        page.feed(cls.html)
        cls.progress, cls.notes = page.joined("progress"), page.joined("progress-notes")
        cls.cost, cls.first, cls.followup = page.joined("joined-timing"), page.joined("engineering-timing"), page.joined("solver-followup")

    def test_both_joined_runs_used_the_same_public_event(self):
        for stale in ("different event", "a known public event used in earlier tests",
                      "Repeat the joined run with changed momenta and connect the two missing groups",
                      "77 of 87 graphs returned together"):
            self.assertNotIn(stale, self.html)
        self.assertIn("same public event with different code and much less work", self.cost)
        self.assertIn("same known public event as the first joined run", self.notes)
        self.assertIn("same known public event as the 19 Dec joined run", self.first)
        self.assertIn("On the same public event, the first two groups returned", self.notes)
        self.assertRegex(self.html, r'aria-label="[^"]*77 of 87 quark graphs returned together on one known event')

    def test_no_speedup_between_the_two_diagnostic_runs(self):
        self.assertIn("Both runs are diagnostic, so no gain can be stated.", self.cost)
        self.assertIn("No speedup can be stated", self.first)
        self.assertNotRegex(self.cost + self.first, r"(?i)\b(?:speed-?up (?:of|was|is)|faster|slower|saved|saving|"
                                                   r"gain (?:of|was|is)|\d+(?:\.\d+)?\s*(?:x|×|times))\b")

    def test_costs_keep_named_scopes_without_double_counting(self):
        intervals = ("0.844 s", "95.438 s", "17.234 s", "28.374 s")
        for value in intervals + ("141.9 s", "139.4 s", "146.9 s", "235,808 KiB", "231,280 KiB", "122.1 s"):
            self.assertEqual(self.html.count(value), 1, value)
            self.assertIn(value, self.cost)
        # Interval and process figures are never summed or combined with the separate polling CPU.
        # Sums of 0.844 + 95.438 + 17.234 + 28.374, 139.4 + 122.1, 141.9 + 122.1, 146.9 + 122.1, 141.9 + 139.4,
        # 146.9 + 139.4, 146.9 + 141.9 and 231,280 + 235,808 KiB.
        for total in ("141.89", "261.5", "264.0", "269.0", "281.3", "286.3", "288.8", "467,088", "per group"):
            self.assertNotIn(total, self.cost)
        self.assertIn("sampled, not a kernel peak", self.cost)
        self.assertLess(self.cost.index("Highest sampled RSS"), self.cost.index("Peak RSS · reported by the kernel"))
        self.assertNotRegex(self.cost, r"(?i)cpu (?:time )?(?:of|for) (?:the )?(?:44|14|11|8)\b")
        self.assertNotIn("0.844", self.progress + self.first + self.followup)

    def test_memory_follow_up_is_a_median_of_paired_differences(self):
        self.assertIn("Peak memory was 11.5 MiB higher. That figure is the median of the 12 differences in peak memory "
                      "within each block, not a difference between two medians.", self.followup)
        self.assertEqual(self.html.count("11.5 MiB"), 1)

    def test_in_step_link_meets_the_touch_target(self):
        self.assertRegex(self.css, r"\.progress-steps li > span a \{ display: inline-flex; align-items: center; min-height: 44px; \}")
        self.assertNotRegex(self.css, r"\.progress-steps li > span a \{ min-height: (?:[0-3]\d|4[0-3])px")

    def test_status_dates_are_not_advanced(self):
        self.assertIn("Engineering evidence · 19 Dec 2026, 02:39 UTC", self.html)
        self.assertIn("to 19 Dec 2026, 02:39 UTC", self.notes)
        self.assertNotIn("03:05", self.progress)
        self.assertEqual(self.html.count("03:05 UTC"), 1)


if __name__ == "__main__":
    unittest.main()
