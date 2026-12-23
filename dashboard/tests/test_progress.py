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
# v97 dated statements. Each appears in the shortcut name or the panel dates and once in its own block.
V97_STAMPS = {"20 Dec 2026, 13:11 UTC": 3, "20 Dec 2026, 13:15 UTC": 3, "20 Dec 2026, 13:46 UTC": 3}
# v98 dated statements. The engineering summary moves to the 14:16 cutoff and 13:46 stays only on the linked timing details.
V98_STAMPS = {"20 Dec 2026, 13:11 UTC": 3, "20 Dec 2026, 13:15 UTC": 3, "20 Dec 2026, 13:46 UTC": 1, "20 Dec 2026, 14:16 UTC": 3}
# v99 dated statements. The engineering summary and its details move to the 16:34 cutoff, the review list of the failed
# test keeps 14:16 on its own heading, the separate corrected pole test carries 14:27 and the independent review of the
# eleven grouped graphs 16:32.
V99_STAMPS = {"20 Dec 2026, 13:11 UTC": 3, "20 Dec 2026, 13:15 UTC": 3, "20 Dec 2026, 13:46 UTC": 1, "20 Dec 2026, 14:16 UTC": 2,
              "20 Dec 2026, 14:27 UTC": 3, "20 Dec 2026, 16:32 UTC": 2, "20 Dec 2026, 16:34 UTC": 3}
AFTER_V99_CUTOFF = r"20 Dec 2026, (?:13:(?:4[7-9]|5\d)|14:(?:0\d|1[0-57-9]|2[0-68-9]|[3-5]\d)|15:\d\d|16:(?:[0-2]\d|3[0135-9]|[45]\d)|1[7-9]:\d\d|2[0-3]:\d\d)"
# v100 dated statements. The v99 set keeps its counts. The grouped offline check carries 17:07 in the shortcut name, the
# panel dates and its heading, and the engineering update cutoff 17:23 in the panel dates, its heading and its details.
V100_STAMPS = dict(V99_STAMPS, **{"20 Dec 2026, 17:07 UTC": 3, "20 Dec 2026, 17:23 UTC": 3})
AFTER_V100_CUTOFF = r"20 Dec 2026, (?:13:(?:4[7-9]|5\d)|14:(?:0\d|1[0-57-9]|2[0-68-9]|[3-5]\d)|15:\d\d|16:(?:[0-2]\d|3[0135-9]|[45]\d)|17:(?:0[0-68-9]|1\d|2[0-24-9]|[3-5]\d)|1[89]:\d\d|2[0-3]:\d\d)"
# v101 dated statements. The v100 set keeps its counts. The implementation checks carry the 18:54 evidence cutoff in the
# panel dates, their heading and their supporting details. Nothing else after 17:23 and nothing after 18:54 may appear.
V101_STAMPS = dict(V100_STAMPS, **{"20 Dec 2026, 18:54 UTC": 3})
V102_STAMPS = dict(V101_STAMPS, **{"20 Dec 2026, 20:14 UTC": 4})
V103_STAMPS = dict(V102_STAMPS, **{"20 Dec 2026, 21:44 UTC": 4})
AFTER_V101_CUTOFF = r"20 Dec 2026, (?:13:(?:4[7-9]|5\d)|14:(?:0\d|1[0-57-9]|2[0-68-9]|[3-5]\d)|15:\d\d|16:(?:[0-2]\d|3[0135-9]|[45]\d)|17:(?:0[0-68-9]|1\d|2[0-24-9]|[3-5]\d)|18:(?:[0-4]\d|5[0-35-9])|19:\d\d|2[0-3]:\d\d)"
AFTER_V102_CUTOFF = r"20 Dec 2026, (?:13:(?:4[7-9]|5\d)|14:(?:0\d|1[0-57-9]|2[0-68-9]|[3-5]\d)|15:\d\d|16:(?:[0-2]\d|3[0135-9]|[45]\d)|17:(?:0[0-68-9]|1\d|2[0-24-9]|[3-5]\d)|18:(?:[0-4]\d|5[0-35-9])|19:\d\d|20:(?:0\d|1[0-35-9]|[2-5]\d)|2[1-3]:\d\d)"
# v104 cutoff. The solver update and corrections carry 21 Dec 2026, 00:40 UTC in the short answer, the panel dates and the
# section heading, three times in all. Older later-date guards strip only this exact stamp and still reject any other date
# after 20 Dec 2026. Two exact coefficient-stage times of the solver table are exempt from the older substring bans on
# summed graph counts, each pinned to one occurrence in the table by the v104 guard.
V104_STAMP = "21 Dec 2026, 00:40 UTC"
V104_STAMPS = {V104_STAMP: 3}
V104_TABLE_TIMES = ("about 131 s", "about 557 s")


# v105 cutoff. The direct timing and precision correction carry 21 Dec 2026, 01:58 UTC in the short answer and the
# section heading, twice in all, and add nothing to the date row. Older later-date guards strip this exact stamp too.
V105_STAMP = "21 Dec 2026, 01:58 UTC"
V105_STAMPS = {V105_STAMP: 2}
# v106 cutoff. The independent checks and matched pentabubble cost carry 21 Dec 2026, 03:25 UTC in the short answer
# and the section heading, twice in all, and add nothing to the date row. Older later-date guards strip this exact stamp too.
V106_STAMP = "21 Dec 2026, 03:25 UTC"
V106_STAMPS = {V106_STAMP: 2}
# v107 cutoff. The eleven-graph discrepancy and source checks carry 21 Dec 2026, 06:09 UTC in the short answer and the
# section heading, twice in all, and add nothing to the date row. Older later-date guards strip this exact stamp too.
V107_STAMP = "21 Dec 2026, 06:09 UTC"
V107_STAMPS = {V107_STAMP: 2}


def strip_v104(text):
    return text.replace(V104_STAMP, "").replace(V105_STAMP, "").replace(V106_STAMP, "").replace(V107_STAMP, "")


def strip_v104_times(text):
    for phrase in V104_TABLE_TIMES:
        text = text.replace(phrase, "", 1)
    return text


AFTER_V103_CUTOFF = r"20 Dec 2026, (?:13:(?:4[7-9]|5\d)|14:(?:0\d|1[0-57-9]|2[0-68-9]|[3-5]\d)|15:\d\d|16:(?:[0-2]\d|3[0135-9]|[45]\d)|17:(?:0[0-68-9]|1\d|2[0-24-9]|[3-5]\d)|18:(?:[0-4]\d|5[0-35-9])|19:\d\d|20:(?:0\d|1[0-35-9]|[2-5]\d)|21:(?:[0-35]\d|4[0-35-9])|2[23]:\d\d)"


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
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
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
        self.assertEqual(first, ("81", "87"))
        self.assertEqual(re.search(r"The same <strong>(\d+)</strong> of (\d+) quark graphs returned together at each of two "
                                   r"known events", self.html).groups(), first)
        self.assertIn("Changing momenta", self.jump)
        self.assertIn("Progress", self.jump)
        self.assertIn("Diagnostic only", self.jump)
        for qualifier in ("unreleased core", "stored pentabubble values", "no values shown"):
            self.assertIn(qualifier, self.jump)
        self.assertIn("20 Dec 2026, 06:35 UTC", self.jump)
        self.assertIn('<time datetime="2026-12-20T06:35Z">20 Dec 2026, 06:35 UTC</time>', self.html)
        # The accessible name uses plain words with separators and repeats the same facts.
        name = jump.get("aria-label")
        for phrase in ("Quark progress at changing momenta",
                       "The same 81 of 87 quark graphs returned together at each of two known events, counted once",
                       "Diagnostic only, on an unreleased core version",
                       "The four pentabubble graphs come from stored values computed beforehand",
                       "Candidate values, none shown", "Engineering evidence 20 Dec 2026, 06:35 UTC", "Go to progress"):
            self.assertIn(phrase, name)
        self.assertNotRegex(name + self.jump, r"154|162|one known event|02:39|05:12|\b77 of 87")
        self.assertNotRegex(name, r"[·;↓]|\w\.\w")
        # Internal links resolve to elements on this page.
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, order, target)

    def test_dates_are_current_and_separate(self):
        self.assertIn('<time datetime="2026-12-20T06:35Z" id="progress-time">'
                      "Engineering evidence · 20 Dec 2026, 06:35 UTC</time>", self.html)
        self.assertIn('<time datetime="2026-12-20T06:35Z">20 Dec 2026, 06:35 UTC</time>', self.html)
        # The runs with five suppliers keep their own date and the independent repeat its own.
        self.assertIn("Five suppliers at B and A · 19 Dec 2026, 22:31 and 22:33 UTC", self.progress)
        self.assertIn("Independent repeat · 20 Dec 2026, 06:27 to 06:32 UTC", self.progress)
        # Each joined run keeps its own event and date. B has a date only.
        self.assertIn("Joined run at A · 19 Dec 2026, 02:33 to 02:35 UTC", self.progress)
        self.assertIn("Joined run at B · 19 Dec 2026", self.progress)
        self.assertNotRegex(self.progress, r"Joined run at B · 19 Dec 2026, \d")
        self.assertIn("19 Dec 2026, 02:33 to 02:35 UTC", self.joined_cost)
        self.assertIn("Event B. One process for the full 77-graph run on the second known event, 19 Dec 2026.", self.joined_cost)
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
        self.assertIn("to 20 Dec 2026, 06:35 UTC", self.notes)
        # The v89, v90, v92 and v93 evidence times must not remain the current engineering date.
        self.assertNotIn("Engineering evidence · 18 Dec 2026", self.html)
        self.assertNotIn("Engineering evidence · 19 Dec 2026", self.html)
        self.assertNotIn("05:12 UTC", self.html)
        self.assertNotIn("01:30 UTC", self.html)
        self.assertNotIn("02:39 UTC", self.html)
        # Older engineering dates must not reappear as the current status.
        self.assertNotRegex(self.progress + self.timing + self.solver + self.joined_cost + self.followup + self.jump,
                            r"\b(?:1[0-7]|0?\d) Dec 2026\b")
        self.assertNotRegex(strip_v104(self.progress + self.solver + self.joined_cost + self.followup + self.jump),
                            r"\b(?:2[1-9]|3[01]) Dec 2026\b")
        # 20 Dec appears only for the joined-run evidence cutoff, the independent repeat, the separate triangle
        # pole check at its own 11:38 cutoff and, since v97, the failed changed-energy pole test at 13:11, the
        # grouping audit at 13:15, the linked timing details at 13:46 and, since v98, the engineering summary cutoff
        # at 14:16 and, since v99, the separate corrected pole test at 14:27, the independent review of the eleven grouped
        # graphs at 16:32 and the engineering summary cutoff at 16:34, each a fixed number of times. The failed test keeps
        # its 14:16 review list. Since v100 the grouped offline check carries 17:07 and the engineering update its 17:23
        # cutoff. Since v101 the implementation checks carry their 18:54 cutoff, since v102 the error propagation and
        # run decision their 20:14 cutoff and since v103 the partial run on known inputs its 21:44 cutoff. No other later
        # time and nothing after 21:44 may appear.
        self.assertEqual(self.html.count("20 Dec 2026, 11:38 UTC"), 2)
        rest = self.html.replace("20 Dec 2026, 11:38 UTC", "")
        for stamp, count in V103_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
            rest = rest.replace(stamp, "")
        self.assertNotRegex(rest, r"20 Dec 2026, (?:0[7-9]|1\d|2[0-3]):\d\d|20 Dec 2026, 06:(?:3[6-9]|[45]\d)")
        self.assertNotRegex(self.html, AFTER_V103_CUTOFF)

    def test_nested_counts_are_never_added(self):
        steps = re.findall(r"<li class=\"step-(\w+)\"><strong>(\d+) <span>([^<]+)</span>", self.html)
        self.assertEqual(steps, [("event", "81", "/ 87"), ("first", "77", "of the 81"), ("penta", "4", "of the 81"),
                                 ("gap", "6", "/ 87")])
        # The earlier 77 and the four pentabubbles partition the 81, and the 81 and the six triangles the 87.
        self.assertEqual(77 + 4, 81)
        self.assertEqual(81 + 6, 87)
        self.assertEqual(44 + 33, 77)
        self.assertEqual(36 + 8, 44)
        self.assertEqual(14 + 11 + 8, 33)
        self.assertEqual((8 + 6) + 11 + 8, 33)
        self.assertIn("These 77 are counted once and include the 44.", self.progress)
        # The same 77 returned at each of two events. They are never doubled.
        self.assertIn("The same 81 graphs as seven diagnostic packets at event A and again at event B, counted once.",
                      self.progress)
        self.assertIn("The 81 counts once per event and is never doubled.", self.notes)
        self.assertNotRegex(self.html, r"\b154\b|\b162\b|77 \+ 77|81 \+ 81|2 × 77|2 × 81|twice 77|twice 81")
        self.assertIn("Driver report. Two groups of 36 and 8 graphs", self.progress)
        self.assertIn("Then groups of 14, 11 and 8 graphs from the other three providers", self.progress)
        self.assertIn("36 and 8, 8 and 6, 11, and 8 graphs, with 77 distinct graph IDs", self.notes)
        self.assertIn("Six triangle graphs", self.progress)
        self.assertIn("The four pentabubble graphs. A fifth supplier looks up packets computed beforehand at A and B", self.progress)
        self.assertIn("not counted in either joined run", self.notes)
        self.assertIn("No partial sum was formed", self.progress)
        for total in ("121", "131", "141", "54 /", "44 / 87", "44 + 77", "77 + 44", "55", "88", "44 + 11", "11 + 44",
                      "77 + 4", "4 + 77", "81 + 6", "77 / 87", "10 / 87"):
            self.assertNotIn(total, strip_v104_times(self.progress) + " " + self.jump)
        # Sums of 81 with the 4, the 6 or the 10 and the doubled 77 or 81 never appear as counts.
        self.assertNotRegex(self.progress + " " + self.jump, r"\b(?:85|91|154|158|162)\b")
        for total in ("110", "121", "44 + 77", "77 + 44", "77 + 11", "88 /", "98", "77 + 33", "33 + 77"):
            self.assertNotIn(total, self.progress + " " + self.jump + " " + self.joined_cost)
        self.assertNotRegex(self.progress + self.jump + self.timing + self.example + self.solver + self.joined_cost,
                            r"\d\s*%|percent|complete(?:d|ness)? share")
        # One common denominator of 87 split into four disjoint segments.
        self.assertIn('<span class="nest-first"></span><span class="nest-added"></span><span class="nest-penta"></span>'
                      '<span class="nest-gap"></span>', self.html)
        self.assertIn("out of 87", self.figure)
        label = re.search(r'<div class="nest" role="img" aria-label="([^"]+)"', self.html).group(1)
        for phrase in ("Out of 87 quark graphs", "44 returned in the first joined run at event A",
                       "33 more returned in the later runs",
                       "4 pentabubble graphs returned from stored values in the runs with five suppliers",
                       "The same 81 returned together at each of two known events, A and B, and are counted once. Diagnostic only.",
                       "6 triangle graphs are still missing"):
            self.assertIn(phrase, label)
        css = (ROOT / "dashboard.css").read_text()
        flexes = {name: int(re.search(r"\.nest-%s \{ flex: (\d+) 1 0" % name, css).group(1))
                  for name in ("first", "added", "penta", "gap")}
        self.assertEqual(flexes, {"first": 44, "added": 33, "penta": 4, "gap": 6})
        self.assertEqual(sum(flexes.values()), 87)

    def test_snapshot_date_and_pole_scope_are_visible(self):
        card = self.html.split('id="fresh-title"', 1)[1].split('id="held"', 1)[0]
        self.assertIn('Science snapshot · <time datetime="2026-12-18T04:37Z">18 Dec 2026, 04:37 UTC</time>', card)
        self.assertIn("Leading poles of the 81 · diagnostic only", self.notes)

    def test_named_scopes_keep_fixed_event_and_channels_apart(self):
        for phrase in ("530 / 530", "one fixed 500 GeV event", "87 quark and 443 gluon graphs",
                       "Graph totals stay at 2,935 / 4,482", "each of two known events", "seven diagnostic packets",
                       "Their numbers are candidates, not admitted, and none is shown", "Still needed for a complete quark result",
                       "Live producers at changing momenta for the six triangle graphs, and for the four pentabubbles "
                       "beyond the stored values at A and B",
                       "A joined path in a released revision, then a total and a finite result",
                       "The supplier code with the stored packets is not released, because that would publish candidate "
                       "values. It waits for a decision by the owner.",
                       "Independent validation of the packet coefficients and their uncertainties, first against a "
                       "second one-loop provider",
                       "The finite two-loop part, lower orders and one-loop squares joined on the same event",
                       "Final checks of uncertainty, renormalization, poles and finite terms",
                       "A full verified calculation from start to end",
                       "General gg coverage of 443 graphs", "Unverified", "Next decisive tests",
                       "The conditional pole check of the six triangle graphs at A and B has run and is shown below with "
                       "its conditions", "Still open are an independent review of the triangle change",
                       "a live evaluation of the six triangle graphs at A and B with finite terms",
                       "The independent rebuild of the packet checker with a recheck of the saved B record",
                       "the check of the packet coefficients against a second one-loop provider, also stay open",
                       "observations from the driver", "two missing groups were not requested by this driver",
                       "lower orders were not part of this run", "No reference or physical accuracy was checked",
                       "no new accepted graphs", "no fully renormalized event", "tracked separately"):
            self.assertIn(phrase.lower(), self.progress.lower())
        self.assertEqual(self.progress.count("Pending"), 4)
        self.assertNotIn("Neither has run yet", self.progress)
        self.assertNotIn("then the six triangle graphs at A and B, compared with the amount", self.progress)
        # Coefficient validation comes first and the full calculation closes the list.
        self.assertLess(self.progress.index("Independent validation of the packet coefficients"),
                        self.progress.index("A full verified calculation from start to end"))
        self.assertLess(self.progress.index("Still needed"), self.progress.index("Notes on the checks"))
        self.assertNotRegex(self.progress, r"(?i)\b(validated|accepted 77|real 77|speed-?up|faster|estimated|by (?:jan|feb|q[1-4]))\b")
        self.assertNotRegex(self.progress + self.jump, r"(?i)\brandom\b|held-out|general result|validated result")

    def test_new_checks_keep_their_scope(self):
        for phrase in ("byte for byte identical", "built alone and inside the joined driver", "checks no numbers"):
            self.assertIn(phrase, self.progress)
        for phrase in ("All 17 protocol steps at A and all 22 at B were acknowledged", "five ε orders",
                       "Both events are known public events, run with the same calculation code and different recording",
                       "A lacks its original responses",
                       "B saved all four inside the program, and two separate readers checked how they were packaged",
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
                       "four are equal structural zeros", "does not validate any pentabubble graph",
                       "Those 14 returned in the 19 Dec run at A and again at B",
                       # B run, its two readers and the earlier stop
                       "A first attempt stopped before B", "nothing ran", "One fresh launch on B then collected all four groups",
                       "All 22 steps were acknowledged and none was refused",
                       "recorded the four original provider responses itself", "no outside program saw those bytes",
                       "passed 17 of 17 checks", "passed 38 of 38 checks",
                       "the same six diagnostic packets and 77 distinct graph IDs",
                       "All these checks cover structure and handling", "No numerical accuracy was checked",
                       # separate lower-order scope
                       "once at A and once at B", "A separate reader parsed the saved A result", "The two inputs were distinct",
                       "No numbers were compared", "some pole predictions, corrections and one-loop contributions",
                       "It does not supply the bare finite two-loop part", "not part of either joined run and forms no sum",
                       # short separate notes
                       "accepted the A and B kinematics for the six triangles", "by counting only",
                       "covers the Euclidean region only", "Neither gives a coefficient",
                       "The full RustRed library was linked for one five-leg fixture",
                       "reproduced all 657 grouped solutions in each leg", "eight new module tests did not compile",
                       "integration check with no new speed figure and no science"):
            self.assertIn(phrase, self.notes)
        # The independent Q11 packet match stays its own note, apart from the B readers.
        packet = re.search(r"<p><b>Packet match\.</b>([^<]*)</p>", self.html).group(1)
        self.assertNotRegex(packet, r"\bB\b|38 of 38|17 of 17")
        lower = re.search(r"<p><b>Lower orders at A and B\.</b>([^<]*)</p>", self.html).group(1)
        self.assertNotRegex(lower, r"(?i)joined run (?:at|on) [AB]\b|\b(?:sum|total) (?:of|was|is)\b|agree")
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
                      "no separate program has checked each raw return of event A",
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
        # The reviewer model is named exactly where independent review is stated. No other identity may appear.
        self.assertEqual(text.count("Claude Opus 5.5"), 3)
        self.assertNotIn("Claude Opus 5.5", self.jump + self.page.attrs["progress-jump"]["aria-label"])
        text = text.replace("Claude Opus 5.5", "")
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
        self.assertIn("The same <strong>81</strong> of 87 quark graphs returned together at each of two known events", html)
        self.assertIn("Engineering evidence · 20 Dec 2026, 06:35 UTC", html)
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
        self.assertRegex(self.html, r'aria-label="[^"]*The same 81 of 87 quark graphs returned together at each of two known events')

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
        # The status date is the v94 evidence cutoff, never a later time and never a check time.
        self.assertIn("Engineering evidence · 20 Dec 2026, 06:35 UTC", self.html)
        self.assertIn("to 20 Dec 2026, 06:35 UTC", self.notes)
        self.assertNotIn("03:05", self.progress)
        self.assertEqual(self.html.count("03:05 UTC"), 1)
        # Shortcut label, its accessible name, the panel date and the notes summary.
        self.assertEqual(self.html.count("06:35 UTC"), 4)
        self.assertEqual(self.html.count("20 Dec 2026, 11:38 UTC"), 2)
        rest = self.html.replace("20 Dec 2026, 11:38 UTC", "")
        for stamp, count in V103_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
            rest = rest.replace(stamp, "")
        self.assertNotRegex(rest, r"20 Dec 2026, (?:0[7-9]|1\d|2[0-3]):\d\d|20 Dec 2026, 06:(?:3[6-9]|[45]\d)|06:34")
        # On 19 Dec only the historical runs keep later times, the four-provider runs and the five-supplier runs.
        self.assertEqual(sorted(set(re.findall(r"19 Dec 2026, (\d\d:\d\d)", self.html))), ["02:33", "03:05", "22:31"])


class StaleV92Guard(unittest.TestCase):
    """Fail on the v92 page and pass on the page with the same 77 graphs at two known events."""

    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()
        page = Sections(["progress", "progress-jump", "progress-notes", "joined-timing", "engineering-timing", "progress-steps"])
        page.feed(cls.html)
        cls.attrs = page.attrs
        cls.progress, cls.jump, cls.notes = page.joined("progress"), page.joined("progress-jump"), page.joined("progress-notes")
        cls.cost, cls.first, cls.steps = page.joined("joined-timing"), page.joined("engineering-timing"), page.joined("progress-steps")

    def test_v92_status_is_gone(self):
        for stale in ("<strong>77</strong> of 87 quark graphs returned together on one known event",
                      "returned together on one known event", "Engineering evidence · 19 Dec 2026, 02:39 UTC",
                      "to 19 Dec 2026, 02:39 UTC", "What the new run shows", "<b>New in this run</b>",
                      "<b>The first groups again</b>", "Joined run · 19 Dec 2026", "The same run at changed momenta",
                      "Repeat the joined run at changed momenta", "Joined diagnostic run with all 77 graphs <span>",
                      "Joined run cost ↓", "checked each raw return yet", "in the new run"):
            self.assertNotIn(stale, self.html)

    def test_two_events_share_one_count_of_77(self):
        self.assertIn("The same 81 of 87 quark graphs returned together at each of two known events",
                      self.attrs["progress-jump"]["aria-label"])
        self.assertIn("The same 81 of 87 quark graphs returned together at each of two known events", self.jump)
        self.assertIn("Returned together at each of two known events", self.steps)
        self.assertIn("counted once", self.steps)
        # The earlier 77 and four pentabubbles make the 81, and the remaining six are triangles.
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertIn("Six triangle graphs", self.steps)
        for doubled in ("154", "162", "77 + 77", "81 + 81", "77 and 77", "81 and 81", "2 × 77", "2 × 81", "twice",
                        "both events together"):
            self.assertNotIn(doubled, self.html)
        self.assertNotRegex(self.progress + self.jump + self.cost, r"(?i)\b(?:new|fresh) validation\b|\bvalidated\b")

    def test_named_scopes_and_dates(self):
        self.assertIn("Joined run at A · 19 Dec 2026, 02:33 to 02:35 UTC", self.progress)
        self.assertIn("Joined run at B · 19 Dec 2026", self.progress)
        self.assertIn("Engineering evidence · 20 Dec 2026, 06:35 UTC", self.progress)
        # The 18 Dec first two groups and the 19 Dec four groups both stay at A.
        self.assertIn("The first joined run, 18 Dec 2026, 23:37 UTC, returned only these on the same public event", self.steps)
        self.assertIn("first at A, then at B", self.steps)
        self.assertIn("One cold run on event A, the same known public event as the 19 Dec joined run at A, "
                      "18 Dec 2026, 23:37 UTC", self.first)
        self.assertIn("Joined run at A on 19 Dec", self.notes)
        self.assertIn("Joined run at B on 19 Dec", self.notes)
        self.assertLess(self.notes.index("Joined run at B on 19 Dec"), self.notes.index("Lower orders at A and B"))
        self.assertLess(self.notes.index("Lower orders at A and B"), self.notes.index("Joined run at A on 19 Dec"))
        self.assertLess(self.notes.index("Packet match"), self.notes.index("RustRed library link"))

    def test_b_costs_keep_their_scope_without_adding(self):
        for value in ("Event B.", "153.3 s", "157.4 s", "144,844 KiB", "about 141 MiB · target process", "2 at most",
                      "The kernel measured the target process alone",
                      "About 4.5 s of CPU ran separately in the supervising process and the receiver",
                      "It excludes the observer and the target and is not included above",
                      "about 0.73 s", "about 109.99 s", "about 17.76 s", "about 28.84 s",
                      "They are parts of the target time above and include record handling",
                      "There is no CPU split by provider", "Values are approximate",
                      "They are consecutive parts of the target time above",
                      "A and B used different recording and instrumentation, so their times are not compared",
                      "about 2.48 s of CPU on one thread at A and about 2.53 s at B",
                      "Neither is included in either joined run"):
            self.assertIn(value, self.cost)
        for value in ("153.3 s", "157.4 s", "144,844 KiB", "about 0.73 s", "about 109.99 s", "about 17.76 s",
                      "about 28.84 s", "2.48 s", "2.53 s", "4.5 s"):
            self.assertEqual(self.html.count(value), 1, value)
        # Excluded labels, the self-report and the narrower native-call interval stay out.
        for excluded in ("156.5", "156.51", "99.1", "4.468", "0.728", "153.31", "157.36", "110.0"):
            self.assertNotIn(excluded, self.html)
        # No sums of B figures with each other or with A. Intervals 0.73 + 109.99 + 17.76 + 28.84, CPU plus the
        # separate 4.5 s, the two lower runs and A plus B process figures.
        for total in ("157.32", "157.8", "161.9", "5.01", "292.7", "299.3", "296.7", "380,652"):
            self.assertNotIn(total, self.cost)
        self.assertNotRegex(self.cost, r"(?i)per (?:graph|provider|group)\s*\d|\d\s*(?:s|seconds?) per (?:graph|provider|group)")
        self.assertNotRegex(self.cost, r"(?i)\b(?:faster|slower|speed-?up|gain (?:of|was|is)|saved|saving)\b|"
                                       r"\b\d+(?:\.\d+)?\s*(?:x|×|times)\b")
        self.assertNotIn("153.3", self.progress + self.jump + self.first)


class StaleV99Guard(unittest.TestCase):
    """Fail on the v99 page and pass on the page with the corrected projection heading, the grouped offline check and the
    limits of real execution."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        ids = ["progress", "progress-jump", "progress-steps", "progress-limits", "shifted-poles", "corrected-poles",
               "offline-check", "offline-check-title", "offline-check-facts", "offline-check-conditions", "offline-link",
               "corrected-link", "engineering-summary", "engineering-summary-facts", "engineering-update",
               "engineering-update-title", "engineering-update-facts", "engineering-update-details", "progress-notes"]
        page = Sections(ids)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in ids}
        cls.name = cls.attrs["progress-jump"]["aria-label"]
        cls.summary = cls.t["engineering-summary"]
        cls.new = " ".join(cls.t[k] for k in ("offline-check", "offline-link", "engineering-update"))

    def test_projection_heading_names_the_compared_quantity_and_its_orders(self):
        self.assertNotIn("Finite one-loop input", self.html)
        self.assertIn("<li><b>Signed one-loop Born projection at the changed energy, ε⁻² to ε⁰.</b> This is the bare tree "
                      "amplitude interfered with the bare one-loop amplitude and summed over helicities", self.html)
        self.assertIn("It includes both pole orders and the finite term.", self.summary)
        self.assertIn("<li><b>Signed one-loop Born projection through ε¹.</b> The same bare projection, with its gauge part, "
                      "heavy-loop part and sum.", self.html)
        self.assertIn("The one-loop square is a separate contribution, and these 18 comparisons do not test it.", self.summary)
        # No heading or statement calls the 18 comparisons finite, renormalized, a square or verified.
        self.assertNotRegex(self.html, r"(?i)\bfinite (?:one-loop|part of the one-loop) (?:input|projection)\b|"
                                       r"renormali[sz]ed (?:one-loop )?(?:born )?projection|18 of 18 [^.]{0,80}(?:square|verified)")
        # The historical square diagnostic keeps its own limits.
        for phrase in ("matched the one-loop square and related terms in 107 comparisons",
                       "The finite bare square at the changed energy was missing", "This is no square result at changing momenta.",
                       "so the comparisons at the archived event are checks between two routes inside the project"):
            self.assertIn(phrase, self.summary)

    def test_offline_check_is_separate_dated_and_linked_from_the_top(self):
        self.assertTrue(self.t["offline-check"], "the grouped offline check is missing")
        self.assertEqual(self.t["offline-check-title"],
                         "Grouped offline check at the changed energy · 20 Dec 2026, 17:07 UTC Diagnostic")
        self.assertEqual(self.html.count('<time datetime="2026-12-20T17:07Z">'), 1)
        self.assertEqual(self.attrs["offline-check"].get("aria-labelledby"), "offline-check-title")
        o = self.order.index
        self.assertLess(o("corrected-poles"), o("offline-check"))
        self.assertLess(o("offline-check"), o("engineering-summary"))
        self.assertLess(o("engineering-summary"), o("engineering-update"))
        self.assertLess(o("engineering-update"), o("progress-notes"))
        link = self.attrs["offline-link"]
        self.assertEqual(link.get("href"), "#offline-check")
        self.assertEqual(link.get("class"), "correction-link")
        self.assertEqual(self.t["offline-link"], "Grouped offline check · stored records only · 20 Dec 2026 ↓")
        self.assertLess(o("corrected-link"), o("offline-link"))
        self.assertLess(o("offline-link"), o("fresh-title"))
        self.assertIn("Grouped offline check · 20 Dec 2026, 17:07 UTC · diagnostic", self.t["progress"])
        self.assertIn("A separate grouped offline check at the same energy on 20 Dec 2026, 17:07 UTC reassembled stored records "
                      "and agreed within the quoted errors. It is no new run and gives no new count. The count stays at 81.",
                      self.name)
        self.assertLess(self.name.index("failed on 20 Dec 2026, 13:11 UTC"), self.name.index("17:07 UTC"))
        self.assertNotRegex(self.name, r"[·;↓]|\w\.\w")

    def test_count_of_81_keeps_its_qualifier_and_the_offline_check_adds_no_count(self):
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.t["progress-jump"])
        self.assertIn("The same 81 of 87 quark graphs returned together at each of two known events, counted once. Diagnostic only",
                      self.name)
        c = self.t["offline-check"]
        for phrase in ("Same changed energy · stored records only · not blind · poles only · no values shown · no new count",
                       "This is no fresh run of 87 graphs and no increase over the earlier diagnostic coverage.",
                       "The count of the joined diagnostic stays at 81 of 87 with all its conditions.",
                       "Nothing was integrated or computed afresh.", "for 87 graph identities"):
            self.assertIn(phrase, c)
        text = self.t["progress"] + " " + self.t["progress-jump"] + " " + self.name
        self.assertNotRegex(text, r"\b(?:85|87 of 87|88|91|100|154|158|162)\b|81 \+|\+ 81|81 × 2|2 × 81")
        self.assertNotRegex(text, r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|87 graphs (?:returned|computed|evaluated)|"
                                  r"total (?:of|for) the 87|complete (?:quark|channel) result (?:is|was)")
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="progress-limits"', 1)[1].split("</ul>", 1)[0])), 6)

    def test_offline_check_keeps_its_scope_and_all_limits(self):
        c = self.t["offline-check"]
        for phrase in ("separate from the failed test and from the corrected test above",
                       "It reassembled stored records from all eight groups, for 87 graph identities, together with the lower orders.",
                       "Seven grouped contributions cover the 81 graphs, including both family-grouped replacements for the 19 graphs",
                       "The eighth is the signed packet of the six triangle graphs derived from the source.",
                       "All eight signed pole components from ε⁻⁴ to ε⁻¹ agreed within the quoted errors, at one and at three times "
                       "those errors.",
                       # v101: the record counts components that change beyond the quoted allowance.
                       "Only three of the eight components change beyond the quoted allowance when the triangles are left out, "
                       "the real part at ε⁻² and both parts at ε⁻¹.",
                       "The other five can change within that allowance and do not distinguish the triangles.",
                       "The two triangle components at ε⁻⁴, real and imaginary, are zeros only under stated conditions.",
                       "was accepted here by a strict offline check only. Its original refusal stands.",
                       "An independent reader reproduced all 75 values of the final assembly step.",
                       "On 63 of them the reported uncertainty exceeds the simple sum of the input errors"):
            self.assertIn(phrase, c)
        self.assertNotIn("Only three of the eight components change when the triangles are left out", c)
        conds = re.findall(r"<li>([^<]+)</li>", self.html.split('id="offline-check-conditions"', 1)[1].split("</ul>", 1)[0])
        self.assertEqual(conds, [
            "It is not blind. The changed energy is the same development point as in the failed test.",
            "The quoted errors come from linear error models of each producer. They are no certified bounds, and correlations "
            "between producers are not modelled.",
            "The sign of the triangle packet was checked from its record only. The ultraviolet terms at ε⁻² and ε⁻¹ were not "
            "derived again.",
            "No one-loop library ran in this check.",
            "No new numerical qualification, full cost, finite interference result or hard result follows. The failed test above "
            "stands."])
        self.assertEqual(self.attrs["offline-check-conditions"].get("aria-labelledby"), "offline-check-limits")
        # The earlier failure and the corrected test stay in full.
        self.assertIn("All three sensitive comparisons failed, even at three times the combined error estimate.",
                      self.t["shifted-poles"])
        self.assertEqual(self.html.count("The failed result stands."), 1)
        self.assertNotRegex(self.html, r"(?i)failure (?:is |was )?(?:withdrawn|reversed|superseded|resolved)|no longer fail|"
                                       r"offline check (?:replaces|supersedes)")
        self.assertNotRegex(c, r"\d\s*%|percent|\be[-+]?\d|\bpull|\bsigma\b|\bσ\b|\d\.\d|\b10\^")

    def test_limits_of_real_execution_keep_their_scopes(self):
        u = self.t["engineering-update"]
        self.assertEqual(self.t["engineering-update-title"], "Engineering update · to 20 Dec 2026, 17:23 UTC")
        self.assertEqual(self.html.count('<time datetime="2026-12-20T17:23Z">'), 1)
        self.assertIn("Engineering update · to 20 Dec 2026, 17:23 UTC", self.t["progress"])
        for phrase in (
                "Limits of real execution · diagnostics at the named events only · no graph credit · no values shown",
                # source derivation, controls, replay and review kept apart
                "gives the phase opposite to the one assumed in the single-role triangle calculation above, and two inverse powers "
                "of the top mass, one from each amplitude",
                "The same work ran 19 guard controls and a clean replay from the source.",
                "The grouped offline check above used its record without rereading the source.",
                "One core measured 430.1 s wall at the changed energy, with 9.1 s setup and 416.6 s in the coefficient stage,",
                "and 1457.2 s wall at the projected 500 GeV event, with 9.4 s setup and 1441.3 s in the coefficient stage.",
                "At the 500 GeV event the errors of the leading components are unavailable",
                # primary comparison through the first positive order
                "comparison for the bare one-loop Born projection through ε¹ at four events, the changed energy included",
                "All 1,632 signed comparisons met their stated allowance.",
                "Individual helicities reuse the error of the program total, the uncertainty condition fails for the heavy-loop "
                "rows, and one error figure moved by one floating-point step with all values unchanged.",
                "The two sides still share numerators, the projection and the normalization.",
                "The four earlier misses at exact-zero references stay on record.",
                # lower side
                "four strict misses in 256 checks, all in the real part of the renormalized one-loop square at ε⁻³",
                "Each is a rounding residual against an exact-zero reference with zero allowance.",
                "This is no general qualification of the lower side or of the square.",
                # restart and stopping
                "The earlier failed restart stays on record.",
                "verified the corrected driver on two real completed jobs, with the interrupted work charged",
                "All 150 slots were checked offline, and not all of them were computed afresh.",
                "A fresh complete assembly, error coverage and reliable execution remain open.",
                "a caller returned after 8.1 s, past its 3 s limit, with no typed failure, and recorded a shorter time than elapsed",
                "Proper stopping, input identity and accounting need verification before a fresh complete run.",
                "Per-step times are no complete evaluation, and no complete timing exists for the whole channel.",
                # details
                "supports the first 11 of its 111 starting rows only",
                "Six of these are sensitive to the sign of the causal prescription, and no root-normalized row was checked.",
                "Initial numerical data, physical continuation and transport still have gaps.",
                "New tests detect the five earlier top-line errors. Checks with the real packet reader and wrapper are outstanding.",
                "The two earlier misses of longitudinal error estimates stay on record.",
                "The grouped eleven-graph discrepancies and the one-core timing limits above are unchanged."):
            self.assertIn(phrase, u)
        self.assertIn('<details class="progress-more" id="engineering-update-details">', self.html)
        for value in ("430.1 s", "416.6 s", "1457.2 s", "1441.3 s", "1,632", "8.1 s"):
            self.assertEqual(self.html.count(value), 1, value)
        # No sums, ratios, projections of times or general claims.
        self.assertNotRegex(u, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×)\b|\bratio\b|\bfaster\b|\bslower\b|speed-?up|per graph|extrapolat|"
                               r"\bwould\b|\bwill\b|full[- ]run time|general (?:lower|square) qualification (?:is|was) (?:met|reached)")
        self.assertNotRegex(u, r"\d\s*%|percent|\b1/4\b")

    def test_stale_claims_are_reconciled_and_glossed(self):
        progress = self.t["progress"]
        self.assertNotIn("Next come internal checks for the eight that catch deliberately inserted errors", progress)
        self.assertIn("Internal checks for the eight now catch the five earlier inserted errors, and their checks with the real "
                      "packet reader and wrapper are outstanding.", progress)
        self.assertNotIn("104 mutation checks", self.html)
        self.assertIn("ran 208 paired mutation checks with deliberately altered inputs and passed 54 further checks", self.summary)
        self.assertIn("A structural zero is an order that vanishes by construction or by proof, and a residual is a small "
                      "numerical remainder of the arithmetic.", self.summary)
        self.assertIn("The archived record also comes from the project’s own earlier code.", self.summary)
        self.assertIn("No independent positive-order check exists.", self.summary)

    def test_plain_words_and_no_internal_codes(self):
        text = self.new + " " + self.name
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet|despite)\b")
        self.assertNotRegex(text, r"(?i)\b(?:aa\d+|a49\w\d+|hh\d+|pp\d+|mm\d+|q11|q36|topline8|topside6|triangle6|penta4|mixed8|"
                                  r"crossline8|E_delta_s|P500|S0|S24|C3|T1|U1|o4a|Track5|archive|json|private|receipt|task|token|"
                                  r"ledger|grant|claude|opus|astra|gpt|ninjars|oneloopmaster|TIRust)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b")
        self.assertNotRegex(text, r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|estimated|validat\w*|certified result)\b")
        self.assertEqual(self.html.count("Claude Opus 5.5"), 3)

# v117: one block on the 87 quark graphs opens the section, a link at the top leads to it and three dated notes mark the overtaken
# leads. All five are whole lines, so taking them out gives the exact v116 page, and every older guard reads that rebuild.
V116_INDEX_SHA256 = "8137f9bc6db9610b17de2ed15a8f35dbdc4fbc241a0a7d3649f297635d9fba21"
V117_RE = re.compile(r' *<section class="quark-status" id="quark-status".*?\n          </section>\n'
                     r'| *<p class="overtaken" id="(?:fresh|sources|count)-overtaken">[^\n]*\n| *<a class="status-link" id="status-link"[^\n]*\n', re.S)
V117_GROUPS = [36, 8, 8, 6, 11, 6, 8, 4]
V117_STATES = {"agrees": '<span class="state diagnostic">Agrees</span>', "open": '<span class="state open">Under way</span>'}
# v118: every graph has an agreeing second derivation. The three pole numbers, the limits and the totals of the block are fixed here,
# because an audit found that a swapped number, a removed limit or a wrong total passed every test.
V118_POLES = [("1/ε³", "6 × 10⁻¹⁵"), ("1/ε²", "3 × 10⁻¹¹"), ("1/ε", "8 × 10⁻¹¹")]
V118_LIMITS = (  # v119: the shared inputs and the open points below follow the comparison with published numbers
    "The comparison is made for the sum of each group, not graph by graph.", "The acceptance rule was fixed before the second values of five of the eight groups were final. The other three already had theirs.",
    "In six of the eight groups each graph was left out once and given the wrong sign once.", "it differs by at most 1.1 parts in 100,000 at all four earlier events, inside the estimated errors.",
    "Taken by its letter the rule is not met, because it also asks for agreement at pole orders where a group has no pole.",
    "The reading for those orders was written after the values existed.",
    "Its writer had not seen the second values of three groups and knew the first findings of the review on the other five.",
    "A mistake that nobody has noticed is not part of it.",
    "This test uses only the second values.", "divided by the value of the largest group and rounded up.",
    "One zero there comes without an error, so that order is judged with the other errors.", "For the 42 non-zero graphs of the first two groups this was done later, in the program for all graphs and at one earlier event only. There too the test found all of these faults.",
    "A factor common to all groups and the prediction stays hidden, and the test says nothing about the finite part.",
    "this comparison tests them only to the accuracy of the first.",
    "Both calculations share the reading of the conventions, the list of the 87 graphs, the tree, the light-quark bubble and the constants of renormalisation and infrared subtraction. "
    "A mistake there would not show between the two.",
    "The published numbers now test the conventions, the list of graphs and the constants of renormalisation, but only in the sum and only to the accuracy given above.",
    "They do not test the constants of infrared subtraction, our own masses, the ’t Hooft–Veltman scheme that we use there, or single groups and graphs.",
    "At four earlier events both calculations of every group agree through the finite part.", "The acceptance rule is not met by its letter, only with a reading that was written after the values existed.",
    "At 1/ε⁴ no group has a pole.", "With that reading the three events with changed momenta pass.",
    "It cannot see a changed normalisation of the finite order in the two groups “One gluon with both ends on the top line” and “Gluon that splits into two”.",
    "In the first two groups of the table their stated errors leave out the rounding of the printed digits, which does not change the finite coefficient.",
    # v120: what is checked apart, what is not, and the older test over 120 events with its limits
    "Other calculations of our own agree for the on-shell constants, the infrared constants, the tree, the light-quark bubble and, at one known event only, the product of one-loop amplitudes.",
    # v121: the check of the shared inputs is not passed, its open points, and what no number shows
    "Our check of these found no wrong input, but it is not passed.", "First, one number of the renormalisation misses our limit by a factor of about 1.4, and only a new independent value can settle it.",
    "The limit that one number of the renormalisation misses is 1 part in 10¹⁰ of two times the summed squared tree times the loop factor 1/(16π²)².",
    "Second, the first round of planted faults was not passed, and all must be run again with version 4 and the repaired comparison program.",
    "Third, the product of one-loop amplitudes still needs a check with explicit spins and colours by somebody who wrote neither side.",
    "In the first round the comparison program stopped nine of ten planted faults, two only as incomplete and two only because the program for all graphs refused itself. It missed the exchange of two printed parts.",
    "An exchange of the two beams inside the symmetric contraction of the group of 36 graphs changes no number.",
    "A common multiple of the tree in both calculations would be seen only at the 500 GeV event and, if it is large enough, at the three published points, not at the new events.",
    "One colour part at one point of the paper below differs by 3.6 summed errors, or 2.4 with half a printed unit added. The cause is not known.",
    # v121: the claim, its limit at 3 times the threshold, the fault, and the condition that is not met
    "The comparison is incomplete, and agreement is claimed only for the comparisons listed as conclusive.", "We make no statement above 3 times the threshold energy.",
    "For one group of eight graphs our independent values are not precise enough at 1.7, 6 and 12 times the threshold energy.", "some stated errors of the independent values are substitute estimates and can be too small, also where the comparison was judged.",
    "Our comparison program had a fault. Its first and its corrected verdict are both given.", "Two audits missed the fault, with a repair between them.", "the coordinator read it only after events 1, 6 and 9 were opened.",
    "the coordinator and the author of the repair knew the first result there before the repair.", "The counter of full recalculations never counts.",
    # v121, audit: what an independent reader found missing
    "For the six graphs the same can happen without a warning.", "two runs of the independent program failed their own checks and were replaced by finer ones before the comparison.",
    "At six of the nine events the scale for judging errors is provisional, as the details say.", "the size against which errors are judged comes from version 3 itself and is provisional.",
    "Three of the compared numbers differ with the same sign at every event where both programs have a value.",
    "the box integrals of the top loop are seen by no sum and no pole test.", "The other 86 graphs are in none of these parts.",
    "This tests the numerics, not the formulas.", "our own condition is not met and the program is being repaired.",
    "It covers the programs for 81 graphs, without the six graphs of the light-quark triangle.", "The events and a rule were fixed before the run.",
    "In the third run, after a change to the program, its normal and its precise setting agree at all of them within the stated errors.",
    "Both settings use the same formulas, so this tests only the numerics.",
    "Outside this list, an earlier version stated errors that were 49 and 170 times too small at 2 of 24 events very close to singular configurations.",
    "The cause is repaired, and the program now refuses both events.")
# v119: the comparison with published numbers. Every sentence of it is fixed here, and no other may be added.
V119_SHARES = ["Negligible", "Negligible", "2 to 40 percent", "55 to 97 percent", "0.1 to 1 percent", "Negligible", "0.2 to 4 percent", "Negligible"]
V119_PUBLISHED = (
    "After renormalisation, the finite part of our two-loop correction with one light-quark loop agrees with the paper arXiv:2402.03301 at its three points, which have another Higgs mass.",
    "The differences are 0.3, 0.3 and 0.1 percent.",
    "Counting also the three colour parts and the term with an added top-quark loop, 14 of 15 values agree within three times the summed errors.",
    "One colour part at one point is off by 3.6, and the rule allows one such value.",
    "The rule was written before our values at these points existed.", "Its author, the coordinator of the calculations, had seen the published numbers.",
    "The paper also gives values before renormalisation.", "They agree only with a factor S_ε², the square of the usual factor (4π)^ε exp(−γε).",
    "Our prediction had left it out because of a wrong sentence in the coordinator’s brief.",
    "As our prediction was labelled, 36 of the 51 non-zero values before renormalisation disagree, and the rule is not met.",
    "The factor was looked for and found only after the published numbers were open, because the values did not fit.", "With it all 51 agree, and only then is the rule met.",
    "Three points at another Higgs mass teach nothing about other regions, such as near a threshold.",
    "The comparison tests the programs of the second values.",
    "Our own stated errors are far smaller than the paper can test.",
    "An error of less than about 1 percent in one group, or errors of two groups that cancel, can stay hidden.")
# v121: these sentences on the published numbers moved from the open part to the closed details. Each has to stand there, with its numbers. Only the words that pointed to a neighbouring sentence changed.
V121_MORE = ("More on the published numbers.", "The three differences after renormalisation are 1.0, 1.2 and 0.1 times the sum of both errors, and nearly all of that error is the one printed in the paper.",
    "Leaving out any of the eight groups, or turning its sign, would have shown.", "Our values were fixed before another worker opened the published ones and compared.",
    "By their own statement, the workers behind our values had not opened them.",
    "A second worker, not told our answer, derived the missing factor from the paper, which implies the loop measure but does not write it down.",
    "The agreement after renormalisation does not depend on the factor.", "The programs of the first values agree with those of the second at our own masses.")
# v120, v121: the full text of the lead, the open points, the test at new events, the fault, the stability test with its times, the conditions and the shared inputs. The words stand here
# once more, so a removed limit, an added sentence or a changed number is found. The text on the new events follows the signed plan.
V120_BOXES = {
    "lead": ('<p class="quark-lead">',
        "Our calculations cover 85 of the 87 two-loop graphs with one light-quark loop, the other 2 are exactly zero, and a second derivation agrees for every group at four earlier events, with 0 graphs open.",
        "The comparison at nine new events is incomplete, because independent values are missing or not precise enough at six of them, and our comparison program had a fault.",
        "This is no physical result and adds no approved graph."),
    "open points": ('<div id="quark-missing">',
        "Missing for an established quark result The audit of version 4 of the program, which is running.",
        "Better independent values for the gaps, from one new program.",
        "They count only at further new events.",
        "A full test of version 4 at all old events and at a new list.",
        "The open points of the shared inputs, named below.",
        "A decision to adopt the result.",
        "The errors so far are estimates, not bounds."),
    "test at new events": ('<div class="pole-check" id="quark-new">',
        "Test at new events: incomplete Incomplete is not a pass.",
        "We compared version 3 of our program for all graphs with other programs of our own.",
        "The full sum could be judged at three of the nine events, none of them near a threshold.",
        "New event Energy / threshold energy Not judged 1, 2, 8 1.5, 2.6, 3.0 Nothing 3, 5, 6 1.0, 1.4, 2.0 Lower orders and the sum 4, 7 1.7, 6 Lower orders and the sum, the group of 11 graphs, the eight graphs with one gluon on the top line 9 12 As at 4 and 7, and the six graphs with a gluon that splits into two Claim and its limit.",
        "The independent values for everything named in the last column are missing or not precise enough.",
        "The comparison is incomplete, and agreement is claimed only for the comparisons listed as conclusive.",
        "These are the ones that the table does not name, up to three times the threshold energy.",
        "Agreement means within three times the summed errors and within one part in a thousand.",
        "Numbers that are exactly zero are not counted.",
        "For one group of eight graphs our independent values are not precise enough at 1.7, 6 and 12 times the threshold energy.",
        "We make no statement above 3 times the threshold energy.",
        "Reasons for the gaps.",
        "The independent program for the lower orders refused five nearly planar events and stopped at event 9.",
        "For the group of 11 graphs the independent program failed its own checks.",
        "For the groups of eight and six graphs the independent values were too imprecise.",
        "Only the gaps of the eight graphs at events 7 and 9 were expected.",
        "For the eight graphs some stated errors of the independent values are substitute estimates and can be too small, also where the comparison was judged.",
        "For the six graphs the same can happen without a warning.",
        "In another group, two runs of the independent program failed their own checks and were replaced by finer ones before the comparison."),
    "fault": ('<div id="quark-fault">',
        "Fault of the comparison program Our comparison program had a fault.",
        "Its first and its corrected verdict are both given.",
        "Not compared.",
        "It read four printed parts of the totals and compared them with nothing, so a planted exchange of two of them went unnoticed.",
        "Both verdicts.",
        "At events 1, 6 and 9 the first and the corrected version both find nothing that stops the test.",
        "That is not a pass.",
        "Only the corrected version compared all nine events, and its verdict is incomplete.",
        "Found late.",
        "Two audits missed the fault, with a repair between them.",
        "A report had asked for this check, but the coordinator read it only after events 1, 6 and 9 were opened.",
        "So the coordinator and the author of the repair knew the first result there before the repair.",
        "A limit on the printed errors was also added only then.",
        "A third audit allowed the repaired program with limits.",
        "Second fault.",
        "The counter of full recalculations never counts.",
        "In the records we count at most one, and the limit is six.",
        "This repair waits for the next round."),
    "stability": ('<div id="quark-stability">',
        "Stability at 120 fixed events What was compared.",
        "Version 3 with itself, in a faster and a finer setting.",
        "Two settings of the same program agree for all groups of graphs and for the sum.",
        "The program refused the 8 extreme events that it should refuse.",
        "This tests the numerics, not the formulas.",
        "At 11 events the second setting was not the finer one for the light-quark triangle.",
        "Own condition not met.",
        "One lower-order number that is exactly zero had a stated error that was too small.",
        "The result does not change, but our own condition is not met and the program is being repaired.",
        "Version 4 holds the repair.",
        "Time.",
        "In the faster setting an event takes 3.2 seconds on one core in the median, 27.4 seconds or less for 95 percent of the 112 accepted events, and 179 seconds at worst."),
    "conditions": ('<div class="pole-check" id="quark-scope">',
        "What the test is about Quantity.",
        "The part of the two-loop correction to q q̄ → t t̄ H with one light-quark loop.",
        "It is the two-loop amplitude times the tree, and the product of one-loop amplitudes.",
        "85 graphs are computed and two are exactly zero.",
        "We use the ’t Hooft–Veltman scheme, minimal infrared subtraction and a scale equal to the top mass.",
        "Internal support only.",
        "This holds for the product of one-loop amplitudes, the infrared constants, the ε² term of the light-quark bubble and the change of scale.",
        "At the four earlier events the product of one-loop amplitudes is between −84 and +134 percent of the total.",
        "Open difference.",
        "One colour part at one point of the paper below differs by 3.6 summed errors, or 2.4 with half a printed unit added.",
        "The cause is not known.",
        "Not covered.",
        "Narrow strips at the edges of the tested range, a pair at its threshold in a nearly planar event, a forward particle at a threshold, and a slow pair flying along the beam.",
        "Finite parts.",
        "The program has no test of its finite parts from inside.",
        "They rest on the comparison with the other programs.",
        "Status.",
        "No physical result is adopted."),
    "one program": ('<p class="quark-note" id="quark-program">',
        "Changes to the program.",
        "The program for all graphs was changed two times after failures in its own stability test, before the comparison at the new events."),
    "shared inputs": ('<div id="quark-shared">',
        "Inputs that both calculations share Not established.",
        "Both calculations share the reading of the conventions, the list of the 87 graphs, the tree, the light-quark bubble and the constants of renormalisation and infrared subtraction.",
        "A mistake there would not show between the two.",
        "Our check of these found no wrong input, but it is not passed.",
        "Three points are open.",
        "First, one number of the renormalisation misses our limit by a factor of about 1.4, and only a new independent value can settle it.",
        "Second, the first round of planted faults was not passed, and all must be run again with version 4 and the repaired comparison program.",
        "Third, the product of one-loop amplitudes still needs a check with explicit spins and colours by somebody who wrote neither side.",
        "Not visible in numbers.",
        "An exchange of the two beams inside the symmetric contraction of the group of 36 graphs changes no number.",
        "Only reading the source can show it, and the reading found it right.",
        "Not covered.",
        "A common multiple of the tree in both calculations would be seen only at the 500 GeV event and, if it is large enough, at the three published points, not at the new events."),
    "gluon channel": ('<p class="quark-note" id="quark-gluon">',
        "Gluon channel.",
        "The list holds 443 graphs, of which 407 can contribute: 357 have only a light quark loop, and 50 have a light and a top loop.",
        "A first full sum exists, at 500 GeV only, and a second calculation is under way.",
        "Done are 33 products of one-loop parts and the 50 with a top loop.",
        "The 50 pass our internal tests and are being audited, but the box integrals of the top loop are seen by no sum and no pole test.",
        "Four parts are running: light bubbles on one gluon (48 graphs), light triangles (78), light boxes (18) and massless vertices (94).",
        "The other 86 graphs are in none of these parts.",
        "In the products six numbers differ from the first calculation by about one part in 10¹³.",
        "Its integration rule cuts off small end pieces, and its stated error was 6 to 12 times too small there.",
        "An audit found the new values right, with the result “use with limits”.",
        "Ward sums and poles do not see a finite error in the transverse part, so second finite values are still needed.")}
# v120b: the three dated notes outside the block, word by word. Two graphs are exactly zero, so none says "all 87".
V120_NOTES = {
    "fresh note": ('<p class="overtaken" id="fresh-overtaken">',
        "Overtaken on 22 Dec 2026.", "The 77 and the missing graphs below show the state of 18 Dec 2026.",
        "As of 23 Dec 2026 our calculations cover 85 of the 87 quark graphs at three events with changed momenta, and the other two are exactly zero.",
        "The sum is still not approved.", "See where the 87 quark graphs stand ."),
    "sources note": ('<p class="overtaken" id="sources-overtaken">',
        "Overtaken on 22 Dec 2026.", "The next paragraph is kept as it was.",
        "A second derivation of the eleven graphs agrees with our program at two events through the finite part, in the same scheme for the light-quark current.",
        "It did not examine the other calculation named there, so the cause of that difference stays unsettled.", "Since 23 Dec 2026 the quark calculation has a measured time, given above."),
    "count note": ('<p class="overtaken" id="count-overtaken">',
        "Overtaken on 22 Dec 2026.", "The count of 81 and the six missing triangle graphs below describe joined runs at two events up to 20 Dec 2026.",
        "As of 23 Dec 2026 our calculations cover 85 of the 87 quark graphs at three events with changed momenta, and the other two are exactly zero.",
        "One program computes the 85 graphs.", "See where the 87 quark graphs stand .")}
# The one sentence outside the block and the notes that is no longer true for the quark graphs: new text and old text. The old text is put back for every older guard.
V120_OUTSIDE = ("A general program for both channels that accepts changing momenta is still missing.",
                "A general program that accepts changing momenta is still being built.")
# Words and numbers that would turn the unfinished comparison into a pass. They may not enter through the text above either.
V120_PASS = r"(?i)\d|\b(?:agree\w*|match\w*|pass\w*|succe\w*|validat\w*|confirm\w*|proven|proves?|consisten\w*|established|within|blocks?|differ\w*|percent)\b"
# v121: the comparison ended incomplete. These sentences of the box may hold numbers or a word of V120_PASS, because the signed plan allows them. No other may.
V121_ALLOWED = ("Incomplete is not a pass.", "We compared version 3 of our program for all graphs with other programs of our own.",
                "The comparison is incomplete, and agreement is claimed only for the comparisons listed as conclusive.", "Agreement means within three times the summed errors and within one part in a thousand.",
                "For one group of eight graphs our independent values are not precise enough at 1.7, 6 and 12 times the threshold energy.", "We make no statement above 3 times the threshold energy.",
                "refused five nearly planar events and stopped at event 9.", "For the group of 11 graphs the independent program failed its own checks.", "Only the gaps of the eight graphs at events 7 and 9 were expected.")
# Never in the lead, the box on the new events, the fault or the link, also not in an allowed sentence: a word of success, a count of comparisons, the size of a difference.
V121_NEVER = r"(?i)\b(?:validat\w*|confirm\w*|proven|proves?|succe\w*|consisten\w*|established|blocks?|percent|(?:all|\d+|\w+) (?:comparisons|components) (?:agree|pass)\w*|passed)\b|\d+ (?:of|/) \d+|10[⁻⁰¹²³⁴-⁹]"
V121_EVENTS = [("1, 2, 8", "1.5, 2.6, 3.0", "Nothing"), ("3, 5, 6", "1.0, 1.4, 2.0", "Lower orders and the sum"),
               ("4, 7", "1.7, 6", "Lower orders and the sum, the group of 11 graphs, the eight graphs with one gluon on the top line"), ("9", "12", "As at 4 and 7, and the six graphs with a gluon that splits into two")]
V121_ROW = r'<tr><th scope="row">([^<]*)</th><td data-label="Energy / threshold energy">([^<]*)</td><td data-label="Not judged">([^<]*)</td></tr>'
V121_JUDGED = ["12 × threshold", "12 × threshold", "3 × threshold, not at 1.7", "6 × threshold", "3 × threshold, not at 1.7", "12 × threshold", "12 × threshold", "12 × threshold"]
V120_IDS = ["quark-status", "quark-status-title", "quark-agree", "quark-zero", "quark-open", "quark-new", "quark-verdict", "quark-events", "quark-now", "quark-missing", "quark-fault", "quark-stability", "quark-scope", "quark-groups", "quark-review",
            "quark-program", "quark-published", "quark-poles", "quark-pole-limits", "quark-shared", "quark-details", "quark-gluon"]
# Everything else a reader sees in the block, without the texts fixed above and the published part: the table, the review, the pole test, the shared inputs and the details.
V120_REST_SHA256 = "a50bda8c243adc47c719dac6fbb8deaee7d087ea332813d6c1d217d74daa6c2c"
V120_DETAILS = '            <details class="progress-more" id="quark-details">\n              <summary>'
V119_RE = re.compile(r' *<div id="quark-published">\n.*?\n            </div>\n(?=            <div class="quark-facts">\n)', re.S)
V117_ROW = re.compile(r'<tr data-second="(\w+)"><th scope="row">([^<]+)</th><td data-label="Graphs"><b>(\d+)</b><span class="quark-cells" '
                      r'aria-hidden="true">((?:<i></i>)+)</span></td><td data-label="Second derivation">(.*?)</td>')
# Event labels, group codes, paths and links of the internal records.
V117_INTERNAL = r"(?i)\b(?:P500|E[A-F]|q36|q11|mixed8|topline8|topside6|triangle6|crossline8|penta4|sha256|receipts?|token|licen[cs]e|account)\b|/\w+/|https?:"


def v120_box(block, name):
    """The parts of a page block that show one fixed text, without comments. Exactly one is allowed."""
    start = V120_BOXES[name][0]
    end = "</p>" if start.startswith("<p") else "\n            </div>" if start in ('<div class="pole-check" id="quark-new">', '<div class="pole-check" id="quark-scope">') else "\n              </div>"
    return re.findall(re.escape(start) + r".*?" + re.escape(end), re.sub(r"(?s)<!--.*?-->", "", block), re.S)


def v120_problems(link, block):
    """Name every fixed text that is changed, and every other word on the new events."""
    bad, rest = [], re.sub(r"(?s)<!--.*?-->", "", block)
    for name, (_, *sentences) in V120_BOXES.items():
        parts = v120_box(block, name)
        if [v106_plain(p) for p in parts] != [" ".join(sentences)]:
            bad.append(name)
        for part in parts:
            rest = rest.replace(part, "")
    said = " ".join(V120_BOXES["test at new events"][1:])
    if any(said.count(x) != 1 for x in V121_ALLOWED) or said.count(" ".join(map(" ".join, V121_EVENTS))) != 1:
        bad.append("pass word")
    for x in (" ".join(map(" ".join, V121_EVENTS)), *V121_ALLOWED):
        said = said.replace(x, " ", 1)
    top = v106_plain(link).replace("· 23 Dec 2026", "").replace("The count of 81 below is overtaken", "")
    if re.search(V120_PASS, said + " " + top):
        bad.append("pass word")
    if re.search(V121_NEVER, top + " " + " ".join(v106_plain(p) for name in ("lead", "test at new events", "fault") for p in v120_box(block, name))):
        bad.append("never word")
    if re.findall(V121_ROW, block) != V121_EVENTS or block.count("<table") != 2:
        bad.append("table by event")
    if re.findall(r'data-label="Judged up to">([^<]*)<', block) != V121_JUDGED:
        bad.append("judged up to")
    if len(re.findall(r"(?i)\bnew\s+events?\b", v106_plain(rest))) > 1:  # only the head of the column that says how far each group was judged
        bad.append("new events elsewhere")
    if hashlib.sha256(v106_plain(V119_RE.sub("", rest)).encode("utf-8")).hexdigest() != V120_REST_SHA256:
        bad.append("other text")
    if re.findall(r'\bid="([^"]+)"', block) != V120_IDS:
        bad.append("order")
    if block.count("<details") != 1 or block.count(V120_DETAILS) != 1 or "S_ε²" in block[block.find("<details"):]:
        bad.append("details")
    if re.search(r"(?i)\ball 87\b", v106_plain(block)):  # two of the 87 are exactly zero and have no computed value
        bad.append("all 87")
    return bad


def v117_without(html):
    """Rebuild the v116 page exactly by removing the block, its link and the three dated notes, and by putting back the one older sentence."""
    return V117_RE.sub("", html).replace(*V120_OUTSIDE)


def v117_problems(html):
    """Name every rule of the block that a page breaks."""
    parts, bad = V117_RE.findall(html), []
    if len(parts) != 5 or [(p.count("22 Dec 2026"), p.count("23 Dec 2026")) for p in parts] != [(0, 1), (1, 1), (0, 1), (1, 1), (1, 1)]:
        return ["parts or date"]
    link, fresh, block, lead, count = parts
    if hashlib.sha256(v117_without(html).encode("utf-8")).hexdigest() != V116_INDEX_SHA256:
        bad.append("v116 page not restored exactly")
    if html.count(V120_OUTSIDE[0]) != 1 or V120_OUTSIDE[1] in html:
        bad.append("general program")
    if block + lead + '          <p class="progress-lead progress-current" id="sources-answer">' not in html or \
            count + '          <figure class="nest-figure" id="progress-figure">' not in html or link + '      <a class="progress-jump"' not in html or \
            fresh + '          <div class="hero-number">\n            <span class="channel" aria-label="Quark annihilation">' not in html:
        bad.append("place")
    if block.count('<time datetime="2026-12-23T08:50Z">23 Dec 2026, 08:50 UTC</time>') != 1 or not all("<b>Overtaken on 22 Dec 2026.</b>" in p for p in (fresh, lead, count)) or \
            html.count("23 Dec 2026") != 5 or re.search(r"\b(?:2[4-9]|3[01]) Dec 2026\b|23 Dec 2026, (?!08:50 UTC)|2026-12-(?:23T(?!08:50Z)|2[4-9]|3[01])", html):  # nothing after the stamp above, change both together
        bad.append("date")
    rows = V117_ROW.findall(block)
    if [int(r[2]) for r in rows] != V117_GROUPS or sum(V117_GROUPS) != 87 or block.count("<tr") != 9 + 5 or any(r[3].count("<i>") != int(r[2]) for r in rows):
        bad.append("graphs")
    if any(V117_STATES.get(r[0]) != r[4] for r in rows):
        bad.append("state and label")
    sums = {s: str(sum(int(r[2]) for r in rows if r[0] == s)) for s in V117_STATES}
    # v120: two graphs of the first group are exactly zero. They are named in its row and are not among the computed ones.
    if re.findall(r'<b id="quark-(agree|zero|open)">(\d+)</b>', block) != [("agree", str(int(sums["agrees"]) - 2)), ("zero", "2"), ("open", sums["open"])] or \
            [r[1].endswith(", two of them exactly zero") for r in rows] != [True] + [False] * 7:
        bad.append("counts")
    # v120b: one sentence of the count note may name the 85, exactly as fixed in V120_NOTES. Every other total stays 87.
    if set(re.findall(r"\b(?:[Aa]ll|the) (?:<b[^>]*>)?(\d+)(?:</b>)? (?:two-loop graphs|quark graphs|graphs)\b", link + fresh + block + lead + count.replace(" One program computes the 85 graphs. See ", " See ", 1))) != {"87"}:
        bad.append("totals")
    for note, (name, (start, *sentences)) in zip((fresh, lead, count), V120_NOTES.items()):
        if not note.strip().startswith(start) or v106_plain(re.sub(r"(?s)<!--.*?-->", "", note)) != " ".join(sentences):
            bad.append(name)
    if re.search(r"(?i)\ball 87\b", v106_plain(link + fresh + lead + count)):
        bad.append("all 87")
    if set(re.findall(r'class="quark-key" data-second="(\w+)"', block)) != {r[0] for r in rows}:
        bad.append("key of the squares")
    if re.findall(r"<dt>([^<]*)</dt><dd>([^<]*)</dd>", block) != V118_POLES:
        bad.append("pole numbers")
    if re.findall(r'data-label="Error share">([^<]*)<', block) != V119_SHARES:
        bad.append("shares")
    if any(v106_plain(re.sub(r"(?s)<!--.*?-->", "", block)).count(s) != 1 for s in V118_LIMITS):  # a sentence in a comment is not shown
        bad.append("limits")
    bad += v120_problems(link, block)
    if v106_plain(re.sub(r"(?s)<!--.*?-->", "", block[max(block.find("<details"), 0):])).count(" ".join(V121_MORE)) != 1:
        bad.append("more on published numbers")
    published = V119_RE.findall(block)
    said = v106_plain(published[0]) if len(published) == 1 else ""
    rest = re.sub("|".join(map(re.escape, V119_PUBLISHED)), "", said).split()  # only the four headings may be left
    if any(said.count(s) != 1 for s in V119_PUBLISHED) or rest != "Comparison with published numbers. Order of work. What went wrong. Limits.".split():
        bad.append("published numbers")
    if '<span><b>Comparison at new events ends incomplete</b>, the comparison program had a fault · diagnostic · 23 Dec 2026 <span aria-hidden="true">↓</span></span><small>The count of 81 below is overtaken</small></a>' not in link:
        bad.append("link")
    if set(re.findall(r'class="state ([^"]*)"', block)) - {"diagnostic", "open"} or \
            re.search(r"(?i)\b(?:validated|approved result|qualified|proven|confirmed)\b", block) or block.count("<b>Not established.</b>") != 1 or \
            "This is no physical result and adds no approved graph." not in block or "The sum is still not approved." not in fresh or \
            'UTC</time></span> <span class="state diagnostic">Diagnostic</span></h3>' not in block:
        bad.append("status")
    text = v106_plain(re.sub(r"<!--.*?-->", "", link + fresh + block + lead + count))
    if re.search(r"\d\.\d{2,}|\d[eE][-+]?\d|GeV⁻", text.replace("arXiv:2402.03301 ", "", 1)):  # the number of the paper is no value
        bad.append("values")
    if re.search(V117_INTERNAL, re.sub(r"</?\w[^>]*>", " ", "".join(parts))) or re.search(V115A_AGE, text):
        bad.append("internal words")
    return bad


class QuarkStatusGuard(unittest.TestCase):
    """The block on the 87 quark graphs keeps its sums, states, date and limits, and the page below it stays the v116 page."""

    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()

    def test_page_meets_every_v117_condition(self):
        self.assertEqual(v117_problems(self.html), [])
        self.assertEqual(v117_problems(v117_without(self.html)), ["parts or date"])

    def test_faults_are_named(self):
        for old, new, rule in (("<b>36</b>", "<b>35</b>", "graphs"), ('data-second="agrees"><th', 'data-second="open"><th', "state and label"),
                               ('<b id="quark-agree">85</b>', '<b id="quark-agree">87</b>', "counts"), ('<b id="quark-zero">2</b>', '<b id="quark-zero">0</b>', "counts"), (", two of them exactly zero", "", "counts"), ('<b id="quark-open">0</b>', '<b id="quark-open">4</b>', "counts"),
                               ('class="state diagnostic">Agrees', 'class="state open">Under way', "state and label"),
                               ("of the 87 two-loop graphs", "of the 85 two-loop graphs", "totals"), ("list of the 87 graphs", "list of the 78 graphs", "totals"),
                               ("<dd>3 × 10⁻¹¹</dd>", "<dd>8 × 10⁻¹¹</dd>", "pole numbers"), ("<dt>1/ε³</dt>", "<dt>1/ε²</dt>", "pole numbers"),
                               ('class="quark-key" data-second="agrees"', 'class="quark-key" data-second="open"', "key of the squares"),
                               ('class="state diagnostic">Agrees', 'class="state qualified">Agrees', "status"), ("<b>Not established.</b> ", "", "status"),
                               ("T08:50Z", "T08:51Z", "date"), ("23 Dec 2026, 08:50 UTC", "23 Dec 2026, 08:51 UTC", "date"), ("23 Dec 2026, 08:50 UTC", "22 Dec 2026, 22:29 UTC", "parts or date"),
                               ("A second worker", "On 23 Dec 2026 a second worker", "parts or date"), ("had a fault · diagnostic ·", "had a fault ·", "link"), ("2 to 40 percent", "0.2 to 4 percent", "shares"),
                               ("This test uses only the second values.", "<!-- This test uses only the second values. -->", "limits"), ("We make no statement above 3 times the threshold energy.", "<!-- We make no statement above 3 times the threshold energy. -->", "test at new events"), ('<span class="state diagnostic">Diagnostic</span></h3>', "</h3>", "status"),
                               ("The sum is still not approved.", "The sum is approved.", "status"), ("With it all 51 agree", "This holds at all masses. With it all 51 agree", "published numbers"), ("A second worker", "On 24 Dec 2026 a second worker", "date"), ("6 × 10⁻¹⁵", "1.2345", "values"), ("Light-quark triangle", "triangle6", "internal words"),
                               ("<b>Overtaken on 22 Dec 2026.</b>", "<b>Note, 22 Dec 2026.</b>", "date"), ("<b>530 / 530</b>", "<b>529 / 530</b>", "v116 page not restored exactly")):
            self.assertIn(old, self.html)
            self.assertIn(rule, v117_problems(self.html.replace(old, new, 1)), new)

    def test_every_limit_is_needed(self):
        block = V117_RE.findall(self.html)[2]
        for limit in V118_LIMITS:
            self.assertEqual(self.html.count(limit), 1, limit)
            self.assertIn(limit, block)
            self.assertEqual(v117_problems(self.html.replace(limit, "")), ["limits", next((n for n in V120_BOXES if limit in v106_plain(v120_box(block, n)[0])), "other text")], limit)
        first, second, third = (number for _, number in V118_POLES)
        for a, b in ((first, second), (first, third), (second, third)):
            swapped = self.html.replace(f"<dd>{a}</dd>", "<dd>#</dd>").replace(f"<dd>{b}</dd>", f"<dd>{a}</dd>").replace("<dd>#</dd>", f"<dd>{b}</dd>")
            self.assertEqual(v117_problems(swapped), ["pole numbers", "other text"], (a, b))

    def test_published_comparison_keeps_numbers_faults_and_limits(self):
        part, = V119_RE.findall(self.html)
        self.assertLess(self.html.index("<h4>Missing for an established quark result</h4>"), self.html.index(part))  # v120: the open points now come first
        self.assertLess(self.html.index(part), self.html.index('<details class="progress-more" id="quark-details">'))
        self.assertNotIn("not yet made", self.html)
        for sentence in V119_PUBLISHED:
            self.assertEqual(self.html.count(sentence), 1, sentence)
            self.assertEqual(v117_problems(self.html.replace(sentence, "")), ["published numbers"], sentence)
        # Every number that a reader sees in this part, the paper number included, is changed once.
        shown = [m for m in re.finditer(r"\d+(?:\.\d+)*", part) if part.rfind("<", 0, m.start()) <= part.rfind(">", 0, m.start())]
        self.assertEqual(len(shown), 12)  # v121: the other three stand in the details, see below
        for m in shown:
            wrong = part[:m.end() - 1] + str((int(m.group()[-1]) + 1) % 10) + part[m.end():]
            self.assertIn("published numbers", v117_problems(self.html.replace(part, wrong)), part[m.start() - 30:m.end() + 10])
        more, = re.findall(r" *<p><b>More on the published numbers\.</b>[^\n]*\n", self.html)
        for m in re.finditer(r"\d+(?:\.\d+)*", more):
            self.assertIn("more on published numbers", v117_problems(self.html.replace(more, more[:m.start()] + "7.7" + more[m.end():])), m.group())
        for sentence in V121_MORE:
            self.assertEqual(more.count(sentence), 1, sentence)
            self.assertEqual(v117_problems(self.html.replace(more, more.replace(sentence, ""))), ["other text", "more on published numbers"], sentence)
        # The whole part, or only its paragraph on what went wrong or on the limits, cannot disappear.
        for gone in (part, *re.findall(r' *<p class="quark-note"><b>(?:What went wrong|Limits)\.</b>[^\n]*\n', part)):
            # v120: without the whole part its place in the order is missing too
            self.assertEqual(v117_problems(self.html.replace(gone, "")), ["order"] * (gone == part) + ["published numbers"], gone[:80])

    def test_unfinished_test_is_never_a_pass(self):
        block = V117_RE.findall(self.html)[2]
        for name, (_, *sentences) in V120_BOXES.items():
            part, = v120_box(block, name)
            self.assertEqual(self.html.count(part), 1, name)
            # Every piece of text between two tags, and every sentence that stands in one piece, is needed.
            pieces = {p.strip() for p in re.split(r"<[^>]+>", part) if p.strip()} | {s for s in sentences if s in part}
            self.assertGreaterEqual(len(pieces), len(sentences), name)
            for piece in pieces:
                self.assertIn(name, v117_problems(self.html.replace(part, part.replace(piece, "", 1))), piece)
            # Every number that a reader sees is changed once, the times per event among them.
            for m in re.finditer(r"\d+", part):
                if part.rfind("<", 0, m.start()) <= part.rfind(">", 0, m.start()):
                    wrong = part[:m.end() - 1] + str((int(m.group()[-1]) + 1) % 10) + part[m.end():]
                    self.assertIn(name, v117_problems(self.html.replace(part, wrong)), part[m.start() - 30:m.end() + 10])
        # Words of a pass, in the box, in the link and anywhere else in the block.
        for old, new, rule in (("Incomplete is not a pass", "Nothing failed", "test at new events"), ("Test at new events: incomplete</h4>", "Test at new events: passed</h4>", "never word"), ("new events is incomplete, because", "new events is complete, although", "lead"), ("a second derivation agrees for every group", "a second derivation confirms every group", "never word"),
                               ("The full sum could be judged at three of the nine events", "The full sum agrees at all nine events", "test at new events"), ("These are the ones that the table does not name, up to three times the threshold energy.", "These are 938 of 1352 components.", "never word"), ("These are the ones", "They are confirmed. These are the ones", "never word"),
                               ("Comparison at new events ends incomplete</b>", "Comparison at new events agrees</b>", "link"), ("Comparison at new events ends incomplete</b>", "Comparison at new events agrees</b>", "pass word"),
                               ("the first and the corrected version both find nothing that stops the test", "the first and the corrected version are both passed", "never word"),
                               # v121: the limit of the claim, the table by event and the column by group
                               (" We make no statement above 3 times the threshold energy.", "", "limits"), ("above 3 times the threshold", "above 12 times the threshold", "test at new events"), ("The claim above still ends at 3 times", "The claim above ends at 12 times", "other text"),
                               ('<th scope="row">3, 5, 6</th>', '<th scope="row">3, 5</th>', "table by event"), ('data-label="Not judged">Lower orders and the sum</td>', 'data-label="Not judged">Lower orders</td>', "table by event"), ("the group of 11 graphs, the eight graphs with one gluon on the top line</td>", "the group of 11 graphs</td>", "table by event"),
                               ("3 × threshold, not at 1.7", "3 × threshold", "judged up to"), ("6 × threshold", "12 × threshold", "judged up to"),
                               # The fault of the comparison program cannot leave the link, the lead or its box, and no disclosure about it can go.
                               (", the comparison program had a fault ·", " ·", "link"), (", and our comparison program had a fault.", ".", "lead"), ("Its first and its corrected verdict are both given.", "", "fault"), ("Two audits missed the fault, with a repair between them. ", "", "fault"), (", with a repair between them", "", "limits"), ("compared them with nothing", "compared them", "fault"),
                               (" A report had asked for this check, but the coordinator read it only after events 1, 6 and 9 were opened.", "", "fault"), (" So the coordinator and the author of the repair knew the first result there before the repair.", "", "fault"),
                               (" A limit on the printed errors was also added only then.", "", "fault"), ("full recalculations never counts", "full recalculations counts", "fault"), ("at most one, and the limit is six", "none", "fault"), ("Our check of these found no wrong input, but it is not passed.", "Our check of these is passed.", "limits"),
                               # The times and the setting they belong to, and the condition that is not met.
                               ("3.2 seconds", "2.3 seconds", "stability"), ("27.4 seconds", "17.4 seconds", "stability"), ("179 seconds", "79 seconds", "stability"), ("In the faster setting an event", "An event", "stability"), ("The finer setting takes 54 seconds", "The finer setting takes 45 seconds", "other text"), ("our own condition is not met", "our own condition is met", "stability"),
                               ("so second finite values are still needed", "so all is well", "gluon channel"),
                               # v121, audit: what the independent reader added, and the texts that moved to the details
                               (" For the six graphs the same can happen without a warning.", "", "limits"), (" In another group, two runs of the independent program failed their own checks and were replaced by finer ones before the comparison.", "", "test at new events"),
                               (" At six of the nine events the scale for judging errors is provisional, as the details say.", "", "limits"), (" Three of the compared numbers differ with the same sign at every event where both programs have a value.", "", "limits"),
                               (", but the box integrals of the top loop are seen by no sum and no pole test", "", "gluon channel"), (" The other 86 graphs are in none of these parts.", "", "limits"), ("and are being audited", "and an audit", "gluon channel"),
                               (" Leaving out any of the eight groups, or turning its sign, would have shown.", "", "more on published numbers"), ("By their own statement, the workers", "The workers", "more on published numbers"),
                               ("<b>One term is new.</b>", "The programs agree at the new events. <b>One term is new.</b>", "new events elsewhere"),
                               ("<b>One term is new.</b>", "The other programs gave the same at all three. <b>One term is new.</b>", "other text"), ('data-label="Error share">Negligible', 'data-label="Error share">Negligible, also later', "other text"),
                               ("Our calculations cover", "All 87 graphs have values. Our calculations cover", "all 87"),
                               ('id="quark-details">', 'id="quark-details" open>', "details"), ('<div class="pole-check" id="quark-new">', '<div class="pole-check" id="quark-later">', "order")):
            self.assertIn(old, self.html)
            self.assertIn(rule, v117_problems(self.html.replace(old, new, 1)), new)
        for word in ("validated", "confirmed", "proven", "24 blocks", "938 of 1352", "6 × 10⁻⁷", "all comparisons agree", "2 percent"):
            self.assertRegex(word, V121_NEVER)
        for word in ("agrees", "passed", "validated", "confirmed", "within 1 percent", "24 blocks"):
            self.assertRegex(word, V120_PASS)

    def test_notes_outside_the_block_name_the_two_zeros(self):
        parts = V117_RE.findall(self.html)
        for part, (name, (_, *sentences)) in zip((parts[1], parts[3], parts[4]), V120_NOTES.items()):
            self.assertEqual(self.html.count(part), 1, name)
            pieces = {p.strip() for p in re.split(r"<[^>]+>", part) if p.strip()} | {s for s in sentences if s in part}
            for piece in pieces:
                # a note without its date stops at the older rule on parts and dates
                self.assertTrue({name, "parts or date"} & set(v117_problems(self.html.replace(part, part.replace(piece, "", 1)))), piece)
            if name == "sources note":
                self.assertIn(name, v117_problems(self.html.replace(sentences[-1], sentences[-1].replace("has a", "has no"))))
                continue
            covered = sentences[2]
            for wrong in ("As of 23 Dec 2026 all 87 quark graphs have diagnostic values at three new events.", covered.replace("85", "87"), covered.replace("exactly zero", "missing"), covered + " All 87 agree."):
                found = v117_problems(self.html.replace(part, part.replace(covered, wrong)))
                self.assertIn(name, found, wrong)
                self.assertEqual("all 87" in found, "all 87" in wrong.lower(), wrong)
        self.assertIn("totals", v117_problems(self.html.replace("One program computes the 85 graphs.", "One program computes the 84 graphs.")))
        self.assertIn("totals", v117_problems(self.html.replace("The sum is still not approved.", "One program computes the 85 graphs. The sum is still not approved.")))
        self.assertIn("general program", v117_problems(self.html.replace(*V120_OUTSIDE)))
        self.assertIn("gluon channel", v117_problems(self.html.replace("at 500 GeV only", "at all events")))


if __name__ == "__main__":
    unittest.main()


class StaleV93Guard(unittest.TestCase):
    """Fail on the v93 page and pass on the page with 81 of 87 graphs at two known events as a diagnostic."""

    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()
        page = Sections(["progress", "progress-jump", "progress-notes", "joined-timing", "progress-steps",
                         "progress-limits"])
        page.feed(cls.html)
        cls.order, cls.attrs = page.order, page.attrs
        cls.progress, cls.jump, cls.notes = page.joined("progress"), page.joined("progress-jump"), page.joined("progress-notes")
        cls.cost, cls.steps, cls.limits = page.joined("joined-timing"), page.joined("progress-steps"), page.joined("progress-limits")

    def test_v93_status_is_gone(self):
        for stale in ("The same <strong>77</strong> of 87", "The same 77 of 87", "05:12 UTC", "Need live producers",
                      "Six triangle and four pentabubble graphs", "What the two runs show", "10 still need live producers",
                      "for the 10 graphs", "Rebuild the packet checker independently and recheck",
                      "Joined diagnostic runs with all 77 graphs"):
            self.assertNotIn(stale, self.html)

    def test_count_of_81_carries_its_diagnostic_qualifier(self):
        self.assertEqual(re.search(r"<strong>(\d+)</strong> of 87", self.html).group(1), "81")
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.jump)
        self.assertIn("Diagnostic only, on an unreleased core version", self.attrs["progress-jump"]["aria-label"])
        self.assertRegex(self.html, r'<li class="step-event"><strong>81 <span>/ 87</span></strong><b>Returned together at each '
                                    r'of two known events · diagnostic only</b>')
        # The limits follow the count directly, before any note.
        self.assertLess(self.order.index("progress-steps"), self.order.index("progress-limits"))
        self.assertLess(self.order.index("progress-limits"), self.order.index("progress-notes"))

    def test_81_is_never_doubled(self):
        self.assertIn("counted once", self.steps)
        self.assertIn("The 81 counts once per event and is never doubled.", self.notes)
        for doubled in ("162", "81 + 81", "2 × 81", "twice 81", "81 at each event, so", "both events together"):
            self.assertNotIn(doubled, self.html)
        self.assertEqual(len(re.findall(r"<strong>81</strong>|<strong>81 <span>", self.html)), 2)

    def test_five_review_conditions_are_next_to_the_count(self):
        for condition in (
                "Diagnostic only. Not a completion, not a total and not a validation.",
                "The joined runs used an unreleased working version of the core, not the released one. The joined call "
                "path is in no released revision, so the 81 is no result of the released code.",
                "The pentabubble supplier returns stored packets at A and B. It looks up values computed beforehand and "
                "evaluates nothing when called.",
                "All values are candidates. They are not admitted or released, and this page shows none of them.",
                "At A the 77 earlier returns are reconstructions checked against their recorded checksums, because A "
                "lacks its original responses. No outside observer witnessed the runs with five suppliers.",
                "Claude Opus 5.5 reviewed this independently on a separate account and passed it for display as a "
                "diagnostic, with these limits."):
            self.assertIn(condition, self.limits)
        self.assertNotRegex(self.progress + self.jump, r"(?i)\brandom\b|held-out|\bgeneral (?:result|event|momenta)\b|"
                                                       r"\bvalidated\b|\badmitted values? (?:of|are|is) \d")

    def test_named_scopes_and_dates(self):
        for phrase in ("The first joined run, 18 Dec 2026, 23:37 UTC, returned only these on the same public event",
                       "Joined run at A · 19 Dec 2026, 02:33 to 02:35 UTC", "Joined run at B · 19 Dec 2026",
                       "Five suppliers at B and A · 19 Dec 2026, 22:31 and 22:33 UTC",
                       "Independent repeat · 20 Dec 2026, 06:27 to 06:32 UTC",
                       "Engineering evidence · 20 Dec 2026, 06:35 UTC", "530 / 530", "one fixed 500 GeV event",
                       "Graph totals stay at 2,935 / 4,482", "The four pentabubble graphs. A fifth supplier",
                       "a check between two routes inside the project and no outside reference",
                       "The quoted errors are bounds, not standard deviations",
                       "The six triangles are not expected to contribute at these two orders",
                       "The lower pole orders cannot be closed without the triangles",
                       "No complete triangle result exists at a real event", "has not yet been reviewed independently",
                       "The coefficients that combine these integrals are not checked",
                       "because the core never treats a missing group as zero"):
            self.assertIn(phrase, self.progress)

    def test_new_costs_keep_their_scope_without_adding(self):
        for value in ("149.9 s", "151.9 s", "141.7 s", "143.0 s", "37,438 s", "74,783 s"):
            self.assertEqual(self.html.count(value), 1, value)
            self.assertIn(value, self.cost)
        for phrase in ("these times exclude computing the pentabubble values", "including its checks and a stopped first attempt",
                       "including the archived comparison", "These figures have different scopes and are not added"):
            self.assertIn(phrase, self.cost)
        # Sums of the two runs, of the two jobs and of any run with a job never appear.
        for total in ("291.6", "294.9", "112,221", "112221", "37,587", "74,932", "times faster"):
            self.assertNotIn(total, self.cost)
        self.assertNotRegex(self.cost, r"(?i)per (?:graph|supplier|event)\s*\d|\d\s*(?:s|seconds?) per (?:graph|supplier)")
        self.assertNotRegex(self.cost + self.progress, r"(?i)\bgain (?:of|was|is)\b|\bspeed-?up (?:of|was|is)\b")



class StaleV95Guard(unittest.TestCase):
    """Fail on the v95 page and pass on the page with the separate, conditional triangle pole check."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        cls.css = (ROOT / "dashboard.css").read_text()
        page = Sections(["progress", "progress-jump", "progress-notes", "progress-steps", "progress-limits",
                         "triangle-poles", "triangle-poles-title", "triangle-poles-facts", "triangle-poles-conditions",
                         "progress-figure"])
        page.feed(cls.html)
        cls.order, cls.attrs = page.order, page.attrs
        cls.progress, cls.jump, cls.notes = page.joined("progress"), page.joined("progress-jump"), page.joined("progress-notes")
        cls.steps, cls.limits = page.joined("progress-steps"), page.joined("progress-limits")
        cls.check, cls.title = page.joined("triangle-poles"), page.joined("triangle-poles-title")
        cls.facts, cls.conditions = page.joined("triangle-poles-facts"), page.joined("triangle-poles-conditions")

    def test_check_is_separate_dated_and_placed_after_the_81(self):
        self.assertTrue(self.check, "triangle pole check is missing")
        self.assertEqual(self.title, "Triangle pole check · 20 Dec 2026, 11:38 UTC")
        self.assertIn('<time datetime="2026-12-20T11:38Z">20 Dec 2026, 11:38 UTC</time>', self.html)
        self.assertIn("Triangle pole check · 20 Dec 2026, 11:38 UTC", self.progress)
        self.assertIn("Separate from the joined runs · conditional · poles only · no values shown", self.check)
        # The 81, its review limits and the open list come first. The check follows and precedes the notes.
        for before in ("progress-steps", "progress-limits"):
            self.assertLess(self.order.index(before), self.order.index("triangle-poles"))
        self.assertLess(self.order.index("triangle-poles"), self.order.index("progress-notes"))
        self.assertLess(self.progress.index("Still needed for a complete quark result"), self.progress.index(self.title + " Separate from the joined runs"))
        self.assertNotIn("Triangle", self.jump + self.attrs["progress-jump"]["aria-label"])

    def test_count_of_81_keeps_its_qualifier_and_is_not_advanced(self):
        self.assertIn("The joined diagnostic stays at 81 of 87, and no triangle graph has returned in a joined run.", self.check)
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertEqual(re.search(r"<strong>(\d+)</strong> of 87", self.html).group(1), "81")
        name = self.attrs["progress-jump"]["aria-label"]
        self.assertIn("The same 81 of 87 quark graphs returned together at each of two known events, counted once. "
                      "Diagnostic only, on an unreleased core version.", name)
        label = re.search(r'<div class="nest" role="img" aria-label="([^"]+)"', self.html).group(1)
        self.assertIn("are counted once. Diagnostic only. 6 triangle graphs are still missing.", label)
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.jump)
        self.assertIn('<time datetime="2026-12-20T06:35Z" id="progress-time">Engineering evidence · 20 Dec 2026, 06:35 UTC</time>',
                      self.html)
        # No count reaches 87 and no count is doubled or summed with the six.
        for stale in ("87 of 87", "87 / 87", "all 87", "<strong>87", "87 returned", "87 graphs returned", "81 + 6", "6 + 81",
                      "162", "81 + 81", "twice", "both events together", "83 / 87", "83 of 87"):
            self.assertNotIn(stale, self.html)
        self.assertNotRegex(self.check, r"\b(?:85|91|154|158|162)\b")
        self.assertEqual(self.check.count("87"), 1)
        self.assertEqual(self.check.count("81"), 2)

    def test_conditional_count_and_its_interpretation(self):
        for phrase in ("A different calculation tested the six missing triangle graphs at events A and B",
                       "It combined stored coefficients and master integrals for just these six",
                       "compared their pole terms with the amounts that the earlier pole prediction leaves missing from the 81",
                       "All 16 comparisons agreed within the combined error allowance.",
                       "four pole orders, ε⁻⁴ through ε⁻¹, each with its real and imaginary part",
                       "Only six of the 16 can distinguish a nonzero signal, the real part at ε⁻² and both parts at ε⁻¹ at "
                       "each event. The other ten are consistent with zero.",
                       "The largest difference was 0.096 of its allowance, in the imaginary part at ε⁻¹ at B.",
                       "A reviewer on a separate account repeated the contraction from the same stored inputs before seeing "
                       "its output", "The reviewer had seen a qualitative summary of the expected poles",
                       "the check is not blind and is no independent validation of the stored inputs",
                       "Poles are the terms in ε⁻⁴, ε⁻³, ε⁻² and ε⁻¹"):
            self.assertIn(phrase, self.check)
        # Two events, four orders and two parts make 16. Six distinguish a signal and ten are consistent with zero.
        self.assertEqual(2 * 4 * 2, 16)
        self.assertEqual(2 * (1 + 2), 6)
        self.assertEqual(16 - 6, 10)
        self.assertEqual(re.findall(r"\b\d+(?:\.\d+)?\b", self.facts), ["16", "0.096"])
        self.assertNotRegex(self.check, r"(?i)\bblind(?:ed)? (?:check|test|review)|independent(?:ly)? validat(?:ed|es)|"
                                        r"\bvalidated\b|\bconfirm|\bproves?\b|\bverified (?:the|that|all)\b")
        self.assertNotRegex(self.check, r"\d\s*%|percent|\be[-+]\d|\bpull|\bsigma\b|\bσ\b")
        self.assertNotRegex(self.check, r"(?i)\b(?:CPU|wall|seconds?|minutes?|\d+(?:\.\d+)? ?s)\b")

    def test_conditions_and_open_issues_stay_next_to_the_check(self):
        conditions = re.findall(r"<li>([^<]+)</li>", self.html.split('id="triangle-poles-conditions"', 1)[1].split("</ul>", 1)[0])
        self.assertEqual(conditions, [
            "It is a conditional comparison of poles and verifies no amplitude.",
            "It assumes that the reduced system kept every needed term, that no coefficient below ε⁻⁴ is needed, that "
            "zeros supplied by the master-integral code are exact and that the quoted master and one-loop uncertainties "
            "suffice.",
            "The sign convention of the imaginary part has partial evidence only.",
            "The predicted amounts and this calculation share inputs.",
            "No finite term was tested.",
            "The lower-order program behind the prediction evaluates its one-loop contributions separately. Joining it "
            "with a verified full two-loop result at arbitrary momenta remains open.",
            "No complete run, new reduction, new integration or amplitude at arbitrary momenta came from this check. "
            "Graph coverage is unchanged."])
        for phrase in ("an independent review of the triangle change",
                       "a check on the unpruned reduction that every needed term is kept and no coefficient below ε⁻⁴ is needed",
                       "an independent derivation of the imaginary sign", "a repeat at a new event fixed in advance",
                       "a live evaluation of the six triangle graphs at A and B with finite terms",
                       "The independent rebuild of the packet checker with a recheck of the saved B record",
                       "the check of the packet coefficients against a second one-loop provider, also stay open"):
            self.assertIn(phrase, self.progress)
        self.assertNotIn("Neither has run yet", self.html)
        self.assertNotIn("then the six triangle graphs at A and B, compared with the amount the pole prediction leaves", self.html)
        # Every prior review limit of the 81 stays in place and unchanged.
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="progress-limits"', 1)[1].split("</ul>", 1)[0])), 6)
        for phrase in ("Diagnostic only. Not a completion, not a total and not a validation.",
                       "so the 81 is no result of the released code.", "evaluates nothing when called.",
                       "this page shows none of them.", "No outside observer witnessed the runs with five suppliers.",
                       "passed it for display as a diagnostic, with these limits."):
            self.assertIn(phrase, self.limits)

    def test_older_invented_point_test_is_kept_apart(self):
        six = re.search(r"<p><b>Six triangles\.</b>([^<]*)</p>", self.html).group(1)
        for phrase in ("An older test of a new numerator algorithm for the six triangle graphs",
                       "first complete record on the six real graphs at an invented test point", "That test remains incomplete.",
                       "has not yet been reviewed independently",
                       "It is separate from the triangle pole check at A and B, which used saved data at real events.",
                       "No complete triangle result exists at a real event."):
            self.assertIn(phrase, six)
        self.assertNotIn("No triangle result exists at a real event", self.html)
        self.assertNotRegex(six, r"\b(?:16|0\.096)\b")
        self.assertIn("Leading poles of the 81 · diagnostic only.", self.notes)
        self.assertIn("The lower pole orders cannot be closed without the triangles.", self.notes)

    def test_prior_dates_and_named_scopes_are_retained(self):
        card = self.html.split('id="fresh-title"', 1)[1].split('id="held"', 1)[0]
        self.assertIn('Science snapshot · <time datetime="2026-12-18T04:37Z">18 Dec 2026, 04:37 UTC</time>', card)
        for phrase in ("Science snapshot · 18 Dec 2026, 04:37 UTC · unchanged", "Engineering evidence · 20 Dec 2026, 06:35 UTC",
                       "Five suppliers at B and A · 19 Dec 2026, 22:31 and 22:33 UTC",
                       "Independent repeat · 20 Dec 2026, 06:27 to 06:32 UTC",
                       "Joined run at A · 19 Dec 2026, 02:33 to 02:35 UTC", "Joined run at B · 19 Dec 2026",
                       "530 / 530", "Graph totals stay at 2,935 / 4,482", "to 20 Dec 2026, 06:35 UTC"):
            self.assertIn(phrase, self.progress)
        self.assertEqual(self.html.count("06:35 UTC"), 4)
        self.assertIn("20 Dec 2026, 06:35 UTC", self.jump)

    def test_plain_words_and_no_private_identifiers(self):
        text = self.check + " " + self.notes
        self.assertNotIn(";", self.check)
        self.assertNotRegex(self.check, r":\s")
        self.assertNotRegex(self.check, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however)\b")
        self.assertNotRegex(text, r"(?i)\b(?:hh4|pp11|mm33|pp2|D1\d\d|N215|BB42|O8c|CC38|H[1-5]|frobenius|crt|json|"
                                  r"astra|private|grant|task|token|receipt|milestones?|seed)\b")
        self.assertNotRegex(self.check, r"(?i)\b(?:opus|claude|model)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:")
        self.assertEqual(self.html.count("Claude Opus 5.5"), 3)

    def test_styles_use_theme_tokens_and_narrow_layouts(self):
        rules = re.findall(r"\.pole-[\w-]+[^{]*\{([^}]*)\}", self.css)
        self.assertGreaterEqual(len(rules), 8)
        for body in rules:
            self.assertNotRegex(body, r"#[0-9a-fA-F]{3,8}\b|rgb\(")
        narrow = self.css.split("@media (max-width: 36rem)", 1)[1].split("}\n}", 1)[0]
        self.assertIn(".pole-check { padding: 12px; }", narrow)
        self.assertIn(".pole-check { border-color: CanvasText; }", self.css.split("@media (forced-colors: active)", 1)[1])


class StaleV96Guard(unittest.TestCase):
    """Fail on the v96 page and pass on the page with the grouping correction and the failed changed-energy test."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        cls.css = (ROOT / "dashboard.css").read_text()
        ids = ["progress", "progress-jump", "progress-steps", "progress-limits", "progress-notes", "grouping-correction",
               "grouping-correction-title", "grouping-correction-facts", "triangle-poles", "triangle-poles-facts",
               "shifted-poles", "shifted-poles-title", "shifted-poles-facts", "shifted-poles-review",
               "engineering-summary", "engineering-summary-title", "engineering-summary-facts", "family-timing",
               "correction-link"]
        page = Sections(ids)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in ids}
        cls.name = cls.attrs["progress-jump"]["aria-label"]
        cls.new = " ".join(cls.t[k] for k in ("grouping-correction", "shifted-poles", "engineering-summary", "family-timing"))

    def test_count_of_81_keeps_its_qualifier_and_counts_returned_graphs_only(self):
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertEqual(re.search(r"<strong>(\d+)</strong> of 87", self.html).group(1), "81")
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.t["progress-jump"])
        self.assertIn("The count says which graphs returned together and says nothing about how each was computed.",
                      self.t["progress-steps"])
        self.assertIn("The 81 of 87 at A and B counts graphs that returned together. Four of them came from stored "
                      "pentabubble values.", self.t["grouping-correction"])
        self.assertIn("The count stays at 81.", self.name)
        self.assertIn("Graph count unchanged · the 81 stays a diagnostic · no values shown", self.t["grouping-correction"])
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="progress-limits"', 1)[1].split("</ul>", 1)[0])), 6)

    def test_nineteen_are_never_subtracted_added_or_double_counted(self):
        self.assertEqual(8 + 11, 19)
        for phrase in ("An audit of the code found that 19 of the 81 were integrated separately.",
                       "Eight ran one at a time inside loops over their families, and another eleven were integrated one at "
                       "a time.", "Both of these paths are stopped."):
            self.assertIn(phrase, self.t["grouping-correction"])
        text = self.t["progress"] + " " + self.t["progress-jump"] + " " + self.name
        # 81 - 19, 87 - 19, 81 + 19, 19 + 6 and 19 + 81 never appear as counts.
        self.assertNotRegex(strip_v104(text), r"\b(?:62|68|100|25)\b|81 - 19|81 − 19|19 \+ |\+ 19\b")
        self.assertNotRegex(text, r"(?i)\b19 (?:of|/) 87\b|\b19 graphs? (?:returned|completed|computed)")
        self.assertEqual(len(re.findall(r"\b19\b(?! Dec)", self.t["grouping-correction"])), 1)

    def test_correction_and_failure_sit_next_to_the_first_count_and_are_linked_from_the_top(self):
        self.assertIn("Correction · 19 of the 81 integrated graph by graph · pole test at a changed energy failed · count "
                      "unchanged", self.t["progress-jump"])
        for phrase in ("Correction on 20 Dec 2026, 13:15 UTC.",
                       "19 of the 81 were integrated graph by graph and both of those paths are stopped.",
                       "A pole test at a changed collision energy failed on 20 Dec 2026, 13:11 UTC."):
            self.assertIn(phrase, self.name)
        self.assertNotRegex(self.name, r"[·;↓]|\w\.\w")
        link = self.attrs["correction-link"]
        self.assertEqual(link.get("href"), "#grouping-correction")
        self.assertLess(self.order.index("progress-jump"), self.order.index("correction-link"))
        self.assertLess(self.order.index("correction-link"), self.order.index("fresh-title"))
        # v98: the correction link names its own target and a second link reaches the failed test directly.
        self.assertIn("Correction to how the 81 were computed · 20 Dec 2026", self.t["correction-link"])
        self.assertEqual(self.attrs["failed-link"].get("href"), "#shifted-poles")
        self.assertLess(self.order.index("correction-link"), self.order.index("failed-link"))
        self.assertLess(self.order.index("failed-link"), self.order.index("fresh-title"))
        # The correction follows the counts directly and precedes the limits. The failed test follows the A and B
        # check at the same level and the summary follows the failure, all before the notes.
        o = self.order.index
        self.assertLess(o("progress-steps"), o("grouping-correction"))
        self.assertLess(o("grouping-correction"), o("progress-limits"))
        self.assertLess(o("triangle-poles"), o("shifted-poles"))
        self.assertLess(o("shifted-poles"), o("engineering-summary"))
        self.assertLess(o("engineering-summary"), o("progress-notes"))
        for key in ("grouping-correction", "shifted-poles", "engineering-summary"):
            self.assertEqual(self.attrs[key].get("aria-labelledby"), key + "-title")
            self.assertIn("pole-check", self.attrs[key].get("class"))
        self.assertIn('class="pole-check pole-failed" id="shifted-poles"', self.html)
        self.assertIn('<span class="state refused">Failed</span></h3>', self.html)

    def test_failed_test_is_stated_with_its_scope_and_without_values(self):
        title = self.t["shifted-poles-title"]
        self.assertEqual(title, "Pole test at a changed energy · 20 Dec 2026, 13:11 UTC Failed")
        for phrase in ("Separate from the joined runs · poles only · not blind · no values shown",
                       "A pole is the coefficient of a negative power of ε.",
                       "can be predicted from the lower orders and the remaining 81 inputs",
                       "the two sides were prepared separately for this test", "A third team then compared the recorded results.",
                       "All three sensitive comparisons failed, even at three times the combined error estimate."):
            self.assertIn(phrase, self.t["shifted-poles"])
        facts = self.t["shifted-poles-facts"]
        for phrase in ("eight signed parts, the real and imaginary parts at ε⁻⁴ through ε⁻¹",
                       "Three of the eight can distinguish a signal. All three failed, the real part at ε⁻² and both parts at ε⁻¹.",
                       "The other five were consistent with zero and gave no discrimination.",
                       "so the test was not blind"):
            self.assertIn(phrase, facts)
        self.assertEqual(3 + 5, 8)
        self.assertNotRegex(self.t["shifted-poles"], r"\d\s*%|percent|\be[-+]?\d|\bpull|\bsigma\b|\bσ\b|\d\.\d|\b10\^")
        self.assertNotRegex(self.t["shifted-poles"], r"(?i)\b(?:passed|agreed|confirm\w*|validat\w*|proves?|blind (?:check|test))\b")

    def test_source_review_and_open_caveats_stay_with_the_failure(self):
        review = re.findall(r"<li>([^<]+)</li>", self.html.split('id="shifted-poles-review"', 1)[1].split("</ul>", 1)[0])
        self.assertEqual(review, [
            "A separate review of the source code found one missing inverse power of the top mass for the dimensionless "
            "triangle rows. The original conversion at A and B has both powers.",
            "The lower-order prediction needs no global unit adjustment.",
            "The triangle calculation was then repeated with the derived two inverse powers of the top mass, using fresh "
            "arithmetic on stored inputs. The code that builds the rows supports that conversion. The earlier executable is "
            "unavailable and its build record is incomplete, so its source and any corrected prediction remain unverified.",
            "No corrected comparison, new joint total or finite interference had been verified by 20 Dec 2026, 14:16 UTC. The "
            "failed result stands.",
            "The source of the triangle calculation is not yet bound to the program that ran."])
        self.assertIn("The pole test at a changed energy has also run and failed.", self.t["progress"])
        # v99: the repeat was compared separately and the grouped replacements were checked. Both are no longer next steps.
        self.assertIn("A separate corrected comparison of the repeated triangle calculation with the unchanged prediction then "
                      "passed conditionally on the same input, with all eight signed parts.", self.t["progress"])
        self.assertIn("Independent checks of the family-grouped replacements for the eight and the eleven have run, with the "
                      "limits stated in the engineering summary.", self.t["progress"])
        self.assertNotIn("Next come an independent review of the repeated triangle calculation", self.t["progress"])
        self.assertIn("Family-grouped integration for the 19 graphs that were integrated separately", self.t["progress"])
        self.assertEqual(self.t["progress"].count("Pending"), 4)

    def test_earlier_a_and_b_check_is_retained_with_its_allowance(self):
        for phrase in ("All 16 comparisons agreed within the combined error allowance.",
                       "Only six of the 16 can distinguish a nonzero signal",
                       "The other ten are consistent with zero.",
                       "The largest difference was 0.096 of its allowance, in the imaginary part at ε⁻¹ at B. Almost all of "
                       "that allowance came from the prediction, and one-loop systematics were outside it."):
            self.assertIn(phrase, self.t["triangle-poles"])
        self.assertEqual(re.findall(r"\b\d+(?:\.\d+)?\b", self.t["triangle-poles-facts"]), ["16", "0.096"])
        self.assertIn("Triangle pole check · 20 Dec 2026, 11:38 UTC", self.t["progress"])

    def test_engineering_summary_keeps_methods_scopes_and_units(self):
        summary = self.t["engineering-summary"]
        self.assertEqual(self.t["engineering-summary-title"], "Engineering summary · to 20 Dec 2026, 16:34 UTC")
        for phrase in ("Diagnostics at the named events only · no graph credit · no values shown",
                       "with the Rust libraries ninjars and oneloopmaster recomputed it",
                       "All 18 of these 18 signed components agreed with the saved lower-order record.",
                       "shares graph generation and the Born projection", "No independent positive-order check exists.",
                       "through the first positive order at A, B and the archived event",
                       "All 204 of 204 complex comparisons agreed using the same master values. That checks coefficients only.",
                       "The positive orders of the integrals need separate tests.",
                       "has producer tests at the archived 500 GeV event and at the changed energy",
                       "the pair of groups, 14 graphs, took 178.69 s elapsed on one core",
                       "An independent check of this replacement for the 8 top-line and 6 top-side graphs",
                       "two older misses of longitudinal error estimates remain on record",
                       "An independent review completed on 20 Dec 2026, 16:32 UTC, and the error question stays open.",
                       "took 3160 s wall and 38,577 CPU-s, including coefficients, master integrals and assembly",
                       "Input problems with stale and duplicate records are open.",
                       "The 81 used stored four-graph values computed earlier.",
                       "A replay on saved files is no independent integration.",
                       "No complete timing exists for the whole channel."):
            self.assertIn(phrase, summary)
        # v100: the heading names the signed bare Born projection and its orders, never a finite part.
        self.assertIn("Signed one-loop Born projection at the changed energy, ε⁻² to ε⁰.", summary)
        self.assertNotIn("Finite one-loop input", self.html)
        self.assertNotIn("One-loop square at the changed energy.", summary)
        self.assertNotIn("after the evidence cut of the last board report", summary)
        for value in ("178.69 s", "3160 s", "38,577 CPU-s"):
            self.assertEqual(self.html.count(value), 1, value)
        # No sums, ratios or projections of these figures.
        self.assertNotRegex(summary, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×|times)\b|\bratio\b|\bfaster\b|\bslower\b|"
                                     r"speed-?up|per graph|extrapolat|\bwould\b|\bwill\b")

    def test_linked_details_keep_their_scope(self):
        details = self.t["family-timing"]
        for phrase in ("More engineering timing · to 20 Dec 2026, 13:46 UTC · named events only",
                       "at event B with one prime took 7,764 s wall and 171,160 CPU-s, including",
                       "Its record names 24 threads, and up to 28 threads were observed in the process during that run.",
                       "no value and no rational reconstruction",
                       "For the 47 primary rows, setup took 4.3 s and one warm evaluation 3.2 s at the 16+10 setting, each on one core.",
                       "All of its checks share one boundary.",
                       "the checked grouped setup took a median of 1.683 s and the reference path 2.869 s, each on one core",
                       "No inference for the full calculation follows.",
                       "held through ε⁷ at A and B only", "It assumes the master integrals and inputs as given.",
                       "earn no science credit"):
            self.assertIn(phrase, details)
        self.assertIn('<a href="#family-timing">More engineering timing ↓</a>', self.html)
        self.assertNotRegex(details, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×|times)\b|\bratio\b|\bfaster\b|\bslower\b|speed-?up")
        o = self.order.index
        self.assertLess(o("solver-followup"), o("family-timing"))
        self.assertLess(o("family-timing"), o("graphs"))

    def test_dates_are_labelled_and_stale_dates_are_absent(self):
        for stamp, count in V99_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
        for line in ("Grouping audit · 20 Dec 2026, 13:15 UTC", "Pole test at a changed energy · 20 Dec 2026, 13:11 UTC · failed",
                     "Engineering summary · to 20 Dec 2026, 16:34 UTC", "Triangle pole check · 20 Dec 2026, 11:38 UTC",
                     "Separate corrected pole test · 20 Dec 2026, 14:27 UTC · conditional",
                     "Engineering evidence · 20 Dec 2026, 06:35 UTC", "Science snapshot · 18 Dec 2026, 04:37 UTC · unchanged"):
            self.assertIn(line, self.t["progress"])
        for stamp in ("2026-12-20T13:15Z", "2026-12-20T13:11Z", "2026-12-20T14:27Z", "2026-12-20T16:34Z"):
            self.assertEqual(self.html.count('<time datetime="%s">' % stamp), 1, stamp)
        self.assertIn("The dated 77 of 18 and 19 Dec and the diagnostic 81 of 19 Dec keep their dates, counts and limits.",
                      self.t["grouping-correction"])
        self.assertIn("Not every earlier run was grouped.", self.t["grouping-correction"])
        self.assertNotRegex(self.html, r"(?i)all (?:earlier |previous )?runs were grouped|(?<!Not )every (?:earlier )?run was grouped")

    def test_plain_words_and_no_internal_codes(self):
        text = self.new + " " + self.t["progress-jump"] + " " + self.name
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although)\b")
        self.assertNotRegex(text, r"(?i)\b(?:q11|q36|q44|topline8|topside6|triangle6|penta4|mixed8|crossline8|"
                                  r"mm\d\d|pp\d\d?|hh\d\d?|a4\dr\d|a4\dd\d|E_delta_s|P500|S0|kappa|Track5|BB\d\d|"
                                  r"MM\d\d|HH\d\d?|PP\d\d?|frobenius|json|astra|opus|claude|private|grant|task|token|receipt|"
                                  r"milestones?|seed|ledger)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b")
        self.assertEqual(self.html.count("Claude Opus 5.5"), 3)

    def test_styles_use_theme_tokens_and_narrow_layouts(self):
        self.assertRegex(self.css, r"\.pole-check\.pole-failed, \.pole-check\.pole-correction \{ border-left: 4px solid var\(--refusal\); \}")
        for selector in (".jump-alert", ".correction-link"):
            body = re.search(re.escape(selector) + r" \{([^}]*)\}", self.css).group(1)
            self.assertNotRegex(body, r"#[0-9a-fA-F]{3,8}\b|rgb\(")
        self.assertRegex(self.css, r"\.correction-link \{[^}]*min-height: 44px")
        narrow = self.css.split("@media (max-width: 36rem)", 1)[1].split("}\n}", 1)[0]
        self.assertIn(".jump-alert { font-size: .84rem; }", narrow)
        self.assertIn(".correction-link {", narrow)
        self.assertIn(".jump-alert, .correction-link { color: LinkText; }", self.css.split("@media (forced-colors: active)", 1)[1])


class StaleV97Guard(unittest.TestCase):
    """Fail on the v97 page and pass on the page with the corrected one-loop observable and the grouped engineering facts."""

    @classmethod
    def setUpClass(cls):
        cls.html = (ROOT / "index.html").read_text()
        cls.css = (ROOT / "dashboard.css").read_text()
        ids = ["progress", "progress-jump", "progress-steps", "progress-limits", "grouping-correction", "grouping-correction-facts",
               "triangle-poles", "triangle-poles-facts", "shifted-poles", "shifted-poles-facts", "shifted-poles-review",
               "engineering-summary", "engineering-summary-title", "engineering-summary-facts", "family-timing",
               "correction-link", "failed-link"]
        page = Sections(ids)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in ids}
        cls.name = cls.attrs["progress-jump"]["aria-label"]
        cls.summary = cls.t["engineering-summary"]

    def test_one_loop_heading_names_the_born_projection(self):
        s = self.summary
        self.assertNotIn("One-loop square at the changed energy", self.html)
        # v100: the mandatory correction. The heading names the signed bare projection with its orders.
        self.assertIn("Signed one-loop Born projection at the changed energy, ε⁻² to ε⁰.", s)
        self.assertNotIn("Finite one-loop input", self.html)
        for phrase in ("This is the bare tree amplitude interfered with the bare one-loop amplitude and summed over helicities, "
                       "called the Born projection, which feeds the ε⁻¹ pole prediction.",
                       "It includes both pole orders and the finite term.",
                       "The gauge contribution, the heavy-loop contribution and their sum were each compared at three orders, "
                       "ε⁻² to ε⁰, in their real and imaginary parts.",
                       "All 18 of these 18 signed components agreed with the saved lower-order record.",
                       "It shares graph generation and the Born projection with the lower-order program.",
                       "The one-loop square is a separate contribution, and these 18 comparisons do not test it."):
            self.assertIn(phrase, s)
        # Three contributions, two parts, three orders.
        self.assertEqual(3 * 2 * 3, 18)
        # The 18 never sits next to the square and the square check stays pending and separate.
        self.assertNotRegex(self.html, r"(?i)one-loop squares? [^.]{0,120}\b18 of\b|\b18 of 18 [^.]{0,120}one-loop square")
        self.assertIn("A general check of the one-loop square at changing momenta is still pending. The bare one-loop projection "
                      "and the coefficient check above cover other quantities.", s)
        self.assertNotIn("18 of 18 signed parts", self.html)
        # The page title and the pending joined item keep the square as a separate double-virtual piece.
        self.assertIn("<p>Born × two-loop <span>+</span> one-loop square <span class=\"epsilon\">through ε⁰</span></p>", self.html)
        self.assertIn("The finite two-loop part, lower orders and one-loop squares joined on the same event", self.t["progress"])

    def test_failed_test_is_reachable_from_the_top_with_matching_labels(self):
        failed, corr = self.attrs["failed-link"], self.attrs["correction-link"]
        self.assertEqual(failed.get("href"), "#shifted-poles")
        self.assertEqual(corr.get("href"), "#grouping-correction")
        self.assertEqual(self.t["failed-link"], "Failed pole test at a changed energy · 20 Dec 2026 ↓")
        self.assertEqual(self.t["correction-link"], "Correction to how the 81 were computed · 20 Dec 2026 ↓")
        self.assertNotIn("Correction and failed pole test", self.html)
        o = self.order.index
        self.assertLess(o("progress-jump"), o("correction-link"))
        self.assertLess(o("correction-link"), o("failed-link"))
        self.assertLess(o("failed-link"), o("fresh-title"))
        self.assertIn('class="correction-link" id="failed-link"', self.html)
        self.assertNotIn("tabindex", failed)
        self.assertIn("Pole test at a changed energy", self.t["shifted-poles"])
        self.assertRegex(self.css, r"\.correction-link \+ \.correction-link \{ display: flex; width: fit-content; margin: 0 0 8px; \}")
        narrow = self.css.split("@media (max-width: 36rem)", 1)[1].split("}\n}", 1)[0]
        self.assertIn(".correction-link + .correction-link { margin: 0 0 6px; }", narrow)

    def test_count_of_81_stays_diagnostic_and_is_never_doubled(self):
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.t["progress-jump"])
        self.assertIn("Diagnostic only, on an unreleased core version.", self.name)
        self.assertIn("counted once", self.name)
        self.assertIn("These are prototype computations and no part of the dated 81.", self.summary)
        self.assertIn("No integration total or estimate is formed.", self.summary)
        self.assertNotRegex(self.html, r"\b162\b|\b87 (?:of|/) 87\b|81 \+ 81|81 × 2")
        self.assertNotRegex(self.t["progress"], r"(?i)\b(?:87 graphs? (?:complete|computed|returned)|total (?:of|for) the 87|"
                                                 r"finite (?:part|result|term) (?:is |was )?(?:verified|available|complete))")
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="progress-limits"', 1)[1].split("</ul>", 1)[0])), 6)

    def test_a_and_b_check_names_the_19_graph_by_graph_inputs(self):
        self.assertIn("That prediction used inputs that include the 19 graphs integrated graph by graph, as the correction "
                      "above describes.", self.t["triangle-poles"])
        lead = self.html.split('id="triangle-poles"', 1)[1].split("</p>", 2)[1]
        self.assertIn('<a href="#grouping-correction">correction above</a>', lead)
        self.assertEqual(re.findall(r"\b\d+(?:\.\d+)?\b", self.t["triangle-poles-facts"]), ["16", "0.096"])
        self.assertIn("All 16 comparisons agreed within the combined error allowance.", self.t["triangle-poles"])

    def test_failure_stays_in_full_with_the_unverified_repeat(self):
        review = re.findall(r"<li>([^<]+)</li>", self.html.split('id="shifted-poles-review"', 1)[1].split("</ul>", 1)[0])
        self.assertEqual(len(review), 5)
        self.assertEqual(review[2], "The triangle calculation was then repeated with the derived two inverse powers of the top mass, "
                         "using fresh arithmetic on stored inputs. The code that builds the rows supports that conversion. The "
                         "earlier executable is unavailable and its build record is incomplete, so its source and any corrected "
                         "prediction remain unverified.")
        self.assertEqual(review[3], "No corrected comparison, new joint total or finite interference had been verified by 20 Dec "
                         "2026, 14:16 UTC. The failed result stands.")
        for phrase in ("Three of the eight can distinguish a signal. All three failed, the real part at ε⁻² and both parts at ε⁻¹.",
                       "The other five were consistent with zero and gave no discrimination.", "so the test was not blind"):
            self.assertIn(phrase, self.t["shifted-poles-facts"])
        self.assertIn('<span class="state refused">Failed</span></h3>', self.html)
        self.assertNotRegex(self.t["shifted-poles"], r"(?i)\b(?:passed|agreed|confirm\w*|validat\w*|corrected (?:result|test) "
                                                     r"(?:passed|agrees))\b")
        # v99: the separate corrected comparison covered all eight signed parts and stands apart from the failure.
        self.assertIn("comparison of the repeated triangle calculation with the unchanged prediction then passed conditionally "
                      "on the same input, with all eight signed parts", self.t["progress"])
        self.assertNotRegex(self.t["shifted-poles"], r"(?i)passed conditionally|conditional pass")

    def test_grouped_engineering_facts_keep_their_scope(self):
        s = self.summary
        for phrase in ("An independent check of this replacement for the 8 top-line and 6 top-side graphs observed 24 integration "
                       "accumulators, each serving several graphs, and reproduced the earlier results at both events.",
                       "It supports an unpublished grouped diagnostic test only.",
                       "Five deliberately inserted errors passed its internal checks and only outside references caught them.",
                       "The two older misses of longitudinal error estimates remain on record.",
                       "the producer of a family-grouped replacement reports three shared families, three decompositions of the "
                       "integration domain and nine integrations at the changed energy, in 16.1 s elapsed on one core.",
                       "A warm repeat took 24.4 s.", "The reported uncertainties grew by a factor of up to 12.7 relative to the "
                       "graph-by-graph route.",
                       "An independent review completed on 20 Dec 2026, 16:32 UTC, and the error question stays open."):
            self.assertIn(phrase, s)
        self.assertEqual(8 + 6, 14)
        for value in ("16.1 s", "24.4 s", "12.7", "178.69 s"):
            self.assertEqual(self.html.count(value), 1, value)
        self.assertNotIn("in progress", self.html)
        self.assertIn("Family-grouped replacements now exist for the eight and for the eleven.", self.t["grouping-correction-facts"])
        self.assertIn("Independent checks of the replacement for the eleven were still to come at this audit. They are now "
                      "complete and leave an error question open.", self.t["grouping-correction-facts"])
        self.assertNotIn("Independent checks are pending.", self.html)
        self.assertNotRegex(s, r"(?i)\bfaster\b|\bslower\b|speed-?up|\bwould\b|\bwill\b|\bvalidat\w*|\bcertif\w*")

    def test_dated_audit_and_stale_board_comparison(self):
        # v99: the summary moves to the fixed 16:34 cutoff. The failed test keeps its 14:16 review list as plain text.
        self.assertEqual(self.t["engineering-summary-title"], "Engineering summary · to 20 Dec 2026, 16:34 UTC")
        self.assertIn("Engineering summary · to 20 Dec 2026, 16:34 UTC", self.t["progress"])
        self.assertEqual(self.html.count('<time datetime="2026-12-20T16:34Z">'), 1)
        self.assertEqual(self.html.count('<time datetime="2026-12-20T14:16Z">'), 0)
        self.assertIn("After the test · to 20 Dec 2026, 14:16 UTC", self.t["shifted-poles"])
        self.assertNotIn("2026-12-20T13:46Z", self.html)
        for stamp, count in V103_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
        self.assertNotRegex(self.html, r"(?i)last board report|evidence cut of the|13:21")
        self.assertNotRegex(self.html, AFTER_V103_CUTOFF)
        self.assertIn("More engineering timing · to 20 Dec 2026, 13:46 UTC · named events only", self.t["family-timing"])

    def test_measured_threads_keep_their_scope(self):
        details = self.t["family-timing"]
        self.assertIn("took 7,764 s wall and 171,160 CPU-s, including its built-in conjugate-point check. Its record names 24 "
                      "threads, and up to 28 threads were observed in the process during that run.", details)
        self.assertNotIn("at 24 threads", self.html)

    def test_accessible_names_and_plain_words(self):
        for key in ("grouping-correction", "shifted-poles", "engineering-summary", "triangle-poles"):
            self.assertEqual(self.attrs[key].get("aria-labelledby"), key + "-title")
        self.assertIn("A pole test at a changed collision energy failed on 20 Dec 2026, 13:11 UTC.", self.name)
        self.assertNotRegex(self.name, r"[·;↓]|\w\.\w")
        text = " ".join(self.t[k] for k in ("grouping-correction", "triangle-poles", "shifted-poles", "engineering-summary",
                                             "family-timing", "failed-link", "correction-link"))
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|not .{1,40} but)\b")
        self.assertNotRegex(text, r"(?i)\b(?:q11|topline8|topside6|pp\d\d?|hh\d\d?|mm\d\d|a49\w\d|E_delta_s|P500|S0|private|"
                                  r"receipt|task|token|ledger|claude|opus|astra)\b")


class StaleV98Guard(unittest.TestCase):
    """Fail on the v98 page and pass on the page with the separate corrected pole test and the grouped diagnostic limits."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        cls.css = (ROOT / "dashboard.css").read_text()
        ids = ["progress", "progress-jump", "progress-steps", "progress-limits", "grouping-correction-facts", "triangle-poles",
               "shifted-poles", "shifted-poles-review", "corrected-poles", "corrected-poles-title", "corrected-poles-facts",
               "corrected-poles-conditions", "engineering-summary", "engineering-summary-title", "engineering-summary-facts",
               "engineering-details", "grouped-timing", "family-timing", "correction-link", "failed-link", "corrected-link"]
        page = Sections(ids)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in ids}
        cls.name = cls.attrs["progress-jump"]["aria-label"]
        cls.summary = cls.t["engineering-summary"]
        cls.new = " ".join(cls.t[k] for k in ("corrected-poles", "engineering-summary", "grouped-timing", "corrected-link"))

    def test_corrected_test_is_separate_dated_and_conditional(self):
        self.assertTrue(self.t["corrected-poles"], "the separate corrected pole test is missing")
        self.assertEqual(self.t["corrected-poles-title"], "Separate corrected pole test · 20 Dec 2026, 14:27 UTC Conditional")
        self.assertIn('<section class="pole-check" id="corrected-poles" aria-labelledby="corrected-poles-title">', self.html)
        self.assertIn('<span class="state qualified">Conditional</span></h3>', self.html)
        self.assertEqual(self.html.count('<time datetime="2026-12-20T14:27Z">'), 1)
        o = self.order.index
        self.assertLess(o("shifted-poles"), o("corrected-poles"))
        self.assertLess(o("corrected-poles"), o("engineering-summary"))
        self.assertLess(o("engineering-summary"), o("progress-notes"))
        c = self.t["corrected-poles"]
        for phrase in ("Same changed energy · nonblind follow-up · poles only · no values shown · the failed test above stands",
                       "found that the triangle rows lacked one inverse power of the top mass",
                       "repeated from the stored coefficients and master values with both inverse mass factors",
                       "applied the same rule to the unchanged prediction from the 81 graphs",
                       "All eight signed parts agreed within one combined allowance, and so also within three.",
                       "leaves the earlier failure on record"):
            self.assertIn(phrase, c)
        facts = re.findall(r"<li>([^<]+)</li>", self.html.split('id="corrected-poles-facts"', 1)[1].split("</ul>", 1)[0])
        self.assertEqual(facts, [
            "Only three of the eight can distinguish a signal, the real part at ε⁻² and both parts at ε⁻¹. All three agreed.",
            "Putting back the old single mass factor reproduces all three failures.",
            "The original conversion at A and B already had both mass factors.",
            "The machine code of the coefficient program that ran matches a fresh rebuild from its sources. The earlier missing "
            "executable is a different program, and its historical build settings are unverified."])
        self.assertNotRegex(c, r"\d\s*%|percent|\be[-+]?\d|\bpull|\bsigma\b|\bσ\b|\d\.\d|\b10\^")

    def test_failure_is_retained_and_never_replaced(self):
        self.assertIn('class="pole-check pole-failed" id="shifted-poles"', self.html)
        self.assertIn("All three sensitive comparisons failed, even at three times the combined error estimate.", self.t["shifted-poles"])
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="shifted-poles-review"', 1)[1].split("</ul>", 1)[0])), 5)
        self.assertEqual(self.html.count("The failed result stands."), 1)
        self.assertIn("It was not blind and the earlier failure stands.", self.name)
        self.assertNotRegex(self.html, r"(?i)failure (?:is |was )?(?:withdrawn|reversed|superseded|resolved)|test now pass|"
                                       r"corrected test (?:replaces|supersedes)|no longer fail")
        self.assertNotRegex(self.t["shifted-poles"], r"(?i)passed conditionally|conditional pass|\b14:27\b")
        # The earlier conditional A and B check stays distinct with its 16 comparisons and its allowance.
        self.assertIn("All 16 comparisons agreed within the combined error allowance.", self.t["triangle-poles"])
        self.assertIn("The largest difference was 0.096 of its allowance", self.t["triangle-poles"])
        self.assertNotIn("14:27", self.t["triangle-poles"])
        self.assertNotIn("16 comparisons", self.t["corrected-poles"])

    def test_corrected_limits_keep_the_19_and_shared_inputs(self):
        conds = re.findall(r"<li>([^<]+)</li>", self.html.split('id="corrected-poles-conditions"', 1)[1].split("</ul>", 1)[0])
        self.assertEqual(conds, [
            "It is not blind. The changed energy is the same development point as in the failed test.",
            "The prediction still includes the 19 contributions integrated graph by graph, with empirical and incomplete error "
            "estimates.",
            "The prediction and the triangle calculation depend on shared inputs.",
            "The allowances cover computational precision only. Unproven physics assumptions lie outside them.",
            "No complete timing, blind test, general check, proof of the finite sign or approval follows. No graph, total or "
            "finite part was tested."])
        self.assertEqual(self.attrs["corrected-poles-conditions"].get("aria-labelledby"), "corrected-poles-limits")

    def test_top_links_reach_failure_and_corrected_test_in_order(self):
        link = self.attrs["corrected-link"]
        self.assertEqual(link.get("href"), "#corrected-poles")
        self.assertEqual(link.get("class"), "correction-link")
        self.assertEqual(self.t["corrected-link"], "Separate corrected pole test · conditional · 20 Dec 2026 ↓")
        o = self.order.index
        self.assertLess(o("correction-link"), o("failed-link"))
        self.assertLess(o("failed-link"), o("corrected-link"))
        self.assertLess(o("corrected-link"), o("fresh-title"))
        # The visible shortcut keeps its single alert line and the third link carries the conditional status.
        self.assertEqual(self.html.count('class="jump-alert"'), 1)
        self.assertNotIn("corrected", self.t["progress-jump"].lower())
        self.assertIn("A separate corrected pole test at the same energy passed conditionally on 20 Dec 2026, 14:27 UTC.", self.name)
        self.assertLess(self.name.index("failed on 20 Dec 2026, 13:11 UTC"), self.name.index("passed conditionally"))
        self.assertNotRegex(self.name, r"[·;↓]|\w\.\w")
        self.assertRegex(self.css, r"\.correction-link \{[^}]*min-height: 44px")
        self.assertRegex(self.css, r"\.correction-link \+ \.correction-link \{ display: flex; width: fit-content; margin: 0 0 8px; \}")

    def test_count_of_81_stays_diagnostic_and_is_never_doubled(self):
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.t["progress-jump"])
        self.assertIn("The count stays at 81.", self.name)
        self.assertIn("from seven grouped packets already produced for 81 graph IDs", self.summary)
        self.assertIn("Scope and count are unchanged. No run computed everything at one event.", self.summary)
        self.assertIn("This is no check of the historical 81 and no new full event.", self.summary)
        text = self.t["progress"] + " " + self.t["progress-jump"] + " " + self.name
        self.assertNotRegex(text, r"\b(?:85|87 of 87|88|91|100|154|158|162)\b|81 \+|\+ 81|81 × 2|2 × 81")
        self.assertNotRegex(text, r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|total (?:of|for) the 87|complete (?:quark|channel) result (?:is|was)")
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="progress-limits"', 1)[1].split("</ul>", 1)[0])), 6)

    def test_grouped_eleven_scope_and_open_error_question(self):
        s = self.summary
        for phrase in ("An independent follow-up found the grouped calculation sound at the level of its integrand.",
                       "At the projected 500 GeV event its default grid refused on the uncertainty budget alone, and a finer grid "
                       "and an independent schedule passed there.",
                       "tries one fixed finer grid only after such an uncertainty-only refusal, and that retry passed all seven checks.",
                       "Against just these eleven archived contributions at that event, four of ten signed parts failed the stated "
                       "rule at ε⁻⁴ and ε⁻³.",
                       "An independent review completed on 20 Dec 2026, 16:32 UTC, and the error question stays open.",
                       "declares structural zeros at ε⁻⁴ and ε⁻³, where the archived record has small residuals that its quoted "
                       "errors do not cover", "with a wider reported uncertainty at ε⁻²",
                       "No archived value is shown and no reference error was adjusted.",
                       "The later version reran there on the usual grid without a retry, and a repeat matched byte for byte.",
                       "Its work counters showed no per-graph calls."):
            self.assertIn(phrase, s)
        self.assertIn('<a href="#grouped-timing">grouped review details</a>', self.html)
        g = self.t["grouped-timing"]
        for phrase in ("Grouped eleven-graph review · 20 Dec 2026, 16:32 UTC · one core",
                       "including its retry, took about 74.53 s wall, and the run at the changed energy about 18.0 s wall",
                       "These are measured diagnostic runs and no end-to-end timing.",
                       "moved one component by 2.61 default reported uncertainties, so this near-roundoff uncertainty is no bound",
                       "At ε⁻¹ and ε⁰ the shifts were at most 0.045 of that allowance.",
                       "The four failures against the archived record at ε⁻⁴ and ε⁻³ remain.",
                       "The structural zeros assume finite subtracted integrals.",
                       "The review is complete, the error question is open, and these results are unpublished diagnostic checks only."):
            self.assertIn(phrase, g)
        for value in ("74.53 s", "18.0 s", "2.61", "0.045"):
            self.assertEqual(self.html.count(value), 1, value)
            self.assertNotIn(value, self.t["progress"])
        o = self.order.index
        self.assertLess(o("family-timing"), o("grouped-timing"))
        self.assertLess(o("grouped-timing"), o("graphs"))
        self.assertNotIn("Independent checks are pending.", self.html)
        self.assertNotRegex(s + g, r"(?i)\b\d+(?:\.\d+)?\s*(?:x|×|times)\b|\bratio\b|\bfaster\b|\bslower\b|speed-?up|extrapolat|"
                                   r"\bwould\b|\bwill\b|validat\w*|certif\w*")

    def test_engineering_limits_and_new_qualifications(self):
        s = self.summary
        for phrase in (
                # one-loop input, the square and the separate recombination
                "That record was refused in its own original run and serves only as saved data with its limits.",
                "A separate approach now has the gauge part, the heavy-loop part and their sum through ε¹ at the changed energy.",
                "Only through ε⁰ was it compared with a separate one-loop library there, and ε¹ at this energy lacks the outside "
                "check against the primary data.",
                "failed on the heavy-loop part at ε⁻², where a structural zero meets a small residual",
                "An independent recombination of 33 master inputs through ε¹ at the archived event, A and B shares numerator and "
                "coefficient conventions.", "Two box entries at the archived event exceed one combined allowance and all lie within three.",
                "Neither check covers the complete square or the ultraviolet terms.",
                "matched the one-loop square and related terms in 107 comparisons", "The finite bare square at the changed energy was missing",
                "This is no square result at changing momenta.",
                # grouped top-line scope
                "Its parity check was independent for the top-line metric part only.", "so they are replays, and the strict packet replay was not run",
                # pentabubble restart
                "A review then found a real failed restart of this computation and missing checks on the event and the executable. "
                "These still block that version.",
                "ran two jobs to completion, kept two interrupted attempts, ran 208 paired mutation checks with deliberately altered "
                "inputs and passed 54 further checks on its tested paths", "Its replay of 150 slots used existing records.",
                "No new full event or independently verified complete restart follows.",
                # triangle group from kinematics
                "once, in 509.9 s wall on one core", "Its record labels 494.639 s as the coefficient stage.",
                "the two calculations with reconstruction took about 429 s and a separate set of check fields about 65 s",
                "It assumed the sign opposite to the earlier programs, so it fixes no physical sign, and its packet cannot be combined "
                "as it stands.",
                # library and offline prediction
                "built and tested with synthetic inputs only. It refuses the unbound triangle role.",
                "plus a strictly rechecked saved lower-order input. That input keeps its refusal in its own original run.",
                "supports the 13 entries with zero stated uncertainty as exact zeros within their models",
                "Three of them still rely on a startup cancellation check inferred from the absence of failure flags.",
                # details
                "All 80 signed comparisons through ε² agree under the stated diagnostic rule.",
                "One check of a closed-form expansion against a series missed its target, and the direct kernel comparisons passed.",
                "outside the intended HEPKit stack",
                "about one quarter of the sum of absolute term weights in this group still comes from lower integrals that lack a "
                "second method", "That share is no fraction of the signed contribution or of the whole channel.",
                "reproduced all 3,416 coefficient and error entries apart from timing records",
                "The earlier short timing exercise missed its speed target.", "A more aggressive version was rejected on exceptional inputs.",
                "All 114,312 integration-by-parts rows were checked formally.",
                "an exact identity held on all 135,316 original columns through ε⁷",
                "Both keep their source, causal, regularity and boundary assumptions.",
                "A review rejects exchanging the regulator and expansion limits, even at finite order",
                "is supported on the tested inputs only, with empirical numerical errors",
                "A transport audit found no traced use of the rejected exchange in the actual triangle supplier.",
                "including initial data, transport path, zero labels and differential equations", "No finite result follows.",
                "A refreshed numeric setup gave no gain on the measured five-setting RustRed run.",
                "Physics checks, coverage, wall time and production readiness are separate questions."):
            self.assertIn(phrase, s)
        for value in ("509.9 s", "494.639 s", "about 429 s", "about 65 s", "3,416", "114,312", "135,316", "107 comparisons"):
            self.assertEqual(self.html.count(value), 1, value)
        self.assertNotRegex(s, r"\d\s*%|percent|\b1/4\b|\b0\.2[45]\b")
        # The summary moves to the cutoff, the details keep it and the older linked timing keeps 13:46.
        self.assertIn("Details of the newer checks · to 20 Dec 2026, 16:34 UTC", self.t["engineering-details"])
        self.assertIn("More engineering timing · to 20 Dec 2026, 13:46 UTC · named events only", self.t["family-timing"])

    def test_dates_are_labelled_and_nothing_after_the_cutoff(self):
        for stamp, count in V103_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
        self.assertEqual(self.t["engineering-summary-title"], "Engineering summary · to 20 Dec 2026, 16:34 UTC")
        for line in ("Separate corrected pole test · 20 Dec 2026, 14:27 UTC · conditional",
                     "Engineering summary · to 20 Dec 2026, 16:34 UTC",
                     "Pole test at a changed energy · 20 Dec 2026, 13:11 UTC · failed"):
            self.assertIn(line, self.t["progress"])
        self.assertIn("After the test · to 20 Dec 2026, 14:16 UTC", self.t["shifted-poles"])
        self.assertIn("No corrected comparison, new joint total or finite interference had been verified by 20 Dec 2026, 14:16 UTC.",
                      self.t["shifted-poles-review"])
        self.assertNotIn("Engineering summary · to 20 Dec 2026, 14:16 UTC", self.html)
        self.assertNotRegex(self.html, AFTER_V103_CUTOFF)
        self.assertNotRegex(strip_v104(self.html), r"(?i)\b(?:2[1-9]|3[01]) Dec 2026\b|\b(?:tomorrow|next week|by (?:jan|feb|mar))\b")

    def test_plain_words_and_no_internal_codes(self):
        text = self.new + " " + self.t["progress-jump"] + " " + self.name
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet)\b")
        self.assertNotRegex(text, r"(?i)\b(?:aa\d+|a49\w\d+|hh\d+|pp\d+|mm\d+|q11|q36|topline8|topside6|triangle6|penta4|mixed8|"
                                  r"crossline8|E_delta_s|P500|S0|S24|C3|o4a|Track5|archive|json|private|receipt|task|token|ledger|"
                                  r"grant|claude|opus|astra|gpt)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b")
        self.assertNotRegex(text, r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|estimated)\b")
        self.assertEqual(self.html.count("Claude Opus 5.5"), 3)


class StaleV100Guard(unittest.TestCase):
    """Fail on the v100 page and pass on the page with the implementation checks to 18:54 UTC, the three labelled triangle
    comparisons and the clarified earlier statements."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        ids = ["progress", "progress-jump", "progress-steps", "progress-limits", "offline-check", "offline-check-later",
               "engineering-summary", "engineering-update", "implementation-checks", "implementation-checks-title",
               "triangle-comparisons", "triangle-comparisons-facts", "implementation-state", "implementation-next",
               "implementation-checks-details", "shifted-poles", "corrected-poles"]
        page = Sections(ids)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in ids}
        cls.name = cls.attrs["progress-jump"]["aria-label"]
        cls.new = cls.t["implementation-checks"]
        cls.items = {k: re.findall(r"<li>(.*?)</li>", cls.html.split('id="%s"' % k, 1)[1].split("</ul>", 1)[0])
                     for k in ("triangle-comparisons", "implementation-next")} if 'id="implementation-next"' in cls.html else {}

    def test_implementation_checks_are_separate_dated_and_reachable(self):
        self.assertTrue(self.new, "the implementation checks are missing")
        self.assertEqual(self.t["implementation-checks-title"], "Implementation checks · to 20 Dec 2026, 18:54 UTC")
        self.assertEqual(self.html.count('<time datetime="2026-12-20T18:54Z">'), 1)
        self.assertEqual(self.attrs["implementation-checks"].get("aria-labelledby"), "implementation-checks-title")
        self.assertIn("Implementation checks · to 20 Dec 2026, 18:54 UTC", self.t["progress"])
        self.assertIn("Supporting checks · to 20 Dec 2026, 18:54 UTC", self.t["implementation-checks-details"])
        self.assertIn('<details class="progress-more" id="implementation-checks-details">', self.html)
        o = self.order.index
        self.assertLess(o("offline-check"), o("engineering-update"))
        self.assertLess(o("engineering-update"), o("implementation-checks"))
        self.assertLess(o("implementation-checks"), o("progress-notes"))
        self.assertIn("Added after the update above · engineering checks at named events · no fresh complete run · "
                      "no graph credit · no values shown", self.new)
        # No fifth long jump link. The existing offline link and one short internal link reach the new comparisons.
        self.assertEqual(self.html.count('class="correction-link"'), 4)
        self.assertEqual(self.html.count('class="progress-jump"'), 1)
        self.assertIn('<a href="#triangle-comparisons-title">three triangle comparisons</a>', self.html)
        self.assertIn("A later direct check of the triangle packet failed its full precision rule.", self.t["offline-check-later"])
        self.assertLess(o("offline-check"), o("offline-check-later"))
        self.assertLess(o("offline-check-later"), o("engineering-summary"))
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, self.order, target)

    def test_count_of_81_keeps_its_qualifier_and_is_never_doubled(self):
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.t["progress-jump"])
        self.assertIn("The same 81 of 87 quark graphs returned together at each of two known events, counted once. Diagnostic only",
                      self.name)
        self.assertIn("The count stays at 81 of 87 as a diagnostic with all its limits.", self.new)
        self.assertEqual(len(re.findall(r"<li>", self.html.split('id="progress-limits"', 1)[1].split("</ul>", 1)[0])), 6)
        # The 81 analytic zero labels of one triangle family are stated once and never read as graphs or added.
        self.assertEqual(self.html.count("81 analytic zero labels"), 1)
        self.assertIn("These 81 labels count zero entries and no graphs.", self.new)
        text = self.t["progress"] + " " + self.t["progress-jump"] + " " + self.name
        self.assertNotRegex(text, r"\b(?:85|87 of 87|88|91|100|154|158|162)\b|81 \+|\+ 81|81 × 2|2 × 81|= 81\b|\b81 =")
        self.assertNotRegex(text, r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|87 graphs (?:returned|computed|evaluated)|"
                                  r"total (?:of|for) the 87|complete (?:quark|channel) result (?:is|was)|38 \+|\+ 41|"
                                  r"81 (?:analytic )?zero labels? (?:of|in) (?:the )?(?:87|graphs)")
        self.assertNotRegex(self.new, r"(?i)\b(?:graph credit (?:is|was) (?:given|earned)|new (?:graph )?count)\b")

    def test_three_triangle_comparisons_have_labels_scopes_and_the_failed_rule(self):
        items = self.items.get("triangle-comparisons", [])
        self.assertEqual([re.match(r"<b>([^<]+)</b>", i).group(1) for i in items],
                         ["Revised normalization check · conditional pass.",
                          "Grouped stored-record check · within the published allowance.",
                          "Direct precision check · failed."])
        c = self.t["triangle-comparisons"] + " " + self.t["triangle-comparisons-facts"]
        for phrase in ("compared the corrected triangle calculation with the earlier prediction from the 81 graphs",
                       "It passed its conditional rule on all eight signed parts.",
                       "compared the triangle supplier as implemented with a different prediction from the seven other groups "
                       "plus the lower orders", "It met the published allowance on 8 of 8.",
                       "A fresh rebuild reproduced the signed triangle packet of that supplier.",
                       "Compared with the corrected triangle calculation, all eight differences lay within one combined allowance.",
                       "and only two components met it", "On the other six the supplier reports the larger uncertainty.",
                       "Only the real part at ε⁻² and both parts at ε⁻¹ can distinguish the triangle contribution in these tests.",
                       "Two readers reproduced the verdicts of all four compared pairs from 32 component classifications.",
                       "In a retrospective follow-up against the narrower allowance",
                       "The supplier is not qualified.", "Its wider allowance is no precision bound",
                       "agreement in these comparisons proves no physical sign", "The failed test of 13:11 UTC stands."):
            self.assertIn(phrase, c)
        self.assertNotRegex(c, r"(?i)supplier (?:is|was) (?:now )?qualified|qualified supplier|(?<!no )precision bound|"
                               r"certif|exact zero|proves? (?:the|a) (?:physical )?sign|\d\s*%|\bpull\b|\bsigma\b|\bσ\b|\d\.\d")
        # The old failure and the earlier conditional comparisons stay in place and in full.
        self.assertIn("All three sensitive comparisons failed, even at three times the combined error estimate.",
                      self.t["shifted-poles"])
        self.assertIn("All eight signed parts agreed within one combined allowance, and so also within three.",
                      self.t["corrected-poles"])
        self.assertEqual(self.html.count("The failed result stands."), 1)
        self.assertNotRegex(self.html, r"(?i)failure (?:is |was )?(?:withdrawn|reversed|superseded|resolved)|no longer fail")

    def test_limits_of_real_execution_and_new_qualifications(self):
        s = self.t["implementation-state"]
        for phrase in (
                "A complete fresh quark calculation at a new event still cannot run.",
                "Real use of the combined caller stays on hold, and a direct precision check of the triangle packet failed."):
            self.assertIn(phrase, self.new)
        for phrase in (
                # source-only job control and the two input gaps without their details
                "exists in source code only", "In tests with synthetic programs the observed timeout cases and the cases where the "
                "calling process dies now end as intended.",
                "An independent replay found two remaining ways for the inputs actually used to differ from the inputs that were "
                "verified.", "Real use of the combined caller stays on hold.",
                "No graph was computed in these tests, and the earlier stopping failure stays on record.",
                # spin algebra numerator check apart from production signs
                "declared its expected overall sign in advance. That prediction failed on every nonzero entry.",
                "was identified afterwards, and with it all 23,730 compared entries agreed exactly.",
                "The failed prediction stays on record.", "This checks these numerators only.",
                "It does not verify the signs used in production across the Born and lower orders.",
                # deepest poles, continuation and zero labels
                "are absent for the six triangle graphs in its specified open region, under the corrected causal prescription",
                "It does not certify the numerical program at new inputs.",
                "on the specified side of each threshold, under stated conditions",
                "38 are identified by the code, two more are exact under the same conditions and 41 need cancellations",
                "The starting table and the differential equations still need separate checks beyond the tested scope.",
                # group of 36
                "An exact check found no ε⁻⁴ term in any of its 24 grouped units, and no single term reaches that order.",
                "The earlier description of an exact cancellation inside each unit at that order was inaccurate, since the "
                "term is absent.",
                # engine changes and the three pentabubble paths
                "matched all 19 paired integral jobs at the original settings",
                "gave a finite value where the older lower algorithm gave a nonfinite one",
                "The earlier miss of the lower speed target and the separate rejection of a sparse variant stay on record.",
                "These isolated engine checks give no single-core timing of a complete run.",
                "The runs behind the 81 looked up pentabubble answers stored beforehand.",
                "The later restart check recovered two real jobs.",
                "None of them is a fresh complete pentabubble calculation inside a combined run."):
            self.assertIn(phrase, s)
        self.assertEqual(len(self.items.get("implementation-next", [])), 4)
        self.assertIn("An independent recomputation of the triangle packet at higher precision with an enclosing error",
                      self.t["implementation-next"])
        self.assertIn("Closing the two input gaps of the combined caller before any real use", self.t["implementation-next"])
        # The lower-side misses name their order, component and events. The stopping failure keeps its single statement.
        self.assertIn("all in the real part of the renormalized one-loop square at ε⁻³, one at each of the four events",
                      self.t["engineering-update"])
        for value in ("8.1 s", "1,632", "430.1 s", "23,730"):
            self.assertEqual(self.html.count(value), 1, value)
        self.assertNotRegex(s, r"(?i)environment variable|\bperl\b|\bexec\b|denylist|PERL5|went away|(?:graph|graphs) computed (?:in|by) "
                               r"(?:a |the )?synthetic|\b\d+(?:\.\d+)?\s*(?:x|×)\b|\bratio\b|\bfaster\b|\bslower\b|speed-?up|"
                               r"extrapolat|per graph")

    def test_supporting_details_keep_scope_and_units(self):
        d = self.t["implementation-checks-details"]
        for phrase in (
                "tested in a separate copy of the grouped triangle coefficient stage, which ends before the master integrals are "
                "evaluated", "went from about 416 s to about 153 s", "One paired measurement at the projected 500 GeV event went "
                "from about 1,400 s to about 515 s", "Nine comparisons on unchanged inputs gave identical outputs once the hash of a "
                "timing file was left out, and a tenth with a deliberately changed input differed.",
                "The first comparison rule wrongly included that timing hash and was amended, and that miss stays on record.",
                "The change is not in use, and these times cover this one stage on a shared machine.",
                "left no remainder through ε⁷ under its stated assumptions",
                "Nine source files common to both programs differ, and the starting boundary still lacks complete independent "
                "verification.", "It gives no amplitude, no measured error and no transfer to the actual program.",
                "four box master integrals at four events through ε¹, 64 complex cells in all",
                "were traced to underestimated integration errors in the earlier independent route",
                "still undercovers these integrals at the archived event", "One note in that earlier check counted 96 cells by "
                "including two further orders. This is a counting inconsistency in the earlier text and changes no value.",
                "This check gives no experimental evidence, no rigorous error bound and no new graph result."):
            self.assertIn(phrase, d)
        for value in ("about 416 s", "about 153 s", "about 1,400 s", "about 515 s", "64 complex cells"):
            self.assertEqual(self.html.count(value), 1, value)
            self.assertNotIn(value, self.t["implementation-state"] + self.t["engineering-update"])
        self.assertNotRegex(self.new, r"(?i)rustred|transport (?:was|is) faster|whole event|\b\d+(?:\.\d+)?\s*(?:x|×|times)\b|"
                                      r"\bratio\b|\bfaster\b|\bslower\b|speed-?up|binary64")

    def test_earlier_statements_are_linked_and_clarified(self):
        s = self.t["engineering-summary"]
        self.assertIn("Only three of the eight components change beyond the quoted allowance when the triangles are left out",
                      self.t["offline-check"])
        self.assertNotIn("Only three of the eight components change when the triangles are left out", self.html)
        # The dated earlier statements stay and link to the later engineering update.
        self.assertIn("ε¹ at this energy lacks the outside check against the primary data. A later comparison with the primary "
                      "program through ε¹ is in the engineering update of 17:23 UTC.", s)
        self.assertIn("Five deliberately inserted errors passed its internal checks and only outside references caught them. "
                      "Later tests that detect them are in the engineering update of 17:23 UTC.", s)
        self.assertEqual(self.html.count('<a href="#engineering-update">engineering update of 17:23 UTC</a>'), 2)
        self.assertIn("The archived record in this comparison comes from the project’s own earlier calculation and is no "
                      "experimental measurement.", s)
        self.assertIn("It covered the light-quark one-loop square, built from a separately derived light-quark loop factor and the "
                      "one-loop Born projection, bare and renormalized from ε⁻⁴ to ε⁰", s)
        self.assertIn("The one-loop Born projection itself came in as a shared input.", s)
        self.assertIn("The one-loop square is a separate contribution, and these 18 comparisons do not test it.", s)

    def test_dates_are_labelled_and_nothing_after_the_cutoff(self):
        for stamp, count in V103_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
        self.assertNotRegex(self.html, AFTER_V103_CUTOFF)
        self.assertNotRegex(strip_v104(self.html), r"(?i)\b(?:2[1-9]|3[01]) Dec 2026\b|\b(?:tomorrow|next week|by (?:jan|feb|mar))\b")
        self.assertEqual(self.html.count("Engineering update · to 20 Dec 2026, 17:23 UTC"), 1)
        self.assertNotIn("20 Dec 2026, 18:54 UTC", self.t["engineering-update"] + self.t["engineering-summary"])

    def test_plain_words_and_no_internal_codes(self):
        text = " ".join((self.new, self.t["offline-check-later"], self.name))
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet|despite)\b")
        self.assertNotRegex(text, r"(?i)\b(?:aa\d+|a\d\d[dr]\d+|hh\d+|pp\d+|mm\d+|q11|q36|topline8|topside6|triangle6|penta4|"
                                  r"joined8|tri6\w*|E_delta_s|P500|T-?prime|S0|C26|archive|json|private|receipt|task|token|ledger|"
                                  r"grant|claude|opus|astra|gpt|ninjars|oneloopmaster|TIRust|RustRed|RustFlow|FeynKit|HEPKit)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b")
        self.assertNotRegex(text, r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|estimated|validat\w*|certified result|"
                                  r"completion|percent)\b|\d\s*%")
        self.assertEqual(self.html.count("Claude Opus 5.5"), 3)


V102_PHRASES = {
    "progress-answer": (
        "Still missing before a complete quark calculation on one CPU.",
        "A reviewed caller that binds all eight graph groups and strictly checks each returned packet with one fresh lower-order part.",
        "A triangle packet that passes the direct precision check.",
        "No fresh combined run was started in the trial window to 20 Dec 2026, 20:14 UTC."),
    "run-decision": (
        "No reviewed caller binds all eight graph groups",
        "The triangle packet still fails the direct uncertainty rule.",
        "The separately stored comparison of the 87 graphs can not stand in for a missing group.",
        "the diagnostic 81 of 87 with four read from storage, a general implementation and checked coverage remain different things"),
    "box-propagation": (
        "replaced four one-loop box master integrals with corrected values in the direct terms",
        "the same four values also enter the pentagon integrals",
        "The archived event in these comparisons is the projected 500 GeV input.",
        "about 21 times its stated correlated uncertainty in the study of the direct terms alone",
        "With the reuse in the pentagon integrals included it became about 0.50 times.",
        "Both accounts are shown because",
        "Both earlier misses of individual box entries at that event stay on record.",
        "These uncertainties are estimates and no proven bounds.",
        "so the complete propagation needs an independent check"),
    "lower-limits": (
        "to rounding on an algebraic zero",
        "leaves out the rounding of the numerators and so understates the error",
        "Its own advance prediction of one phase sign failed and was corrected by a new derivation. That miss stays on record.",
        "shares the one-loop numerators and the literature constants with the primary program",
        "revises no frozen verdict"),
    "triangle-limits": (
        "is zero at the exact changed-energy anchor only. Events A and B were not checked through the grouped engine.",
        "A separate derivation fixed eight starting constants exactly.",
        "The proof for ε⁻³ still assumes nineteen further zeros in the compiled starting orders.",
        "at library level only, with synthetic projection coefficients. It does not transfer to the operational executable.",
        "Failed direct precision check.",
        "passed the full rule on only two of eight components, and all eight distances fit the combined allowance",
        "The stored-record comparison uses a wider reference.",
        "It is no fresh end-to-end run.",
        "The six precision failures stay the result of the actual supplier.",
        "does not replace that packet, check a finite part, prove the normalization or give an independent master boundary",
        "is a hypothesis until a factor is isolated",
        "Three of four transport benchmarks succeeded and the fourth was not established.",
        "The transport error rests on numerical convergence and is no bound."),
    "follow-ups": (
        "left every value string unchanged in tests on the two existing inputs",
        "Error strings can vary.", "This is a technical check only and approves nothing.",
        "covers every geometry and master combination of the lower pentabubble integrals and lacks the needed precision",
        "whose integrator reported no convergence", "does not show the reference to be wrong",
        "The earlier stored replay and the two-job restart test answer different questions and stay apart."),
    "error-propagation-details": (
        "A corrected comparison of 105 source files agrees for the earlier development point.",
        "tested a cooperative stop in a synthetic setup", "The driver lacks the handshake",
        "two engine builds still differ after the build location is remapped",
        "agreed on 38 completed paired jobs, and one planned pair was interrupted",
        "It makes no speed claim and is no full check of this change."),
}
V102_IDS = ["progress", "progress-jump", "progress-answer", "progress-dates-v102", "offline-check", "offline-check-later",
            "implementation-checks", "error-propagation", "error-propagation-title", "run-decision", "box-propagation",
            "lower-limits", "triangle-limits", "follow-ups", "error-propagation-details", "progress-notes",
            "implementation-checks-details"]


def v102_problems(html):
    """Return the unmet v102 conditions for a page. Empty for the v102 page, non-empty for the v101 page and for
    pages that return to direct-only propagation, imply a full run, drop the third-pole qualification or leave the
    direct precision failure unmarked."""
    page = Sections(V102_IDS)
    page.feed(html)
    t = {k: page.joined(k) for k in V102_IDS}
    bad = []
    if 'id="error-propagation"' not in html or 'id="progress-answer"' not in html:
        return ["missing v102 section or answer"]
    o = page.order.index
    if not (o("progress-answer") < o("progress-figure") < o("implementation-checks") < o("error-propagation") < o("progress-notes")):
        bad.append("order")
    if t["error-propagation-title"] != "Error propagation and run decision · to 20 Dec 2026, 20:14 UTC":
        bad.append("title")
    for key, phrases in V102_PHRASES.items():
        for phrase in phrases:
            if phrase not in t[key]:
                bad.append("%s: %s" % (key, phrase[:40]))
    # Direct-only propagation, an implied full run, a dropped qualification or an unmarked direct failure.
    if "0.50 times" not in t["box-propagation"] or "pentagon" not in t["box-propagation"]:
        bad.append("direct-only propagation")
    if "No fresh combined quark run was started in this trial window." not in t["error-propagation"] or \
            re.search(r"(?i)(?<!no )\b(?:fresh|complete|full) (?:combined )?(?:quark )?(?:run|calculation) (?:was|has been) "
                      r"(?:started|completed|run|finished|done)\b", t["error-propagation"] + " " + t["progress-answer"]):
        bad.append("implied full run")
    if re.search(r"(?i)(?<!no )(?<!not )(?:combined|complete|full) (?:quark )?run (?:result|returned|gave)", html):
        bad.append("implied full-run result")
    if "nineteen further zeros" not in t["triangle-limits"] or "anchor only" not in t["triangle-limits"]:
        bad.append("third pole unqualified")
    if "Direct check · failed." not in t["offline-check-later"] or \
            "Implementation checks · to 20 Dec 2026, 18:54 UTC · direct check failed" not in t["progress"]:
        bad.append("direct failure unmarked")
    if html.count("Error propagation and run decision · to 20 Dec 2026, 20:14 UTC") != 1:
        bad.append("stamp")
    return bad


class StaleV101Guard(unittest.TestCase):
    """Fail on the v101 page and pass on the page with the error propagation and run decision to 20:14 UTC."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        page = Sections(V102_IDS)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in V102_IDS}
        cls.name = cls.attrs["progress-jump"]["aria-label"]
        cls.new = cls.t["error-propagation"]

    def test_page_meets_every_v102_condition(self):
        self.assertEqual(v102_problems(self.html), [])

    def test_controls_catch_regressions(self):
        cases = {
            "direct-only": ("With the reuse in the pentagon integrals included it became about 0.50 times. ", ""),
            "full run": ("No fresh combined quark run was started in this trial window.",
                         "A fresh combined quark run was completed in this trial window."),
            "third pole": ("The proof for ε⁻³ still assumes nineteen further zeros in the compiled starting orders.",
                           "The proof for ε⁻³ is complete."),
            "unmarked offline": ("<b>Direct check · failed.</b> ", ""),
            "unmarked stamp": ("18:54 UTC · direct check failed</span>", "18:54 UTC</span>"),
            "old page": ('id="error-propagation"', 'id="error-propagation-x"'),
        }
        for label, (old, new) in cases.items():
            self.assertEqual(self.html.count(old), 1, label)
            self.assertTrue(v102_problems(self.html.replace(old, new)), label)

    def test_new_section_is_dated_separate_and_reachable_without_a_new_jump_link(self):
        o = self.order.index
        self.assertEqual(self.attrs["error-propagation"].get("aria-labelledby"), "error-propagation-title")
        self.assertEqual(self.html.count('<time datetime="2026-12-20T20:14Z">'), 1)
        self.assertLess(o("implementation-checks"), o("error-propagation"))
        self.assertLess(o("error-propagation"), o("progress-notes"))
        self.assertLess(o("progress-answer"), o("implementation-checks"))
        self.assertIn('<a href="#error-propagation-title">error propagation and run decision</a>', self.t["progress-answer"] and self.html)
        self.assertIn("Error propagation and run decision · to 20 Dec 2026, 20:14 UTC", self.t["progress"])
        self.assertIn("Supporting checks · to 20 Dec 2026, 20:14 UTC", self.t["error-propagation-details"])
        self.assertIn("Added after the implementation checks · engineering checks at named events · no fresh combined run · "
                      "no graph credit · no values shown", self.new)
        self.assertEqual(self.html.count('class="correction-link"'), 4)
        self.assertEqual(self.html.count('class="progress-jump"'), 1)
        self.assertEqual(self.html.count('id="progress-answer"'), 1)
        self.assertEqual(self.html.split('id="progress-answer"', 1)[1].split("</p>", 1)[0].count("<a "), 1)
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, self.order, target)

    def test_count_of_81_keeps_its_qualifier_and_is_never_doubled(self):
        self.assertEqual(re.findall(r"<strong>(\d+) <span>", self.html), ["81", "77", "4", "6"])
        self.assertIn("The same 81 of 87 quark graphs returned together at each of two known events, counted once. Diagnostic only",
                      self.name)
        self.assertIn("Diagnostic only · unreleased core · stored pentabubble values · no values shown", self.t["progress-jump"])
        self.assertEqual(self.html.count("The count stays at 81 of 87 as a diagnostic with all its limits."), 1)
        self.assertIn("The diagnostic count of 81 and its limits are unchanged.", self.new)
        text = " ".join((self.t["progress"], self.t["progress-jump"], self.name))
        self.assertNotRegex(text, r"\b(?:85|87 of 87|88|91|100|154|158|162|172)\b|81 \+|\+ 81|81 × 2|2 × 81|= 81\b|\b81 =")
        self.assertNotRegex(text, r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|87 graphs (?:returned|computed|evaluated)|"
                                  r"total (?:of|for) the 87|complete (?:quark|channel) result (?:is|was)")
        self.assertNotRegex(self.new + self.t["progress-answer"],
                            r"(?i)graph credit (?:is|was) (?:given|earned)|new (?:graph )?count|\b(?:approved|admitted|released|"
                            r"qualified|authori[sz]ed)\b")

    def test_earlier_statements_clarified_without_changing_values(self):
        html = self.html
        for old in ("One earlier note counted 96 cells, and that count is wrong.",
                    "The earlier description of a numerical cancellation at that order was inaccurate.",
                    "The Born projection itself came in as a shared input."):
            self.assertNotIn(old, html)
        for new in ("One note in that earlier check counted 96 cells by including two further orders. This is a counting "
                    "inconsistency in the earlier text and changes no value.",
                    "The earlier description of an exact cancellation inside each unit at that order was inaccurate, since the "
                    "term is absent.", "The one-loop Born projection itself came in as a shared input.",
                    "a separately derived light-quark loop factor and the one-loop Born projection, bare and renormalized"):
            self.assertEqual(html.count(new), 1, new)
        self.assertEqual(html.count("64 complex cells"), 1)
        self.assertEqual(html.count("96 cells"), 1)
        self.assertNotIn("64 complex cells", self.new)
        # Failures and conditional checks of earlier releases stay in place.
        for kept in ("Direct precision check · failed.", "The failed test of 13:11 UTC stands.", "The failed result stands.",
                     "Real use of the combined caller stays on hold."):
            self.assertEqual(html.count(kept), 1, kept)

    def test_dates_are_labelled_and_nothing_after_the_cutoff(self):
        for stamp, count in V103_STAMPS.items():
            self.assertEqual(self.html.count(stamp), count, stamp)
        self.assertNotRegex(self.html, AFTER_V103_CUTOFF)
        self.assertNotRegex(strip_v104(self.html), r"(?i)\b(?:2[1-9]|3[01]) Dec 2026\b|\b(?:tomorrow|next week|by (?:jan|feb|mar))\b")
        self.assertNotIn("20:14", self.t["implementation-checks"] + self.t["offline-check"])
        self.assertEqual(self.html.count("20 Dec 2026, 18:54 UTC"), 3)

    def test_plain_words_and_no_internal_codes_or_values(self):
        text = " ".join((self.new, self.t["progress-answer"], self.t["offline-check-later"]))
        self.assertNotIn(";", text)
        self.assertNotRegex(text, r":\s")
        self.assertNotRegex(text, r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet|despite)\b")
        self.assertNotRegex(text, r"(?i)\b(?:aa\d+|a\d\d[dr]\d+|hh\d+|jj\d+|pp\d+|mm\d+|kk\d+|q11|q36|topline8|topside6|triangle6|"
                                  r"penta4|joined8|tri6\w*|E_delta_s|P500|T-?prime|S0|S2|C2[4-7]|archive|json|private|receipt|task|"
                                  r"token|ledger|grant|claude|opus|astra|gpt|ninjars|oneloopmaster|TIRust|RustRed|RustFlow|FeynKit|"
                                  r"HEPKit|master 12|SIGTERM|cargo|rustc)\b")
        self.assertNotRegex(text, r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b")
        self.assertNotRegex(text, r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|validat\w*|certified result|completion|percent|"
                                  r"weeks?|hours? (?:left|remaining)|deadline|eta)\b|\d\s*%")
        # No scientific value. Only the two ratios of the box correction and plain counts appear.
        self.assertEqual(re.findall(r"\d+\.\d+", text), ["0.50"])
        self.assertNotRegex(text, r"\d[eE][+-]?\d|×\s*10|\bsigma\b|\bσ\b")
        self.assertEqual(self.html.count("Claude Opus 5.5"), 3)

    def test_v101_page_fails_this_guard(self):
        # The v101 page lacks the section, the answer and the marks. Rebuild it from the clarified strings and check.
        old = self.html
        old = old.split('          <section class="pole-check" id="error-propagation"', 1)[0] + \
            '          <details class="progress-more" id="progress-notes">' + \
            old.split('          <details class="progress-more" id="progress-notes">', 1)[1]
        old = re.sub(r'\n          <p class="progress-lead" id="progress-answer">.*?</p>', "", old, count=1, flags=re.S)
        old = old.replace("<b>Direct check · failed.</b> ", "").replace(" · direct check failed", "")
        self.assertNotIn('id="error-propagation"', old)
        self.assertTrue(v102_problems(old))


V103_PHRASES = {
    "partial-answer": (
        "Partial run on known inputs · to 20 Dec 2026, 21:44 UTC.",
        "Seven of eight graph groups ran on one CPU at known events.",
        "The four pentabubble graphs were left out on purpose, so no complete sum exists and a complete fresh quark calculation on "
        "one CPU has no measured time.",
        "The run decision of 20:14 UTC is separate and refused a fresh run.",
        "The diagnostic 81 of 87 is unchanged."),
    "partial-execution": (
        "Added after the run decision · separate test at known events · seven of eight groups · no complete sum · no graph credit · "
        "no values shown",
        "The four pentabubble graphs were left out on purpose, and the core then refused to form a sum.",
        "No complete sum exists, and a complete fresh quark calculation on one CPU has no measured time.",
        "This test had its own earlier assignment and reported after the run decision.",
        "That decision refused the proposed fresh run and selected no input.",
        "The count of 81 stays a diagnostic with all its limits."),
    "partial-intake": (
        "The seven groups span 83 of the 87 quark graph identities, one identity for each graph.",
        "The reader counted 83 on all three calls.",
        "The caller accepted 83 at the shifted energy, 77 at the projected 500 GeV event and 83 again on returning to the shifted energy.",
        "Each accepted packet is a candidate and none is shown.",
        "Six triangles at 500 GeV · rejected.",
        "They finished and returned a readable record. The caller then rejected it because two leading uncertainties were missing.",
        "At 500 GeV it needed one refinement step before the caller accepted it.",
        "Lower orders · strict check failed.", "passed 37 internal checks",
        "Their acceptance rests on a parser that reads the record format.",
        "so this parser success can not count as a strict pass",
        "Corrected uncertainty label.",
        "The bare one-loop square at order ε⁻¹ is real, and its value matched the earlier record at the shifted energy.",
        "One reported uncertainty differed from that record by one last binary digit, and that still fails strict equality.",
        "A later review corrected the earlier label of this entry to an uncertainty.", "The original failure stands.",
        "A two-file correction of the lower program did not remove this variation.",
        "This is no new checked count of 83. It adds nothing to the earlier 81 and replaces none of it."),
    "partial-times": (
        "About 1,053 s at the shifted energy, about 2,305 s at the projected 500 GeV event and about 769 s on returning to the "
        "shifted energy.",
        "The repeat returned records identical byte for byte to the first call.",
        "These are elapsed wall times per call with the licensed launcher.",
        "The first attempt failed because the licence notice of a library entered the output.",
        "about 642 CPU seconds over the three calls on the same CPU, so the call times include that contention",
        "CPU times are not added to the elapsed times.",
        "Construction and loading of the caller took under one second.",
        "The earlier engineering estimates and the setup times of separate suppliers on this page are different quantities.",
        "direct CPU-affinity records for every child process as well as the parent, all on one CPU",
        "Child thread counts were not measured, containment of the full process tree is not shown and the amount of reuse in the "
        "repeat is unknown."),
    "partial-speed": (
        "A separate benchmark of the six-triangle program on known inputs went from a median of about 425 s to about 161 s elapsed "
        "at the shifted energy and from about 1,408 s to about 519 s at 500 GeV.",
        "Earlier timings were seen before its plan was frozen.",
        "The program spends most of its time solving for coefficients.",
        "skips products known to vanish and reuses identical polynomial entries within one calculation",
        "Ten pairs gave final packets identical byte for byte.",
        "Strict file equality failed for every pair, also for repeated runs of one build, because intermediate master tables vary "
        "from run to run.",
        "The changed code is not in production use and this measures no full calculation.",
        "The direct precision check passed on only two of eight components and its three distinguishing components stand.",
        "The earlier measurement of the coefficient stage alone is a separate result.",
        "The fourth transport benchmark stays not established.",
        "did not call RustRed", "A separate grouped RustRed test over five settings fell from about 10.76 s to 5.40 s through less "
        "repeated setup and checking work.",
        "The numerical factorization itself took about 1.95 s and 1.97 s.",
        "An alternative refactorization showed no net benefit.", "None of this transfers to a physical event."),
    "partial-execution-details": (
        "Error budgets, poles and phases · to 20 Dec 2026, 21:44 UTC",
        "tied them to randomized polynomial factorization", "This covers the tested path and inputs only and shows no determinism.",
        "In a separate comparison every such difference lay inside the summed stated errors of the two runs.",
        "A later check confirmed at four events why the reused box integrals cancel in the reference.",
        "can not assume that correlation",
        "agrees on 32 real components with each of two references under the named rules, and with the two early versions",
        "Each of the two later versions of that route misses 12 of 32.",
        "The explanation through an unsplit corner was inferred from the source and is corrected in the solver update.",
        "A later test traced the stall to a fixed minimum panel width.",
        "The original discrepancies stay on record next to this follow-up.",
        "resolved 48 of 80 compared components, with only 10 of 32 positive-order terms",
        "was stated here as 15 of 18 components for the double pole. That count was wrong.",
        "it is 9 of 18 at one times the stated uncertainty and all 18 at three times, and every miss concerns the real part of "
        "the double pole", "All 18 components of the single pole agree.",
        "At the archived event a refinement moved away from the exact value.",
        "This comparison has a different scope from the earlier numerical checks.",
        "the earlier method missed a rounding term at the single pole", "The primary route passes the pole checks.",
        "The finite part stays uncovered and the next orders are missing.",
        "The first Born prescription of an independent check failed.",
        "agreed in distance on 32 comparisons with each of two records, and none passed the uncertainty-size clause against either",
        "This is no full independent one-loop precision.",
        "the tree and triangle conventions on synthetic inputs", "The earlier missed sign prediction stands.",
        "have no complete executable link, the lower-order assumptions remain and no physical phase is proved",
        "rests on shared coefficients, phase and normalization that were not tested",
        "ran with synthetic workers only", "One inherited test fails",
        "There is no real use and no retroactive application to the earlier capture.",
        "Among the open items are"),
}
V103_IDS = ["progress", "progress-jump", "partial-answer", "progress-answer", "progress-figure", "error-propagation",
            "partial-execution", "partial-execution-title", "partial-intake", "partial-times", "partial-speed",
            "partial-execution-details", "progress-notes", "triangle-limits", "implementation-checks", "offline-check-later"]
V103_LISTS = {"partial-intake": 7, "partial-times": 4, "partial-speed": 5}


def v103_problems(html):
    """Return the unmet v103 conditions for a page. Empty for the v103 page, non-empty for the v102 page and for pages that
    imply a complete sum or a full run, double count the 81, drop a diagnostic limit or a stale date, or blur the scopes."""
    if 'id="partial-execution"' not in html or 'id="partial-answer"' not in html:
        return ["missing v103 section or answer"]
    page = Sections(V103_IDS)
    page.feed(html)
    t = {k: page.joined(k) for k in V103_IDS}
    o = page.order.index
    bad = []
    if not (html.index('id="partial-answer"') < html.index('class="progress-dates"') < html.index('id="progress-answer"')):
        bad.append("answer not before the date stamps")
    if not (o("partial-answer") < o("progress-figure") < o("error-propagation") < o("partial-execution") < o("progress-notes")):
        bad.append("order")
    if t["partial-execution-title"] != "Partial run on known inputs · to 20 Dec 2026, 21:44 UTC":
        bad.append("title")
    for key, phrases in V103_PHRASES.items():
        for phrase in phrases:
            if phrase not in t[key]:
                bad.append("%s: %s" % (key, phrase[:40]))
    new = t["partial-answer"] + " " + t["partial-execution"]
    # The count of 81 keeps its diagnostic qualifier and nothing is added to it or doubled.
    if re.findall(r"<strong>(\d+) <span>", html) != ["81", "77", "4", "6"]:
        bad.append("progress counts")
    if len(re.findall(r"\b83\b", html)) != len(re.findall(r"\b83\b", t["partial-execution"])) or \
            len(re.findall(r"\b83\b", t["partial-execution"])) != 5:
        bad.append("83 outside its scope")
    if re.search(r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|\b(?:160|164|166|243|249)\b|8[13] \+|\+ 8[13]|81 × \d|\d × 81|"
                 r"(?:new|validated|checked|admitted) (?:count|total) (?:of|is|was) 8[3-7]|83 (?:graphs )?(?:validated|admitted|computed)",
                 new.replace("This is no new checked count of 83.", "")):
        bad.append("double or new count")
    # No complete sum, no full run and no refused run under way.
    if re.search(r"(?i)(?<!no )\b(?:complete|full|total) (?:sum|result) (?:exists|was formed|is formed)|"
                 r"(?<!no )\bfresh (?:combined |quark )?run (?:was|has been|is) (?:started|completed|run|under ?way)|"
                 r"under ?way|in progress|is running|now running|has started", new):
        bad.append("implied complete sum or run")
    # The corrected label is an uncertainty, never an imaginary part, a changed value or a formatting matter.
    if re.search(r"(?i)imaginary|\bIm\b|value (?:changed|differed)|format(?:ting)? (?:issue|problem)|serializ", new):
        bad.append("uncertainty label")
    # Plain words, no internal codes, no values, no forecast and no contrastive framing.
    plain = re.sub(r"\s+", " ", new)
    if ";" in plain or re.search(r":\s", plain):
        bad.append("punctuation")
    if re.search(r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet|despite)\b", plain):
        bad.append("contrast")
    if re.search(r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|estimated|validat\w*|faster|speed-?up|completion|percent|"
                 r"weeks?|deadline|eta)\b|\d\s*%|\bgain (?:of|was|is)\b", plain):
        bad.append("forecast or speed claim")
    if re.search(r"(?i)\b(?:aa\d+|a\d\d[dr]\d+|hh\d+|jj\d+|pp\d+|mm\d+|kk\d+|oo\d+|q11|q36|topline8|topside6|triangle6|penta4|"
                 r"joined8|tri6\w*|E_delta_s|P500|T-?prime|master 12|symbolica|json|private|receipt|task|token|ledger|grant|"
                 r"claude|opus|astra|gpt|ninjars|oneloopmaster|TIRust|HEPKit|cargo|rustc)\b", plain):
        bad.append("internal code or name")
    if re.search(r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b|\d[eE][+-]?\d|×\s*10|\bsigma\b", plain):
        bad.append("value, hash or path")
    if sorted(set(re.findall(r"\d+\.\d+", plain))) != ["1.95", "1.97", "10.76", "5.40"]:
        bad.append("decimals")
    # Dated audit. The new cutoff appears four times, the earlier stamps keep their counts, nothing comes later.
    for stamp, count in V103_STAMPS.items():
        if html.count(stamp) != count:
            bad.append("stamp " + stamp)
    if re.search(AFTER_V103_CUTOFF, html) or re.search(r"\b(?:2[1-9]|3[01]) Dec 2026\b", strip_v104(html)):
        bad.append("after cutoff")
    if "Partial run on known inputs · to 20 Dec 2026, 21:44 UTC" not in t["progress"].split("Changing momenta", 1)[-1]:
        bad.append("panel stamp")
    if "20:14" in t["implementation-checks"] or "21:44" in t["error-propagation"] + t["implementation-checks"]:
        bad.append("earlier cutoffs moved")
    # Earlier failures, the A and B diagnostic and its conditions stay visible.
    for kept in ("No fresh combined run was started in the trial window to 20 Dec 2026, 20:14 UTC.",
                 "Implementation checks · to 20 Dec 2026, 18:54 UTC · direct check failed",
                 "Events A and B were not checked through the grouped engine.",
                 "Three of four transport benchmarks succeeded and the fourth was not established.",
                 "The six precision failures stay the result of the actual supplier.",
                 "The diagnostic count of 81 and its limits are unchanged."):
        if kept not in t["progress"]:
            bad.append("kept: " + kept[:40])
    if "The same 81 returned together at each of two known events, A and B, and are counted once. Diagnostic only." not in \
            page.attrs.get("progress-figure", {}).get("aria-label", "") + html:
        bad.append("A and B diagnostic")
    # Accessible names for each new list and the details element.
    for key in ("partial-intake", "partial-times", "partial-speed"):
        if page.attrs[key].get("aria-labelledby") != key + "-title" or ('id="%s-title"' % key) not in html:
            bad.append("name " + key)
    if page.attrs["partial-execution"].get("aria-labelledby") != "partial-execution-title":
        bad.append("section name")
    return bad


class StaleV102Guard(unittest.TestCase):
    """Fail on the v102 page and pass on the page with the partial run on known inputs to 21:44 UTC."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        page = Sections(V103_IDS)
        page.feed(cls.html)
        cls.order, cls.attrs, cls.t = page.order, page.attrs, {k: page.joined(k) for k in V103_IDS}
        cls.new = cls.t["partial-execution"]

    def test_page_meets_every_v103_condition(self):
        self.assertEqual(v103_problems(self.html), [])

    def test_controls_catch_regressions(self):
        cases = {
            "complete sum": ("No complete sum exists, and a complete fresh quark calculation on one CPU has no measured time.",
                             "A complete sum exists, and a complete fresh quark calculation on one CPU took 4,127 s."),
            "new count": ("This is no new checked count of 83.", "This is a new validated count of 83."),
            "double count": ("The diagnostic 81 of 87 is unchanged.", "The diagnostic 81 + 83 of 87 is now 164."),
            "imaginary": ("A later review corrected the earlier label of this entry to an uncertainty.",
                          "The difference sits in the imaginary part."),
            "parser": ("so this parser success can not count as a strict pass", "so this parser success counts as a strict pass"),
            "rejection": ("Six triangles at 500 GeV · rejected.", "Six triangles at 500 GeV."),
            "refused run": ("The run decision of 20:14 UTC is separate and refused a fresh run.",
                            "The fresh run refused at 20:14 UTC is under way."),
            "speed claim": ("this measures no full calculation", "this is a full calculation speedup of 2.6"),
            "affinity": ("Child thread counts were not measured, ", ""),
            "rustred": ("did not call RustRed", "used RustRed"),
            "determinism": ("This covers the tested path and inputs only and shows no determinism.", "This proves determinism."),
            "phase": ("no physical phase is proved", "the physical phase is proved"),
            "fourth benchmark": ("The fourth transport benchmark stays not established.", ""),
            "late date": ("Partial run on known inputs · to 20 Dec 2026, 21:44 UTC.", "Partial run on known inputs · to 20 Dec 2026, 22:10 UTC."),
            "forecast": ("The count of 81 stays a diagnostic with all its limits.</p>",
                         "The count of 81 stays a diagnostic with all its limits. A full run will follow.</p>"),
            "internal code": ("A separate partial test ran", "A separate partial test (hh28) ran"),
            "stamp": ("<span>Partial run on known inputs · to 20 Dec 2026, 21:44 UTC</span>", ""),
            "answer moved": ('          <p class="progress-lead" id="partial-answer">', '          <p class="progress-lead" id="partial-answer-x">'),
        }
        for label, (old, new) in cases.items():
            self.assertEqual(self.html.count(old), 1, label)
            self.assertTrue(v103_problems(self.html.replace(old, new)), label)

    def test_new_section_is_dated_separate_and_reachable_without_a_new_jump_link(self):
        o = self.order.index
        self.assertEqual(self.html.count('<time datetime="2026-12-20T21:44Z">'), 1)
        self.assertLess(o("error-propagation"), o("partial-execution"))
        self.assertLess(o("partial-execution"), o("progress-notes"))
        self.assertLess(self.html.index('id="partial-answer"'), self.html.index('class="progress-dates"'))
        self.assertEqual(self.html.split('id="partial-answer"', 1)[1].split("</p>", 1)[0].count("<a "), 1)
        self.assertIn('<a href="#partial-execution-title">partial run</a>', self.html)
        self.assertEqual(self.html.count('class="correction-link"'), 4)
        self.assertEqual(self.html.count('class="progress-jump"'), 1)
        for key, n in V103_LISTS.items():
            self.assertEqual(self.html.split('id="%s"' % key, 1)[1].split("</ul>", 1)[0].count("<li>"), n, key)
        self.assertEqual(self.html.split('id="partial-execution-details"', 1)[1].split("</details>", 1)[0].count("<p>"), 11)
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, self.order, target)
        # The answer stays short so the first screen does not grow much.
        self.assertLess(len(self.t["partial-answer"]), 420)

    def test_known_inputs_and_scopes_are_named(self):
        for scope in ("on known inputs", "at two known events", "the shifted energy", "the projected 500 GeV event",
                      "isolated triangle program", "A separate grouped RustRed test over five settings",
                      "This covers the tested path and inputs only", "on synthetic inputs", "with synthetic workers only"):
            self.assertIn(scope, self.new, scope)
        self.assertIn("separate test at known events", self.new)
        self.assertNotRegex(self.new, r"(?i)\b(?:all events|any event|every event|new event|changing momenta)\b")

    def test_v102_page_fails_this_guard(self):
        old = self.html
        old = old.split('          <section class="pole-check" id="partial-execution"', 1)[0] + \
            '          <details class="progress-more" id="progress-notes">' + \
            old.split('          <details class="progress-more" id="progress-notes">', 1)[1]
        old = re.sub(r'\n          <p class="progress-lead" id="partial-answer">.*?</p>', "", old, count=1, flags=re.S)
        old = old.replace("<span>Partial run on known inputs · to 20 Dec 2026, 21:44 UTC</span>", "")
        self.assertNotIn('id="partial-execution"', old)
        self.assertTrue(v103_problems(old))


V104_PHRASES = {
    "solver-answer": (
        "Solver update · to 21 Dec 2026, 00:40 UTC.",
        "Only the coefficient stage of the six triangle graphs took less time, in an unreleased test at known inputs.",
        "The complete quark calculation still has no measured time and the full linear light-quark term is still missing.",
        "No graph credit is added."),
    "solver-update": (
        "Added after the partial run · unreleased tests at known inputs · no complete calculation · no graph credit · no values shown",
        "The complete quark calculation still has no measured time, and the full linear light-quark term is still missing.",
        "The earlier partial run still leaves out the four pentabubble graphs, and the earlier refusal of a fresh complete trial "
        "stands.", "Only the new unreleased coefficient build used the new solver.",
        "There is no measured gain for the complete calculation and no new graph credit.",
        "The diagnostic count of 81 of 87 stays unchanged."),
    "solver-speed": (
        "Reduction writes each graph as coefficients times a small set of master integrals",
        "whose entries are Laurent series, the expansion in the regulator ε",
        "nearly three quarters of the recorded elapsed time across the three calls, including the refused call at 500 GeV",
        "The two groups on the top line and top side took about a fifth together.", "Separate setup is excluded.",
        "Seven groups shared one CPU with their supervising process.",
        "The three calls used known inputs, the shifted energy, the projected 500 GeV input and the shifted energy again.",
        "through a thin adapter and uses the engine’s own arithmetic",
        "It skips zero terms, batches inversions and reuses the fixed pivots.",
        "The older measurements used an unreleased Laurent engine and found no RustRed call in the coefficient stage or in the "
        "master transport.", "The earlier roughly twofold RustRed result came from a different test over five settings."),
    "solver-table": (
        "Six-triangle coefficient stage · one thread · median elapsed time over three pairs per input · unchanged numerators",
        "Known input", "Earlier optimized solver", "New RustRed solver", "Shifted energy", "Projected 500 GeV"),
    "solver-table-note": (
        "Across single pairs the gain ranged from about 1.07 to 1.69 times on a shared host.",
        "Outputs were identical after timing and other incidental fields were excluded.",
        "One interrupted run is kept and its replacement is labelled separately."),
    "solver-limits": (
        "These are times of the coefficient stage.", "RustRed has no installed release with this change.",
        "The change is unreleased and not in production use.",
        "The new solver changed no checked output, so timing and numerical precision are tested separately.",
        "The original strict failure of the direct precision check stands.",
        "by reusing expressions shared across spin dimensions",
        "The call for 24 fields went from about 41 to 21 s at the shifted energy and from about 40 to 21 s at 500 GeV, and every "
        "paired field comparison was exact.",
        "Its coefficient-stage times came from one pair per input on the earlier optimized solver and stand apart from the table.",
        "The two tests are separate and their ratios are never multiplied.",
        "Both changes remain unreleased.", "The numerator change still needs an independent review and rebuild",
        "the solver change awaits its independent review", "that review failed its frozen equality rule",
        "about 38,107 CPU seconds with up to 15 jobs at a time, and its elapsed time is a different quantity",
        "all reached the region cap without meeting their tolerance", "makes no speed claim",
        "found no change worth a paired test", "Still missing for the full term.",
        "a triangle record with both leading uncertainties at 500 GeV, a strict pass of the lower orders and a measured complete "
        "calculation"),
    "solver-corrections": (
        "The earlier statement of 15 of 18 components inside the stated uncertainty was wrong.",
        "five at the projected 500 GeV input and four at the shifted energy, include repeats",
        "All nine real parts miss the stated uncertainty and all nine imaginary parts lie inside.",
        "So 9 of 18 components agree at one times the uncertainty and all 18 at three times.",
        "The single pole stays at 18 of 18.",
        "A separate check over six settings shows the same six real misses, with 30 of 36 components inside, 24 of them "
        "structural zeros through the double pole.",
        "This is separate from the four earlier archived failures and sets no new error rule.",
        "The split of its integration contour stands.", "A later test reproduced the original failure with the actual code.",
        "A fixed minimum panel width stalled the refinement at one corner.", "Adding the split alone did not fix this.",
        "A relative threshold restored convergence in 16 of 16 controlled checks, and the error estimates still exceed those of "
        "the references.", "The original failures stay on record.",
        "Agreement within a joint error allowance is not the same as independently small enough uncertainties.",
        "came from one stored result packet per input, which covered all four graphs",
        "The conditions of that diagnostic and all earlier failures stay in force."),
    "solver-triangles": (
        "proved the nineteen zeros and the eight constants in the scalar convention",
        "A further check confirmed the three mirrored rows used in production.",
        "stay conditional on the exact grouped source and normalization and on identifying the physical basis",
        "Checks at fixed inputs can not certify arbitrary kinematics.", "checks a conditional solution only",
        "remains a premise that needs more evidence",
        "raised the direct comparison from 2 of 8 to 5 of 8 components in the best tested setting",
        "The narrowest three still failed because of the printed precision.",
        "met the original two-part comparison at the shifted energy on all 8 components with a wider checked print",
        "Its cold repeats differed and the planned limit on the printing error failed.",
        "The independent high-precision comparison was unavailable because one route difference exceeded its estimate.",
        "None of this supplies the missing leading uncertainties at 500 GeV, and the new printed records have no qualification "
        "or release.", "The original failure and the separate grouped test stay on record.",
        "A review checked the printing procedure on synthetic data only.",
        "It did not check the eight emitted entries, the master transport or the released core reader.",
        "The arithmetic allowance stays unproven, so this is no independent validation of the actual record.",
        "stands for the original test, which stopped near an unhandled denominator before any comparison",
        "agreed directly on all entries except four", "No certified truncation bound follows",
        "the shared coefficients and the choice of physical continuation are not approved",
        "This is a separate benchmark and no rerun of the check missed in the output test.",
        "made the triangle master outputs repeatable across two builds",
        "It also slowed the computation and lost one verified digit, and its uncertainty failed the strict size rule.",
        "Nothing changed in production."),
}
V104_IDS = ["progress", "progress-jump", "partial-answer", "solver-answer", "progress-answer", "partial-execution",
            "partial-execution-details", "triangle-limits", "solver-update", "solver-update-title", "solver-speed", "solver-table",
            "solver-table-note", "solver-limits", "solver-corrections", "solver-triangles", "progress-notes"]
V104_LISTS = {"solver-speed": 2, "solver-limits": 6, "solver-corrections": 3, "solver-triangles": 5}
# Every number in the new answer and section. A new or changed number fails the guard.
V104_NUMBERS = ["00", "1.07", "1.69", "2", "5", "8", "9", "15", "16", "18", "21", "24", "30", "36", "38,107", "40", "41", "81",
                "87", "131", "207", "436", "500", "557", "2026"]
# The two rows of the coefficient-stage table, exactly.
V104_ROWS = ('<tr><th scope="row">Shifted energy</th><td>about 207 s</td><td>about 131 s</td></tr>',
             '<tr><th scope="row">Projected 500 GeV</th><td>about 557 s</td><td>about 436 s</td></tr>')


def v104_problems(html):
    """Return the unmet v104 conditions. Empty for the v104 page, non-empty for the v103 page and for pages that claim a
    complete gain or run, multiply separate ratios, add or double a count, restore the wrong double-pole count or the old
    cause, drop a limit, a scope or the refusal, name internal codes or add a later date."""
    if 'id="solver-update"' not in html or 'id="solver-answer"' not in html:
        return ["missing v104 section or answer"]
    page = Sections(V104_IDS)
    page.feed(html)
    t = {k: page.joined(k) for k in V104_IDS}
    o = page.order.index
    bad = []
    if not (html.index('id="partial-answer"') < html.index('id="solver-answer"') < html.index('class="progress-dates"')
            < html.index('id="progress-answer"')):
        bad.append("answers not before the date stamps")
    if not (o("partial-execution") < o("solver-update") < o("progress-notes")):
        bad.append("order")
    if t["solver-update-title"] != "Solver update and corrections · to 21 Dec 2026, 00:40 UTC":
        bad.append("title")
    for key, phrases in V104_PHRASES.items():
        for phrase in phrases:
            if phrase not in t[key]:
                bad.append("%s: %s" % (key, phrase[:40]))
    new = t["solver-answer"] + " " + t["solver-update"]
    plain = re.sub(r"\s+", " ", new)
    # The 81 keeps its diagnostic qualifier, the progress counts stay and nothing is added or doubled.
    if re.findall(r"<strong>(\d+) <span>", html) != ["81", "77", "4", "6"]:
        bad.append("progress counts")
    if plain.count("81") != 2 or "diagnostic count of 81 of 87 stays unchanged" not in plain:
        bad.append("81 qualifier")
    if re.search(r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|\b(?:83|85|91|154|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|"
                 r"(?:new|validated|checked|admitted) (?:count|total|credit) (?:of|is|was) \d|graph credit (?:of|is|was) \d", plain):
        bad.append("double or new count")
    # No complete gain, no complete or fresh run, no product of separate ratios, no production or release claim.
    if re.search(r"(?i)(?<!no )measured gain for the complete|complete (?:quark )?calculation (?:now |)(?:took|takes|ran|runs|is|was|became) "
                 r"(?:about |now |)(?:\d|quicker|shorter)|full (?:run|calculation|term) (?:took|takes|exists|is complete)|"
                 r"(?<!no )fresh (?:complete |combined |quark )?(?:run|trial) (?:was|has been|is) (?:started|completed|under ?way)|"
                 r"\d+(?:\.\d+)? ?(?:×|x) ?\d|ratios? (?:multiply|combine|compound)|(?<!not )in production use|"
                 r"has an installed release|(?<!no )installed release", plain):
        bad.append("complete gain, run, product or release")
    if "There is no measured gain for the complete calculation" not in plain or "never multiplied" not in plain:
        bad.append("missing no-gain or no-product statement")
    # Plain words, no internal codes, no values, no percent sign and no forecast.
    if ";" in plain or re.search(r":\s", plain):
        bad.append("punctuation")
    if re.search(r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet|despite)\b", plain):
        bad.append("contrast")
    if re.search(r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|estimated|faster|speed-?up|completion|percent|weeks?|deadline|"
                 r"eta|private|soon|next)\b|\d\s*%", plain):
        bad.append("forecast, percent or private")
    if re.search(r"(?i)\b(?:aa\d+|a\d\d[dr]\d+|aac\d*|hh\d+|jj\d+|pp\d+|mm\d+|kk\d+|oo\d+|q11|q36|topline8|topside6|triangle6|"
                 r"penta4|tri6\w*|track ?5|rustred-laurent|E_delta_s|P500|T-?prime|master 12|symbolica|json|receipt|task|token|"
                 r"ledger|grant|claude|opus|astra|gpt|ninjars|oneloopmaster|TIRust|cargo|rustc|crate|amendment)\b", plain):
        bad.append("internal code or name")
    if re.search(r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b|\d[eE][+-]?\d|×\s*10|\bsigma\b", plain):
        bad.append("value, hash or path")
    if sorted(set(re.findall(r"\d+(?:[.,]\d+)*", plain)), key=lambda x: float(x.replace(",", ""))) != \
            sorted(V104_NUMBERS, key=lambda x: float(x.replace(",", ""))):
        bad.append("numbers")
    for phrase in V104_TABLE_TIMES:
        if html.count(phrase) != 1 or phrase not in t["solver-table"]:
            bad.append("table time " + phrase)
    # Corrections in place keep the history visible. The wrong count and the old cause never stand unqualified.
    for gone in ("found 15 of 18 components for the double pole", "The three misses at the shifted energy",
                 "The explanation through an unsplit corner is inferred from the source.", "551 of 555", "555 of 555"):
        if gone in html:
            bad.append("stale: " + gone[:40])
    for kept in ("was stated here as 15 of 18 components for the double pole. That count was wrong.",
                 "The proof for ε⁻³ still assumes nineteen further zeros in the compiled starting orders. A later independent "
                 "derivation proved them", "The fourth transport benchmark stays not established.",
                 "Three of four transport benchmarks succeeded and the fourth was not established.",
                 "did not call RustRed", "The run decision of 20:14 UTC is separate and refused a fresh run.",
                 "The diagnostic 81 of 87 is unchanged.", "The count of 81 stays a diagnostic with all its limits."):
        if kept not in t["progress"]:
            bad.append("kept: " + kept[:40])
    if html.count("15 of 18") != 2:
        bad.append("15 of 18 outside the corrections")
    # One dated stamp three times, one time element, nothing later, earlier cutoffs unchanged.
    for stamp, count in dict(V103_STAMPS, **V104_STAMPS).items():
        if html.count(stamp) != count:
            bad.append("stamp " + stamp)
    if html.count('<time datetime="2026-12-21T00:40Z">') != 1 or re.search(r"\b(?:2[1-9]|3[01]) Dec 2026\b", strip_v104(html)):
        bad.append("after cutoff")
    if "<span>Solver update and corrections · to 21 Dec 2026, 00:40 UTC</span>" not in html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]:
        bad.append("panel stamp")
    # The short answer has one internal link, the jump row is unchanged and every list and the table have a name.
    answer = html.split('id="solver-answer"', 1)[1].split("</p>", 1)[0]
    if answer.count("<a ") != 1 or '<a href="#solver-update-title">solver update</a>' not in answer or len(t["solver-answer"]) >= 420:
        bad.append("answer link or length")
    if html.count('class="progress-jump"') != 1 or html.count('class="correction-link"') != 4:
        bad.append("jump row")
    for key, n in V104_LISTS.items():
        if page.attrs[key].get("aria-labelledby") != key + "-title" or ('id="%s-title"' % key) not in html or \
                html.split('id="%s"' % key, 1)[1].split("</ul>", 1)[0].count("<li>") != n:
            bad.append("list " + key)
    table = html.split('id="solver-table"', 1)[1].split("</table>", 1)[0]
    if any(table.count(row) != 1 for row in V104_ROWS):
        bad.append("table rows")
    if page.attrs["solver-table"].get("aria-describedby") != "solver-table-note" or table.count("<tr>") != 3 or \
            table.count('<th scope="row">') != 2 or table.count('<th scope="col">') != 3 or "<caption>" not in table:
        bad.append("table")
    if page.attrs["solver-update"].get("aria-labelledby") != "solver-update-title":
        bad.append("section name")
    if "Solver update and corrections" in t["partial-execution"] or "The earlier statement of 15 of 18" in t["partial-execution"]:
        bad.append("solver update nested in the partial run")
    return bad


class StaleV103Guard(unittest.TestCase):
    """Fail on the v103 page and pass on the page with the solver update and corrections to 21 Dec 2026, 00:40 UTC."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))

    def test_page_meets_every_v104_condition(self):
        self.assertEqual(v104_problems(self.html), [])

    def test_controls_catch_regressions(self):
        cases = {
            "complete gain": ("There is no measured gain for the complete calculation and no new graph credit.",
                              "The complete calculation is now 1.58 times quicker and no new graph credit."),
            "complete time": ("The complete quark calculation still has no measured time and the full linear",
                              "The complete quark calculation now takes about 3,000 s and the full linear"),
            "new count": ("No graph credit is added.", "A new count of 87 is added."),
            "double count": ("The diagnostic count of 81 of 87 stays unchanged.", "The diagnostic count of 81 + 6 of 87 stays unchanged."),
            "qualifier": ("The diagnostic count of 81 of 87 stays unchanged.", "The count stays unchanged."),
            "wrong count back": ("was stated here as 15 of 18 components for the double pole. That count was wrong.",
                                 "found 15 of 18 components for the double pole."),
            "old cause back": ("The explanation through an unsplit corner was inferred from the source and is corrected",
                               "The explanation through an unsplit corner is inferred from the source. It is corrected"),
            "single pole": ("The single pole stays at 18 of 18.", "The single pole stays at 15 of 18."),
            "product": ("The two tests are separate and their ratios are never multiplied.",
                        "Together the two ratios multiply to about 2.1 × 1.3."),
            "production": ("The change is unreleased and not in production use.", "The change is now in production use."),
            "release": ("RustRed has no installed release with this change.", "RustRed has an installed release with this change."),
            "synthetic": ("A review checked the printing procedure on synthetic data only.", "A review checked the printing procedure."),
            "pentabubbles": ("The earlier partial run still leaves out the four pentabubble graphs, and",
                             "The earlier partial run now includes the four pentabubble graphs, and"),
            "refusal": (", and the earlier refusal of a fresh complete trial stands.", "."),
            "rerun": ("This is a separate benchmark and no rerun of the check missed in the output test.",
                      "This is the successful rerun of the check missed in the output test."),
            "table value": ("<td>about 207 s</td>", "<td>about 107 s</td>"),
            "nested": ("          </details>\n          </section>\n          <section class=\"pole-check\" id=\"solver-update\"",
                       "          </details>\n          <section class=\"pole-check\" id=\"solver-update\""),
            "percent": ("took about a fifth together.", "took about 19% together."),
            "private": ("in an unreleased test at known inputs.", "in a private test at known inputs."),
            "internal code": ("A new unreleased RustRed component", "A new unreleased RustRed component (aa35)"),
            "forecast": ("No graph credit is added.", "No graph credit is added. A full run will follow."),
            "late date": ("<span>Solver update and corrections · to 21 Dec 2026, 00:40 UTC</span>",
                          "<span>Solver update and corrections · to 21 Dec 2026, 02:10 UTC</span>"),
            "stamp": ("<span>Solver update and corrections · to 21 Dec 2026, 00:40 UTC</span>", ""),
            "answer moved": ('<p class="progress-lead" id="solver-answer">', '<p class="progress-lead" id="solver-answer-x">'),
            "limit dropped": ("Its cold repeats differed and the planned limit on the printing error failed. ", ""),
            "precision": ("The new solver changed no checked output, so timing and numerical precision are tested separately.",
                          "The new solver also improved the precision."),
        }
        for label, (old, new) in cases.items():
            self.assertEqual(self.html.count(old), 1, label)
            self.assertTrue(v104_problems(self.html.replace(old, new)), label)

    def test_new_section_is_dated_separate_and_reachable_without_a_new_jump_link(self):
        page = Sections(V104_IDS)
        page.feed(self.html)
        o = page.order.index
        self.assertEqual(self.html.count('<time datetime="2026-12-21T00:40Z">'), 1)
        self.assertEqual(self.html.count(V104_STAMP), 3)
        self.assertLess(o("partial-execution"), o("solver-update"))
        self.assertLess(o("solver-update"), o("progress-notes"))
        self.assertLess(self.html.index('id="solver-answer"'), self.html.index('class="progress-dates"'))
        self.assertEqual(self.html.count('class="progress-jump"'), 1)
        for target in re.findall(r'href="#([\w-]+)"', self.html):
            self.assertIn(target, page.order, target)
        self.assertEqual(self.html.count('href="#solver-corrections-title"'), 2)
        self.assertEqual(self.html.count('href="#solver-triangles-title"'), 1)

    def test_scopes_are_named(self):
        page = Sections(V104_IDS)
        page.feed(self.html)
        new = page.joined("solver-update")
        for scope in ("at two known inputs", "unreleased tests at known inputs", "on a shared host", "one thread",
                      "three pairs per input", "one pair per input", "on synthetic data only", "at the shifted energy",
                      "projected 500 GeV", "Coefficient stage only."):
            self.assertIn(scope, new, scope)
        self.assertNotRegex(new, r"(?i)\b(?:all events|any event|every event|new event|changing momenta|arbitrary events)\b")

    def test_v103_page_fails_this_guard(self):
        old = self.html
        old = old.split('          <section class="pole-check" id="solver-update"', 1)[0] + \
            '          <details class="progress-more" id="progress-notes">' + \
            old.split('          <details class="progress-more" id="progress-notes">', 1)[1]
        old = re.sub(r'\n          <p class="progress-lead" id="solver-answer">.*?</p>', "", old, count=1, flags=re.S)
        old = old.replace("<span>Solver update and corrections · to 21 Dec 2026, 00:40 UTC</span>", "")
        old = old.replace("was stated here as 15 of 18 components for the double pole. That count was wrong.",
                          "found 15 of 18 components for the double pole and all 18 for the single pole.")
        self.assertNotIn('id="solver-update"', old)
        self.assertTrue(v104_problems(old))


V105_PHRASES = {
    "timing-answer": (
        "Direct timing · to 21 Dec 2026, 01:58 UTC.",
        "A separate rerun timed the new solver and the quicker numerator together in the coefficient stage of the six triangle "
        "graphs.", "by a little over two fifths at both inputs.",
        "No full-channel time, installed change, graph credit or complete result follows."),
    "timing-update": (
        "Separate rerun after the 00:40 update · unreleased builds at two known inputs · coefficient stage only · no graph "
        "credit · no values shown",
        "directly against the earlier optimized baseline",
        "from about 2 min 33 s to 1 min 28 s at the shifted energy and from about 8 min 45 s to 4 min 54 s at the projected "
        "500 GeV input", "The new solver alone saved about one fifth at either input.",
        "The complete quark calculation still has no measured time, and the full linear light-quark term is still missing.",
        "The count of 81 of 87 stays a diagnostic and is unchanged.",
        "median elapsed time of three matched runs per build and input",
        "All runs used one CPU and one math thread on a shared host.",
        "The timed stage includes the numerator program, the reconstruction and the withheld checks.",
        "Builds, master transport and final assembly are excluded.",
        "no ratios of separate tests are multiplied",
        "The compared coefficients agreed between the baseline and the new solver at both inputs.",
        "The two numerator builds agreed after the numerator program identity and its timings were excluded.",
        "Some comparison fields were revised after the first differences were seen.",
        "This is agreement at two historical inputs and no proved error bound.",
        "Some rebuilt programs did not reproduce their recorded binaries byte for byte.",
        "The new library does not enforce its input limit on one call outside its supported range.",
        "The engine rejects that input.",
        "No full-channel timing, installed change, new credit, fresh event or complete signed result follows.",
        "Both changes stay unreleased.",
        "The original separate tests keep their own timing limits and nothing is extrapolated from them.",
        "The seven group observations of the partial run are distinct from the missing four-graph pentabubble group.",
        "The earlier refusal to launch a fresh complete trial stands.",
        "the lower-order calculation combined some factors in a varying order",
        "made the uncertainties repeatable at both inputs and left the central values unchanged",
        "The new error record at the shifted energy still differs from the archived record, so that strict failure stands.",
        "This test is separate from the triangle master tests.",
        "The 00:40 update gave the wrong cause for the rise from 2 of 8 to 5 of 8 components.",
        "That explanation is superseded and the item above is corrected in place.",
        "The direct pole test at the shifted energy passed 2 of 8 components with the released output.",
        "Changed error bookkeeping brought it to 3 of 8 at the default input precision.",
        "Master inputs with 64 digits and that change brought it to 5 of 8, with the output still printed to 30 significant "
        "digits.", "The remaining three missed the requirement on the size of the uncertainty.",
        "Later separate tests with a wider output reached 8 of 8 at the shifted energy.",
        "This is a diagnostic result with no qualification, and agreement is no proved error bound.",
        "An independent reading of the saved packets found that cold repeats still differed.",
        "Two leading uncertainties at 500 GeV are still unavailable.",
        "accepted all 12 packets on format and event only", "A wrong sign can pass it, and the checker does not verify physics.",
        "A rounding review found gaps on synthetic cases with root conditioning and a term rounded to zero.",
        "These synthetic gaps imply no observed failure of a physical error radius."),
    "solver-triangles": (
        "Higher-precision master inputs raised the direct comparison from 2 of 8 to 5 of 8 components in the best tested "
        "setting, with the output print unchanged.",
        "An earlier wording here gave the wrong cause and is superseded by the correction below.",
        "The narrowest three still failed because of the printed precision."),
    "solver-update": (
        "Seven groups shared one CPU with their supervising process. Their CPU affinity was recorded, and continuous "
        "isolation and thread counts were not verified.",
        "with 30 of 36 components inside, 24 of them structural zeros through the double pole.",
        "Twenty-four lower jobs took about three tenths.",
        "Outputs were identical after timing and other incidental fields were excluded. The unfiltered reconstruction and "
        "withheld-check records differed.",
        "The first candidate missed its expected gain and a later third variant was rejected.",
        "The new solver changed no checked output"),
}
V105_IDS = ["progress", "solver-answer", "timing-answer", "progress-dates", "solver-update", "solver-triangles",
            "timing-update", "timing-update-title", "timing-table", "timing-table-note", "timing-limits", "timing-precision",
            "progress-notes"]
V105_LISTS = {"timing-limits": 4, "timing-precision": 4}
# Every number in the new answer and section. A new or changed number fails the guard.
V105_NUMBERS = ["00", "01", "1", "2", "3", "4", "5", "7", "8", "12", "21", "28", "30", "33", "40", "45", "54", "58", "64", "81",
                "87", "500", "2026"]
V105_ROWS = ('<tr><th scope="row">Earlier optimized baseline</th><td>about 2 min 33 s</td><td>about 8 min 45 s</td></tr>',
             '<tr><th scope="row">New solver, same numerator</th><td>about 2 min 3 s</td><td>about 7 min 2 s</td></tr>',
             '<tr><th scope="row">New solver, quicker numerator</th><td>about 1 min 28 s</td><td>about 4 min 54 s</td></tr>')
V105_DATE_ROW_SPANS = 16


def v105_sentences(text):
    return [x.strip() for x in re.split(r"(?<=[.!?])\s+", re.sub(r"\s+", " ", text)) if x.strip()]


def v105_problems(html):
    """Return the unmet v105 conditions. Empty for the v105 page, non-empty for the v104 page and for pages that credit a
    wider print with the rise to 5 of 8, qualify the 8 of 8, drop a limit or a scope, add or double a count, multiply
    separate ratios, name internal codes, add a date stamp to the date row or a later date."""
    bad = []
    # The wrong attribution of the v104 page, in any wording, anywhere on the page.
    plain_page = re.sub(r"<[^>]+>", " ", html)
    for sentence in v105_sentences(plain_page):
        if "5 of 8" in sentence and re.search(r"(?i)\bwid(?:er|en\w*)\b", sentence):
            bad.append("wrong attribution: " + sentence[:60])
        if "8 of 8" in sentence and re.search(r"(?i)(?<!no )\bqualified\b|qualified result", sentence):
            bad.append("8 of 8 qualified")
    if "A wider print of the triangle output raised" in html:
        bad.append("wrong attribution kept")
    if 'id="timing-update"' not in html or 'id="timing-answer"' not in html:
        return bad + ["missing v105 section or answer"]
    page = Sections(V105_IDS)
    page.feed(html)
    t = {k: page.joined(k) for k in V105_IDS}
    o = page.order.index
    if not (html.index('id="solver-answer"') < html.index('id="timing-answer"') < html.index('class="progress-dates"')
            < html.index('id="progress-answer"')):
        bad.append("answers not before the date stamps")
    if not (o("solver-update") < o("timing-update") < o("progress-notes")):
        bad.append("order")
    if t["timing-update-title"] != "Direct timing and precision correction · to 21 Dec 2026, 01:58 UTC":
        bad.append("title")
    for key, phrases in V105_PHRASES.items():
        for phrase in phrases:
            if phrase not in re.sub(r"\s+", " ", t[key]):
                bad.append("%s: %s" % (key, phrase[:40]))
    new = re.sub(r"\s+", " ", t["timing-answer"] + " " + t["timing-update"])
    # The 81 keeps its diagnostic qualifier, the progress counts stay and nothing is added or doubled.
    if re.findall(r"<strong>(\d+) <span>", html) != ["81", "77", "4", "6"]:
        bad.append("progress counts")
    if new.count("81") != 1 or "The count of 81 of 87 stays a diagnostic and is unchanged." not in new:
        bad.append("81 qualifier")
    if re.search(r"(?i)\b(?:8[2-7]|9\d) (?:of|/) 87\b|\b(?:83|85|88|91|154|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|"
                 r"(?:new|validated|checked|admitted) (?:count|total|credit) (?:of|is|was) \d|graph credit (?:of|is|was) \d", new):
        bad.append("double or new count")
    # No complete gain, no full-channel time, no product of separate ratios, no adoption or readiness claim.
    if re.search(r"(?i)complete (?:quark )?calculation (?:now |)(?:took|takes|ran|runs|is|was|became) (?:about |now |)"
                 r"(?:\d|quicker|shorter)|full[- ]channel (?:time|timing) (?:is|was|of)|(?<!no )fresh (?:complete |combined )?"
                 r"(?:run|trial) (?:was|has been|is) (?:started|completed)|\d+(?:\.\d+)? ?(?:×|x) ?\d|ratios? (?:multiply|combine|"
                 r"compound)|(?<!not )in production|adopted|fully operational|ready for (?:use|production)|"
                 r"complete physical contribution|(?<!no )installed release|(?<!no )proved error bound", new):
        bad.append("complete gain, product, adoption or bound")
    if new.count("no proved error bound") != 2:
        bad.append("agreement distinguished from a bound")
    # Plain words, no internal codes, no values, no percent and no forecast.
    if ";" in new or re.search(r":\s", new):
        bad.append("punctuation")
    if re.search(r"(?i)\b(?:but|whereas|rather than|instead of|unlike|however|although|though|while|yet|despite)\b", new):
        bad.append("contrast")
    if re.search(r"(?i)\b(?:will|would|expect(?:ed)? to|forecast|estimated|faster|speed-?up|completion|percent|weeks?|deadline|"
                 r"eta|private|soon|next)\b|\d\s*%", new):
        bad.append("forecast, percent or private")
    if re.search(r"(?i)\b(?:aa\d+|a\d\d[dr]\d+|hh\d+|jj\d+|pp\d+|mm\d+|kk\d+|oo\d+|tri6\w*|rustred-laurent|E_delta_s|P500|"
                 r"T-?prime|symbolica|rustflow|json|receipt|task|token|ledger|grant|claude|opus|astra|gpt|cargo|crate|germ)\b", new):
        bad.append("internal code or name")
    if re.search(r"\b[0-9a-f]{12,}\b|/(?:home|shared|tmp|common)/|https?:|\.rs\b|\.py\b|\d[eE][+-]?\d|×\s*10|\bsigma\b", new):
        bad.append("value, hash or path")
    if set(re.findall(r"\d+(?:[.,]\d+)*", new)) != set(V105_NUMBERS) or len(set(V105_NUMBERS)) != len(V105_NUMBERS):
        bad.append("numbers")
    # The optional v104 review wording is fixed and stale forms are gone.
    for gone in ("just under a third", "A quicker solver changes no number", "30 of 36 components inside and 24 structural"):
        if gone in html:
            bad.append("stale: " + gone[:40])
    # Two stamps, one time element, nothing in the date row, no later date and the earlier cutoffs unchanged.
    for stamp, count in dict(V103_STAMPS, **V104_STAMPS, **V105_STAMPS).items():
        if html.count(stamp) != count:
            bad.append("stamp " + stamp)
    if html.count('<time datetime="2026-12-21T01:58Z">') != 1 or \
            re.search(r"\b(?:2[1-9]|3[01]) Dec 2026\b", html.replace(V104_STAMP, "").replace(V105_STAMP, "").replace(V106_STAMP, "").replace(V107_STAMP, "")):
        bad.append("after cutoff")
    row = html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]
    if "01:58" in row or row.count("<span>") != V105_DATE_ROW_SPANS:
        bad.append("date row grew")
    answer = html.split('id="timing-answer"', 1)[1].split("</p>", 1)[0]
    if answer.count("<a ") != 1 or '<a href="#timing-update-title">direct timing</a>' not in answer or \
            len(t["timing-answer"]) >= 420:
        bad.append("answer link or length")
    if html.count('class="progress-jump"') != 1 or html.count('class="correction-link"') != 4:
        bad.append("jump row")
    if html.count('href="#timing-precision-title"') != 1:
        bad.append("correction link")
    for key, n in V105_LISTS.items():
        if page.attrs[key].get("aria-labelledby") != key + "-title" or ('id="%s-title"' % key) not in html or \
                html.split('id="%s"' % key, 1)[1].split("</ul>", 1)[0].count("<li>") != n:
            bad.append("list " + key)
    table = html.split('id="timing-table"', 1)[1].split("</table>", 1)[0]
    if any(table.count(row) != 1 for row in V105_ROWS) or table.count("<tr>") != 4 or \
            table.count('<th scope="row">') != 3 or table.count('<th scope="col">') != 3 or "<caption>" not in table or \
            page.attrs["timing-table"].get("aria-describedby") != "timing-table-note":
        bad.append("table")
    if page.attrs["timing-update"].get("aria-labelledby") != "timing-update-title":
        bad.append("section name")
    return bad


class StaleV104Guard(unittest.TestCase):
    """Fail on the v104 page and pass on the page with the direct timing and precision correction to 01:58 UTC."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))

    def test_page_meets_every_v105_condition(self):
        self.assertEqual(v105_problems(self.html), [])

    def test_wrong_attribution_of_five_of_eight_fails(self):
        fixed = ("Higher-precision master inputs raised the direct comparison from 2 of 8 to 5 of 8 components in the best "
                 "tested setting, with the output print unchanged.")
        self.assertEqual(self.html.count(fixed), 1)
        for wrong in ("A wider print of the triangle output raised the direct comparison from 2 of 8 to 5 of 8 components in the "
                      "best tested setting.",
                      "Widening the printed output raised the direct comparison from 2 of 8 to 5 of 8 components in the best "
                      "tested setting, with the output print unchanged.",
                      "Higher-precision master inputs and a wider output raised the direct comparison from 2 of 8 to 5 of 8 "
                      "components in the best tested setting, with the output print unchanged."):
            problems = v105_problems(self.html.replace(fixed, wrong))
            self.assertTrue(any(p.startswith("wrong attribution") for p in problems), wrong)

    def test_controls_catch_regressions(self):
        cases = {
            "qualified 8 of 8": ("This is a diagnostic result with no qualification, and agreement is no proved error bound.",
                                 "This 8 of 8 is a qualified result."),
            "bound": ("This is agreement at two historical inputs and no proved error bound.",
                      "This is agreement at two historical inputs and a proved error bound."),
            "count": ("The count of 81 of 87 stays a diagnostic and is unchanged.", "The count of 81 + 6 of 87 is unchanged."),
            "qualifier": ("The count of 81 of 87 stays a diagnostic and is unchanged.", "The count is unchanged."),
            "product": ("no ratios of separate tests are multiplied", "the separate ratios multiply to about 0.71 × 0.80"),
            "full channel": ("No full-channel time, installed change, graph credit or complete result follows.",
                             "The full-channel time is now known."),
            "adoption": ("Both changes stay unreleased.", "Both changes are adopted."),
            "cold repeats": ("An independent reading of the saved packets found that cold repeats still differed.", ""),
            "wrong sign": ("A wrong sign can pass it, and the checker does not verify physics.", "The checker verifies physics."),
            "radius": ("These synthetic gaps imply no observed failure of a physical error radius.", ""),
            "lower failure": ("so that strict failure stands.", "so that failure is resolved."),
            "refusal": ("The earlier refusal to launch a fresh complete trial stands.", ""),
            "affinity": ("Their CPU affinity was recorded, and continuous isolation and thread counts were not verified.",
                         "They ran in continuous isolation."),
            "zeros": ("with 30 of 36 components inside, 24 of them structural zeros", "with 30 of 36 components inside and 24 structural zeros"),
            "share": ("Twenty-four lower jobs took about three tenths.", "Twenty-four lower jobs took just under a third."),
            "unchanged output": ("The unfiltered reconstruction and withheld-check records differed. ", ""),
            "percent": ("by a little over two fifths at both inputs.", "by about 42% at both inputs."),
            "internal code": ("A separate independent rerun tested", "A separate independent rerun (oo44) tested"),
            "forecast": ("Both changes stay unreleased.", "Both changes will be released soon."),
            "late date": ('<time datetime="2026-12-21T01:58Z">21 Dec 2026, 01:58 UTC</time>',
                          '<time datetime="2026-12-21T03:10Z">21 Dec 2026, 03:10 UTC</time>'),
            "date row": ("<span>Solver update and corrections · to 21 Dec 2026, 00:40 UTC</span>",
                         "<span>Solver update and corrections · to 21 Dec 2026, 00:40 UTC</span><span>Direct timing</span>"),
            "table value": ("<td>about 1 min 28 s</td>", "<td>about 58 s</td>"),
            "answer moved": ('<p class="progress-lead" id="timing-answer">', '<p class="progress-lead" id="timing-answer-x">'),
            "semicolon": ("Both changes stay unreleased.", "Both changes stay unreleased; for now."),
        }
        for label, (old, new) in cases.items():
            self.assertEqual(self.html.count(old), 1, label)
            self.assertTrue(v105_problems(self.html.replace(old, new)), label)

    def test_scopes_and_limits_are_named(self):
        page = Sections(V105_IDS)
        page.feed(self.html)
        new = re.sub(r"\s+", " ", page.joined("timing-update"))
        for scope in ("at two known inputs", "coefficient stage only", "one CPU and one math thread", "on a shared host",
                      "three matched runs per build and input", "at the shifted energy", "projected 500 GeV",
                      "on synthetic cases", "on format and event only", "at two historical inputs", "unreleased builds"):
            self.assertIn(scope, new, scope)
        self.assertNotRegex(new, r"(?i)\b(?:all events|any event|every event|new events?|changing momenta|arbitrary)\b")

    def test_v104_page_fails_this_guard(self):
        old = self.html
        old = old.split('          <section class="pole-check" id="timing-update"', 1)[0] + \
            '          <details class="progress-more" id="progress-notes">' + \
            old.split('          <details class="progress-more" id="progress-notes">', 1)[1]
        old = re.sub(r'\n          <p class="progress-lead" id="timing-answer">.*?</p>', "", old, count=1, flags=re.S)
        old = old.replace("Higher-precision master inputs raised the direct comparison from 2 of 8 to 5 of 8 components in the "
                          "best tested setting, with the output print unchanged. An earlier wording here gave the wrong cause "
                          "and is superseded by the <a href=\"#timing-precision-title\">correction</a> below.",
                          "A wider print of the triangle output raised the direct comparison from 2 of 8 to 5 of 8 components "
                          "in the best tested setting.")
        self.assertNotIn('id="timing-update"', old)
        self.assertTrue(v105_problems(old))
        self.assertIn("A wider print of the triangle output raised", old)


# v106: the independent checks and matched pentabubble cost to 21 Dec 2026, 03:25 UTC. One short current answer
# stands first with one internal link, the earlier answers follow as a group, and the section follows the direct timing.
V106_IDS_ORDER = ['id="progress-title"', 'id="checks-answer"', 'id="earlier-answers"', 'id="partial-answer"',
                  'id="solver-answer"', 'id="timing-answer"', 'class="progress-dates"', 'id="progress-answer"']
V106_TITLE = "Independent checks and matched pentabubble cost · to 21 Dec 2026, 03:25 UTC"
V106_LINK = '<a href="#checks-update-title">independent checks and matched cost</a>'
V106_FACTS = {
    "checks-solver": ("agreed on the two measured inputs", "An independent check with invented inputs then found a wrong result",
                      "At the largest admitted input order, cancellation can turn a nonzero term into a stored zero.",
                      "The first guard, added to keep inputs inside that order, missed this case.",
                      "can ignore extra columns in an inconsistent wide system",
                      "The original input-limit issue, the later incomplete guard and the timing scope are separate findings.",
                      "Neither historical input is known to have met these failures, and neither is proved immune.",
                      "no solver release or production activation",
                      "The directly measured speed result covered the coefficient stage at the two earlier inputs, before these guard changes.",
                      "It has no implication for the time of a complete event."),
    "checks-cost": ("Total CPU time across all sixteen upper pentabubble jobs fell from about 6.5 hours to about 3.5 hours, a factor of about 1.8.",
                    "This is a ratio of sums, and CPU time is kept separate from elapsed time.",
                    "ran one after the other on the same CPU, with the candidate first in eight pairs.",
                    "The numerical outputs, estimates and work counts matched. Only memory and timing fields differed.",
                    "All runs stopped at their region budget and other work shared the host, so no time to convergence follows.",
                    "This ratio is not multiplied with or added to the triangle ratios.",
                    "The earlier seven-group run explicitly left out the four pentabubbles, so there is still no measured complete one-CPU calculation."),
    "checks-triangle": ("for each of the six triangle topologies that the spin numerator has no quadratic term",
                        "This does not prove the 730 sample-based simplifications at general kinematics.",
                        "Independent checks enclosed the root and matrix arithmetic at the two tested inputs.",
                        "a coefficient rounded to zero can lose its error allowance. This shows no wrong physical value.",
                        "A study of 176 coefficient cells at the shifted input found no such skips in the tested settings.",
                        "Root division was outside the test, and records for the projected 500 GeV input were incomplete.",
                        "The rise from 2 to 3 to 5 of 8 kept the unchanged output print of 30 digits.",
                        "The later 8 of 8 agreement is a separate diagnostic with differing repeats and no proved error bound.",
                        "Two leading uncertainties at 500 GeV remain unavailable in that diagnostic.",
                        "assumes exact source coefficients and valid boundary errors. It is not adopted.",
                        "Its fourth validation segment is incomplete and its dropped-tail controls failed.",
                        "The relative signs in the eleven-graph case were exercised with invented inputs.",
                        "A conjugation control was inconclusive and the two top group connections were not executed in that check.",
                        "The signed interference is distinct from the one-loop square.",
                        "At both earlier inputs the residue tables matched across all 24 prime fields",
                        "about 21 seconds with the simplifications and about 38 seconds without. This is a new numerator-only test.",
                        "The general transverse root invariance and a proof for the modified code are still open.",
                        "The harder corner of the lower pentabubbles still misses the required precision beyond the double pole.",
                        "The earlier one-loop limits and the phase and normalization gaps are unchanged."),
}


def v106_plain(fragment):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", fragment)).strip()


def v106_problems(html):
    bad = []
    if 'id="checks-update"' not in html or 'id="checks-answer"' not in html or 'id="earlier-answers"' not in html:
        return ["missing v106 section or answer"]
    pos = [html.find(k) for k in V106_IDS_ORDER]
    if -1 in pos or pos != sorted(pos):
        bad.append("answer order")
    first = html.split('id="progress-title"', 1)[1].split('<p class="progress-lead', 1)[1].split(">", 1)[0]
    if 'id="checks-answer"' not in first:
        bad.append("current answer not first")
    if not html.find('id="timing-update"') < html.find('id="checks-update"') < html.find('id="progress-notes"'):
        bad.append("section order")
    answer_html = html.split('id="checks-answer"', 1)[1].split("</p>", 1)[0].split(">", 1)[1]
    section_html = html.split('id="checks-update"', 1)[1].split("</section>", 1)[0]
    answer, section = v106_plain(answer_html), v106_plain(section_html)
    if answer_html.count("<a ") != 1 or V106_LINK not in answer_html or len(answer) >= 420 or \
            not answer.startswith("Independent checks · to 21 Dec 2026, 03:25 UTC."):
        bad.append("answer link or length")
    title = v106_plain(section_html.split('id="checks-update-title">', 1)[1].split("</h3>", 1)[0]) \
        if 'id="checks-update-title">' in section_html else ""
    if title != V106_TITLE:
        bad.append("section name")
    for ident, facts in V106_FACTS.items():
        block = v106_plain(section_html.split('id="' + ident + '"', 1)[1].split("</ul>", 1)[0]) if 'id="' + ident + '"' in section_html else ""
        for fact in facts:
            if (block + " " + section).count(fact) < 1:
                bad.append("missing fact: " + fact[:50])
    # The count of 81 appears once in the new text, with its diagnostic qualifier, and is never doubled or added.
    text = answer + " " + section
    if text.count("81") != 1 or "The diagnostic count of 81 of 87 stays unchanged and remains a diagnostic count only." not in text:
        bad.append("count of 81 without its qualifier")
    if re.search(r"\b(?:8[2-7]|9\d) (?:of|/) 87\b|\b(?:85|87 of 87|88|91|100|154|158|162|172)\b|81 \+|\+ 81|81 ×|× 81|= 81\b", text):
        bad.append("double count")
    # Named scopes stay attached to each new statement.
    for scope in ("coefficient stage at the two earlier inputs", "sixteen upper pentabubble jobs", "six triangle topologies",
                  "two tested inputs", "in the tested settings", "24 prime fields", "numerator-only test", "invented inputs",
                  "unreleased code · known or invented inputs · no graph credit · no values shown"):
        if scope not in text:
            bad.append("scope: " + scope)
    if "no measured time" not in answer or "complete term linear in the number of light flavours is still missing" not in section \
            or "A complete fresh trial was refused earlier." not in section:
        bad.append("open conditions")
    if re.search(r";|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|"
                 r"speed-?up|under ?way|private|history)\b", text, re.I) or re.search(r"\d\s*%|percent|1\.85|×", text):
        bad.append("wording")
    if re.search(r"\b(?:aa|hh|jj|pp|mm|kk|oo)\d+\b|P500|E_delta_s|tri6|rustred-laurent|symbolica|rustflow|germ\b|"
                 r"\b(?:claude|opus|astra|gpt|openai|anthropic)\b", text, re.I):
        bad.append("labels or provider names")
    if re.search(r"(?<!neither is )proved immune", text):
        bad.append("immunity claim")
    # Stamps. Two new stamps, one time element, earlier cutoffs unchanged, nothing later and nothing in the date row.
    for stamp, count in dict(V103_STAMPS, **V104_STAMPS, **V105_STAMPS, **V106_STAMPS).items():
        if html.count(stamp) != count:
            bad.append("stamp " + stamp)
    if html.count('<time datetime="2026-12-21T03:25Z">') != 1 or \
            re.search(r"\b(?:2[2-9]|3[01]) Dec 2026\b|21 Dec 2026, (?:0[4-9]|1\d|2[0-3]):\d\d|21 Dec 2026, 03:(?:2[6-9]|[3-5]\d)", html):
        bad.append("after cutoff")
    row = html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]
    if "03:25" in row or row.count("<span>") != V105_DATE_ROW_SPANS:
        bad.append("date row grew")
    return bad


def v106_without(html):
    """Rebuild the v105 page from the v106 page by removing the new answer, its group wrapper and the new section."""
    old = re.sub(r'          <p class="progress-lead progress-current" id="checks-answer">.*?</p>\n', "", html, count=1, flags=re.S)
    old = old.replace('          <div class="progress-earlier" id="earlier-answers" role="group" aria-label="Earlier answers">\n', "", 1)
    old = old.replace('          </div>\n          <p class="progress-dates">', '          <p class="progress-dates">', 1)
    return old.split('          <section class="pole-check" id="checks-update"', 1)[0] + \
        '          <details class="progress-more" id="progress-notes">' + \
        old.split('          <details class="progress-more" id="progress-notes">', 1)[1]


class StaleV105Guard(unittest.TestCase):
    """Fail on the v105 page and pass on the page with the independent checks and matched cost to 03:25 UTC.
    Since v107 it reads the v106 page rebuilt exactly from the current page."""

    @classmethod
    def setUpClass(cls):
        cls.html = v107_without(v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text())))))))

    def test_page_meets_every_v106_condition(self):
        self.assertEqual(v106_problems(self.html), [])

    def test_unchanged_v105_page_fails(self):
        old = v106_without(self.html)
        self.assertNotIn('id="checks-update"', old)
        self.assertIn('id="timing-update"', old)
        self.assertEqual(v105_problems(old), [])
        self.assertTrue(v106_problems(old))

    def test_count_of_81_keeps_its_qualifier_and_is_never_doubled(self):
        q = "The diagnostic count of 81 of 87 stays unchanged and remains a diagnostic count only."
        self.assertEqual(self.html.count(q), 1)
        for wrong in ("The count of 81 of 87 stays unchanged.", q + " Together with 81 + 6 this is complete.",
                      q + " That is 87 of 87.", q + " The 81 of 87 is now final at 85 of 87."):
            self.assertTrue(v106_problems(self.html.replace(q, wrong)), wrong)

    def test_every_limit_and_qualification_is_required(self):
        for facts in V106_FACTS.values():
            for fact in facts:
                self.assertIn("missing fact: " + fact[:50], v106_problems(self.html.replace(fact, "")), fact)

    def test_named_scopes_and_wording(self):
        for old, new in (("coefficient stage at the two earlier inputs", "complete calculation"),
                         ("sixteen upper pentabubble jobs", "pentabubble jobs"), ("six triangle topologies", "triangles"),
                         ("a factor of about 1.8.", "about 1.85 times faster."), ("matched. Only memory", "matched; only memory"),
                         ("neither is proved immune", "both are proved immune"), ("Laurent solver agreed", "Laurent solver (Claude) agreed")):
            self.assertTrue(v106_problems(self.html.replace(old, new, 1)), old)

    def test_stale_and_late_dates_fail(self):
        for old, new in (("21 Dec 2026, 03:25 UTC</time>", "21 Dec 2026, 04:10 UTC</time>"),
                         ("Independent checks · to 21 Dec 2026, 03:25 UTC.", "Independent checks · to 21 Dec 2026, 01:58 UTC."),
                         ('<p class="progress-dates">', '<p class="progress-dates"><span>Independent checks · 21 Dec 2026, 03:25 UTC</span>'),
                         ("Seven of eight graph groups", "Seven of eight graph groups to 22 Dec 2026")):
            self.assertTrue(v106_problems(self.html.replace(old, new, 1)), new)

    def test_answer_order_and_link(self):
        moved = self.html.replace('<a href="#checks-update-title">independent checks and matched cost</a>', "independent checks")
        self.assertIn("answer link or length", v106_problems(moved))
        answer = re.search(r'          <p class="progress-lead progress-current" id="checks-answer">.*?</p>\n', self.html, re.S).group(0)
        late = self.html.replace(answer, "", 1).replace('          </div>\n          <p class="progress-dates">',
                                                          answer + '          </div>\n          <p class="progress-dates">', 1)
        self.assertTrue(v106_problems(late))


# v107: the eleven-graph discrepancy and source checks to 21 Dec 2026, 06:09 UTC. One short current answer stands first
# with one internal link, the four earlier answers sit in one closed fold, and the section follows the independent checks.
# Removing these parts rebuilds the v106 page exactly.
V107_IDS_ORDER = ['id="progress-title"', 'id="sources-answer"', 'id="earlier-fold"', 'id="checks-answer"', 'id="earlier-answers"',
                  'id="partial-answer"', 'id="solver-answer"', 'id="timing-answer"', 'class="progress-dates"', 'id="progress-answer"']
V107_TITLE = "Eleven-graph discrepancy and source checks · to 21 Dec 2026, 06:09 UTC"
V107_LINK = '<a href="#sources-update-title">eleven-graph discrepancy and source checks</a>'
V107_FOLD = '          <details class="progress-earlier-fold" id="earlier-fold">\n          <summary>Four earlier answers</summary>\n'
V107_QUALIFIER = "The diagnostic 81 of 87 is unchanged and stays a diagnostic count only"
V107_SEPARATE = ("They concern the external projection and the source code and do not settle the physical scheme.",
                 "The physical convention still has to be established.",
                 "No convention is chosen and neither calculation is blamed.",
                 "The earlier corrected double-pole comparison of the eleven graphs has a different scope",
                 "organized by three families, agreed with the recorded packets through the double pole at the two earlier inputs.",
                 "It disagreed in the single pole and the finite term, even at three times the combined uncertainty.")
V107_FACTS = {
    "sources-eleven": ("The difference enters at the finite and next orders of the underlying one-loop current.",
                    "Checking nineteen scalar integrals against oneloopmaster through finite order did not test the full numerator "
                    "and reduction at those orders or the next order of those integrals.",
                    "A separate check on invented inputs found a plausible mechanism.",
                    "treat part of the external light-quark current in four dimensions and in the continued dimension, respectively.",
                    "This could leave the leading poles unchanged and move the later terms.",
                    "A later test changed only the external metric in the independent calculation at the shifted input.",
                    "The default reproduced the disagreement.",
                    "Using four dimensions kept the leading poles and matched all six saved packets at three times the uncertainty.",
                    "Those six contain only two distinct value sets, and only one passed at one times the uncertainty.",
                    "Two initial controls missed, with corrections recorded and tested separately.",
                    "There is no repeat at 500 GeV and no independent reduction of the difference.",
                    "the production tree and loop projection use four dimensions for this external current.",
                    "Internal loop indices stay dimensionally continued.",
                    "The extra term appears only in a diagnostic check.",
                    "used invented tensors and left the full generator prescription unverified."),
    "sources-solver": ("have a newer unreleased candidate repair.",
                       "An independent test recovered both earlier failures on the earlier code.",
                       "The repair refused the order collision and checked the extra equations.",
                       "Only the tested checked interfaces with admissible inputs are covered.",
                       "Caller-supplied factors are still trusted, and zeros inferred from a few evaluation points remain a separate limit.",
                       "give a conditional limit well below the exact-zero marker during forward elimination.",
                       "The later stages, finite precision and the zero decisions remain open.",
                       "The original traces cannot rule out the order collision throughout those calls. There is no evidence that it happened.",
                       "succeeded under a revised reader, with incomplete build reproduction.",
                       "Neither the earlier timings nor this result describes a full run or the repaired solver.",
                       "There is no production solver release.",
                       "were for one historical input and stopped on a region limit.",
                       "The original timing-only check failed on memory fields.",
                       "Numerical outputs and work matched once those fields were separated."),
    "sources-signs": ("had phase +i relative to the hand expression and −i after external-fermion ordering.",
                      "Both earlier partial captures recorded one executable whose declared source fixes a negative sign.",
                      "That executable did not rebuild byte for byte.",
                      "The absolute loop sign remains open and no sum was produced.",
                      "This is separate from the agreement of relative signs and from any one-loop square.",
                      "sorting stabilized the printed values and uncertainties.",
                      "The central values were unchanged and all seven generated records passed structural intake.",
                      "still failed in 130 of 368 comparisons, and some error entries fell outside the earlier spread.",
                      "An input check confirms format and identity only, so it does not certify precision."),
    "sources-bound": ("A proposed bound on three sensitive triangle components is still conditional.",
                      "The basis change is supported algebraically away from exceptional cases.",
                      "A separate exact branch check covers the two archived reference legs under their starting convention.",
                      "Its transfer to the input of the proposed bound remains conditional.",
                      "A rational residual vanished through order seven. Solving and changing basis may lose orders.",
                      "Exact coefficients and zeros in the required range, the physical continuation and the boundary errors remain open.",
                      "The failed dropped-tail controls and the unfinished fourth benchmark stand.",
                      "The rise from 2 to 3 to 5 of 8 with unchanged output precision stays distinct from the later 8 of 8 test "
                      "with its repeat and uncertainty limits.",
                      "Nothing is newly counted."),
}


def v107_problems(html):
    bad = []
    if 'id="sources-update"' not in html or 'id="sources-answer"' not in html or V107_FOLD not in html:
        return ["missing v107 section, answer or fold"]
    pos = [html.find(k) for k in V107_IDS_ORDER]
    if -1 in pos or pos != sorted(pos):
        bad.append("answer order")
    first = html.split('id="progress-title"', 1)[1].split('<p class="progress-lead', 1)[1].split(">", 1)[0]
    if 'id="sources-answer"' not in first or html.count("progress-current") != 1:
        bad.append("current answer not first")
    fold = html.split(V107_FOLD, 1)[1].split("          </details>\n", 1)[0]
    if not fold.startswith('          <p class="progress-lead" id="checks-answer">') or 'id="earlier-answers"' not in fold \
            or 'id="timing-answer"' not in fold or "progress-dates" in fold or "<details" in fold:
        bad.append("fold")
    if not html.find('id="checks-update"') < html.find('id="sources-update"') < html.find('id="progress-notes"'):
        bad.append("section order")
    answer_html = html.split('id="sources-answer"', 1)[1].split("</p>", 1)[0].split(">", 1)[1]
    section_html = html.split('id="sources-update"', 1)[1].split("</section>", 1)[0]
    answer, section = v106_plain(answer_html), v106_plain(section_html)
    if answer_html.count("<a ") != 1 or V107_LINK not in answer_html or len(answer) >= 420 or \
            not answer.startswith("Eleven-graph discrepancy · to 21 Dec 2026, 06:09 UTC.") or "no measured time" not in answer:
        bad.append("answer link or length")
    title = v106_plain(section_html.split('id="sources-update-title">', 1)[1].split("</h3>", 1)[0]) \
        if 'id="sources-update-title">' in section_html else ""
    if title != V107_TITLE:
        bad.append("section name")
    for ident, facts in V107_FACTS.items():
        block = v106_plain(section_html.split('id="' + ident + '"', 1)[1].split("</ul>", 1)[0]) if 'id="' + ident + '"' in section_html else ""
        for fact in facts:
            if fact not in block:
                bad.append("missing fact: " + fact[:50])
    for fact in V107_SEPARATE:
        if fact not in section:
            bad.append("separation: " + fact[:50])
    if '<a href="#solver-corrections">solver corrections</a>' not in section_html or '<a href="#progress-limits">limits</a>' not in section_html:
        bad.append("links to earlier blocks")
    # The count of 81 appears once in the new text, with its diagnostic qualifier, and is never doubled or added.
    text = answer + " " + section
    if text.count("81") != 1 or V107_QUALIFIER not in text:
        bad.append("count of 81 without its qualifier")
    if re.search(r"\b(?:8[2-7]|9\d) (?:of|/) 87\b|\b(?:85|87 of 87|88|91|100|154|158|162|172)\b|81 \+|\+ 81|81 ×|× 81|= 81\b", text):
        bad.append("double count")
    for scope in ("at the two earlier inputs", "nineteen scalar integrals", "on invented inputs", "at the shifted input",
                  "invented tensors", "tested checked interfaces with admissible inputs", "two earlier coefficient requests",
                  "sixteen fixed-work pairs", "one historical input", "130 of 368 comparisons", "three sensitive triangle components",
                  "two archived reference legs", "unreleased code · known or invented inputs · no graph credit · no values shown"):
        if scope not in text:
            bad.append("scope: " + scope)
    if "There is still no measured time for the complete quark calculation, and the whole term linear in the number of light " \
       "flavours stays open." not in section or "The earlier refusal of a complete fresh trial still stands." not in section:
        bad.append("open conditions")
    if re.search(r";|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|"
                 r"speed-?up|under ?way|private|history|prove[sd]?|proven|resolved|settled by|adopted|released)\b", text, re.I) \
            or re.search(r"\d\s*%|percent|×", text):
        bad.append("wording")
    if re.search(r"\b(?:aa|hh|jj|pp|mm|kk|oo|px|po)\d+\b|\bq11\b|\bHV\b|P500|E_delta_s|g_4|g_d|tri6|rustred-laurent|symbolica|"
                 r"rustflow|germ\b|\b(?:claude|opus|astra|gpt|openai|anthropic)\b", text, re.I):
        bad.append("labels or provider names")
    if re.search(r"convention (?:is|was) (?:chosen|settled|established)\b(?! and)|(?:wrong|faulty|incorrect) calculation", text, re.I):
        bad.append("convention or blame")
    # Stamps. Two new stamps, one time element, earlier cutoffs unchanged, nothing later and nothing in the date row.
    for stamp, count in dict(V103_STAMPS, **V104_STAMPS, **V105_STAMPS, **V106_STAMPS, **V107_STAMPS).items():
        if html.count(stamp) != count:
            bad.append("stamp " + stamp)
    if html.count('<time datetime="2026-12-21T06:09Z">') != 1 or \
            re.search(r"\b(?:2[2-9]|3[01]) Dec 2026\b|21 Dec 2026, (?:0[7-9]|1\d|2[0-3]):\d\d|21 Dec 2026, 06:(?:09:|[1-5]\d)", html):
        bad.append("after cutoff")
    row = html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]
    if "06:09" in row or "03:25" in row or row.count("<span>") != V105_DATE_ROW_SPANS:
        bad.append("date row grew")
    return bad


def v107_without(html):
    """Rebuild the v106 page from the v107 page by removing the new answer, the fold and the new section."""
    old = re.sub(r'          <p class="progress-lead progress-current" id="sources-answer">.*?</p>\n', "", html, count=1, flags=re.S)
    old = old.replace(V107_FOLD, "", 1)
    old = old.replace('<p class="progress-lead" id="checks-answer">', '<p class="progress-lead progress-current" id="checks-answer">', 1)
    old = old.replace('          </div>\n          </details>\n          <p class="progress-dates">', '          </div>\n          <p class="progress-dates">', 1)
    return old.split('          <section class="pole-check" id="sources-update"', 1)[0] + \
        '          <details class="progress-more" id="progress-notes">' + \
        old.split('          <details class="progress-more" id="progress-notes">', 1)[1]


class StaleV106Guard(unittest.TestCase):
    """Fail on the v106 page and pass on the page with the eleven-graph discrepancy and source checks to 06:09 UTC.
    Since v108 it reads the v107 page rebuilt exactly from the current page."""

    @classmethod
    def setUpClass(cls):
        cls.html = v108_without(v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text())))))))
        cls.css = (ROOT / "dashboard.css").read_text()

    def test_page_meets_every_v107_condition(self):
        self.assertEqual(v107_problems(self.html), [])

    def test_unchanged_v106_page_fails(self):
        old = v107_without(self.html)
        self.assertNotIn('id="sources-update"', old)
        self.assertNotIn('id="earlier-fold"', old)
        self.assertIn('<p class="progress-lead progress-current" id="checks-answer">', old)
        self.assertEqual(v106_problems(old), [])
        self.assertEqual(v105_problems(v106_without(old)), [])
        self.assertTrue(v107_problems(old))

    def test_count_of_81_keeps_its_qualifier_and_is_never_doubled(self):
        self.assertEqual(self.html.count(V107_QUALIFIER), 1)
        for wrong in ("The diagnostic 81 of 87 is unchanged.", V107_QUALIFIER + " Together with 81 + 6 this is complete.",
                      V107_QUALIFIER + " That is 87 of 87.", V107_QUALIFIER + " The 81 of 87 is now final at 85 of 87.",
                      V107_QUALIFIER.replace("diagnostic count only", "count")):
            self.assertTrue(v107_problems(self.html.replace(V107_QUALIFIER, wrong)), wrong)

    def test_every_limit_and_qualification_is_required(self):
        for facts in list(V107_FACTS.values()) + [V107_SEPARATE]:
            for fact in facts:
                self.assertEqual(self.html.count(fact), 1, fact)
                self.assertTrue(v107_problems(self.html.replace(fact, "")), fact)

    def test_scheme_stays_separate_from_the_source_tests(self):
        for old, new in (("do not settle the physical scheme", "settle the physical scheme"),
                         ("No convention is chosen and neither calculation is blamed.", "The four-dimensional convention is chosen."),
                         ("No convention is chosen and neither calculation is blamed.", "The recorded calculation is the wrong calculation."),
                         ("The physical convention still has to be established.", "The physical convention is established."),
                         ("has a different scope, and its counts", "is revised, and its counts"),
                         ("This could leave the leading poles unchanged", "This proves the leading poles unchanged"),
                         ("The default reproduced the disagreement.", "The default resolved the disagreement.")):
            self.assertEqual(self.html.count(old), 1, old)
            self.assertTrue(v107_problems(self.html.replace(old, new, 1)), new)

    def test_named_scopes_and_wording(self):
        for old, new in (("through the double pole at the two earlier inputs", "through the double pole at all inputs"), ("nineteen scalar integrals", "the scalar integrals"),
                         ("sixteen fixed-work pairs", "fixed-work pairs"), ("one historical input", "every input"),
                         ("130 of 368 comparisons", "some comparisons"), ("only one passed at one times", "all passed at one times"),
                         ("There is no production solver release.", "The solver is released."),
                         ("no sum was produced.", "no sum was produced; the sign is known."),
                         ("A later test changed only", "A later test (oo46) changed only"),
                         ("eleven-graph group, organized", "q11 group, organized"),
                         ("Born phase.</b> On invented", "Born phase.</b> As example: on invented"),
                         ("stays open.</b>", "would close soon.</b>"), ("unreleased candidate repair", "private candidate repair")):
            self.assertEqual(self.html.count(old), 1, old)
            self.assertTrue(v107_problems(self.html.replace(old, new, 1)), new)

    def test_stale_and_late_dates_fail(self):
        for old, new in (("21 Dec 2026, 06:09 UTC</time>", "21 Dec 2026, 06:40 UTC</time>"),
                         ("Eleven-graph discrepancy · to 21 Dec 2026, 06:09 UTC.", "Eleven-graph discrepancy · to 21 Dec 2026, 03:25 UTC."),
                         ('<p class="progress-dates">', '<p class="progress-dates"><span>Source checks · 21 Dec 2026, 06:09 UTC</span>'),
                         ("Seven of eight graph groups", "Seven of eight graph groups to 22 Dec 2026"),
                         ("Separate checks after the previous update", "Separate checks to 21 Dec 2026, 07:15 UTC")):
            self.assertTrue(v107_problems(self.html.replace(old, new, 1)), new)

    def test_answer_first_link_and_fold(self):
        self.assertIn("answer link or length", v107_problems(self.html.replace(V107_LINK, "source checks")))
        answer = re.search(r'          <p class="progress-lead progress-current" id="sources-answer">.*?</p>\n', self.html, re.S).group(0)
        late = self.html.replace(answer, "", 1).replace('          </details>\n          <p class="progress-dates">',
                                                          '          </details>\n' + answer + '          <p class="progress-dates">', 1)
        self.assertTrue(v107_problems(late))
        for old, new in (('id="earlier-fold">', 'id="earlier-fold" open>'),
                         ('<p class="progress-lead" id="checks-answer">', '<p class="progress-lead progress-current" id="checks-answer">'),
                         ("<summary>Four earlier answers</summary>", "<summary>Earlier</summary>")):
            self.assertTrue(v107_problems(self.html.replace(old, new, 1)), new)
        unfolded = self.html.replace(V107_FOLD, "", 1).replace('          </div>\n          </details>\n          <p class="progress-dates">',
                                                                '          </div>\n          <p class="progress-dates">', 1)
        self.assertTrue(v107_problems(unfolded))

    def test_tap_targets_have_a_minimal_rule(self):
        self.assertEqual(self.css.count("#sources-answer a { padding-block: 14px; }"), 1)
        self.assertEqual(self.css.count(".progress-earlier-fold > summary { min-height: 44px; padding-block: 10px; }"), 1)
        self.assertNotRegex(self.css, r"#sources-answer[^{]*\{[^}]*(?:display|font-size|position)")


V107_LEAD = ('          <p class="progress-lead progress-current" id="sources-answer"><b>Eleven-graph discrepancy · to 21 Dec 2026, 06:09 UTC.</b> '
             'A separate calculation of the eleven-graph group disagrees with the recorded one after the double pole. '
             'A diagnostic test points to how part of the external light-quark current is treated. '
             'The physical convention is not settled, and the complete quark calculation still has no measured time. '
             'See the <a href="#sources-update-title">eleven-graph discrepancy and source checks</a>.</p>\n')
V108_LEAD_RE = r'          <p class="progress-lead progress-current" id="sources-answer">.*?</p>\n'
V108_CLAUSE = "Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain."
V108_FACTS = ("Another eleven-graph calculation differs from the recorded one past the double pole.",
              "A diagnostic test points to how part of the external light-quark current is treated.",
              "The physical scheme is open and the full quark calculation has no measured time.")


def v108_without(html):
    """Rebuild the v107 page from the v108 page by restoring the earlier current answer."""
    return re.sub(V108_LEAD_RE, lambda _m: V107_LEAD, html, count=1, flags=re.S)


def v108_folds_around(html, marker):
    """Number of details elements in the progress panel that are still unclosed at the marker, so enclose it."""
    start = html.find('id="progress"')
    seg = html[start:html.find(marker, start)]
    return len(re.findall(r"<details\b", seg)) - seg.count("</details>")


def v108_problems(html):
    bad = []
    lead_match = re.search(V108_LEAD_RE, html, re.S)
    if not lead_match or 'id="progress"' not in html:
        return ["missing current answer"]
    if v107_problems(v108_without(html)):
        bad.append("v107 conditions on the rebuilt page")
    lead_html = lead_match.group(0).split(">", 1)[1].rsplit("</p>", 1)[0]
    lead = v106_plain(lead_html)
    # The qualified count stands in the current answer, which is the first lead and sits outside every fold.
    if v108_folds_around(html, 'id="sources-answer"') != 0:
        bad.append("answer inside a fold")
    first = html.split('id="progress-title"', 1)[1].split('<p class="progress-lead', 1)[1].split(">", 1)[0]
    if 'id="sources-answer"' not in first or html.find('id="sources-answer"') > html.find('id="earlier-fold"'):
        bad.append("current answer not first")
    if V108_CLAUSE not in lead or lead.count("81 of 87") != 2 or lead.count("81") != 2 or \
            re.findall(r"\b(diagnostic) 81 of 87 at ([AB])\b", lead, re.I) != [("Diagnostic", "A"), ("diagnostic", "B")]:
        bad.append("count of 81 without its qualifier")
    if re.search(r"\b(?:8[2-7]|9\d) (?:of|/) 87\b|\b(?:85|87 of 87|88|160|162|164|166)\b|8[1-7] \+|\+ 8[1-7]|\b(?:together|both|total|in all|"
                 r"complete[ds]?|accepted|final|verified|credit(?:ed)?)\b|×|\d\s*%|percent", lead, re.I):
        bad.append("aggregate or completion")
    if not lead.startswith("Eleven-graph discrepancy · to 21 Dec 2026, 06:09 UTC.") or "no measured time" not in lead or \
            any(fact not in lead for fact in V108_FACTS):
        bad.append("earlier answer facts")
    if lead_html.count("<a ") != 1 or V107_LINK not in lead_html or len(lead) >= 420:
        bad.append("answer link or length")
    if re.search(r";|:\s|\b(?:but|whereas|however|although|though|while|yet|despite|will|would|forecast|estimated|faster|"
                 r"speed-?up|under ?way|private|history|prove[sd]?|proven|resolved|settled by|adopted|released)\b", lead, re.I):
        bad.append("wording")
    return bad


class StaleV107Guard(unittest.TestCase):
    """Fail on the v107 page, where the diagnostic 81 of 87 sits only in a closed fold of the progress panel, and pass on
    the page whose current answer names the diagnostic 81 of 87 at each of the two inputs outside every fold.
    These checks read the v108 page rebuilt exactly from the current page."""

    @classmethod
    def setUpClass(cls):
        cls.html = v109_without(v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text())))))))
        cls.lead = re.search(V108_LEAD_RE, cls.html, re.S).group(0)

    def test_page_meets_every_v108_condition(self):
        self.assertEqual(v108_problems(self.html), [])
        self.assertEqual(self.html.count(V108_CLAUSE), 1)
        self.assertEqual(self.html.count(V107_LEAD), 0)

    def test_unchanged_v107_page_fails(self):
        old = v108_without(self.html)
        self.assertEqual(old.count(V107_LEAD), 1)
        self.assertEqual(old.replace(V107_LEAD, self.lead, 1), self.html)
        self.assertEqual(v107_problems(old), [])
        self.assertIn("count of 81 without its qualifier", v108_problems(old))

    def test_count_inside_a_closed_fold_fails(self):
        wrapped = self.html.replace(self.lead, '          <details class="progress-more" id="current-fold">\n          <summary>Current</summary>\n'
                                    + self.lead + '          </details>\n', 1)
        self.assertIn("answer inside a fold", v108_problems(wrapped))
        moved = self.html.replace(self.lead, "", 1).replace('          <div class="progress-earlier" id="earlier-answers"',
                                                             self.lead + '          <div class="progress-earlier" id="earlier-answers"', 1)
        self.assertTrue(v108_problems(moved))
        clause_in_fold = self.html.replace(" " + V108_CLAUSE, "", 1).replace(
            "The diagnostic 81 of 87 is unchanged. Details", V108_CLAUSE + " The diagnostic 81 of 87 is unchanged. Details", 1)
        self.assertNotEqual(clause_in_fold, self.html)
        self.assertIn("count of 81 without its qualifier", v108_problems(clause_in_fold))

    def test_count_keeps_its_qualifier_once_per_input_and_is_never_added(self):
        for wrong in ("81 of 87 at A and 81 of 87 at B remain.", "Diagnostic 81 of 87 at A and B remain.",
                      "Diagnostic 81 of 87 at A and 81 of 87 at B remain.", "Diagnostic 81 of 87 at A and diagnostic 81 of 87 at A remain.",
                      "Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain, 162 in all.",
                      "Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B are complete.",
                      "Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B are final.",
                      "Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain, together 162 of 174.",
                      "Diagnostic 81 + 6 of 87 at A and diagnostic 81 of 87 at B remain.", "The count is unchanged."):
            self.assertTrue(v108_problems(self.html.replace(V108_CLAUSE, wrong, 1)), wrong)

    def test_earlier_facts_link_length_and_wording(self):
        for fact in V108_FACTS + ("no measured time",):
            self.assertEqual(self.lead.count(fact), 1, fact)
            self.assertTrue(v108_problems(self.html.replace(self.lead, self.lead.replace(fact, "", 1), 1)), fact)
        self.assertIn("answer link or length", v108_problems(self.html.replace(V108_CLAUSE, V108_CLAUSE + " Nothing else is new.", 1)))
        self.assertIn("answer link or length", v108_problems(self.html.replace(self.lead, self.lead.replace(V107_LINK, "source checks"), 1)))
        for wrong in (V108_CLAUSE[:-1] + "; both are diagnostic.", V108_CLAUSE[:-1] + " but will grow."):
            self.assertTrue(v108_problems(self.html.replace(V108_CLAUSE, wrong, 1)), wrong)


V109_LINKED = '<a href="#progress-limits">Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain</a>.'


def v109_without(html):
    """Rebuild the v108 page exactly by removing the limits link around the qualified count."""
    return html.replace(" " + V109_LINKED + " ", " " + V108_CLAUSE + " ", 1)


def v109_problems(html):
    bad = []
    lead_match = re.search(V108_LEAD_RE, html, re.S)
    if not lead_match:
        return ["missing current answer"]
    if v108_problems(v109_without(html)):
        bad.append("v108 conditions on the rebuilt page")
    lead_html = lead_match.group(0).split(">", 1)[1].rsplit("</p>", 1)[0]
    links = re.findall(r'<a href="([^"]+)">(.*?)</a>', lead_html, re.S)
    # The qualified count itself leads to the limits block, and the eleven-graph link stays as an independent second link.
    limits = [text for href, text in links if href == "#progress-limits"]
    if lead_html.count("<a ") != 2 or len(limits) != 1 or html.count(V109_LINKED) != 1 or \
            re.findall(r"\b(diagnostic) 81 of 87 at ([AB])\b", v106_plain(limits[0]), re.I) != [("Diagnostic", "A"), ("diagnostic", "B")]:
        bad.append("limits link at the qualified count")
    if ("#sources-update-title", "eleven-graph discrepancy and source checks") not in links:
        bad.append("eleven-graph link")
    target = html.split('id="progress-limits"', 1)
    if len(target) != 2 or html.count('id="progress-limits"') != 1 or v108_folds_around(html, 'id="progress-limits"') != 0 or \
            "<dt>Limits of the 81</dt>" not in target[0][-120:] or len(re.findall(r"<li>", target[1].split("</ul>", 1)[0])) != 6:
        bad.append("limits target")
    return bad


class StaleV108Guard(unittest.TestCase):
    """Fail on the v108 page, whose qualified count in the current answer had no link to its limits, and pass on the page
    whose qualified count itself links to the limits block, next to the unchanged eleven-graph link."""

    @classmethod
    def setUpClass(cls):
        cls.html = v112_without(v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))))
        cls.css = (ROOT / "dashboard.css").read_text()

    def test_page_meets_every_v109_condition(self):
        self.assertEqual(v109_problems(self.html), [])
        self.assertEqual(self.html.count(V109_LINKED), 1)
        self.assertEqual(self.html.count('href="#progress-limits"'), 2)

    def test_unchanged_v108_page_fails(self):
        old = v109_without(self.html)
        self.assertNotEqual(old, self.html)
        self.assertEqual(old.count(V108_CLAUSE), 1)
        self.assertEqual(v108_problems(old), [])
        self.assertIn("limits link at the qualified count", v109_problems(old))

    def test_wrong_or_missing_limits_link_fails(self):
        for wrong in ('<a href="#progress-notes">Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain</a>.',
                      '<a href="#sources-update-title">Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain</a>.',
                      '<a href="#progress-limits">Diagnostic 81 of 87 at A and 81 of 87 at B remain</a>.',
                      '<a href="#progress-limits">81 of 87 at A and diagnostic 81 of 87 at B remain</a>.',
                      'Diagnostic 81 of 87 at A and diagnostic 81 of 87 at B remain.'):
            self.assertTrue(v109_problems(self.html.replace(V109_LINKED, wrong, 1)), wrong)
        far = self.html.replace(V109_LINKED, V108_CLAUSE, 1).replace(
            "<summary>Four earlier answers</summary>", '<summary>Four earlier answers</summary><a href="#progress-limits">Limits</a>', 1)
        self.assertIn("limits link at the qualified count", v109_problems(far))

    def test_eleven_graph_link_is_guarded_separately(self):
        self.assertIn("eleven-graph link", v109_problems(self.html.replace(V107_LINK, "eleven-graph discrepancy and source checks", 1)))
        self.assertTrue(v109_problems(self.html.replace(V107_LINK, '<a href="#progress-limits">eleven-graph discrepancy and source checks</a>', 1)))

    def test_limits_target_is_open_and_labelled(self):
        self.assertEqual(self.css.count("#progress-limits { scroll-margin-top: 64px; }"), 1)
        self.assertIn("limits target", v109_problems(self.html.replace('<ul class="progress-limits" id="progress-limits">',
                                                                        '<ul class="progress-limits" id="limits-of-81">', 1)))
        folded = self.html.replace('<div><dt>Limits of the 81</dt><dd><ul class="progress-limits" id="progress-limits">',
                                   '<div><dt>Limits of the 81</dt><dd><details><summary>Limits</summary><ul class="progress-limits" id="progress-limits">', 1)
        self.assertNotEqual(folded, self.html)
        self.assertIn("limits target", v109_problems(folded))


# v112: one compact dated engineering progress section to 21 Dec 2026, 16:50 UTC stands directly after the closed fold of the
# four earlier answers and above the date stamps, in normal flow and outside every fold. It reports unpublished tests on
# invented inputs with their limits next to each statement, adds no graph credit, count or value and leaves every earlier
# result, date and limit unchanged. The older guards that read dates, wording and attribution counts of the whole page read
# the v111 page rebuilt from the current page by removing exactly this one section. The rebuild is proven by the SHA-256 of
# the v111 bytes, and the section itself must pass every wording, date, code and count rule of those guards below.
import hashlib  # noqa: E402

# v115a: two labels named their own age and turned wrong when later notes were added. The 20:27 UTC note now opens with
# "Engineering note" and the fold reads "Notes on the checks". Both keep their dates. Every rule in this file reads the corrected
# page. Only the recorded digests of the older pages need the older labels, so exactly these two are put back for a digest.
V115A_LABELS = (('<p class="pole-scope">Newest engineering note · ', '<p class="pole-scope">Engineering note · '),
                ('<summary>Notes on the newest checks <span>', '<summary>Notes on the checks <span>'))


def published_sha256(html):
    """Digest of a rebuilt page as it was published. A page that still shows an older label, or repeats a corrected one, has none."""
    for stale, label in V115A_LABELS:
        if stale in html or html.count(label) > 1:
            return ""
        html = html.replace(label, stale, 1)
    return hashlib.sha256(html.encode("utf-8")).hexdigest()


V111_INDEX_SHA256 = "d4a187841f51c0d0b26c95e18e08fdc1fb31211cb40b8c00c564e8980215530b"
V112_RE = re.compile(r'(          </div>\n          </details>\n)(          <section class="pole-check" id="engineering-progress" '
                     r'aria-labelledby="engineering-progress-title">\n.*?\n          </section>\n)(          <p class="progress-dates">)', re.S)
V112_TITLE = "Engineering progress · to 21 Dec 2026, 16:50 UTC"
# Whole-pixel lines give the section a whole-pixel height, so the anchors below keep their v111 sub-pixel offsets.
V112_CSS = "#engineering-progress, #engineering-progress * { line-height: 22px; }"
V112_TIME = '<time datetime="2026-12-21T16:50Z">21 Dec 2026, 16:50 UTC</time>'
V112_SCOPE = "Unpublished tests on invented inputs · independent checks still needed · no graph credit · no values shown"
V112_ATTRIBUTION = ("Implementation and routine reviews after the 06:09 UTC reference cut by Claude Opus 5.5 · independent assessment of the "
                    "external spin prescription and coordination by GPT 6.3 Astra · a model name does not establish correctness")
V112_LABELS = ["What ran.", "Two one-loop pilots.", "Why the positive order matters.", "Risks.", "Runtime.", "What remains."]
V112_FACTS = (
    "A Rust implementation can now form the eleven numerator terms in groups of three, four and four on shared denominators.",
    "An independent check corrected where the light-quark bubble attaches.",
    "It belongs on the gluon from the incoming quarks, with ordinary propagator powers.",
    "A separate assessment found that continuing the external spin sum also changes the Born denominator in a normalized comparison.",
    "A proposed pure Rust export supports larger exact inputs.",
    "The locked libraries ninjars and TIRust each ran the three groups at two invented geometries.",
    "The light-quark bubble enters multiplied by a pole.",
    "The first order of the one-loop integrals above the finite term then reaches the finite two-loop answer.",
    "The helicity check lost precision for momenta close to the beam axis.",
    "In one isolated bubble test the analytic phase is consistent.",
    "An independent review of the RustRed solver found that a nonzero value could be reported as exact zero when all sampled points vanish.",
    "The earlier solver timing left out unequal setup work.",
    "An independent synthetic test on one core counted that setup.",
    "Reuse of the prepared solver work broke even at two or three right-hand sides on the tested sizes.",
    "The missing order of the one-loop integrals and the solver limits come first.",
)
# Each tested or changed statement keeps its limiting evidence next to it. Losing any one of these fails.
V112_QUALIFIERS = (
    "No overall physical normalization follows.",
    "Its prediction for odd dimensions needed an amendment, and its input and export checks still need independent review.",
    "They share code for the scalar master integrals, so the two routes are no independent confirmation of each other.",
    "Two analytic signs were changed after the first ninjars run.",
    "TIRust refused its integration-by-parts route and kept unmet predictions.",
    "No amplitude value is shown.",
    "Neither pilot supplies that order, so neither provides the finite two-loop answer.",
    "How often real inputs come that close is unknown, and an amended tolerance was disputed.",
    "The row relation it tests is built into the implementation, and the test did not run the full lower-order calculation.",
    "That fault is still open.",
    "It describes the tested algorithm with the zero fault still open and says nothing about the time of the amplitude.",
    "There is still no checked end-to-end single-core time or peak memory for a changed physical input at the requested precision.",
    "Independent reviews of the new parts are still needed.",
    "The diagnostic count and all earlier results, dates and limits are unchanged.",
)
V112_BANNED = (r"(?i)\b(?:but|whereas|however|although|though|while|yet|despite|instead|rather|will|would|soon|expected|forecast|"
               r"estimated|tomorrow|validat\w*|accepted|admitted|approved|released|speed-?up|faster|slower|proof|proven|prove[sd]?|"
               r"verified|complete[sd]?|completion|credit(?:ed)?|private|history|archive|news|timeline|milestones?|grant|tasks?|"
               r"tokens?|legacy|CHF|upstream|trial|real events?|new graphs?|accounts?|worker|agent|steward|integrated)\b")
V112_CODES = r"(?i)\b(?:cq|aa|hh|jj|pp|mm|kk|nn|sr|jj)\d+\b|\bq11\b|triangle6|penta4|topline8|crossline8|P\d+\b|O\d\b"


def v112_without(html):
    """Rebuild the v111 page exactly by removing the one engineering progress section."""
    return V112_RE.sub(lambda m: m.group(1) + m.group(3), html, count=1)


def v112_problems(html):
    found = V112_RE.findall(html)
    if html.count('id="engineering-progress"') != 1 or len(found) != 1:
        return ["missing or misplaced section"]
    bad = []
    section = found[0][1]
    old = v112_without(html)
    if published_sha256(old) != V111_INDEX_SHA256:
        bad.append("v111 page not restored exactly")
    if v109_problems(old):
        bad.append("v109 conditions on the rebuilt page")
    # Place. The lead with both links stays first and directly above the closed fold, the section follows the fold in normal
    # flow, outside every fold, before the date stamps and the older detail.
    lead = re.search(V108_LEAD_RE, html, re.S)
    if not lead or html[lead.end():lead.end() + len(V107_FOLD)] != V107_FOLD or 'id="earlier-fold" open' in html:
        bad.append("lead and fold apart")
    if v108_folds_around(html, 'id="engineering-progress"') != 0 or re.search(r"<details|<summary|hidden|style=", section):
        bad.append("inside a fold")
    order = ['id="progress-title"', 'id="sources-answer"', 'id="earlier-fold"', 'id="engineering-progress"', 'class="progress-dates"',
             'id="progress-answer"', 'id="progress-figure"', 'id="grouping-correction"', 'id="sources-update"']
    if [html.find(x) for x in order] != sorted(html.find(x) for x in order) or min(html.find(x) for x in order) < 0:
        bad.append("order")
    # Date. One stamp with one time element, nothing later anywhere and the date row unchanged.
    head = re.search(r'<h3 id="engineering-progress-title">(.*?)</h3>', section, re.S)
    if not head or v106_plain(head.group(1)) != V112_TITLE or section.count(V112_TIME) != 1 or html.count("21 Dec 2026, 16:50 UTC") != 1 or \
            html.count("16:50") != 2 or html.count('<time datetime="2026-12-21T16:50Z">') != 1 or \
            re.search(r"\b(?:2[2-9]|3[01]) Dec 2026\b|21 Dec 2026, (?:0[7-9]|1\d|2[0-3]):\d\d|21 Dec 2026, 06:(?:09:|[1-5]\d)",
                      html.replace("21 Dec 2026, 16:50 UTC", "", 1)):
        bad.append("date")
    if html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0] != old.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]:
        bad.append("date row changed")
    # Scope, the six labelled items, every fact with its qualification, and the attribution by model name only.
    text = v106_plain(section)
    if section.count('<p class="pole-scope">' + V112_SCOPE + "</p>") != 1:
        bad.append("scope")
    items = re.findall(r"<li><b>(.*?)</b> ", section)
    if items != V112_LABELS or section.count("<li>") != 6 or section.count('<ul class="pole-facts" id="engineering-progress-facts">') != 1:
        bad.append("items")
    if any(text.count(fact) != 1 for fact in V112_FACTS):
        bad.append("facts")
    if any(text.count(q) != 1 for q in V112_QUALIFIERS):
        bad.append("qualification")
    if section.count('<p class="pole-scope">' + V112_ATTRIBUTION + "</p>") != 1 or text.count("Claude Opus 5.5") != 1 or \
            html.count("Claude Opus 5.5") != old.count("Claude Opus 5.5") + 1 or html.count("GPT 6.3 Astra") != old.count("GPT 6.3 Astra") + 1:
        bad.append("attribution")
    # Plain restrained wording. No semicolon, colon-led explanation, contrast formula, forecast, claim of acceptance or
    # completion, task code, count, percentage or number beyond the dated stamp, the reference cut and the model names.
    plain = text.replace("no graph credit", "", 1)
    if ";" in text or re.search(r":\s", text) or re.search(V112_BANNED, plain) or re.search(r"\bnot\b[^.]*\bbut\b", text):
        bad.append("wording")
    if re.search(V112_CODES, text) or re.search(r"\d\s*%|percent|×", text):
        bad.append("codes")
    rest = text.replace("21 Dec 2026, 16:50 UTC", "").replace("06:09 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")
    if re.search(r"\d", rest) or re.search(r"\b(?:81|87|77|44)\b", text) or "The diagnostic count" not in text:
        bad.append("count or number")
    if len(text) > 3000 or section.count("<a ") or section.count("<img") or section.count("<svg") or section.count("<figure"):
        bad.append("length or extras")
    return bad


class StaleV111Guard(unittest.TestCase):
    """Fail on the v111 page, which has no dated engineering progress after the 06:09 UTC reference cut, and pass on the page
    with one compact qualified section to 21 Dec 2026, 16:50 UTC directly after the closed fold of the earlier answers."""

    @classmethod
    def setUpClass(cls):
        cls.html = v113_without(v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text())))))
        cls.section = V112_RE.search(cls.html).group(2)

    def test_page_meets_every_v112_condition(self):
        self.assertEqual(v112_problems(self.html), [])

    def test_exact_reversal_restores_the_v111_bytes(self):
        old = v112_without(self.html)
        self.assertNotEqual(old, self.html)
        self.assertEqual(published_sha256(old), V111_INDEX_SHA256)
        self.assertEqual(v112_without(old), old)
        self.assertEqual(old.replace(V107_FOLD, "", 1).count("</details>\n          <p class=\"progress-dates\">"), 1)

    def test_unchanged_v111_page_fails(self):
        old = v112_without(self.html)
        self.assertEqual(v112_problems(old), ["missing or misplaced section"])
        self.assertEqual(v109_problems(old), [])

    def test_each_qualification_and_fact_is_required(self):
        for sentence in V112_QUALIFIERS + V112_FACTS:
            self.assertEqual(self.section.count(sentence), 1, sentence)
            self.assertTrue(v112_problems(self.html.replace(sentence, "", 1)), sentence)
        self.assertIn("qualification", v112_problems(self.html.replace("That fault is still open.", "That fault is fixed.", 1)))
        self.assertIn("scope", v112_problems(self.html.replace("Unpublished tests on invented inputs · ", "", 1)))
        self.assertIn("attribution", v112_problems(self.html.replace(" · a model name does not establish correctness", "", 1)))

    def test_misplaced_section_fails(self):
        base = v112_without(self.html)
        lead = re.search(V108_LEAD_RE, base, re.S)
        before_lead = base[:lead.start()] + self.section + base[lead.start():]
        between = base[:lead.end()] + self.section + base[lead.end():]
        in_fold = base.replace("          </div>\n          </details>\n", "          </div>\n" + self.section + "          </details>\n", 1)
        after_dates = base.replace('          <p class="progress-lead">The <b>530 / 530</b>', self.section + '          <p class="progress-lead">The <b>530 / 530</b>', 1)
        folded = self.html.replace(self.section, "          <details>\n" + self.section + "          </details>\n", 1)
        hidden = self.html.replace('id="engineering-progress" ', 'id="engineering-progress" hidden ', 1)
        for page in (before_lead, between, in_fold, after_dates, folded, hidden):
            self.assertNotEqual(page, self.html)
            self.assertTrue(v112_problems(page))
        self.assertIn("lead and fold apart", v112_problems(self.html.replace('id="earlier-fold">', 'id="earlier-fold" open>', 1)))

    def test_wording_dates_codes_and_counts_fail(self):
        for old, new in (("No overall physical normalization follows.", "No overall physical normalization follows; none is claimed."),
                         ("It belongs on the gluon", "Note: it belongs on the gluon"),
                         ("No amplitude value is shown.", "No amplitude value is shown, but one exists."),
                         ("That fault is still open.", "That fault will be fixed soon."),
                         ("broke even at two or three right-hand sides", "gave a speedup at two or three right-hand sides"),
                         ("A proposed pure Rust export", "A validated pure Rust export"),
                         ("TIRust refused", "TIRust in cq58f3 refused"),
                         ("The diagnostic count and all", "The diagnostic 81 of 87 and all"),
                         ("on shared denominators.", "on shared denominators in 40% less time."),
                         ("21 Dec 2026, 16:50 UTC</time>", "21 Dec 2026, 17:10 UTC</time>"),
                         ('datetime="2026-12-21T16:50Z"', 'datetime="2026-12-21T17:10Z"'),
                         ("Unpublished tests on invented inputs", "Private tests on invented inputs"),
                         ("by Claude Opus 5.5 ·", "by Claude Opus 5.5 on a separate account ·")):
            changed = self.html.replace(old, new, 1)
            self.assertNotEqual(changed, self.html, new)
            self.assertTrue(v112_problems(changed), new)
        dated = self.html.replace('<p class="progress-dates">', '<p class="progress-dates"><span>Engineering progress · 21 Dec 2026, 16:50 UTC</span>', 1)
        self.assertTrue(v112_problems(dated))

    def test_whole_pixel_lines_keep_later_anchor_offsets(self):
        css = (ROOT / "dashboard.css").read_text()
        self.assertEqual(css.count(V112_CSS), 1)
        self.assertEqual(css.count("#engineering-progress"), 2)
        self.assertNotRegex(css.split(V112_CSS, 1)[0].rsplit("\n", 2)[-2] + V112_CSS, r"#[0-9a-fA-F]{3,8}\b|rgb\(|font-size|position|display")

    def test_older_guards_read_only_the_exact_rebuild(self):
        # The rebuilt page differs from the current page only by the one section, so every older check still reads the current
        # bytes everywhere else.
        old = v112_without(self.html)
        self.assertEqual(len(self.html) - len(old), len(self.section))
        self.assertEqual(self.html.replace(self.section, "", 1), old)
        self.assertEqual(self.html.count("Claude Opus 5.5"), 4)
        self.assertEqual(old.count("Claude Opus 5.5"), 3)


# v113: one dated engineering checks section to 21 Dec 2026, 20:27 UTC stands directly after the date stamps and before the
# fixed-event lead, in normal flow and outside every fold. It reports unpublished tests on invented inputs with their limits next
# to each statement, adds no graph credit, count or value and leaves every earlier result, date and limit unchanged. The older
# guards that read the whole page read the v112 page rebuilt from the current page by removing exactly this one section. The
# rebuild is proven by the SHA-256 of the v112 bytes, and the section itself must pass the wording, date, code and count rules.
V112_INDEX_SHA256 = "bbc0ecdadaf00d00c3b6b37aca2663ca572d84a05026e079b9d4e298946f3d54"
V113_RE = re.compile(r'(<p class="progress-dates">[^\n]*</p>\n)(          <section class="pole-check" id="engineering-checks" '
                     r'aria-labelledby="engineering-checks-title">\n.*?\n          </section>\n)(          <p class="progress-lead">The <b>530 / 530</b>)', re.S)
V113_TITLE = "Engineering checks · to 21 Dec 2026, 20:27 UTC"
# Whole-pixel lines give the section a whole-pixel height, so the anchors below keep their v112 sub-pixel offsets.
V113_CSS = "#engineering-checks, #engineering-checks * { line-height: 22px; }"
V113_TIME = '<time datetime="2026-12-21T20:27Z">21 Dec 2026, 20:27 UTC</time>'
V113_SCOPE = ("Engineering note · unpublished tests on invented inputs outside production · independent checks still open · "
              "no graph credit · no values shown")
V113_ATTRIBUTION = "Implementation and routine reviews by Claude Opus 5.5 · coordination by GPT 6.3 Astra · a model name does not establish correctness"
V113_LABELS = ["What ran.", "What broke.", "What was checked.", "What must still work."]
V113_FACTS = (
    "The two one-loop reduction libraries agreed on the tested grouped inputs once exact on-shell invariants were supplied.",
    "Separately, the positive orders of the regulator ran on invented Euclidean inputs, with independent checks of selected moments.",
    "A separate complex scalar test checks the shared soft triangle and two individual soft boxes, with related numerical methods for the physical boxes.",
    "Both light self-energy diagrams were compared one by one after a common phase choice for the tree.",
    "The bubble sits on the s-channel gluon produced by the incoming quark pair.",
    "A separate triangle test reproduced a common relative sign.",
)
# Each tested or changed statement keeps its limiting evidence next to it. Losing any one of these fails.
V113_QUALIFIERS = (
    "They share one library for the scalar integrals, so agreement alone cannot settle the finite master values or higher orders.",
    "A missing transverse term can pass a test through the finite part and change the next term, which contributes when multiplied by a pole.",
    "The scalar test failed at its default settings and has no rigorous error bound.",
    "The original lower interface can silently drop a missing helicity or stop with a panic on an extra one.",
    "Its origin and any compensation further down are unresolved.",
    "Independent tests of the Born denominators and the signed quotient on synthetic series leave precision near a rotated beam and checks of the inputs open.",
    "A new checked solver path avoids the false exact zero on the tested synthetic cases, with some unnecessary refusals and extra checking cost.",
    "The grouped continuation to physical inputs is open.",
    "The proposed input checks for the lower interface are separate work, and independent reviews of the new parts are still needed.",
    "None of this gives a time for a full calculation.",
    "Local timings are not the run of one full point, and the earlier timed evidence on this page stands.",
    "The hold on physical output stays.",
    "The diagnostic count and all earlier results, dates and limits are unchanged.",
)


def v113_without(html):
    """Rebuild the v112 page exactly by removing the one engineering checks section."""
    return V113_RE.sub(lambda m: m.group(1) + m.group(3), html, count=1)


def v113_problems(html):
    found = V113_RE.findall(html)
    if html.count('id="engineering-checks"') != 1 or len(found) != 1:
        return ["missing or misplaced section"]
    bad = []
    section = found[0][1]
    old = v113_without(html)
    if published_sha256(old) != V112_INDEX_SHA256:
        bad.append("v112 page not restored exactly")
    if v112_problems(old):
        bad.append("v112 conditions on the rebuilt page")
    if v108_folds_around(html, 'id="engineering-checks"') != 0 or re.search(r"<details|<summary|hidden|style=", section):
        bad.append("inside a fold")
    order = ['id="progress-title"', 'id="sources-answer"', 'id="earlier-fold"', 'id="engineering-progress"', 'class="progress-dates"',
             'id="engineering-checks"', 'id="progress-answer"', 'id="progress-figure"', 'id="grouping-correction"', 'id="sources-update"']
    if [html.find(x) for x in order] != sorted(html.find(x) for x in order) or min(html.find(x) for x in order) < 0:
        bad.append("order")
    head = re.search(r'<h3 id="engineering-checks-title">(.*?)</h3>', section, re.S)
    if not head or v106_plain(head.group(1)) != V113_TITLE or section.count(V113_TIME) != 1 or html.count("21 Dec 2026, 20:27 UTC") != 1 or \
            html.count("20:27") != old.count("20:27") + 2 or html.count('<time datetime="2026-12-21T20:27Z">') != 1 or \
            re.search(r"\b(?:2[2-9]|3[01]) Dec 2026\b|21 Dec 2026, (?:2[1-3]:\d\d|20:(?:2[89]|[3-5]\d))", html):
        bad.append("date")
    if html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0] != old.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]:
        bad.append("date row changed")
    text = v106_plain(section)
    if section.count('<p class="pole-scope">' + V113_SCOPE + "</p>") != 1:
        bad.append("scope")
    items = re.findall(r"<li><b>(.*?)</b> ", section)
    if items != V113_LABELS or section.count("<li>") != 4 or section.count('<ul class="pole-facts" id="engineering-checks-facts">') != 1:
        bad.append("items")
    if any(text.count(fact) != 1 for fact in V113_FACTS):
        bad.append("facts")
    if any(text.count(q) != 1 for q in V113_QUALIFIERS):
        bad.append("qualification")
    if section.count('<p class="pole-scope">' + V113_ATTRIBUTION + "</p>") != 1 or text.count("Claude Opus 5.5") != 1 or \
            html.count("Claude Opus 5.5") != old.count("Claude Opus 5.5") + 1 or html.count("GPT 6.3 Astra") != old.count("GPT 6.3 Astra") + 1:
        bad.append("attribution")
    plain = text.replace("no graph credit", "", 1)
    if ";" in text or re.search(r":\s", text) or re.search(V112_BANNED, plain) or re.search(r"\bnot\b[^.]*\bbut\b", text):
        bad.append("wording")
    if re.search(V112_CODES, text) or re.search(r"\d\s*%|percent|×", text):
        bad.append("codes")
    rest = text.replace("21 Dec 2026, 20:27 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")
    if re.search(r"\d", rest) or re.search(r"\b(?:81|87|77|44)\b", text) or "The diagnostic count" not in text:
        bad.append("count or number")
    if len(text) > 3000 or section.count("<a ") or section.count("<img") or section.count("<svg") or section.count("<figure") or \
            re.search(r"<button|<input|tabindex", section):
        bad.append("length or extras")
    return bad


class StaleV112Guard(unittest.TestCase):
    """Fail on the v112 page, which has no dated engineering checks after 16:50 UTC, and pass on the page with one compact
    qualified section to 21 Dec 2026, 20:27 UTC directly after the date stamps."""

    @classmethod
    def setUpClass(cls):
        cls.html = v114_without(v115_without(v116_without(v117_without((ROOT / "index.html").read_text()))))
        found = V113_RE.search(cls.html)
        cls.section = found.group(2) if found else ""

    def test_page_meets_every_v113_condition(self):
        self.assertEqual(v113_problems(self.html), [])

    def test_exact_reversal_restores_the_v112_and_v111_bytes(self):
        old = v113_without(self.html)
        self.assertNotEqual(old, self.html)
        self.assertEqual(published_sha256(old), V112_INDEX_SHA256)
        self.assertEqual(v113_without(old), old)
        self.assertEqual(published_sha256(v112_without(old)), V111_INDEX_SHA256)

    def test_unchanged_v112_page_fails(self):
        old = v113_without(self.html)
        self.assertEqual(v113_problems(old), ["missing or misplaced section"])
        self.assertEqual(v112_problems(old), [])

    def test_each_qualification_and_fact_is_required(self):
        for sentence in V113_QUALIFIERS + V113_FACTS:
            self.assertEqual(self.section.count(sentence), 1, sentence)
            self.assertTrue(v113_problems(self.html.replace(sentence, "", 1)), sentence)
        self.assertIn("qualification", v113_problems(self.html.replace("The hold on physical output stays.", "The hold on physical output ends.", 1)))
        self.assertIn("qualification", v113_problems(self.html.replace(" and has no rigorous error bound", " within a rigorous error bound", 1)))
        self.assertIn("scope", v113_problems(self.html.replace("unpublished tests on invented inputs outside production · ", "", 1)))
        self.assertIn("attribution", v113_problems(self.html.replace(" · a model name does not establish correctness</p>\n          </section>\n          <p class=\"progress-lead\">The",
                                                                     "</p>\n          </section>\n          <p class=\"progress-lead\">The", 1)))

    def test_misplaced_section_fails(self):
        base = v113_without(self.html)
        before_dates = base.replace('          <p class="progress-dates">', self.section + '          <p class="progress-dates">', 1)
        in_fold = base.replace("          </div>\n          </details>\n", "          </div>\n" + self.section + "          </details>\n", 1)
        in_v112 = base.replace("            </ul>\n            <p class=\"pole-scope\">Implementation and routine reviews after",
                               "            </ul>\n" + self.section + "            <p class=\"pole-scope\">Implementation and routine reviews after", 1)
        after_lead = base.replace('          <p class="progress-lead" id="progress-answer">', self.section + '          <p class="progress-lead" id="progress-answer">', 1)
        folded = self.html.replace(self.section, "          <details>\n" + self.section + "          </details>\n", 1)
        hidden = self.html.replace('id="engineering-checks" ', 'id="engineering-checks" hidden ', 1)
        for page in (before_dates, in_fold, in_v112, after_lead, folded, hidden):
            self.assertNotEqual(page, self.html)
            self.assertTrue(v113_problems(page))

    def test_wording_dates_codes_and_counts_fail(self):
        for old, new in (("The hold on physical output stays.", "The hold on physical output stays; none is lifted."),
                         ("What ran.</b> The two", "What ran.</b> Note: the two"),
                         ("The grouped continuation to physical inputs is open.", "The grouped continuation to physical inputs is open, but nearly done."),
                         ("physical inputs is open.", "physical inputs will be closed soon."),
                         ("A new checked solver path avoids", "A validated solver path avoids"),
                         ("with some unnecessary refusals", "with a speedup and some unnecessary refusals"),
                         ("A separate triangle test reproduced", "Task cq58 reproduced"),
                         ("The diagnostic count and all", "The diagnostic 81 of 87 and all"),
                         ("extra checking cost.", "extra checking cost of 40%."),
                         ("21 Dec 2026, 20:27 UTC</time>", "21 Dec 2026, 20:45 UTC</time>"),
                         ('datetime="2026-12-21T20:27Z"', 'datetime="2026-12-21T20:45Z"'),
                         ("unpublished tests on invented inputs", "private tests on invented inputs"),
                         ("independent checks still open", "independent checks complete"),
                         ("by Claude Opus 5.5 ·", "by Claude Opus 5.5 on a separate account ·")):
            changed = self.html.replace(old, new, 1)
            self.assertNotEqual(changed, self.html, new)
            self.assertTrue(v113_problems(changed), new)
        dated = self.html.replace('<p class="progress-dates">', '<p class="progress-dates"><span>Engineering checks · 21 Dec 2026, 20:27 UTC</span>', 1)
        self.assertTrue(v113_problems(dated))

    def test_older_guards_read_only_the_exact_rebuild(self):
        old = v113_without(self.html)
        self.assertEqual(len(self.html) - len(old), len(self.section))
        self.assertEqual(self.html.replace(self.section, "", 1), old)
        self.assertEqual(self.html.count("Claude Opus 5.5"), 5)
        self.assertEqual(old.count("Claude Opus 5.5"), 4)
        self.assertEqual(self.html.count("GPT 6.3 Astra"), old.count("GPT 6.3 Astra") + 1)

    def test_whole_pixel_lines_keep_later_anchor_offsets(self):
        css = (ROOT / "dashboard.css").read_text()
        self.assertEqual(css.count(V113_CSS), 1)
        self.assertEqual(css.count("#engineering-checks"), 2)
        self.assertEqual(css.count(V112_CSS + "\n" + V113_CSS), 1)
        self.assertNotRegex(V113_CSS, r"#[0-9a-fA-F]{3,8}\b|rgb\(|font-size|position|display")
        self.assertEqual(css.replace(V113_CSS + "\n", "", 1).count("#engineering-checks"), 0)


# v114: one compact dated section of interface checks to 21 Dec 2026, 23:45 UTC stands directly after the closed fold of the
# earlier answers and directly before the 16:50 UTC engineering progress. The v113 page is rebuilt exactly by removing it, and
# every older guard reads that rebuild. The date row between the 16:50 and 20:27 sections is unchanged.
V113_INDEX_SHA256 = "8fb274812e2ba5a332bc9d2705a89a5607104e7aaced92b442a5107f9b3303cc"
V114_RE = re.compile(r'(          </details>\n)(          <section class="pole-check" id="engineering-interfaces" '
                     r'aria-labelledby="engineering-interfaces-title">\n.*?\n          </section>\n)(          <section class="pole-check" id="engineering-progress" )', re.S)
V114_TITLE = "Interface checks · to 21 Dec 2026, 23:45 UTC"
V114_TIME = '<time datetime="2026-12-21T23:45Z">21 Dec 2026, 23:45 UTC</time>'
V114_CSS = "#engineering-interfaces, #engineering-interfaces * { line-height: 22px; }"
V114_SCOPE = "Unpublished tests on invented inputs outside production · independent checks still open · no graph credit · no values shown · no new physical result"
V114_ATTRIBUTION = "Implementation and routine reviews by Claude Opus 5.5 · coordination by GPT 6.3 Astra · a model name does not establish correctness"
V114_LABELS = ["What ran.", "What broke.", "Soft terms.", "What must still work."]
V114_QUALIFIERS = tuple([
    "refuses numerical overflow, where an earlier guard could take inconsistent rows.",
    "A corrected copy of the lower package passed its own local checks.",
    "which stopped an earlier independent test from running unchanged.",
    "passed one series length silently and stopped with a panic on a shorter one.",
    "In exact text records a stated orientation could still be flipped through another path.",
    "The incoming massless spinors missed their precision targets at one invented point.",
    "printed a failed accuracy check near threshold and still returned values, as its independent review found.",
    "missed its resolution and controls and was refused.",
    "was inconclusive, and its first positive order stays unknown.",
    "withheld the product, since one finite term was unresolved.",
    "One generated coefficient table was checked at one synthetic geometry modulo one prime.",
    "It gives no reduction, overall normalization or checked physical sign.",
    "Fresh independent reviews of the new guards are still needed.",
    "Error spreads are estimates, not bounds.",
    "None of this gives a time for a full calculation.",
    "The hold on physical output stays.",
    "The diagnostic count and all earlier results, dates and limits are unchanged."
])


def v114_without(html):
    """Rebuild the v113 page exactly by removing the one interface checks section."""
    return V114_RE.sub(lambda m: m.group(1) + m.group(3), html, count=1)


def v114_problems(html):
    found = V114_RE.findall(html)
    if html.count('id="engineering-interfaces"') != 1 or len(found) != 1:
        return ["missing or misplaced section"]
    bad = []
    section = found[0][1]
    old = v114_without(html)
    if published_sha256(old) != V113_INDEX_SHA256:
        bad.append("v113 page not restored exactly")
    if v113_problems(old):
        bad.append("v113 conditions on the rebuilt page")
    if v108_folds_around(html, 'id="engineering-interfaces"') != 0 or re.search(r"<details|<summary|hidden|style=", section):
        bad.append("inside a fold")
    order = ['id="progress-title"', 'id="sources-answer"', 'id="earlier-fold"', 'id="engineering-interfaces"', 'id="engineering-progress"',
             'class="progress-dates"', 'id="engineering-checks"', 'id="progress-answer"', 'id="progress-figure"', 'id="sources-update"']
    if [html.find(x) for x in order] != sorted(html.find(x) for x in order) or min(html.find(x) for x in order) < 0:
        bad.append("order")
    head = re.search(r'<h3 id="engineering-interfaces-title">(.*?)</h3>', section, re.S)
    if not head or v106_plain(head.group(1)) != V114_TITLE or section.count(V114_TIME) != 1 or html.count("21 Dec 2026, 23:45 UTC") != 1 or \
            html.count("23:45") != old.count("23:45") + 2 or html.count('<time datetime="2026-12-21T23:45Z">') != 1 or \
            re.search(r"\b(?:2[2-9]|3[01]) Dec 2026\b|21 Dec 2026, 23:(?:4[6-9]|5\d)", html):
        bad.append("date")
    if html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0] != old.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]:
        bad.append("date row changed")
    text = v106_plain(section)
    if section.count('<p class="pole-scope">' + V114_SCOPE + "</p>") != 1:
        bad.append("scope")
    items = re.findall(r"<li><b>(.*?)</b> ", section)
    if items != V114_LABELS or section.count("<li>") != 4 or section.count('<ul class="pole-facts" id="engineering-interfaces-facts">') != 1:
        bad.append("items")
    if any(text.count(q) != 1 for q in V114_QUALIFIERS):
        bad.append("qualification")
    if section.count('<p class="pole-scope">' + V114_ATTRIBUTION + "</p>") != 1 or text.count("Claude Opus 5.5") != 1 or \
            html.count("Claude Opus 5.5") != old.count("Claude Opus 5.5") + 1 or html.count("GPT 6.3 Astra") != old.count("GPT 6.3 Astra") + 1:
        bad.append("attribution")
    plain = text.replace("no graph credit", "", 1)
    if ";" in text or re.search(r":\s", text) or re.search(V112_BANNED, plain) or re.search(r"\bnot\b[^.]*\bbut\b", text):
        bad.append("wording")
    if re.search(V112_CODES, text) or re.search(r"\d\s*%|percent|×", text):
        bad.append("codes")
    rest = text.replace("21 Dec 2026, 23:45 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")
    if re.search(r"\d", rest) or re.search(r"\b(?:81|87|77|44)\b", text) or "The diagnostic count" not in text:
        bad.append("count or number")
    if len(text) > 3000 or section.count("<a ") or section.count("<img") or section.count("<svg") or section.count("<figure") or \
            re.search(r"<button|<input|tabindex", section):
        bad.append("length or extras")
    return bad


class StaleV113Guard(unittest.TestCase):
    """Fail on the v113 page, which has no dated interface checks to 23:45 UTC, and pass on the page with one compact qualified
    section directly after the closed fold and directly before the 16:50 UTC engineering progress."""

    @classmethod
    def setUpClass(cls):
        cls.html = v115_without(v116_without(v117_without((ROOT / "index.html").read_text())))
        found = V114_RE.search(cls.html)
        cls.section = found.group(2) if found else ""

    def test_page_meets_every_v114_condition(self):
        self.assertEqual(v114_problems(self.html), [])

    def test_exact_reversal_restores_the_v113_v112_and_v111_bytes(self):
        old = v114_without(self.html)
        self.assertNotEqual(old, self.html)
        self.assertEqual(published_sha256(old), V113_INDEX_SHA256)
        self.assertEqual(v114_without(old), old)
        self.assertEqual(published_sha256(v113_without(old)), V112_INDEX_SHA256)
        self.assertEqual(published_sha256(v112_without(v113_without(old))), V111_INDEX_SHA256)
        self.assertEqual(len(self.html) - len(old), len(self.section))
        self.assertEqual(self.html.replace(self.section, "", 1), old)

    def test_unchanged_v113_page_fails_cleanly(self):
        old = v114_without(self.html)
        self.assertEqual(v114_problems(old), ["missing or misplaced section"])
        self.assertEqual(v113_problems(old), [])

    def test_each_qualification_is_required(self):
        for sentence in V114_QUALIFIERS:
            self.assertEqual(self.section.count(sentence), 1, sentence)
            self.assertTrue(v114_problems(self.html.replace(sentence, "", 1)), sentence)
        self.assertIn("qualification", v114_problems(self.html.replace("The hold on physical output stays.", "The hold on physical output ends.", 1)))
        self.assertIn("qualification", v114_problems(self.html.replace("its first positive order stays unknown", "its first positive order is known", 1)))
        self.assertIn("scope", v114_problems(self.html.replace("Unpublished tests on invented inputs outside production · ", "", 1)))
        self.assertIn("attribution", v114_problems(self.html.replace(" · a model name does not establish correctness</p>\n          </section>\n          <section",
                                                                     "</p>\n          </section>\n          <section", 1)))

    def test_misplaced_or_separated_section_fails(self):
        base = v114_without(self.html)
        stray = self.html.replace("          </details>\n" + self.section, "          </details>\n          <p class=\"progress-lead\">Stray.</p>\n" + self.section, 1)
        after_eng = base.replace('          <p class="progress-dates">', self.section + '          <p class="progress-dates">', 1)
        in_fold = base.replace("          </div>\n          </details>\n", "          </div>\n" + self.section + "          </details>\n", 1)
        before_fold = base.replace('          <details class="progress-earlier-fold" id="earlier-fold">', self.section + '          <details class="progress-earlier-fold" id="earlier-fold">', 1)
        hidden = self.html.replace('id="engineering-interfaces" ', 'id="engineering-interfaces" hidden ', 1)
        row = "          <p class=\"progress-dates\">" + self.html.split('          <p class="progress-dates">', 1)[1].split("\n", 1)[0] + "\n"
        dates_moved = self.html.replace(row, "", 1).replace("          </details>\n" + self.section, "          </details>\n" + row + self.section, 1)
        for page in (stray, after_eng, in_fold, before_fold, hidden, dates_moved):
            self.assertNotEqual(page, self.html)
            self.assertTrue(v114_problems(page))

    def test_wording_dates_codes_and_counts_fail(self):
        for old, new in (("The hold on physical output stays.", "The hold on physical output stays; none is lifted."),
                         ("What ran.</b> A separate", "What ran.</b> Note: a separate"),
                         ("Error spreads are estimates, not bounds.", "Error spreads are proven bounds."),
                         ("Fresh independent reviews of the new guards are still needed.", "The new guards are verified."),
                         ("was inconclusive", "was inconclusive but nearly done"),
                         ("The diagnostic count and all", "The diagnostic 81 of 87 and all"),
                         ("modulo one prime.", "modulo one prime with 40% coverage."),
                         ("A corrected copy", "Task cq59 made a corrected copy"),
                         ("21 Dec 2026, 23:45 UTC</time>", "21 Dec 2026, 23:55 UTC</time>"),
                         ('datetime="2026-12-21T23:45Z"', 'datetime="2026-12-21T23:55Z"'),
                         ("Unpublished tests on invented inputs", "Private tests on invented inputs"),
                         ("independent checks still open · no graph credit · no values shown · no new physical result", "independent checks complete"),
                         ("by Claude Opus 5.5 ·", "by Claude Opus 5.5 on a separate account ·")):
            changed = self.html.replace(old, new, 1)
            self.assertNotEqual(changed, self.html, new)
            self.assertTrue(v114_problems(changed), new)
        dated = self.html.replace('<p class="progress-dates">', '<p class="progress-dates"><span>Interface checks · 21 Dec 2026, 23:45 UTC</span>', 1)
        self.assertTrue(v114_problems(dated))

    def test_whole_pixel_lines_keep_later_anchor_offsets(self):
        css = (ROOT / "dashboard.css").read_text()
        self.assertEqual(css.count(V114_CSS), 1)
        self.assertEqual(css.count("#engineering-interfaces"), 2)
        self.assertEqual(css.count(V113_CSS + "\n" + V114_CSS), 1)
        self.assertNotRegex(V114_CSS, r"#[0-9a-fA-F]{3,8}\b|rgb\(|font-size|position|display")
        self.assertEqual(css.replace(V114_CSS + "\n", "", 1).count("#engineering-interfaces"), 0)


# v115: one compact dated section on quark-channel precision and signs to 22 Dec 2026, 03:46 UTC stands directly after the closed
# fold of the earlier answers and directly before the 23:45 UTC interface checks. The v114 page is rebuilt exactly by removing it,
# and every older guard reads that rebuild. The one amended adjacency is the stricter fold, new section, 23:45 section chain.
V114_INDEX_SHA256 = "12b86c462e7a28d626b9761b3503f40e46b8483e6a7920f82f3761c813c8d884"
V115_RE = re.compile(r'(          </details>\n)(          <section class="pole-check" id="engineering-precision" '
                     r'aria-labelledby="engineering-precision-title">\n.*?\n          </section>\n)(          <section class="pole-check" id="engineering-interfaces" )', re.S)
V115_TITLE = 'Quark-channel precision and signs · to 22 Dec 2026, 03:46 UTC'
V115_TIME = '<time datetime="2026-12-22T03:46Z">22 Dec 2026, 03:46 UTC</time>'
V115_CSS = '#engineering-precision, #engineering-precision * { line-height: 22px; }'
V115_SCOPE = 'Unpublished engineering on invented inputs outside production · independent checks still open · no graph credit · no values shown · no new physical result'
V115_ATTRIBUTION = 'Implementation and routine reviews by Claude Opus 5.5 · coordination by GPT 6.3 Astra · a model name does not establish correctness'
V115_LABELS = ['What blocks a signed result.', 'Precision.', 'Signs and tolerances.', 'What must still work.']
V115_QUALIFIERS = tuple([
    'the number left once the divergent poles cancel',
    'was refused, since one finite term stayed unresolved.',
    'A refusal never stands in for a zero.',
    'That remaining integral still missed the requested precision at both tested geometries.',
    'because the poles can carry them into the finite answer.',
    'up to one overall phase at one invented point.',
    'The overall external sign is still undecided.',
    'even when it cancels in other products.',
    'so some returned terms exceeded it without a refusal.',
    'Still needed are one trusted signed handoff',
    'and a measured time for a full event.',
    'Error spreads are estimates, not bounds.',
    'None of this gives a time for a full calculation.',
    'The hold on physical output stays.',
    'The diagnostic count and all earlier results, dates and limits are unchanged.'
])


def v115_without(html):
    """Rebuild the v114 page exactly by removing the one precision and signs section."""
    return V115_RE.sub(lambda m: m.group(1) + m.group(3), html, count=1)


def v115_problems(html):
    found = V115_RE.findall(html)
    if html.count('id="engineering-precision"') != 1 or len(found) != 1:
        return ["missing or misplaced section"]
    bad = []
    section = found[0][1]
    old = v115_without(html)
    if published_sha256(old) != V114_INDEX_SHA256:
        bad.append("v114 page not restored exactly")
    if v114_problems(old):
        bad.append("v114 conditions on the rebuilt page")
    if v108_folds_around(html, 'id="engineering-precision"') != 0 or re.search(r"<details|<summary|hidden|style=", section):
        bad.append("inside a fold")
    order = ['id="progress-title"', 'id="sources-answer"', 'id="earlier-fold"', 'id="engineering-precision"', 'id="engineering-interfaces"',
             'id="engineering-progress"', 'class="progress-dates"', 'id="engineering-checks"', 'id="progress-answer"', 'id="progress-figure"',
             'id="sources-update"']
    if [html.find(x) for x in order] != sorted(html.find(x) for x in order) or min(html.find(x) for x in order) < 0:
        bad.append("order")
    if html.count("          </details>\n" + section + '          <section class="pole-check" id="engineering-interfaces" ') != 1:
        bad.append("chain")
    head = re.search(r'<h3 id="engineering-precision-title">(.*?)</h3>', section, re.S)
    if not head or v106_plain(head.group(1)) != V115_TITLE or section.count(V115_TIME) != 1 or html.count("22 Dec 2026, 03:46 UTC") != 1 or \
            html.count("22 Dec 2026") != 1 or html.count('<time datetime="2026-12-22T03:46Z">') != 1 or \
            re.search(r"\b(?:2[3-9]|3[01]) Dec 2026\b|22 Dec 2026, (?:0[4-9]|[12]\d):|22 Dec 2026, 03:(?:4[7-9]|5\d)", html):
        bad.append("date")
    if html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0] != old.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]:
        bad.append("date row changed")
    text = v106_plain(section)
    if section.count('<p class="pole-scope">' + V115_SCOPE + "</p>") != 1:
        bad.append("scope")
    items = re.findall(r"<li><b>(.*?)</b> ", section)
    if items != V115_LABELS or section.count("<li>") != 4 or section.count('<ul class="pole-facts" id="engineering-precision-facts">') != 1:
        bad.append("items")
    if any(text.count(q) != 1 for q in V115_QUALIFIERS):
        bad.append("qualification")
    if section.count('<p class="pole-scope">' + V115_ATTRIBUTION + "</p>") != 1 or text.count("Claude Opus 5.5") != 1 or \
            html.count("Claude Opus 5.5") != old.count("Claude Opus 5.5") + 1 or html.count("GPT 6.3 Astra") != old.count("GPT 6.3 Astra") + 1:
        bad.append("attribution")
    plain = text.replace("no graph credit", "", 1)
    if ";" in text or re.search(r":\s", text) or re.search(V112_BANNED, plain) or re.search(r"\bnot\b[^.]*\bbut\b", text):
        bad.append("wording")
    if re.search(V112_CODES, text) or re.search(r"\d\s*%|percent|×", text):
        bad.append("codes")
    rest = text.replace("22 Dec 2026, 03:46 UTC", "").replace("Claude Opus 5.5", "").replace("GPT 6.3 Astra", "")
    if re.search(r"\d", rest) or "The diagnostic count" not in text:
        bad.append("count or number")
    if len(text) > 3000 or section.count("<a ") or section.count("<img") or section.count("<svg") or section.count("<figure") or \
            re.search(r"<button|<input|tabindex", section):
        bad.append("length or extras")
    return bad


class StaleV114Guard(unittest.TestCase):
    """Fail on the v114 page, which has no dated precision and signs section to 03:46 UTC, and pass on the page with one compact
    qualified section directly after the closed fold and directly before the 23:45 UTC interface checks."""

    @classmethod
    def setUpClass(cls):
        cls.html = v116_without(v117_without((ROOT / "index.html").read_text()))
        found = V115_RE.search(cls.html)
        cls.section = found.group(2) if found else ""

    def test_page_meets_every_v115_condition(self):
        self.assertEqual(v115_problems(self.html), [])

    def test_exact_reversal_restores_the_v114_and_older_bytes(self):
        old = v115_without(self.html)
        self.assertNotEqual(old, self.html)
        self.assertEqual(published_sha256(old), V114_INDEX_SHA256)
        self.assertEqual(v115_without(old), old)
        self.assertEqual(published_sha256(v114_without(old)), V113_INDEX_SHA256)
        self.assertEqual(published_sha256(v113_without(v114_without(old))), V112_INDEX_SHA256)
        self.assertEqual(len(self.html) - len(old), len(self.section))
        self.assertEqual(self.html.replace(self.section, "", 1), old)

    def test_unchanged_v114_page_fails_cleanly(self):
        old = v115_without(self.html)
        self.assertEqual(v115_problems(old), ["missing or misplaced section"])
        self.assertEqual(v114_problems(old), [])

    def test_each_qualification_is_required(self):
        for sentence in V115_QUALIFIERS:
            self.assertEqual(self.section.count(sentence), 1, sentence)
            self.assertTrue(v115_problems(self.html.replace(sentence, "", 1)), sentence)
        self.assertIn("scope", v115_problems(self.html.replace("Unpublished engineering on invented inputs outside production · ", "", 1)))
        self.assertIn("attribution", v115_problems(self.html.replace(
            " · a model name does not establish correctness</p>\n          </section>\n          <section class=\"pole-check\" id=\"engineering-interfaces\"",
            "</p>\n          </section>\n          <section class=\"pole-check\" id=\"engineering-interfaces\"", 1)))

    def test_chain_fold_new_section_and_interface_checks(self):
        base = v115_without(self.html)
        stray_before = self.html.replace("          </details>\n" + self.section, "          </details>\n          <p class=\"progress-lead\">Stray.</p>\n" + self.section, 1)
        stray_after = self.html.replace(self.section, self.section + "          <p class=\"progress-lead\">Stray.</p>\n", 1)
        after_ifc = base.replace('          <section class="pole-check" id="engineering-progress" ', self.section + '          <section class="pole-check" id="engineering-progress" ', 1)
        in_fold = base.replace("          </div>\n          </details>\n", "          </div>\n" + self.section + "          </details>\n", 1)
        before_fold = base.replace('          <details class="progress-earlier-fold" id="earlier-fold">', self.section + '          <details class="progress-earlier-fold" id="earlier-fold">', 1)
        hidden = self.html.replace('id="engineering-precision" ', 'id="engineering-precision" hidden ', 1)
        row = "          <p class=\"progress-dates\">" + self.html.split('          <p class="progress-dates">', 1)[1].split("\n", 1)[0] + "\n"
        dates_moved = self.html.replace(row, "", 1).replace("          </details>\n" + self.section, "          </details>\n" + row + self.section, 1)
        for page in (stray_before, stray_after, after_ifc, in_fold, before_fold, hidden, dates_moved):
            self.assertNotEqual(page, self.html)
            self.assertTrue(v115_problems(page))

    def test_wording_dates_codes_and_counts_fail(self):
        for old, new in (("The hold on physical output stays.", "The hold on physical output stays; none is lifted."),
                         ("Precision.</b> A new method", "Precision.</b> Note: a new method"),
                         ("Error spreads are estimates, not bounds.", "Error spreads are proven bounds."),
                         ("That remaining integral still missed the requested precision at both tested geometries.", "That remaining integral now meets the requested precision."),
                         ("The overall external sign is still undecided.", "The overall external sign is settled."),
                         ("A refusal never stands in for a zero.", "A refusal counts as a zero."),
                         ("The diagnostic count and all", "The diagnostic 81 of 87 and all"),
                         ("at both tested geometries.", "at both tested geometries with 40% coverage."),
                         ("A grouped calculation", "Task cq60 made a grouped calculation"),
                         ("22 Dec 2026, 03:46 UTC</time>", "22 Dec 2026, 03:56 UTC</time>"),
                         ('datetime="2026-12-22T03:46Z"', 'datetime="2026-12-22T03:56Z"'),
                         ("Unpublished engineering on invented inputs", "Private engineering on invented inputs"),
                         ("independent checks still open · no graph credit · no values shown · no new physical result", "independent checks complete"),
                         ("by Claude Opus 5.5 ·", "by Claude Opus 5.5 on a separate account ·"),
                         ("still undecided.", "still undecided but nearly done.")):
            changed = self.html.replace(old, new, 1)
            self.assertNotEqual(changed, self.html, new)
            self.assertTrue(v115_problems(changed), new)
        dated = self.html.replace('<p class="progress-dates">', '<p class="progress-dates"><span>Precision · 22 Dec 2026, 03:46 UTC</span>', 1)
        self.assertTrue(v115_problems(dated))

    def test_whole_pixel_lines_keep_later_anchor_offsets(self):
        css = (ROOT / "dashboard.css").read_text()
        self.assertEqual(css.count(V115_CSS), 1)
        self.assertEqual(css.count("#engineering-precision"), 2)
        self.assertEqual(css.count(V114_CSS + "\n" + V115_CSS), 1)
        self.assertNotRegex(V115_CSS, r"#[0-9a-fA-F]{3,8}\b|rgb\(|font-size|position|display")
        self.assertEqual(css.replace(V115_CSS + "\n", "", 1).count("#engineering-precision"), 0)


# v115a: the page is the v115 page with exactly the two corrected labels. No label may name its own age, because a dated note stops
# being the newest as soon as the next one is added. Each corrected label stands once, with its date and its scope unchanged.
V115_INDEX_SHA256 = "8daa24c04248d7947edb6e304b6171dd165606839f33b6b2411e1002016744a4"
V115A_NOTES = "Notes on the checks · to 20 Dec 2026, 06:35 UTC"
V115A_AGE = r"(?i)\b(?:newest|latest|most recent)\b"


def v115a_problems(html):
    bad = []
    if any(stale in html for stale, _ in V115A_LABELS):
        bad.append("stale label")
    if any(html.count(label) != 1 for _, label in V115A_LABELS):
        bad.append("corrected label")
    if re.search(V115A_AGE, html):
        bad.append("label names its own age")
    note = re.search(r'<h3 id="engineering-checks-title">([^\n]*)</h3>\n            <p class="pole-scope">([^\n]*)</p>\n', html)
    if not note or [v106_plain(part) for part in note.groups()] != [V113_TITLE, V113_SCOPE]:
        bad.append("note label, date or scope")
    fold = re.search(r'<details class="progress-more" id="progress-notes">\n            <summary>([^\n]*)</summary>\n', html)
    if not fold or v106_plain(fold.group(1)) != V115A_NOTES:
        bad.append("notes label or date")
    if published_sha256(html) != V115_INDEX_SHA256:
        bad.append("v115 page not restored exactly")
    if v115_problems(html):
        bad.append("v115 conditions on the corrected page")
    return bad


class StaleV115Guard(unittest.TestCase):
    """Fail on the v115 page, where the third newest of four dated notes still called itself the newest and a fold of older notes
    named the newest checks, and pass on the page with both labels corrected and nothing else changed."""

    @classmethod
    def setUpClass(cls):
        cls.html = cls.v115 = v116_without(v117_without((ROOT / "index.html").read_text()))
        for stale, label in V115A_LABELS:
            cls.v115 = cls.v115.replace(label, stale, 1)

    def test_page_meets_every_v115a_condition(self):
        self.assertEqual(v115a_problems(self.html), [])

    def test_exact_reversal_restores_the_v115_bytes(self):
        self.assertEqual(hashlib.sha256(self.v115.encode("utf-8")).hexdigest(), V115_INDEX_SHA256)
        self.assertEqual(published_sha256(self.html), V115_INDEX_SHA256)
        self.assertEqual([(self.v115.count(stale), self.v115.count(label)) for stale, label in V115A_LABELS], [(1, 0), (1, 0)])
        self.assertEqual([(self.html.count(stale), self.html.count(label)) for stale, label in V115A_LABELS], [(0, 1), (0, 1)])
        forward = self.v115
        for stale, label in V115A_LABELS:
            forward = forward.replace(stale, label, 1)
        self.assertEqual(forward, self.html)
        before, after = self.v115.split("\n"), self.html.split("\n")
        self.assertEqual(len(before), len(after))
        self.assertEqual(sum(a != b for a, b in zip(before, after)), 2)

    def test_unchanged_v115_page_fails(self):
        found = v115a_problems(self.v115)
        for problem in ("stale label", "corrected label", "label names its own age", "note label, date or scope", "notes label or date"):
            self.assertIn(problem, found)

    def test_either_stale_label_alone_fails(self):
        for (stale, label), place in zip(V115A_LABELS, ("note label, date or scope", "notes label or date")):
            page = self.html.replace(label, stale, 1)
            self.assertNotEqual(page, self.html)
            self.assertEqual(published_sha256(page), "")
            self.assertTrue({"stale label", "label names its own age", place} <= set(v115a_problems(page)), stale)
            repeated = self.html.replace(label, label + label, 1)
            self.assertIn("corrected label", v115a_problems(repeated))

    def test_other_age_wording_fails(self):
        for old, new in (("Engineering note · unpublished", "Latest engineering note · unpublished"),
                         ("Engineering note · unpublished", "NEWEST engineering note · unpublished"),
                         ("Engineering note · unpublished", "Newest note · unpublished"),
                         ("Notes on the checks <span>", "Notes on the latest checks <span>"),
                         ("Notes on the checks <span>", "Most recent notes on the checks <span>")):
            self.assertEqual(self.html.count(old), 1, old)
            self.assertIn("label names its own age", v115a_problems(self.html.replace(old, new, 1)), new)

    def test_labels_keep_their_dates_and_every_qualification(self):
        line = '<p class="pole-scope">' + V113_SCOPE + "</p>"
        self.assertEqual(self.html.count(line), 1)
        parts = V113_SCOPE.split(" · ")
        self.assertEqual(len(parts), 5)
        for i in range(len(parts)):
            page = self.html.replace(line, '<p class="pole-scope">' + " · ".join(parts[:i] + parts[i + 1:]) + "</p>", 1)
            self.assertIn("note label, date or scope", v115a_problems(page), parts[i])
        for old, new in (("<span>· to 20 Dec 2026, 06:35 UTC</span></summary>", "</summary>"),
                         ("<span>· to 20 Dec 2026, 06:35 UTC</span></summary>", "<span>· to 22 Dec 2026, 03:46 UTC</span></summary>")):
            self.assertEqual(self.html.count(old), 1, old)
            self.assertIn("notes label or date", v115a_problems(self.html.replace(old, new, 1)), new)
        self.assertIn("note label, date or scope", v115a_problems(self.html.replace(V113_TIME, V115_TIME, 1)))


# v116: one dated note on shared quark integrals and their cost on one core to 22 Dec 2026, 16:10 UTC stands directly after the closed fold
# of the earlier answers and directly before the 03:46 UTC precision note. The v115a page is rebuilt exactly by removing it, and every older
# guard reads that rebuild. The one amended adjacency is the stricter chain of fold, new note and precision note.
V115A_INDEX_SHA256 = "2f0129eda30529957600fdaaeb1b4151b586b00bb104a2473572a95b9e0012fb"
V116_RE = re.compile(r'(          </details>\n)(          <section class="pole-check" id="engineering-integrals" '
                     r'aria-labelledby="engineering-integrals-title">\n.*?\n          </section>\n)(          <section class="pole-check" id="engineering-precision" )', re.S)
V116_TITLE = "Shared quark integrals and timing · to 22 Dec 2026, 16:10 UTC"
V116_STAMP = "22 Dec 2026, 16:10 UTC"
V116_TIME = '<time datetime="2026-12-22T16:10Z">' + V116_STAMP + "</time>"
V116_CSS = "#engineering-integrals, #engineering-integrals * { line-height: 22px; }"
V116_ATTRIBUTION = "Earlier engineering by Claude Opus 5.5 · this calculation, its review and the reference build by Claude Opus 5.6 · coordination by GPT 6.3 Astra · a model name does not establish correctness"
V116_LABELS = ["Shared integrals.", "One core.", "Outside comparison.", "What must still work."]
V116_STATEMENTS = (
    "This still falls short of a signed physical result.",
    "Three terms of the eleven-term current share one integral calculation, called F0.",
    "Moving that integration into the complex plane let their grouped result meet accuracy limits fixed in advance at ten invented inputs of moderate energy.",
    "At five of six inputs of higher energy some or all of its results were withheld.",
    "A separate reference build of OneLOop, a library of one-loop integrals, used the Symbolica Community algebra package.",
    "It agreed with the F0 calculation at four invented points for the scalar integrals it supplies.",
    "Its triangles and box stop at the finite term.",
    "The next order is still needed for this comparison, since it can feed the finite result when multiplied by a pole.",
    "This separate build says nothing about what the main code uses.",
    "The review asked for changes, including to the precision checks.",
    "One check let a zero pass with a large uncertainty, and a later check stopped it.",
    "The overall sign and an independent check that the poles cancel remain open.",
    "Error spreads are estimates, not bounds.",
    "No new physical output or graph credit follows.",
    "The diagnostic count and all earlier results, dates and limits are unchanged.",
)
# The two measured costs and the two sentences that limit them to one component.
V116_COSTS = (
    "The reviewed F0 calculation took 4.7 to 5.7 CPU seconds for one test input and peaked at 18 MiB of memory.",
    "The separate export of exact inputs took 3 to 6 CPU seconds and is excluded, as is compilation.",
)
V116_LIMITS = (
    "These are component costs only.",
    "They give no time for a full event and no basis to extrapolate to one.",
)
V116_CORE = V116_LABELS[1]


def v116_without(html):
    """Rebuild the v115a page exactly by removing the one note on shared quark integrals."""
    return V116_RE.sub(lambda m: m.group(1) + m.group(3), html, count=1)


def v116_items(section):
    """Label and sentences of each item."""
    return [(label, re.split(r"(?<=\.)\s+(?=[A-Z])", body)) for label, body in re.findall(r"<li><b>([^<]*)</b> (.*?)</li>", section)]


def v116_timing_holds(section):
    """The item on one core holds both costs, side by side and directly before their two limits, and nothing else. No sentence of another
    item holds a number or names an event or a speed, so neither cost can be read as the time of a full event."""
    items = v116_items(section)
    others = [s for label, said in items if label != V116_CORE for s in said]
    return ([said for label, said in items if label == V116_CORE] == [list(V116_COSTS + V116_LIMITS)]
            and not [s for s in others if re.search(r"\d", s.replace("F0", "")) or re.search(r"(?i)\bevents?\b|\bspeed|\bfast|\bquick|\brate\b|\bper second\b", s)])


def v116_problems(html):
    """Name every rule of the note that a page breaks, so a test can ask for the intended one."""
    if html.count('id="engineering-integrals"') == 0:
        return ["missing note"]
    found = V116_RE.findall(html)
    if len(found) != 1 or html.count('id="engineering-integrals"') != 1:
        return ["chain"]
    bad, section, old = [], found[0][1], v116_without(html)
    text = v106_plain(section)
    if hashlib.sha256(old.encode("utf-8")).hexdigest() != V115A_INDEX_SHA256 or v115a_problems(old):
        bad.append("v115a page not restored exactly")
    if v108_folds_around(html, 'id="engineering-integrals"') != 0 or re.search(r"<details|<summary|hidden|style=", section):
        bad.append("inside a fold")
    head = re.search(r'<h3 id="engineering-integrals-title">(.*?)</h3>', section, re.S)
    if not head or v106_plain(head.group(1)) != V116_TITLE or section.count(V116_TIME) != 1 or html.count(V116_STAMP) != 1 or \
            html.count("22 Dec 2026") != old.count("22 Dec 2026") + 1 or \
            re.search(r"\b(?:2[3-9]|3[01]) Dec 2026\b|22 Dec 2026, (?:1[7-9]|2\d):|22 Dec 2026, 16:(?:1[1-9]|[2-5]\d)", html):
        bad.append("date")
    if html.split('class="progress-dates"', 1)[1].split("</p>", 1)[0] != old.split('class="progress-dates"', 1)[1].split("</p>", 1)[0]:
        bad.append("date row changed")
    # The scope line is exactly the one of the previous note.
    if section.count('<p class="pole-scope">' + V115_SCOPE + "</p>") != 1:
        bad.append("scope")
    if section.count('<p class="pole-scope">' + V116_ATTRIBUTION + "</p>") != 1 or section.count('class="pole-scope"') != 2 or \
            html.count("Claude Opus 5.6") != old.count("Claude Opus 5.6") + 1:
        bad.append("attribution")
    if re.findall(r"<li><b>(.*?)</b> ", section) != V116_LABELS or section.count("<li>") != len(V116_LABELS) or \
            section.count('<ul class="pole-facts" id="engineering-integrals-facts">') != 1:
        bad.append("items")
    if [s for label, said in v116_items(section) if label != V116_CORE for s in said] != list(V116_STATEMENTS):
        bad.append("statement")
    if not v116_timing_holds(section):
        bad.append("timing")
    plain = text.replace("no graph credit", "", 1).replace("graph credit", "", 1)
    if ";" in text or re.search(r":\s", text) or re.search(V112_BANNED, plain) or re.search(V115A_AGE, text) or re.search(r"\bnot\b[^.]*\bbut\b", text):
        bad.append("wording")
    if re.search(V112_CODES, text) or re.search(r"\d\s*%|percent|×", text):
        bad.append("codes")
    if len(text) > 3000 or re.search(r"<a |<img|<svg|<figure|<button|<input|tabindex", section):
        bad.append("length or extras")
    return bad


class StaleV115AGuard(unittest.TestCase):
    """Fail on the v115a page, which has no dated note on shared quark integrals, and pass on the page with one compact qualified note
    directly between the closed fold and the 03:46 UTC precision note."""

    @classmethod
    def setUpClass(cls):
        cls.html = v117_without((ROOT / "index.html").read_text())
        found = V116_RE.search(cls.html)
        cls.section = found.group(2) if found else ""

    def changed(self, old, new):
        """The page with one exact change inside the note."""
        self.assertEqual(self.section.count(old), 1, old)
        return self.html.replace(self.section, self.section.replace(old, new, 1), 1)

    def test_page_meets_every_v116_condition(self):
        self.assertEqual(v116_problems(self.html), [])

    def test_exact_reversal_restores_the_v115a_and_older_bytes(self):
        old = v116_without(self.html)
        self.assertEqual(hashlib.sha256(old.encode("utf-8")).hexdigest(), V115A_INDEX_SHA256)
        self.assertEqual(self.html.replace(self.section, "", 1), old)
        self.assertEqual(len(self.html) - len(old), len(self.section))
        self.assertEqual(v116_without(old), old)
        self.assertEqual(published_sha256(old), V115_INDEX_SHA256)
        self.assertEqual(published_sha256(v115_without(old)), V114_INDEX_SHA256)
        self.assertEqual((v115a_problems(old), v115_problems(old), v114_problems(v115_without(old))), ([], [], []))

    def test_page_without_the_note_fails(self):
        self.assertEqual(v116_problems(v116_without(self.html)), ["missing note"])

    def test_chain_closed_fold_note_and_precision_note(self):
        base, stray = v116_without(self.html), '          <p class="progress-lead">Stray.</p>\n'
        fold, ifc = '          <details class="progress-earlier-fold" id="earlier-fold">', '          <section class="pole-check" id="engineering-interfaces" '
        pages = (self.html.replace(self.section, stray + self.section, 1), self.html.replace(self.section, self.section + stray, 1),
                 self.html.replace(self.section, self.section + self.section, 1), base.replace(fold, self.section + fold, 1),
                 base.replace(ifc, self.section + ifc, 1), base.replace("          </div>\n          </details>\n", "          </div>\n" + self.section + "          </details>\n", 1))
        for page in pages:
            self.assertNotIn(page, (self.html, base))
            self.assertEqual(v116_problems(page), ["chain"])
        # The rebuilt older pages keep their own chain, so the fold stands directly before the precision note on them alone.
        direct = '          </details>\n          <section class="pole-check" id="engineering-precision" '
        self.assertEqual((base.count(direct), self.html.count(direct)), (1, 0))

    def test_stale_scope_fails(self):
        parts = V115_SCOPE.split(" · ")
        for line in ([" · ".join(parts[:i] + parts[i + 1:]) for i in range(len(parts))]
                     + ["Unpublished tests on invented inputs · independent checks still needed · no graph credit · no values shown"]):
            self.assertEqual(v116_problems(self.changed(V115_SCOPE, line)), ["scope"], line)

    def test_timing_told_as_a_full_event_fails(self):
        for old, new in (("for one test input and", "for one full event and"),
                         ("These are component costs only.", "This is the speed of a full event."),
                         ("They give no time for a full event and no basis to extrapolate to one.", "They give the time for a full event."),
                         (" and is excluded, as is compilation.", " and is included."),
                         ("4.7 to 5.7 CPU seconds", "8 to 12 CPU seconds"),
                         (" ".join(V116_LIMITS), V116_LIMITS[0])):
            self.assertEqual(v116_problems(self.changed(old, new)), ["timing"], new)
        moved = self.changed(" " + " ".join(V116_LIMITS), "").replace("<b>Outside comparison.</b> ", "<b>Outside comparison.</b> " + " ".join(V116_LIMITS) + " ", 1)
        self.assertIn("timing", v116_problems(moved))

    def test_each_statement_is_required(self):
        for sentence in V116_STATEMENTS:
            self.assertEqual(self.section.count(sentence), 1, sentence)
            self.assertIn("statement", v116_problems(self.changed(sentence, "")), sentence)
        for old, new in (("some or all of its results were withheld.", "all of its results were kept."),
                         ("This still falls short of a signed physical result.", "This gives a signed physical result."),
                         ("Its triangles and box stop at the finite term.", "Its triangles and box reach every order."),
                         ("remain open.", "are settled."), ("at four invented points", "at ten invented points"),
                         ("at ten invented inputs of moderate energy", "at every energy")):
            self.assertEqual(v116_problems(self.changed(old, new)), ["statement"], new)

    def test_dates_labels_and_attribution(self):
        self.assertIn("date", v116_problems(self.changed(V116_STAMP + "</time>", "22 Dec 2026, 17:10 UTC</time>")))
        self.assertIn("date", v116_problems(self.changed('datetime="2026-12-22T16:10Z"', 'datetime="2026-12-22T16:40Z"')))
        self.assertEqual(v116_problems(self.changed("this calculation, its review and the reference build by Claude Opus 5.6 · ", "")), ["attribution"])
        self.assertEqual(v116_problems(self.changed(" · a model name does not establish correctness", "")), ["attribution"])
        dated = self.html.replace('<p class="progress-dates">', '<p class="progress-dates"><span>Integrals · ' + V116_STAMP + "</span>", 1)
        self.assertTrue({"v115a page not restored exactly", "date"} <= set(v116_problems(dated)))
        # Either corrected label of v115a turned back, or its date changed, breaks the exact rebuild and is named by the v115a rule.
        for stale, label in V115A_LABELS:
            page = self.html.replace(label, stale, 1)
            self.assertEqual(v116_problems(page), ["v115a page not restored exactly"])
            self.assertIn("stale label", v115a_problems(v116_without(page)))
        page = self.html.replace("<span>· to 20 Dec 2026, 06:35 UTC</span></summary>", "<span>· to 21 Dec 2026, 06:35 UTC</span></summary>", 1)
        self.assertEqual(v116_problems(page), ["v115a page not restored exactly"])
        self.assertIn("notes label or date", v115a_problems(v116_without(page)))

    def test_wording_and_extras_fail(self):
        for old, new, rule in (("No new physical output or graph credit follows.", "No new physical output or graph credit follows; none is planned.", "wording"),
                               ("The review asked for changes,", "The latest review asked for changes,", "wording"),
                               ("The review asked for changes,", "Task cq60 asked for changes,", "codes"),
                               ("called F0.", 'called <a href="#sources">F0</a>.', "length or extras"),
                               ('<ul class="pole-facts" id="engineering-integrals-facts">', '<ul class="pole-facts" hidden id="engineering-integrals-facts">', "inside a fold")):
            self.assertIn(rule, v116_problems(self.changed(old, new)), new)

    def test_whole_pixel_lines_keep_later_anchor_offsets(self):
        css = (ROOT / "dashboard.css").read_text()
        self.assertEqual((css.count(V116_CSS), css.count("#engineering-integrals"), css.count(V115_CSS + "\n" + V116_CSS + "\n")), (1, 2, 1))
        self.assertNotRegex(V116_CSS, r"#[0-9a-fA-F]{3,8}\b|rgb\(|font-size|position|display")
        self.assertEqual(css.replace(V116_CSS + "\n", "", 1).count("#engineering-integrals"), 0)
