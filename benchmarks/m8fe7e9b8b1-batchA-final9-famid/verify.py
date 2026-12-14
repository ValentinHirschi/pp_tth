#!/usr/bin/env python3
"""Offline verifier for benchmarks/m8fe7e9b8b1-batchA-final9-famid (Python 3 standard library only).

usage:
  python3 -B verify.py                 verify the package (exit 0 on success, 1 on any failure)
  python3 -B verify.py --inject MODE   apply one negative control in memory; the run must FAIL (exit 1)
  python3 -B verify.py --inject all    run every negative control; exit 0 only if every one is detected
  python3 -B verify.py --list-injects  list the negative-control modes
  python3 -B verify.py --write-summary write verification_summary.json (release steward only)

Nothing is written except by --write-summary. The package directory may be read-only.
"""
import hashlib
import json
import os
import re
import sys
from decimal import Decimal as D, localcontext, getcontext
from pathlib import Path

HERE = Path(os.path.dirname(os.path.abspath(__file__)))
PACKAGE = "benchmarks/m8fe7e9b8b1-batchA-final9-famid"
PREFIX = "m8fe7e9b8b1-batchA-final9-famid"
SCHEMAS = {
    "results.json": PREFIX + "/results/v1",
    "identity.json": PREFIX + "/identity/v1",
    "catalogue_entries.json": PREFIX + "/catalogue-entries/v1",
    "manifest.json": PREFIX + "/manifest/v1",
    "verification_summary.json": PREFIX + "/verification-summary/v1",
}
FILES = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "manifest.json",
         "verify.py", "verification_summary.json"]
PINNED_BY_MANIFEST_JSON = ["README.md", "results.json", "identity.json", "catalogue_entries.json", "verify.py"]
CHARTS = ["raw|mu=mt", "exp|mu=mt", "raw|mu2=1", "exp|mu2=1"]
# public chart name -> chart label in the producer results file (for the producer-side value digests)
PRODUCER_CHART = {"raw|mu=mt": "raw|mu=mt", "exp|mu=mt": "hv|mu=mt", "raw|mu2=1": "raw|mu=1", "exp|mu2=1": "hv|mu=1"}
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
CELLS = {"gg-two_loop_born-0": 6, "qqbar-two_loop_born-0": 3}
N_GRAPHS = 9
FAMILY = "M8fe7e9b8b1"
PRODUCER = "Claude Opus 5.5"
REVIEWER = "GPT 6.3 Astra"
VERDICT = "PASS-WITH-FINDINGS"
STANDING_LABELS = [
    "Gauge-dependent single graph in Feynman gauge. No amplitude or cell completion claim.",
    "Archived 500 GeV point only. Bare, unaveraged signed complex Born interference in inverse square GeV with unit couplings and the factor two included.",
    "Dimensional scheme fixed to ’t Hooft–Veltman. Raw and exponential measures at top mass and one GeV.",
    "Empirical numerical allowances include ten times the alias estimate and exclude upstream binary64 kinematic rounding. Numerical zeros are consistent with zero within allowance.",
    "Exporter cross-checks share the numerator implementation. No second independent numerator code.",
    "Printed digits beyond the stated allowance are informational. Science orders are minus four through zero.",
]
_SUPP = "Order one is supplementary."
_RE3 = ("The real component at epsilon order -3 differs by more than half a printed unit in all four charts at 180 digits. "
        "Each discrepancy is below 5.19e-40 of its allowance.")
_RE4 = ("The real component at epsilon order -4 differs by more than half a printed unit in all four charts at 180 digits. "
        "Each discrepancy is below 5.19e-40 of its allowance.")
_DOT = ("The full reduction uses one extra dot seed. Double poles on masters 1, 3, 4 and 28 require master order three for "
        "supplementary order one. That order is unavailable and must remain null. All science and pole checks are complete.")
ADDITIONAL_LABELS = {
    "D0784": [_SUPP], "D0806": [_SUPP], "D291": [_SUPP], "D304": [_SUPP], "D1281": [_SUPP],
    "D1255": [_RE3, _SUPP], "D344": [_RE3, _SUPP], "D2915": [_RE4, _DOT], "D2918": [_RE4, _DOT],
}
STABLE_IDS = {
    "D0784": ("602cac75f1603c7e3462496a5a0384cb", "gg-two_loop_born-0"),
    "D0806": ("9b07fe8b7d14bf6a0a675bb86e13504b", "gg-two_loop_born-0"),
    "D291": ("b027c4082dc5d441acf007f3e38433a4", "qqbar-two_loop_born-0"),
    "D304": ("73002dc6d69710b103c1c15b13597d60", "qqbar-two_loop_born-0"),
    "D1281": ("f8a3e59416fb47dcc0170c298e22b31b", "gg-two_loop_born-0"),
    "D1255": ("43b4574d9b9537f8aedc5ae469a01f77", "gg-two_loop_born-0"),
    "D344": ("372776e6b6c34852b244134b376cfda5", "qqbar-two_loop_born-0"),
    "D2915": ("04491bdcfb1acca871455ed0fa73220d", "gg-two_loop_born-0"),
    "D2918": ("f7495afe6737a1103a17a142b39b0cc5", "gg-two_loop_born-0"),
}
EPS1_NULL = ["D2915", "D2918"]
C2 = {"D0784": 5.843615389002922e-15, "D0806": 6.849794814619016e-15, "D291": 8.500404549416284e-16,
      "D304": 5.022187169530094e-16, "D1281": 2.5306971190986744e-15, "D1255": 1.6423855388692555e-15,
      "D344": 6.000723676003251e-16, "D2915": 1.6148519128486117e-15, "D2918": 4.622962756333593e-15}
C2_REVIEW_PEAK = 6.849794814619016e-15
REVIEW_REPLAY = ["D0806", "D291", "D2918", "D344"]
ROUNDING = {"D1255": (-3, 4), "D344": (-3, 4), "D2915": (-4, 4), "D2918": (-4, 4)}   # 16 real components, 4 graphs
ROUNDING_BOUND = D("5.19e-40")
CALIBRATORS = ["D2783", "D387", "D390", "D5541"]
DOUBLE_POLE_MASTERS = [1, 3, 4, 28]
FINDING_KEYS = ["a_supplementary_eps1_null_on_D2915_D2918", "b_print_digits_vs_180_digit_recomputation",
                "c_single_implementation_numerator_checks", "d_scope_final_nine_only_not_the_earlier_22",
                "e_calibration_masters_transport_and_controls"]
COUNTS = {"before": {"total_complete": 2387, "total_graphs": 4482,
                     "gg-two_loop_born-0": [1502, 3313], "qqbar-two_loop_born-0": [355, 639]},
          "after": {"total_complete": 2396, "total_graphs": 4482,
                    "gg-two_loop_born-0": [1508, 3313], "qqbar-two_loop_born-0": [358, 639]}}
N_EARLIER = 22
MT_NUM, MT_DEN = 3048725841497293, 17592186044416           # binary64(173.3) GeV, exact
GAMMA_E_50 = "0.57721566490153286060651209008240243104215933593992"
PREC = 120
HEX32 = re.compile(r"^[0-9a-f]{32}$")
SIG46 = re.compile(r"^-?[1-9]\.[0-9]{45}e[+-]?[0-9]+$")
ZERO46 = re.compile(r"^-?0\.0{45}e[+-]?[0-9]+$")


class Fail(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def graph_block(g):
    """The verbatim producer numbers of one graph under the public chart names."""
    return {"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"],
            "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}


def producer_block(g):
    """The same numbers re-assembled in the layout and chart labels of the producer results file."""
    vals = {}
    for ch in CHARTS:
        row = dict(g["vanishing_orders_m8_to_m5"][ch])
        row.update(g["values"][ch])
        vals[PRODUCER_CHART[ch]] = row
    e1 = g["eps1_beyond_science_orders"]
    return {"values": vals, "eps1_beyond_orders": None if e1 is None else {PRODUCER_CHART[c]: e1[c] for c in CHARTS}}


# ---------------------------------------------------------------- constants
def gamma_euler(prec):
    """Brent-McMillan (algorithm B1): gamma = A/B with A_0 = -ln n, error O(exp(-4n))."""
    with localcontext() as c:
        c.prec = prec + 20
        n = int(prec * 2.3026 / 4) + 10
        ln_n = D(n).ln()
        a = -ln_n
        b = D(1)
        A, B = a, b
        k = 1
        while True:
            b = b * n * n / (k * k)
            a = (a * n * n / k + b) / k
            A += a
            B += b
            if b < D(10) ** (-(prec + 15)) * B and k > n:
                break
            k += 1
        return +(A / B)


def chart_constants():
    with localcontext() as c:
        c.prec = PREC
        gE = gamma_euler(PREC)
        mt = D(MT_NUM) / D(MT_DEN)
        L = -2 * mt.ln()                             # ln(1/m_t^2)
        return {"raw|mu=mt": -2 * gE, "exp|mu=mt": D(0), "raw|mu2=1": 2 * L - 2 * gE, "exp|mu2=1": 2 * L}, gE, L, mt


# ---------------------------------------------------------------- checks
class Ctx:
    def __init__(self, files, write_mode=False, control=False):
        self.files = files
        self.write_mode = write_mode
        self.control = control
        self.j = {}
        self.results = {}

    def json(self, name):
        if name not in self.j:
            if name not in self.files:
                raise Fail("missing file %s" % name)
            try:
                self.j[name] = json.loads(self.files[name].decode("utf-8"))
            except Exception as e:
                raise Fail("%s does not parse: %s" % (name, e))
        return self.j[name]


def all_entries(g):
    """Every printed complex entry: 4 charts x eps^-8..eps^0, plus eps^1 where it is not null."""
    for ch in CHARTS:
        for o in VANISHING:
            yield ch, o, g["vanishing_orders_m8_to_m5"][ch][str(o)]
        for o in SCIENCE:
            yield ch, o, g["values"][ch][str(o)]
        if g["eps1_beyond_science_orders"] is not None:
            yield ch, 1, g["eps1_beyond_science_orders"][ch]


def c_manifest(ctx):
    fails, compared = [], 0
    files = ctx.files
    if "MANIFEST.sha256" in files:
        listed = {}
        for line in files["MANIFEST.sha256"].decode("utf-8").splitlines():
            m = re.match(r"^([0-9a-f]{64})  (\S+)$", line)
            if not m:
                fails.append("bad MANIFEST line %r" % line)
                continue
            listed[m.group(2)] = m.group(1)
        expect = sorted(set(FILES))
        if sorted(listed) != expect:
            fails.append("MANIFEST lists %s, expected %s" % (sorted(listed), expect))
        for p, h in listed.items():
            compared += 1
            if p not in files:
                fails.append("MANIFEST names missing file %s" % p)
            elif sha(files[p]) != h:
                fails.append("sha256 mismatch for %s" % p)
    elif not ctx.write_mode:
        fails.append("MANIFEST.sha256 missing")
    man = ctx.json("manifest.json")
    for p in PINNED_BY_MANIFEST_JSON:
        compared += 1
        h = man.get("files_sha256", {}).get(p)
        if p not in files or h != sha(files[p]):
            fails.append("manifest.json files_sha256 mismatch for %s" % p)
    return fails, compared, {"manifest_lines": len(FILES), "manifest_json_file_pins": len(PINNED_BY_MANIFEST_JSON),
                             "input_pins": len(man.get("inputs_sha256", {}))}


def c_schema(ctx):
    fails, compared = [], 0
    for name, sch in SCHEMAS.items():
        if ctx.write_mode and name == "verification_summary.json":
            continue
        compared += 1
        if ctx.json(name).get("schema") != sch:
            fails.append("%s schema is %r, expected %r" % (name, ctx.json(name).get("schema"), sch))
    r = ctx.json("results.json")
    need = ["schema", "package", "producer_model", "independent_reviewer_model", "verdict", "dispositions", "family",
            "point", "m_t_GeV_exact", "quantity", "normalisation", "conventions", "uncertainty", "standing_labels",
            "additional_labels_by_graph", "findings", "earlier_graphs_not_released", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_family", "integral_chart", "lines", "disposition", "labels",
             "additional_labels", "values", "eps1_beyond_science_orders", "eps1_note", "vanishing_orders_m8_to_m5",
             "exporter_numerator_checks", "dashboard_move"]
    for g in r.get("graphs", []):
        name = g.get("display_name")
        for k in gneed:
            compared += 1
            if k not in g:
                fails.append("graph %s lacks %s" % (name, k))
        compared += 2
        if sorted(g.get("values", {})) != sorted(CHARTS):
            fails.append("graph %s charts %s" % (name, sorted(g.get("values", {}))))
        if sorted(g.get("vanishing_orders_m8_to_m5", {})) != sorted(CHARTS):
            fails.append("graph %s vanishing charts %s" % (name, sorted(g.get("vanishing_orders_m8_to_m5", {}))))
        for ch in CHARTS:
            compared += 2
            if sorted(g.get("values", {}).get(ch, {}), key=int) != [str(o) for o in SCIENCE]:
                fails.append("graph %s chart %s science orders are not eps^-4..eps^0" % (name, ch))
            if sorted(g.get("vanishing_orders_m8_to_m5", {}).get(ch, {}), key=int) != [str(o) for o in VANISHING]:
                fails.append("graph %s chart %s vanishing orders are not eps^-8..eps^-5" % (name, ch))
        e1 = g.get("eps1_beyond_science_orders")
        compared += 2
        if name in EPS1_NULL:
            if e1 is not None:
                fails.append("graph %s eps^1 must be null (needs master eps^3)" % name)
            if not (isinstance(g.get("eps1_note"), str) and "eps^3" in g["eps1_note"]):
                fails.append("graph %s lacks the eps^1 null note" % name)
        else:
            if not (isinstance(e1, dict) and sorted(e1) == sorted(CHARTS)):
                fails.append("graph %s eps^1 is not present in all 4 charts" % name)
            if g.get("eps1_note") is not None:
                fails.append("graph %s carries an eps^1 null note but eps^1 is computed" % name)
    return fails, compared, {"json_files": len(SCHEMAS) - (1 if ctx.write_mode else 0), "charts": CHARTS,
                             "science_orders": "eps^-4..eps^0", "kept_orders": "eps^-8..eps^1",
                             "eps1_null_graphs": EPS1_NULL}


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 1
    if len(gs) != N_GRAPHS:
        fails.append("graph count %d != %d" % (len(gs), N_GRAPHS))
    by_cell = {}
    for g in gs:
        sid, cell = g["key"]["stable_id"], g["key"]["cell"]
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 3
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
        if STABLE_IDS.get(g["display_name"]) != (sid, cell):
            fails.append("graph %s key (%s, %s) is not the reviewed key" % (g["display_name"], sid, cell))
        if g.get("integral_family") != FAMILY or g.get("integral_chart") != "FamId":
            fails.append("graph %s family/chart %r/%r" % (g["display_name"], g.get("integral_family"), g.get("integral_chart")))
    compared += 1
    if by_cell != CELLS:
        fails.append("per-cell counts %s != %s" % (by_cell, CELLS))
    compared += 2
    if len(set(keys)) != len(keys):
        fails.append("duplicate (stable_id, cell) keys: %d" % (len(keys) - len(set(keys))))
    names = [(g["display_name"], g["key"]["cell"]) for g in gs]
    if len(set(names)) != len(names):
        fails.append("duplicate (display_name, cell)")
    ikeys = [(x["stable_id"], x["cell"]) for x in idn.get("graphs", [])]
    mkeys = [(x["stable_id"], x["cell"]) for x in cat.get("dashboard_moves", {}).get("graphs", [])]
    compared += 2
    if sorted(ikeys) != sorted(keys):
        fails.append("identity.json keys differ from results.json")
    if sorted(mkeys) != sorted(keys):
        fails.append("catalogue_entries.json dashboard moves differ from results.json")
    for x in idn.get("graphs", []):
        compared += 1
        if x.get("status_at_base_revision") != "not_started":
            fails.append("%s status at base revision is %r" % (x.get("display_name"), x.get("status_at_base_revision")))
    for x in cat.get("dashboard_moves", {}).get("graphs", []):
        compared += 1
        if x.get("from") != "not_started" or x.get("to") != "complete (release with label)":
            fails.append("bad dashboard move for %s" % x.get("display_name"))
    compared += 1
    if idn.get("dashboard_counts") != COUNTS:
        fails.append("identity.json dashboard_counts %s != %s" % (idn.get("dashboard_counts"), COUNTS))
    b, a = COUNTS["before"], COUNTS["after"]
    compared += 3
    if b["total_complete"] + len(set(keys)) != a["total_complete"]:
        fails.append("total recount %d + %d != %d" % (b["total_complete"], len(set(keys)), a["total_complete"]))
    for cell, n in by_cell.items():
        if cell in b and b[cell][0] + n != a[cell][0]:
            fails.append("cell recount %s" % cell)
    for p in idn.get("pending_moves_of_previous_packages", []):
        compared += 1
        if p.get("overlap_with_this_package") != 0:
            fails.append("overlap with pending package %s" % p.get("package"))
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    earlier = r.get("earlier_graphs_not_released", [])
    ek = {(x["stable_id"], x["cell"]) for x in earlier}
    compared += 3
    if len(earlier) != N_EARLIER or len(ek) != N_EARLIER:
        fails.append("earlier graphs listed %d (distinct %d), expected %d" % (len(earlier), len(ek), N_EARLIER))
    if ek & set(keys):
        fails.append("an earlier (not reviewed here) graph is also released")
    if any(x.get("status") != "not_started" for x in earlier):
        fails.append("an earlier graph is not open at the base revision")
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "2387 -> 2396 / 4482 (53.5%)",
                             "gg-two_loop_born-0": "1502 -> 1508 / 3313",
                             "qqbar-two_loop_born-0": "355 -> 358 / 639",
                             "earlier_graphs_not_released": len(earlier)}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    compared += 2
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 6 pinned labels")
    if r.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
        fails.append("results.json additional_labels_by_graph differ from the review")
    for g in r["graphs"]:
        compared += 2
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 6 standing labels" % g.get("display_name"))
        if g.get("additional_labels") != ADDITIONAL_LABELS.get(g.get("display_name")):
            fails.append("graph %s additional labels differ from the review" % g.get("display_name"))
    docs = [("results.json", r), ("README.md", None)]
    if not ctx.write_mode:
        docs.append(("verification_summary.json", ctx.json("verification_summary.json")))
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if doc is not None and name == "verification_summary.json":
            compared += 2
            if doc.get("standing_labels") != STANDING_LABELS:
                fails.append("verification_summary.json standing_labels differ")
            if doc.get("additional_labels_by_graph") != ADDITIONAL_LABELS:
                fails.append("verification_summary.json additional labels differ")
        for lab in STANDING_LABELS:
            compared += 1
            if lab not in text:
                fails.append("%s lacks standing label %r" % (name, lab[:40]))
        for who in (PRODUCER, REVIEWER, VERDICT):
            compared += 1
            if who not in text:
                fails.append("%s lacks %r" % (name, who))
        if doc is not None:
            compared += 1
            if sorted(doc.get("findings", {})) != sorted(FINDING_KEYS):
                fails.append("%s findings keys %s" % (name, sorted(doc.get("findings", {}))))
    # README: one section per graph carrying its additional labels verbatim
    for gname, labs in ADDITIONAL_LABELS.items():
        m = re.search(r"^#### %s\b(.*?)(?=^#### |^## |\Z)" % re.escape(gname), readme, re.S | re.M)
        compared += 1 + len(labs)
        if not m:
            fails.append("README.md lacks the label section of %s" % gname)
            continue
        for lab in labs:
            if lab not in m.group(1):
                fails.append("README.md section %s lacks additional label %r" % (gname, lab[:50]))
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 3
    if r.get("producer_model") != PRODUCER or r.get("independent_reviewer_model") != REVIEWER or r.get("verdict") != VERDICT:
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS),
                             "additional_labels": sum(len(v) for v in ADDITIONAL_LABELS.values()),
                             "producer": PRODUCER, "independent_reviewer": REVIEWER, "verdict": VERDICT,
                             "findings": len(FINDING_KEYS)}


def c_findings(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    names = {g["display_name"]: g for g in r["graphs"]}
    a = f.get(FINDING_KEYS[0], {})
    compared += 3
    if sorted(a.get("graphs", [])) != sorted(EPS1_NULL) or a.get("double_pole_masters") != DOUBLE_POLE_MASTERS:
        fails.append("finding (a) graphs/masters %r %r" % (a.get("graphs"), a.get("double_pole_masters")))
    if a.get("required_master_order_for_eps1") != 3 or a.get("master_bank_max_order") != 2:
        fails.append("finding (a) master orders changed")
    if a.get("science_orders_complete") is not True:
        fails.append("finding (a) science orders not stated complete")
    b = f.get(FINDING_KEYS[1], {})
    rows = b.get("rows", [])
    per, worst = {}, D(0)
    for row in rows:
        per.setdefault(row[0], []).append(row)
        compared += 4
        if row[3] != "re":
            fails.append("finding (b) row %s is not a real component" % row[:3])
        if row[1] not in CHARTS:
            fails.append("finding (b) row %s chart" % row[:3])
        fr = D(repr(row[5]))
        worst = max(worst, fr)
        if not (D(0) < fr < ROUNDING_BOUND):
            fails.append("finding (b) row %s is not below 5.19e-40 of its allowance" % row[:3])
        if row[0] in names and not (ROUNDING.get(row[0], (None,))[0] == row[2]):
            fails.append("finding (b) row %s order differs from the review label" % row[:3])
    compared += 4
    got = {k: (v[0][2], len(v)) for k, v in per.items()}
    if got != ROUNDING or b.get("components") != 16 or b.get("graphs") != 4:
        fails.append("finding (b) rows %s (components %r, graphs %r) differ from the review (16 on 4 graphs)" % (
            got, b.get("components"), b.get("graphs")))
    for gname, v in per.items():
        if sorted(x[1] for x in v) != sorted(CHARTS):
            fails.append("finding (b) %s rows do not cover all four charts" % gname)
    if b.get("decimal_digits") != 180 or b.get("audit_rows") != {"science": 180, "vanishing": 144, "supplementary": 28, "total": 352}:
        fails.append("finding (b) audit precision or row counts changed")
    if b.get("print_replay_mismatches") != 0:
        fails.append("finding (b) print replay mismatches")
    for g in r["graphs"]:
        compared += 1
        n = g.get("independent_review", {}).get("re_components_beyond_half_ulp_at_180_digits")
        if n != ROUNDING.get(g["display_name"], (0, 0))[1]:
            fails.append("graph %s carries %r rounding components" % (g["display_name"], n))
    c = f.get(FINDING_KEYS[2], {})
    compared += 4
    if c.get("C2_max_scaled_error_by_graph") != C2:
        fails.append("finding (c) C2 values differ from the producer's exact values")
    if c.get("review_replay_graphs") != REVIEW_REPLAY or c.get("review_replay_C2_peak") != C2_REVIEW_PEAK:
        fails.append("finding (c) review replay sample or C2 peak changed")
    if c.get("C1_mismatches") != 0 or c.get("modular_mismatches") != 0 or c.get("modular_terms_per_sample") != 7878:
        fails.append("finding (c) modular/C1 counts changed")
    if c.get("second_independent_numerator_code") is not False:
        fails.append("finding (c) must state that no second numerator code exists")
    for g in r["graphs"]:
        compared += 2
        ex = g.get("exporter_numerator_checks", {})
        if ex.get("C2_max_scaled_error") != C2.get(g["display_name"]) or ex.get("C1_mismatches") != 0:
            fails.append("graph %s exporter checks differ" % g["display_name"])
        if not (ex.get("C2_max_scaled_error", 1) < 1e-13):
            fails.append("graph %s C2 above 1e-13" % g["display_name"])
    d = f.get(FINDING_KEYS[3], {})
    compared += 2
    if d.get("covers_graphs") != N_GRAPHS or d.get("earlier_graphs_without_release_decision") != N_EARLIER:
        fails.append("finding (d) scope numbers changed")
    if "no release decision on the preceding 22 graphs" not in d.get("rule_verbatim", ""):
        fails.append("finding (d) lacks the review's scope rule")
    e = f.get(FINDING_KEYS[4], {})
    cal = e.get("calibrators", {})
    compared += 4
    if sorted(cal) != CALIBRATORS or any(v.get("status") != "PASS" for v in cal.values()):
        fails.append("finding (e) calibrators %r" % sorted(cal))
    if not all(D(repr(cal[k]["scale_digits"])) > 45 for k in ("D387", "D390") if k in cal):
        fails.append("finding (e) D387/D390 below 45 digits")
    if e.get("transport_checks") != 1056 or e.get("transport_violations") != 0:
        fails.append("finding (e) transport counts changed")
    nc = e.get("negative_controls", {})
    if nc.get("count") != 4 or nc.get("all_loud") is not True:
        fails.append("finding (e) negative controls not 4/4 loud")
    return fails, compared, {"eps1_null_graphs": EPS1_NULL, "rounding_components": len(rows), "rounding_graphs": len(per),
                             "max_rounding_fraction_of_allowance": format(worst, ".5e"),
                             "C2_peak": format(max(C2.values()), ".6e"), "calibrators": CALIBRATORS}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json")
    pub, prod = man.get("graph_values_sha256", {}), man.get("producer_block_sha256", {})
    seen = set()
    for g in ctx.json("results.json")["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        compared += 2
        if pub.get(k) != sha(canon(graph_block(g))):
            fails.append("values digest mismatch for %s" % g["display_name"])
        if prod.get(k) != sha(canon(producer_block(g))):
            fails.append("producer-layout digest mismatch for %s" % g["display_name"])
    compared += 1
    if set(pub) != seen or set(prod) != seen:
        fails.append("manifest.json digests name other keys than results.json")
    return fails, compared, {"graph_digests": len(pub), "producer_layout_digests": len(prod),
                             "rule": "graph_values_sha256: sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5}; producer_block_sha256: the same numbers re-assembled as {values (eps^-8..eps^0), eps1_beyond_orders} under the producer's chart labels, equal to the producer results file graph by graph"}


def c_format(ctx):
    fails, compared, zeros, n = [], 0, 0, 0
    for g in ctx.json("results.json")["graphs"]:
        for ch, o, e in all_entries(g):
            n += 1
            for key in ("re", "im"):
                compared += 1
                s = e.get(key)
                if isinstance(s, str) and ZERO46.match(s):
                    zeros += 1
                    continue
                if not isinstance(s, str) or not SIG46.match(s):
                    fails.append("%s %s eps^%d %s is not a 46-digit decimal: %r" % (g["display_name"], ch, o, key, s))
            for key in ("u_abs_35d", "u_abs", "u_rel", "numerical_zero", "parts"):
                compared += 1
                if key not in e:
                    fails.append("%s %s eps^%d lacks %s" % (g["display_name"], ch, o, key))
    return fails, compared, {"entries": n, "exact_zero_components": zeros,
                             "rule": "re, im with 46 significant digits (exact zeros print as 0.000...e-N); u_abs_35d, u_abs, u_rel, numerical_zero, parts present"}


def c_unc(ctx):
    fails, compared, n = [], 0, 0
    worst_rel = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in all_entries(g):
                n += 1
                tag = "%s %s eps^%d" % (g["display_name"], ch, o)
                u35, up = D(e["u_abs_35d"]), e["u_abs"]
                compared += 3
                if not (D(up) >= D.from_float(float(up)) >= u35 > 0):
                    fails.append("%s printed u_abs %s not an outward rounding of %s" % (tag, up, e["u_abs_35d"]))
                parts = sum((D(p) for p in e["parts"].values()), D(0))
                if parts > u35 * D("1.0005"):
                    fails.append("%s parts sum %s exceeds u_abs_35d %s beyond print rounding" % (tag, parts, u35))
                z = (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt()
                if e["numerical_zero"]:
                    if e["u_rel"] is not None:
                        fails.append("%s numerical zero carries u_rel" % tag)
                else:
                    q = u35 / z
                    rel = abs(D(e["u_rel"]) - q) / q
                    worst_rel = max(worst_rel, rel)
                    if rel > D("5e-4"):
                        fails.append("%s u_rel %s inconsistent with u_abs_35d/|z| = %.3e" % (tag, e["u_rel"], q))
    return fails, compared, {"entries": n, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding",
                             "worst_u_rel_print_deviation": format(worst_rel, ".3e")}


def c_zero(ctx):
    fails, compared, zeros = [], 0, 0
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in all_entries(g):
                z2 = D(e["re"]) ** 2 + D(e["im"]) ** 2
                u = D(e["u_abs_35d"])
                compared += 1
                if e["numerical_zero"] != (z2 <= u * u):
                    fails.append("%s %s eps^%d numerical_zero=%s but |z|^2 %s u^2" % (
                        g["display_name"], ch, o, e["numerical_zero"], "<=" if z2 <= u * u else ">"))
                if e["numerical_zero"]:
                    zeros += 1
                    compared += 1
                    if not (D(e["u_abs"]) ** 2 >= z2):
                        fails.append("%s %s eps^%d printed u_abs below |z| on a numerical zero" % (g["display_name"], ch, o))
    return fails, compared, {"numerical_zeros": zeros, "rule": "numerical_zero <=> re^2 + im^2 <= u_abs_35d^2 (exact Decimal); on zeros u_abs^2 >= re^2 + im^2"}


def c_vanish(ctx):
    fails, compared = [], 0
    worst = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch in CHARTS:
                for o in VANISHING:
                    e = g["vanishing_orders_m8_to_m5"][ch][str(o)]
                    compared += 1
                    z = (D(e["re"]) ** 2 + D(e["im"]) ** 2).sqrt()
                    u = D(e["u_abs_35d"])
                    if not (u > 0 and z <= u and e["numerical_zero"] is True):
                        fails.append("%s %s eps^%d |value| %.3e exceeds u_abs_35d %s" % (g["display_name"], ch, o, z, e["u_abs_35d"]))
                    worst = max(worst, z)
    return fails, compared, {"entries": N_GRAPHS * 4 * 4, "max_abs": format(worst, ".3e"),
                             "rule": "|value| <= u_abs_35d and numerical_zero for eps^-8..eps^-5 in all 4 charts"}


def c_const(ctx):
    fails = []
    F, gE, L, mt = chart_constants()
    with localcontext() as c:
        c.prec = PREC
        if abs(gE - D(GAMMA_E_50)) > D("1e-49"):
            fails.append("gamma_E computed %s disagrees with the 50-digit reference" % str(gE)[:60])
        if D.from_float(173.3) != mt:
            fails.append("binary64(173.3) != %d/%d" % (MT_NUM, MT_DEN))
        if ctx.json("results.json").get("m_t_GeV_exact") != "%d/%d" % (MT_NUM, MT_DEN):
            fails.append("results.json m_t_GeV_exact changed")
    return fails, 3, {"gamma_E_digits_checked": 50, "L": "ln(1/m_t^2) = " + format(L, ".30e"),
                      "m_t": "%d/%d = binary64(173.3)" % (MT_NUM, MT_DEN), "decimal_precision": PREC}


def c_transport(ctx):
    fails, compared, identities = [], 0, 0
    F, gE, L, mt = chart_constants()
    worst = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            known = {}
            for ch in CHARTS:
                known[ch] = {o: g["vanishing_orders_m8_to_m5"][ch][str(o)] for o in VANISHING}
                known[ch].update({o: g["values"][ch][str(o)] for o in SCIENCE})
                if g["eps1_beyond_science_orders"] is not None:
                    known[ch][1] = g["eps1_beyond_science_orders"][ch]
            targets = VANISHING + SCIENCE + ([1] if g["eps1_beyond_science_orders"] is not None else [])
            for a in CHARTS:
                for b in CHARTS:
                    if a == b:
                        continue
                    dc = F[b] - F[a]
                    gk = [D(1)]
                    for k in range(1, 12):
                        gk.append(gk[-1] * dc / k)
                    for n in targets:
                        tgt = known[b][n]
                        identities += 1
                        for comp in ("re", "im"):
                            t = D(0)
                            tol = D(tgt["u_abs_35d"])
                            for j in range(-8, n + 1):
                                k = n - j
                                t += gk[k] * D(known[a][j][comp])
                                tol += abs(gk[k]) * D(known[a][j]["u_abs_35d"])
                            dev = abs(t - D(tgt[comp]))
                            compared += 1
                            if dev > tol:
                                fails.append("%s %s -> %s eps^%d %s: |transported - published| = %.3e > %.3e" % (
                                    g["display_name"], a, b, n, comp, dev, tol))
                            if tol:
                                worst = max(worst, dev / tol)
    return fails, compared, {"ordered_chart_pairs": 12, "complex_identities": identities,
                             "target_orders": "eps^-8..eps^1 (eps^-8..eps^0 where eps^1 is null)",
                             "worst_deviation_over_allowance": format(worst, ".3e"),
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b order by order (lower triangular, so a null eps^1 does not enter any order <= 0); c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum_k |g_k| u(a); 120-digit Decimal"}


def c_summary(ctx):
    if ctx.write_mode or ctx.control:
        return [], 0, {"skipped": "write mode or negative control"}
    s = ctx.json("verification_summary.json")
    fails, compared = [], 0
    for name, res in ctx.results.items():
        if name in ("manifest_and_pins", "schema", "labels_credits_findings", "summary_consistency"):
            continue
        compared += 1
        if s.get("checks", {}).get(name) != res:
            fails.append("verification_summary.json check %s differs from this run" % name)
    compared += 1
    if [(n["mode"], n["detected"]) for n in s.get("negative_controls", [])] != [(m, True) for m in INJECTS]:
        fails.append("verification_summary.json negative controls differ from the %d modes of this verifier" % len(INJECTS))
    return fails, compared, {"compared_checks": compared}


CHECKS = [
    ("manifest_and_pins", c_manifest),
    ("schema", c_schema),
    ("identity_and_counts", c_identity),
    ("labels_credits_findings", c_labels),
    ("findings_content", c_findings),
    ("values_verbatim_digests", c_digests),
    ("value_format", c_format),
    ("outward_rounded_uncertainty", c_unc),
    ("zero_floor", c_zero),
    ("vanishing_orders_m8_to_m5", c_vanish),
    ("constants", c_const),
    ("chart_transport", c_transport),
    ("summary_consistency", c_summary),
]


def run_checks(files, write_mode=False, control=False):
    ctx = Ctx(files, write_mode, control)
    failed = []
    for name, fn in CHECKS:
        try:
            fails, compared, measured = fn(ctx)
        except Fail as e:
            fails, compared, measured = [str(e)], 0, {}
        except (KeyError, TypeError, ValueError, AttributeError, IndexError, ArithmeticError) as e:
            fails, compared, measured = ["%s: %r" % (type(e).__name__, e)], 0, {}
        ctx.results[name] = {"pass": not fails, "compared": compared, "measured": measured}
        if fails:
            failed.append((name, fails))
    return ctx.results, failed


# ---------------------------------------------------------------- negative controls
def load_files():
    out = {}
    for p in FILES + ["MANIFEST.sha256"]:
        f = HERE / p
        if f.exists():
            out[p] = f.read_bytes()
    return out


def dump(obj):
    return (json.dumps(obj, indent=1, ensure_ascii=False) + "\n").encode("utf-8")


def resign(files, values=True):
    """Re-pin after a mutation so that only the semantic check under test can catch it."""
    man = json.loads(files["manifest.json"])
    if values:
        r = json.loads(files["results.json"])
        man["graph_values_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(graph_block(g)))
                                      for g in r["graphs"]}
        man["producer_block_sha256"] = {g["key"]["stable_id"] + "|" + g["key"]["cell"]: sha(canon(producer_block(g)))
                                        for g in r["graphs"]}
    man["files_sha256"] = {p: sha(files[p]) for p in PINNED_BY_MANIFEST_JSON}
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


def edit_results(files, fn, values=True):
    r = json.loads(files["results.json"])
    fn(r)
    files["results.json"] = dump(r)
    resign(files, values)


def graph(r, name):
    for g in r["graphs"]:
        if g["display_name"] == name:
            return g
    raise KeyError(name)


def first_zero(r):
    for g in r["graphs"]:
        for ch in CHARTS:
            for o in SCIENCE:
                if g["values"][ch][str(o)]["numerical_zero"]:
                    return g["values"][ch][str(o)]


def bump_last_digit(s):
    mant, ex = s.split("e")
    last = int(mant[-1])
    return mant[:-1] + str((last + 1) % 10 if last != 9 else 8) + "e" + ex


def minus_one_ulp(s):
    mant, ex = s.split("e")
    digits = mant.replace(".", "")
    v = int(digits) - 1
    nd = len(digits)
    t = str(v).rjust(nd, "0")
    return t[0] + "." + t[1:] + "e" + ex


def inj_manifest(files):
    files["README.md"] = files["README.md"] + b"\n"


def inj_value(files):
    def f(r):
        e = r["graphs"][0]["values"]["raw|mu=mt"]["0"]
        e["re"] = bump_last_digit(e["re"])
    edit_results(files, f, values=False)


def inj_u_minus_1ulp(files):
    def f(r):
        e = r["graphs"][0]["values"]["raw|mu=mt"]["0"]
        e["u_abs"] = minus_one_ulp(e["u_abs"])
    edit_results(files, f)


def inj_zero_floor(files):
    def f(r):
        e = first_zero(r)
        e["re"] = format(D(e["u_abs_35d"]) * 2, ".45e")
    edit_results(files, f)


def inj_zero_flag(files):
    edit_results(files, lambda r: first_zero(r).__setitem__("numerical_zero", False))


def inj_zero_flag_set(files):
    def f(r):
        for g in r["graphs"]:
            e = g["values"]["exp|mu=mt"]["0"]
            if not e["numerical_zero"]:
                e["numerical_zero"] = True
                e["u_rel"] = None
                return
    edit_results(files, f)


def inj_transport(files):
    def f(r):
        e = r["graphs"][0]["values"]["exp|mu2=1"]["0"]
        e["im"] = format(D(e["im"]) + 50 * D(e["u_abs_35d"]), ".45e")
    edit_results(files, f)


def inj_transport_eps1(files):
    def f(r):
        e = graph(r, "D0784")["eps1_beyond_science_orders"]["raw|mu2=1"]
        e["re"] = format(D(e["re"]) + 50 * D(e["u_abs_35d"]), ".45e")
    edit_results(files, f)


def inj_transport_null_graph(files):
    def f(r):
        e = graph(r, "D2915")["values"]["raw|mu=mt"]["-1"]
        e["re"] = format(D(e["re"]) + 50 * D(e["u_abs_35d"]), ".45e")
    edit_results(files, f)


def inj_missing_graph(files):
    edit_results(files, lambda r: r["graphs"].pop())


def inj_duplicate_graph(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][0]))))


def inj_cell_swap(files):
    def f(r):
        for g in r["graphs"]:
            if g["key"]["cell"].startswith("qqbar"):
                g["key"]["cell"] = "gg-two_loop_born-0"
                return
    edit_results(files, f)


def inj_missing_label(files):
    edit_results(files, lambda r: r.__setitem__("standing_labels", r["standing_labels"][:-1]))


def inj_graph_label(files):
    def f(r):
        r["graphs"][5]["labels"] = r["graphs"][5]["labels"][1:]
    edit_results(files, f)


def inj_additional_dropped(files):
    def f(r):
        graph(r, "D2915")["additional_labels"] = graph(r, "D2915")["additional_labels"][:1]
    edit_results(files, f)


def inj_additional_altered(files):
    def f(r):
        g = graph(r, "D1255")
        g["additional_labels"][0] = g["additional_labels"][0].replace("5.19e-40", "5.19e-41")
    edit_results(files, f)


def inj_readme_label(files):
    files["README.md"] = files["README.md"].replace(STANDING_LABELS[4].encode(), b"(label removed)")
    resign(files)


def inj_readme_additional(files):
    t = files["README.md"].decode("utf-8")
    i = t.index("#### D2918")
    t = t[:i] + t[i:].replace(_DOT, "(label removed)", 1)
    files["README.md"] = t.encode("utf-8")
    resign(files)


def inj_credit(files):
    files["README.md"] = files["README.md"].replace(REVIEWER.encode(), b"another reviewer")
    resign(files)


def inj_producer_credit(files):
    edit_results(files, lambda r: r.__setitem__("producer_model", "unknown"))


def inj_eps_m5(files):
    def f(r):
        e = r["graphs"][1]["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        e["re"] = format(D(e["u_abs_35d"]) * 3, ".45e")
    edit_results(files, f)


def inj_science_order_missing(files):
    edit_results(files, lambda r: r["graphs"][2]["values"]["exp|mu=mt"].pop("-4"))


def inj_eps1_filled(files):
    def f(r):
        graph(r, "D2918")["eps1_beyond_science_orders"] = json.loads(json.dumps(graph(r, "D0784")["eps1_beyond_science_orders"]))
    edit_results(files, f)


def inj_eps1_dropped(files):
    edit_results(files, lambda r: graph(r, "D304").__setitem__("eps1_beyond_science_orders", None))


def inj_schema(files):
    edit_results(files, lambda r: r.__setitem__("schema", PREFIX + "/results/v0"))


def inj_finding(files):
    edit_results(files, lambda r: r["findings"].pop(FINDING_KEYS[2]))


def inj_verdict(files):
    edit_results(files, lambda r: r.__setitem__("verdict", "PASS"))


def inj_rounding_row_dropped(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[1]]["rows"].pop())


def inj_c2_changed(files):
    def f(r):
        graph(r, "D0806")["exporter_numerator_checks"]["C2_max_scaled_error"] = 6.8e-15
    edit_results(files, f)


def inj_earlier_overlap(files):
    def f(r):
        g = r["graphs"][0]
        r["earlier_graphs_not_released"][0] = {"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"],
                                               "display_name": g["display_name"], "integral_chart": "FamId",
                                               "status": "not_started", "reason": "earlier"}
    edit_results(files, f)


def inj_calibrator_dropped(files):
    edit_results(files, lambda r: r["findings"][FINDING_KEYS[4]]["calibrators"].pop("D390"))


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one Re changed, MANIFEST re-pinned, value digests not"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs lowered by one unit in the last place"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on a nonzero exp|mu=mt eps^0 entry"),
    "chart_transport_break": (inj_transport, "one exp|mu2=1 eps^0 component shifted by 50 u_abs, all digests re-pinned"),
    "eps1_transport_break": (inj_transport_eps1, "D0784 raw|mu2=1 eps^1 Re shifted by 50 u_abs, all digests re-pinned"),
    "null_eps1_graph_transport_break": (inj_transport_null_graph, "D2915 raw|mu=mt eps^-1 Re shifted by 50 u_abs"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the first"),
    "cell_count_swap": (inj_cell_swap, "one qqbar graph relabelled as gg (7 + 2)"),
    "missing_standing_label": (inj_missing_label, "sixth standing label removed from results.json"),
    "graph_label_dropped": (inj_graph_label, "one graph drops its first standing label"),
    "additional_label_dropped": (inj_additional_dropped, "D2915 drops its extra-dot-seed additional label"),
    "additional_label_altered": (inj_additional_altered, "D1255 additional label bound changed to 5.19e-41"),
    "readme_label_missing": (inj_readme_label, "fifth standing label removed from README.md"),
    "readme_additional_label_missing": (inj_readme_additional, "extra-dot-seed label removed from the README section of D2918"),
    "reviewer_credit_missing": (inj_credit, "independent reviewer credit removed from README.md"),
    "producer_credit_changed": (inj_producer_credit, "producer credit changed in results.json"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 Re set to three times its allowance"),
    "science_order_missing": (inj_science_order_missing, "eps^-4 removed from one chart of one graph"),
    "eps1_null_filled": (inj_eps1_filled, "D2918 eps^1 filled with another graph's numbers"),
    "eps1_dropped": (inj_eps1_dropped, "D304 eps^1 set to null"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "finding_dropped": (inj_finding, "finding (c) removed from results.json"),
    "verdict_changed": (inj_verdict, "review verdict changed to PASS in results.json"),
    "rounding_row_dropped": (inj_rounding_row_dropped, "one of the 16 finding (b) rounding rows removed"),
    "c2_value_changed": (inj_c2_changed, "D0806 exporter C2 value rounded to 6.8e-15"),
    "earlier_graph_overlap": (inj_earlier_overlap, "a released graph also listed among the 22 earlier graphs"),
    "calibrator_dropped": (inj_calibrator_dropped, "calibrator D390 removed from finding (e)"),
}


def run_control(mode, base, write_mode=False):
    files = dict(base)
    INJECTS[mode][0](files)
    _, failed = run_checks(files, write_mode=write_mode, control=True)
    return failed


def controls(base, write_mode=False):
    out = []
    for mode in INJECTS:
        failed = run_control(mode, base, write_mode)
        out.append({"mode": mode, "mutation": INJECTS[mode][1], "detected": bool(failed),
                    "caught_by": [n for n, _ in failed]})
    return out


def summary(results, ncs):
    r = json.loads(load_files()["results.json"])
    return {
        "schema": SCHEMAS["verification_summary.json"],
        "package": PACKAGE,
        "verifier": "verify.py (Python 3 standard library only, offline, writes nothing unless --write-summary)",
        "scope": "9 n_l^0 graphs (6 gg-two_loop_born-0 + 3 qqbar-two_loop_born-0) of family M8fe7e9b8b1, chart FamId, final nine of batch A (tops with at most 4-line masters), archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (180 science entries) + eps^-8..eps^-5 (144) + eps^1 (28; null on D2915 and D2918)",
        "producer_model": PRODUCER,
        "independent_reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "additional_labels_by_graph": ADDITIONAL_LABELS,
        "findings": r["findings"],
        "checks": results,
        "negative_controls": ncs,
    }


def main(argv):
    if "--list-injects" in argv:
        for k, (_, d) in INJECTS.items():
            print("%-32s %s" % (k, d))
        return 0
    getcontext().prec = PREC
    base = load_files()
    if "--inject" in argv:
        i = argv.index("--inject")
        mode = argv[i + 1] if i + 1 < len(argv) else ""
        if mode == "all":
            bad = 0
            for nc in controls(base):
                ok = nc["detected"]
                bad += not ok
                print("INJECT %-32s %s  caught by: %s" % (nc["mode"], "DETECTED (FAIL as required)" if ok else "NOT DETECTED",
                                                          ", ".join(nc["caught_by"]) or "-"))
            print("ALL %d NEGATIVE CONTROLS DETECTED" % len(INJECTS) if not bad else "%d NEGATIVE CONTROLS NOT DETECTED" % bad)
            return 0 if not bad else 1
        if mode not in INJECTS:
            print("unknown inject mode %r; use --list-injects" % mode, file=sys.stderr)
            return 2
        failed = run_control(mode, base)
        for name, fails in failed:
            for f in fails[:3]:
                print("FAIL [%s] %s" % (name, f))
        if failed:
            print("VERIFICATION FAILED under --inject %s (%s): %d check(s) failed -- negative control detected" % (
                mode, INJECTS[mode][1], len(failed)))
            return 1
        print("INJECT %s NOT DETECTED: verification passed on tampered data" % mode)
        return 0
    write = "--write-summary" in argv
    results, failed = run_checks(base, write_mode=write)
    ncs = controls(base, write)
    undetected = [n["mode"] for n in ncs if not n["detected"]]
    for name, res in results.items():
        print("%-28s %s  compared=%d" % (name, "PASS" if res["pass"] else "FAIL", res["compared"]))
    for name, fails in failed:
        for f in fails[:10]:
            print("FAIL [%s] %s" % (name, f))
    print("negative controls: %d/%d detected" % (len(ncs) - len(undetected), len(ncs)))
    if failed or undetected:
        print("VERIFICATION FAILED")
        return 1
    if write:
        (HERE / "verification_summary.json").write_bytes(dump(summary(results, ncs)))
        print("wrote verification_summary.json")
        return 0
    print("ALL CHECKS PASSED: 9 graphs (6 gg + 3 qqbar), 6 standing labels + per-graph additional labels, %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
