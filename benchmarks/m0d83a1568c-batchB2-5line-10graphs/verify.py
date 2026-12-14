#!/usr/bin/env python3
"""Offline verifier for benchmarks/m0d83a1568c-batchB2-5line-10graphs (Python 3 standard library only).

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
PACKAGE = "benchmarks/m0d83a1568c-batchB2-5line-10graphs"
PREFIX = "m0d83a1568c-batchB2-5line-10graphs"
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
SCIENCE = [-4, -3, -2, -1, 0]
VANISHING = [-8, -7, -6, -5]
CELLS = {"gg-two_loop_born-0": 8, "qqbar-two_loop_born-0": 2}
N_GRAPHS = 10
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
FINDING_KEYS = ["a_shared_3line_master_18_exceeds_10x_alias_estimate", "b_print_digits_vs_160_digit_recomputation",
                "c_single_implementation_numerator_checks", "d_six_line_tops_five_line_master_blocks",
                "e_open_targets_excluded_and_binary64_rounding_excluded"]
COUNTS = {"before": {"total_complete": 2377, "total_graphs": 4482,
                     "gg-two_loop_born-0": [1494, 3313], "qqbar-two_loop_born-0": [353, 639]},
          "after": {"total_complete": 2387, "total_graphs": 4482,
                    "gg-two_loop_born-0": [1502, 3313], "qqbar-two_loop_born-0": [355, 639]}}
DEFERRED = {"FamId": 3, "FamHeavy": 22, "FamBeamHeavy": 10, "FamBeam": 10}
N_DEFERRED = 45
OPEN_FAMID = ["D1314", "D3009", "D557"]
ROUNDING = {"D0735": 5, "D334": 3, "D3437": 4, "D3459": 3, "D1245": 3, "D330": 2, "D3642": 1}   # 21 components, 7 graphs
MASTER18 = {"alias_only_ratio": "1.2471", "including_serialization_ratio": "0.70350", "max_graph_effect_of_u_abs": "1.362e-15"}
BLOCKS = {"D0735": [217], "D1396": [151, 199], "D334": [248], "D3437": [248], "D3459": [248], "D1245": [248],
          "D330": [181, 229], "D1241": [181, 229], "D3642": [181, 229], "D3208": [179, 227]}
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
    """The verbatim producer numbers of one graph: 4 charts x eps^-4..eps^0, eps^1, eps^-8..eps^-5."""
    return {"values": g["values"], "eps1_beyond_science_orders": g["eps1_beyond_science_orders"],
            "vanishing_orders_m8_to_m5": g["vanishing_orders_m8_to_m5"]}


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
            "findings", "deferred_graphs", "graphs"]
    for k in need:
        compared += 1
        if k not in r:
            fails.append("results.json lacks %s" % k)
    gneed = ["key", "display_name", "integral_chart", "lines", "disposition", "labels", "values",
             "eps1_beyond_science_orders", "vanishing_orders_m8_to_m5", "dashboard_move"]
    for g in r.get("graphs", []):
        for k in gneed:
            compared += 1
            if k not in g:
                fails.append("graph %s lacks %s" % (g.get("display_name"), k))
        for ch in CHARTS:
            compared += 1
            if sorted(g.get("values", {}).get(ch, {}), key=int) != [str(o) for o in SCIENCE]:
                fails.append("graph %s chart %s orders are not eps^-4..eps^0" % (g.get("display_name"), ch))
            if sorted(g.get("vanishing_orders_m8_to_m5", {}).get(ch, {}), key=int) != [str(o) for o in VANISHING]:
                fails.append("graph %s chart %s vanishing orders are not eps^-8..eps^-5" % (g.get("display_name"), ch))
            if ch not in g.get("eps1_beyond_science_orders", {}):
                fails.append("graph %s chart %s lacks eps^1" % (g.get("display_name"), ch))
        if sorted(g.get("values", {})) != sorted(CHARTS):
            fails.append("graph %s charts %s" % (g.get("display_name"), sorted(g.get("values", {}))))
    return fails, compared, {"json_files": len(SCHEMAS) - (1 if ctx.write_mode else 0), "charts": CHARTS,
                             "science_orders": "eps^-4..eps^0", "kept_orders": "eps^-8..eps^1"}


def entries(g):
    for ch in CHARTS:
        for o in SCIENCE:
            yield ch, o, g["values"][ch][str(o)]
        yield ch, 1, g["eps1_beyond_science_orders"][ch]


def c_identity(ctx):
    fails, compared = [], 0
    r, idn, cat = ctx.json("results.json"), ctx.json("identity.json"), ctx.json("catalogue_entries.json")
    gs = r["graphs"]
    keys = [(g["key"]["stable_id"], g["key"]["cell"]) for g in gs]
    compared += 1
    if len(gs) != N_GRAPHS:
        fails.append("graph count %d != %d" % (len(gs), N_GRAPHS))
    by_cell = {}
    for sid, cell in keys:
        by_cell[cell] = by_cell.get(cell, 0) + 1
        compared += 1
        if not HEX32.match(sid):
            fails.append("stable_id %r is not 32 hex" % sid)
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
    snap = idn.get("dashboard_counts", {})
    compared += 1
    if snap != COUNTS:
        fails.append("identity.json dashboard_counts %s != %s" % (snap, COUNTS))
    b, a = COUNTS["before"], COUNTS["after"]
    compared += 3
    if b["total_complete"] + len(set(keys)) != a["total_complete"]:
        fails.append("total recount %d + %d != %d" % (b["total_complete"], len(set(keys)), a["total_complete"]))
    for cell, n in by_cell.items():
        if cell in b and b[cell][0] + n != a[cell][0]:
            fails.append("cell recount %s" % cell)
    d = r.get("dispositions", {})
    compared += 1
    if d != {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0}:
        fails.append("dispositions %s" % d)
    for g in gs:
        compared += 1
        if g.get("disposition") != "release-with-label":
            fails.append("graph %s disposition %r" % (g["display_name"], g.get("disposition")))
    deferred = r.get("deferred_graphs", [])
    dk = {(x["stable_id"], x["cell"]) for x in deferred}
    charts = {}
    for x in deferred:
        charts[x["integral_chart"]] = charts.get(x["integral_chart"], 0) + 1
    compared += 3
    if len(deferred) != N_DEFERRED or charts != DEFERRED:
        fails.append("deferred graphs %d %s" % (len(deferred), charts))
    if dk & set(keys):
        fails.append("a deferred graph is also released")
    compared += 1
    if sorted(x["display_name"] for x in deferred if x["integral_chart"] == "FamId") != OPEN_FAMID:
        fails.append("open FamId targets are not %s" % OPEN_FAMID)
    return fails, compared, {"graphs": len(gs), "per_cell": by_cell, "duplicates": len(keys) - len(set(keys)),
                             "public_two_loop_counts": "2377 -> 2387 / 4482 (53.3%)",
                             "gg-two_loop_born-0": "1494 -> 1502 / 3313",
                             "qqbar-two_loop_born-0": "353 -> 355 / 639",
                             "open_famid_targets": sorted(x["display_name"] for x in deferred if x["integral_chart"] == "FamId"),
                             "deferred_open_excluded": charts}


def c_labels(ctx):
    fails, compared = [], 0
    r = ctx.json("results.json")
    readme = ctx.files.get("README.md", b"").decode("utf-8")
    compared += 1
    if r.get("standing_labels") != STANDING_LABELS:
        fails.append("results.json standing_labels differ from the 6 pinned labels")
    for g in r["graphs"]:
        compared += 1
        if g.get("labels") != STANDING_LABELS:
            fails.append("graph %s does not carry all 6 standing labels" % g.get("display_name"))
    docs = [("results.json", r), ("README.md", None)]
    if not ctx.write_mode:
        docs.append(("verification_summary.json", ctx.json("verification_summary.json")))
    for name, doc in docs:
        text = readme if doc is None else json.dumps(doc, ensure_ascii=False)
        if doc is not None and name == "verification_summary.json":
            compared += 1
            if doc.get("standing_labels") != STANDING_LABELS:
                fails.append("verification_summary.json standing_labels differ")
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
    for k in FINDING_KEYS:
        compared += 1
        if ("(%s)" % k[0]) not in readme:
            fails.append("README.md lacks finding (%s)" % k[0])
    compared += 3
    if r.get("producer_model") != PRODUCER or r.get("independent_reviewer_model") != REVIEWER or r.get("verdict") != VERDICT:
        fails.append("results.json credits or verdict changed")
    return fails, compared, {"standing_labels": len(STANDING_LABELS), "producer": PRODUCER, "independent_reviewer": REVIEWER,
                             "verdict": VERDICT, "findings": len(FINDING_KEYS)}


def c_digests(ctx):
    fails, compared = [], 0
    man = ctx.json("manifest.json").get("graph_values_sha256", {})
    r = ctx.json("results.json")
    seen = set()
    for g in r["graphs"]:
        k = g["key"]["stable_id"] + "|" + g["key"]["cell"]
        seen.add(k)
        compared += 1
        if man.get(k) != sha(canon(graph_block(g))):
            fails.append("values digest mismatch for %s (%s)" % (g["display_name"], k))
    compared += 1
    if set(man) != seen:
        fails.append("manifest.json digests name %d keys, results.json %d" % (len(man), len(seen)))
    return fails, compared, {"graph_digests": len(man),
                             "rule": "sha256 of compact sorted ASCII JSON of {values, eps1_beyond_science_orders, vanishing_orders_m8_to_m5}; equal to the producer results file block by block"}


def c_format(ctx):
    fails, compared, zeros = [], 0, 0
    for g in ctx.json("results.json")["graphs"]:
        for ch, o, e in entries(g):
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
    return fails, compared, {"entries": N_GRAPHS * 4 * 6, "exact_zero_components": zeros,
                             "rule": "re, im with 46 significant digits (exact zeros print as 0.000...e-N); u_abs_35d, u_abs, u_rel, numerical_zero, parts present"}


def c_unc(ctx):
    fails, compared = [], 0
    worst_rel = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in entries(g):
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
    return fails, compared, {"entries": N_GRAPHS * 4 * 6, "rule": "Decimal(u_abs) >= Decimal.from_float(float(u_abs)) >= Decimal(u_abs_35d) > 0; sum of printed parts <= u_abs_35d within 4-digit print rounding; u_rel = u_abs_35d/|z| within print rounding",
                             "worst_u_rel_print_deviation": format(worst_rel, ".3e")}


def c_zero(ctx):
    fails, compared, zeros = [], 0, 0
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            for ch, o, e in entries(g):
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
    for g in ctx.json("results.json")["graphs"]:
        for ch in CHARTS:
            for o in VANISHING:
                e = g["vanishing_orders_m8_to_m5"][ch][str(o)]
                compared += 1
                a, u = D(e["abs"]), D(e["u_abs"])
                if not (u > 0 and a <= u):
                    fails.append("%s %s eps^%d |value| %s exceeds u_abs %s" % (g["display_name"], ch, o, e["abs"], e["u_abs"]))
                worst = max(worst, a)
    return fails, compared, {"entries": N_GRAPHS * 4 * 4, "max_abs": format(worst, ".3e"), "rule": "|value| <= u_abs for eps^-8..eps^-5 in all 4 charts"}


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
    fails, compared = [], 0
    F, gE, L, mt = chart_constants()
    worst = D(0)
    with localcontext() as c:
        c.prec = PREC
        for g in ctx.json("results.json")["graphs"]:
            known = {}
            for ch in CHARTS:
                known[ch] = {o: g["values"][ch][str(o)] for o in SCIENCE}
                known[ch][1] = g["eps1_beyond_science_orders"][ch]
            for a in CHARTS:
                for b in CHARTS:
                    if a == b:
                        continue
                    dc = F[b] - F[a]
                    gk = [D(1)]
                    for k in range(1, 10):
                        gk.append(gk[-1] * dc / k)
                    for n in SCIENCE + [1]:
                        tgt = known[b][n]
                        for comp in ("re", "im"):
                            t = D(0)
                            tol = D(tgt["u_abs_35d"])
                            for k in range(0, n + 9):
                                j = n - k
                                if j >= -4:
                                    t += gk[k] * D(known[a][j][comp])
                                    tol += abs(gk[k]) * D(known[a][j]["u_abs_35d"])
                                else:
                                    v = g["vanishing_orders_m8_to_m5"][a][str(j)]
                                    tol += abs(gk[k]) * (D(v["abs"]) * D("1.0005") + D(v["u_abs"]))
                            dev = abs(t - D(tgt[comp]))
                            compared += 1
                            if dev > tol:
                                fails.append("%s %s -> %s eps^%d %s: |transported - published| = %.3e > %.3e" % (
                                    g["display_name"], a, b, n, comp, dev, tol))
                            if tol:
                                worst = max(worst, dev / tol)
    return fails, compared, {"ordered_chart_pairs": 12, "target_orders": "eps^-4..eps^1",
                             "worst_deviation_over_allowance": format(worst, ".3e"),
                             "rule": "series of exp((c_b - c_a) eps) times chart a equals chart b; c(raw|mu=mt) = -2 gamma_E, c(exp|mu=mt) = 0, c(raw|mu2=1) = 2L - 2 gamma_E, c(exp|mu2=1) = 2L, L = ln(1/m_t^2); allowance = u(b) + sum |g_k| u(a) + sum over eps^-8..eps^-5 of |g_k| (|value| + u)"}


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


def c_findings(ctx):
    """Content of the review findings: shared master 18 ratio and impact, the 21 rounding rows, the blocks of finding (d)."""
    fails, compared = [], 0
    r = ctx.json("results.json")
    f = r.get("findings", {})
    a = f.get(FINDING_KEYS[0], {})
    for k, v in MASTER18.items():
        compared += 1
        if a.get(k) != v:
            fails.append("finding (a) %s is %r, expected %r" % (k, a.get(k), v))
    compared += 1
    if not (D(a.get("max_graph_effect_of_u_abs", "1")) < 1):
        fails.append("finding (a) graph effect not below the printed allowance")
    b = f.get(FINDING_KEYS[1], {})
    rows = b.get("rows", [])
    per = {}
    for row in rows:
        per[row[0]] = per.get(row[0], 0) + 1
        compared += 3
        if row[4] != "im":
            fails.append("finding (b) row %s is not an imaginary component" % row[:3])
        if not (0.5 < row[5]):
            fails.append("finding (b) row %s is not beyond half a printed ULP" % row[:3])
        if not (0 < row[6] < 1):
            fails.append("finding (b) row %s is not strictly within u_abs" % row[:3])
    compared += 3
    if per != ROUNDING or b.get("components") != 21 or b.get("graphs") != 7:
        fails.append("finding (b) rows %s (components %r, graphs %r) differ from the review (21 on 7 graphs)" % (
            per, b.get("components"), b.get("graphs")))
    if b.get("per_graph") != ROUNDING:
        fails.append("finding (b) per_graph differs from the review")
    names = {g["display_name"] for g in r["graphs"]}
    if not set(per) <= names:
        fails.append("finding (b) names a graph outside the package")
    for g in r["graphs"]:
        compared += 3
        n = g.get("independent_review", {}).get("im_components_beyond_half_ulp_at_160_digits")
        if n != ROUNDING.get(g["display_name"], 0):
            fails.append("graph %s carries %r rounding components, the review rows give %d" % (
                g["display_name"], n, ROUNDING.get(g["display_name"], 0)))
        if g.get("needed_5line_blocks") != BLOCKS.get(g["display_name"]):
            fails.append("graph %s needed_5line_blocks %r" % (g["display_name"], g.get("needed_5line_blocks")))
        if g.get("lines") != 6:
            fails.append("graph %s top has %r lines, finding (d) says 6" % (g["display_name"], g.get("lines")))
    e = f.get(FINDING_KEYS[4], {})
    compared += 1
    if sorted(e.get("open_famid_targets", [])) != OPEN_FAMID:
        fails.append("finding (e) open FamId targets %r" % e.get("open_famid_targets"))
    return fails, compared, {"master_18": MASTER18, "rounding_components": sum(per.values()), "rounding_graphs": len(per),
                             "max_rounding_fraction_of_u_abs": format(max((row[6] for row in rows), default=0), ".5e"),
                             "graph_tops_six_lines": sum(g.get("lines") == 6 for g in r["graphs"]),
                             "open_famid_targets": OPEN_FAMID}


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
    man["files_sha256"] = {p: sha(files[p]) for p in PINNED_BY_MANIFEST_JSON}
    files["manifest.json"] = dump(man)
    if "MANIFEST.sha256" in files:
        files["MANIFEST.sha256"] = "".join("%s  %s\n" % (sha(files[p]), p) for p in sorted(FILES)).encode()


def edit_results(files, fn, values=True):
    r = json.loads(files["results.json"])
    fn(r)
    files["results.json"] = dump(r)
    resign(files, values)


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


def inj_transport(files):
    def f(r):
        e = r["graphs"][0]["values"]["exp|mu2=1"]["0"]
        e["im"] = format(D(e["im"]) + 50 * D(e["u_abs_35d"]), ".45e")
    edit_results(files, f)


def inj_missing_graph(files):
    edit_results(files, lambda r: r["graphs"].pop())


def inj_duplicate_graph(files):
    edit_results(files, lambda r: r["graphs"].__setitem__(-1, json.loads(json.dumps(r["graphs"][0]))))


def inj_missing_label(files):
    def f(r):
        r["standing_labels"] = r["standing_labels"][:-1]
    edit_results(files, f)


def inj_graph_label(files):
    def f(r):
        r["graphs"][5]["labels"] = r["graphs"][5]["labels"][1:]
    edit_results(files, f)


def inj_eps_m5(files):
    def f(r):
        v = r["graphs"][1]["vanishing_orders_m8_to_m5"]["raw|mu=mt"]["-5"]
        v["abs"] = format(D(v["u_abs"]) * 3, ".3e")
    edit_results(files, f)


def inj_schema(files):
    def f(r):
        r["schema"] = PREFIX + "/results/v0"
    edit_results(files, f)


def inj_cell_swap(files):
    def f(r):
        for g in r["graphs"]:
            if g["key"]["cell"].startswith("qqbar"):
                g["key"]["cell"] = "gg-two_loop_born-0"
                return
    edit_results(files, f)


def inj_credit(files):
    files["README.md"] = files["README.md"].replace(REVIEWER.encode(), b"another reviewer")
    resign(files)


def inj_readme_label(files):
    files["README.md"] = files["README.md"].replace(STANDING_LABELS[4].encode(), b"(label removed)")
    resign(files)


def inj_zero_flag(files):
    def f(r):
        first_zero(r)["numerical_zero"] = False
    edit_results(files, f)


def inj_finding(files):
    def f(r):
        del r["findings"][FINDING_KEYS[2]]
    edit_results(files, f)


def inj_verdict(files):
    def f(r):
        r["verdict"] = "PASS"
    edit_results(files, f)


def inj_deferred_overlap(files):
    def f(r):
        g = r["graphs"][0]
        r["deferred_graphs"][0] = {"stable_id": g["key"]["stable_id"], "cell": g["key"]["cell"],
                                   "display_name": g["display_name"], "integral_chart": "FamId",
                                   "status": "not_started", "reason": "open"}
    edit_results(files, f)


def inj_zero_flag_set(files):
    def f(r):
        for g in r["graphs"]:
            e = g["values"]["exp|mu=mt"]["0"]
            if not e["numerical_zero"]:
                e["numerical_zero"] = True
                e["u_rel"] = None
                return
    edit_results(files, f)


def inj_rounding_row_dropped(files):
    def f(r):
        r["findings"][FINDING_KEYS[1]]["rows"].pop()
    edit_results(files, f)


def inj_master18_ratio(files):
    def f(r):
        r["findings"][FINDING_KEYS[0]]["alias_only_ratio"] = "0.9000"
    edit_results(files, f)


def inj_open_target_dropped(files):
    def f(r):
        r["deferred_graphs"] = [x for x in r["deferred_graphs"] if x["display_name"] != "D557"]
    edit_results(files, f)


INJECTS = {
    "manifest_tamper": (inj_manifest, "README.md changed without re-pinning"),
    "value_tamper": (inj_value, "last digit of one Re changed, MANIFEST re-pinned, value digest not"),
    "u_abs_minus_1ulp": (inj_u_minus_1ulp, "printed u_abs lowered by one unit in the last place"),
    "zero_floor_breach": (inj_zero_floor, "numerical zero moved to twice its allowance"),
    "zero_flag_flip": (inj_zero_flag, "numerical_zero flag cleared on a numerical zero"),
    "chart_transport_break": (inj_transport, "one exp|mu2=1 eps^0 component shifted by 50 u_abs, all digests re-pinned"),
    "missing_graph": (inj_missing_graph, "last graph removed"),
    "duplicate_graph": (inj_duplicate_graph, "last graph replaced by a copy of the first"),
    "missing_standing_label": (inj_missing_label, "sixth standing label removed from results.json"),
    "graph_label_dropped": (inj_graph_label, "one graph drops its first label"),
    "readme_label_missing": (inj_readme_label, "fifth standing label removed from README.md"),
    "reviewer_credit_missing": (inj_credit, "independent reviewer credit removed from README.md"),
    "eps_m5_breach": (inj_eps_m5, "eps^-5 |value| set to three times its allowance"),
    "bad_schema": (inj_schema, "results.json schema version changed"),
    "cell_count_swap": (inj_cell_swap, "one qqbar graph relabelled as gg (9 + 1)"),
    "finding_dropped": (inj_finding, "finding (c) removed from results.json"),
    "verdict_changed": (inj_verdict, "review verdict changed to PASS in results.json"),
    "deferred_overlap": (inj_deferred_overlap, "a released graph also listed as an open deferred graph"),
    "zero_flag_set": (inj_zero_flag_set, "numerical_zero flag set on a nonzero exp|mu=mt eps^0 entry"),
    "rounding_row_dropped": (inj_rounding_row_dropped, "one of the 21 finding (b) rounding rows removed"),
    "master18_ratio_changed": (inj_master18_ratio, "finding (a) master 18 alias-only ratio changed to 0.9000"),
    "open_target_dropped": (inj_open_target_dropped, "open FamId target D557 removed from the deferred list"),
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
        "scope": "10 n_l^0 graphs (8 gg-two_loop_born-0 + 2 qqbar-two_loop_born-0), family M0d83a1568c batch B2 (six-line tops reducing onto 5-line master blocks 248, 181/229, 179/227 and the earlier blocks 217, 151/199), archived 500 GeV point, key (stable_id, cell), 4 charts x eps^-4..eps^0 (200 science entries) + eps^1 (40) + eps^-8..eps^-5 (160)",
        "producer_model": PRODUCER,
        "independent_reviewer_model": REVIEWER,
        "verdict": VERDICT,
        "dispositions": {"release-with-label": N_GRAPHS, "release": 0, "withhold": 0},
        "post_dashboard_counts": [COUNTS["after"]["total_complete"], COUNTS["after"]["total_graphs"]],
        "standing_labels": STANDING_LABELS,
        "findings": r["findings"],
        "checks": results,
        "negative_controls": ncs,
    }


def main(argv):
    if "--list-injects" in argv:
        for k, (_, d) in INJECTS.items():
            print("%-24s %s" % (k, d))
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
                print("INJECT %-24s %s  caught by: %s" % (nc["mode"], "DETECTED (FAIL as required)" if ok else "NOT DETECTED",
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
    print("ALL CHECKS PASSED: 10 graphs (8 gg + 2 qqbar), 6 standing labels, %d negative controls detected" % len(ncs))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
