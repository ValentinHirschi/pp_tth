"""Offline verifier of the independent longitudinal check of the eight top-line light-bubble graphs (stdlib only).

    python3 -B -I benchmarks/qqbar-topline-eight-bubble/independent-check/verify.py [--output RECEIPT.json]

From the checker's Laurent coefficients (every run and variant, raw mu^2 = 1, without colour), the checker's colour
factors and the released results.json of the parent package, it recomputes the whole per-component comparison table,
pre-registered and amendment A1 (post hoc), with the pinned rules: central value, variant allowance, noise floor,
transport to the other charts, colour projections, verdicts, the eps^-3 rule, the internal direct-vs-Ward check, the
A1 informativeness cells and the 5 pre-registered negative controls (each must FAIL at all three events).  It also
checks hashes, run settings, documents and labels, and runs integrity controls.  Exit code 0 only if everything holds.
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
ROOT = HERE.parents[2]
GRAPHS = ["D131", "D132", "D151", "D160", "D128", "D130", "D144", "D156"]
LABEL = {"D132": "D132 BOX_A", "D131": "D131 BOX_B", "D151": "D151 Vg_A", "D160": "D160 Vg_B", "D130": "D130 VH_A",
         "D128": "D128 VH_B", "D144": "D144 SE_A", "D156": "D156 SE_B"}
PARTNER = {"D132": "D131", "D131": "D132", "D151": "D160", "D160": "D151", "D130": "D128", "D128": "D130",
           "D144": "D156", "D156": "D144"}
SPANNING = {"D131", "D132", "D151", "D160"}
EVENTS = ["archived500", "archived750", "authors1tev"]
MT = {"archived500": 173.3, "archived750": 173.3, "authors1tev": 175.0}
CHARTS = ["raw_mu2=1", "raw_mu=mt", "exp_mu2=1", "exp_mu=mt"]
ORD = ["-3", "-2", "-1", "0", "1"]
GE = 0.57721566490153286061
PRE = ("n80", ["n64", "n96", "K32", "lam5"], "n64")
A1 = ("a5n80", ["a5n64", "a5n96", "a5K32", "a3n80"], "a5n64")
ORIGINALS = {"PREREGISTRATION-part1.md": "5fa05fbda61df9413d5094772d2a894f8c38060d05708ea22ca792e20bab6f34",
             "AMENDMENT-part1-metric.md": "cdd8aa7900c259dbd5f508d814f214ef02a14f4771d961cd708a4e9b503f6327"}
SETTINGS = {"n80": (80, 24, 0.1, 8.0), "n64": (64, 24, 0.1, 8.0), "n96": (96, 24, 0.1, 8.0), "K32": (64, 32, 0.12, 8.0),
            "lam5": (64, 24, 0.1, 5.0), "a5n80": (80, 24, 0.1, 5.0), "a5n64": (64, 24, 0.1, 5.0), "a5n96": (96, 24, 0.1, 5.0),
            "a5K32": (64, 32, 0.12, 5.0), "a3n80": (80, 24, 0.1, 3.0), "test32": (32, 24, 0.07, 8.0)}
PRIVATE = re.compile("|".join("/" + d + "/" for d in ("shared", "home", "common")) + r"|claude" + "-account|"
                     + r"\b(" + "|".join(c + c for c in "COJQLHMA") + r"|Ne" + r"on)\b|(?<![\w/.])che" + r"cks/|"
                     + r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
LABELS = ["longitudinal PASS at all 3 events including 1 TeV, all 4 charts, through eps^+1, including -C_A/2",
          "eps^-3 UNRESOLVED (analytic zeros at noise level)", "metric check only post hoc"]


def sha(b):
    return hashlib.sha256(b).hexdigest()


# ============================================================ loading
def load_ctx():
    ctx = {"files": {}, "prov": json.loads((HERE / "provenance.json").read_bytes())}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts and p.name != "provenance.json":
            ctx["files"][str(p.relative_to(HERE))] = p.read_bytes()
    ctx["public"] = {k: (ROOT / k).read_bytes() for k in ctx["prov"]["public_inputs_sha256"]}
    ctx["parent_manifest"] = json.loads((PARENT / "manifest.json").read_bytes())
    parse(ctx)
    return ctx


def parse(ctx):
    f = ctx["files"]
    ctx["runs"] = json.loads(gzip.decompress(f["data/laurent.json.gz"]))["runs"]
    ctx["smoke"] = json.loads(gzip.decompress(f["data/smoke-tests.json.gz"]))["runs"]
    ctx["colour"] = {g: v[0] for g, v in json.loads(f["data/colour.json"]).items()}
    ctx["pre"] = json.loads(gzip.decompress(f["data/comparison-preregistered.json.gz"]))
    ctx["a1"] = json.loads(gzip.decompress(f["data/comparison-a1-metric.json.gz"]))
    ctx["docs"] = json.loads(f["data/documents.json"])
    ctx["rel"] = json.loads(ctx["public"]["benchmarks/qqbar-topline-eight-bubble/results.json"])["results"]


# ============================================================ the comparison rules
def lau(ctx, g, ev, part, tag):
    return {k: complex(*v) for k, v in ctx["runs"][f"{g}_{ev}_{part}_{tag}"]["laurent_raw_mu2=1_colour_stripped"].items()}


def mine(ctx, g, ev, pf, col, setting):
    """colour-included central value and allowance per order: {o: [Re, Im, dRe, dIm]}"""
    central, variants, near = setting
    c = lau(ctx, g, ev, pf, central)
    vs = {t: lau(ctx, g, ev, pf, t) for t in variants}
    out = {}
    for o in ORD:
        z = c[o]
        sre = max(abs((vs[t][o] - z).real) for t in variants)
        sim = max(abs((vs[t][o] - z).imag) for t in variants)
        dre = abs(col) * max(sre, 3 * abs((vs[near][o] - z).real))
        dim = abs(col) * max(sim, 3 * abs((vs[near][o] - z).imag))
        fl = 2e-12 * abs(col) * max(abs(z.real), abs(z.imag))
        out[o] = [col * z.real, col * z.imag, max(dre, fl), max(dim, fl)]
    return out


def transport(v, ell):
    a = [ell ** k / math.factorial(k) for k in range(6)]
    out = {}
    for n, o in enumerate(ORD):
        re_ = im = dre = dim = 0.0
        for k in range(n + 1):
            x = v[ORD[n - k]]
            re_ += a[k] * x[0]
            im += a[k] * x[1]
            dre += abs(a[k]) * x[2]
            dim += abs(a[k]) * x[3]
        out[o] = [re_, im, dre, dim]
    return out


def ell_of(chart, ev):
    ell = 0.0
    if "mu=mt" in chart:
        ell += 2 * math.log(MT[ev] ** 2)
    if chart.startswith("exp"):
        ell += 2 * GE
    return ell


def verdict(m, r):
    res = []
    for i in (0, 1):
        d = abs(m[i] - r[i])
        tol = m[2 + i] + r[2 + i]
        ratio = d / tol if tol > 0 else (0.0 if d == 0 else float("inf"))
        res.append(("PASS" if ratio <= 1 else ("UNRESOLVED" if ratio <= 10 else "FAIL"), ratio))
    return res


def compare(ctx, amended):
    """all rows, the eps^-3 list, the internal check and the 5 negative controls; amended = A1 for the metric part"""
    rel, col = ctx["rel"], ctx["colour"]
    setting = {"metric": A1 if amended else PRE, "long": PRE}
    pf = {"metric": "metric", "long": "longW"}
    rows, eps3, M = [], [], {}
    for ev in EVENTS:
        for g in GRAPHS:
            for part in ("metric", "long"):
                raw = mine(ctx, g, ev, pf[part], col[g], setting[part])
                M[(ev, g, part)] = raw
                c3, c2 = complex(*raw["-3"][:2]), complex(*raw["-2"][:2])
                eps3.append({"event": ev, "graph": g, "part": part, "ratio": abs(c3) / abs(c2), "pass": abs(c3) <= 1e-9 * abs(c2)})
                for ch in CHARTS:
                    mv = raw if ch == "raw_mu2=1" else transport(raw, ell_of(ch, ev))
                    rv = rel[ev][ch][LABEL[g]]["full_colour_" + part]
                    for o in ORD:
                        for i, (vd, ratio) in enumerate(verdict(mv[o], rv[o])):
                            rows.append({"event": ev, "chart": ch, "graph": g, "part": part, "component": "full_colour_" + part,
                                         "order": o, "reim": "Re" if i == 0 else "Im", "mine": mv[o][i], "released": rv[o][i],
                                         "d_mine": mv[o][2 + i], "d_rel": rv[o][2 + i], "ratio": ratio, "verdict": vd})
                    if ch == "raw_mu2=1":
                        for comp, cf in [("CF_" + part, 4 / 3)] + ([("mCA2_" + part, -1.5)] if g in SPANNING else []):
                            mv2 = {o: [x / col[g] * cf if j < 2 else abs(x / col[g] * cf) for j, x in enumerate(mv[o])] for o in ORD}
                            rv2 = rel[ev][ch][LABEL[g]][comp]
                            for o in ORD:
                                for i, (vd, ratio) in enumerate(verdict(mv2[o], rv2[o])):
                                    rows.append({"event": ev, "chart": ch, "graph": g, "part": part, "component": comp, "order": o,
                                                 "reim": "Re" if i == 0 else "Im", "mine": mv2[o][i], "released": rv2[o][i],
                                                 "d_mine": mv2[o][2 + i], "d_rel": rv2[o][2 + i], "ratio": ratio, "verdict": vd})
    internal = []
    for ev in EVENTS:
        for g in ("D144", "D156"):
            x = mine(ctx, g, ev, "long", col[g], PRE)
            y = M[(ev, g, "long")]
            for o in ORD[1:]:
                for i in (0, 1):
                    d = abs(x[o][i] - y[o][i])
                    tol = x[o][2 + i] + y[o][2 + i]
                    internal.append({"ratio": d / tol if tol else 0.0, "rel": d / max(abs(y[o][0]), abs(y[o][1]))})

    def R(ev, g, part):
        return rel[ev]["raw_mu2=1"][LABEL[g]]["full_colour_" + part]

    def nu1(g, ev):
        c = lau(ctx, g, ev, "longWnu1", "n80")
        cg = col[g]
        return {o: [cg * c[o].real, cg * c[o].imag, 2e-12 * abs(cg) * abs(c[o]), 2e-12 * abs(cg) * abs(c[o])] for o in ORD}

    def nc(fn):
        per = {}
        for ev in EVENTS:
            worst = 0.0
            for g in GRAPHS:
                for part in ("metric", "long"):
                    r = fn(ev, g, part)
                    if r is None:
                        continue
                    mv, rv = r
                    for o in ORD[1:]:
                        for _vd, ratio in verdict(mv[o], rv[o]):
                            worst = max(worst, ratio)
            per[ev] = worst
        return {"worst_ratio_per_event": per, "fails_all_events": all(w > 10 for w in per.values())}
    neg = {
        "1_long_sign_flipped": nc(lambda ev, g, part: ({o: [-x if j < 2 else x for j, x in enumerate(M[(ev, g, part)][o])] for o in ORD}, R(ev, g, part)) if part == "long" else None),
        "2_born_ordering_swapped": nc(lambda ev, g, part: (M[(ev, g, part)], R(ev, PARTNER[g], part))),
        "3_CF_colour_for_spanning_full_colour": nc(lambda ev, g, part: ({o: [x * (4 / 3) / col[g] if j < 2 else abs(x * (4 / 3) / col[g]) for j, x in enumerate(M[(ev, g, part)][o])] for o in ORD}, R(ev, g, part)) if g in SPANNING else None),
        "4_long_with_power_1+eps": nc(lambda ev, g, part: (nu1(g, ev), R(ev, g, part)) if part == "long" else None),
        "5_release_eps1_against_mine_eps0": nc(lambda ev, g, part: ({o: M[(ev, g, part)][ORD[ORD.index(o) - 1]] if o != "-3" else M[(ev, g, part)][o] for o in ORD}, R(ev, g, part))),
    }
    return rows, eps3, internal, neg


def counts(rows):
    c = {}
    for r in rows:
        k = f"{r['part']}/{r['verdict']}"
        c[k] = c.get(k, 0) + 1
    return c


def same_rows(mine_rows, shipped):
    bad = []
    if len(mine_rows) != len(shipped):
        return [["row count", len(mine_rows), len(shipped)]]
    for i, (a, b) in enumerate(zip(mine_rows, shipped)):
        for k in ("event", "chart", "graph", "part", "component", "order", "reim", "verdict"):
            if a[k] != b[k]:
                bad.append([i, k, a[k], b[k]])
        for k in ("mine", "released", "d_mine", "d_rel", "ratio"):
            x, y = a[k], b[k]
            if not (x == y or abs(x - y) <= 1e-12 * max(abs(x), abs(y))):
                bad.append([i, k, x, y])
    return bad


def cache(ctx, amended):
    key = "_cmp_a1" if amended else "_cmp_pre"
    if key not in ctx:
        ctx[key] = compare(ctx, amended)
    return ctx[key]


# ============================================================ checks
def check_pins(ctx):
    p = ctx["prov"]
    bad = [k for k, h in p["addendum_files_sha256"].items() if k not in ctx["files"] or sha(ctx["files"][k]) != h]
    extra = sorted(set(ctx["files"]) - set(p["addendum_files_sha256"]))
    badp = [k for k, h in p["public_inputs_sha256"].items() if sha(ctx["public"][k]) != h]
    kern = p["code_pins"]["kernel (byte-identical to the public cross-line files at a7c9433f)"]
    kern_ok = all(kern[n] == p["public_inputs_sha256"]["benchmarks/qqbar-crossline-dressed-boxes8/producer/src/" + n] for n in ("numer.py", "secdec.py"))
    ok = not bad and not extra and not badp and kern_ok
    return ok, {"addendum_files": len(p["addendum_files_sha256"]), "mismatched": bad, "unlisted": extra,
                "public_mismatched": badp, "kernel_equals_public_crossline_files": kern_ok}


def check_release_unchanged(ctx):
    """the parent release is the one compared against, and its pinned files are unchanged by this addendum"""
    p = ctx["prov"]["subject_release"]
    res = {"results_json_is_the_compared_release": sha(ctx["public"]["benchmarks/qqbar-topline-eight-bubble/results.json"]) == p["results_json_sha256"]
           == ctx["parent_manifest"]["files"]["results.json"],
           "parent_manifest_unchanged": sha((PARENT / "manifest.json").read_bytes()) == p["manifest_json_sha256"],
           "parent_files_match_its_manifest": all(sha((PARENT / f).read_bytes()) == h for f, h in ctx["parent_manifest"]["files"].items()),
           "addendum_not_in_parent_manifest": not any(f.startswith(HERE.name + "/") for f in ctx["parent_manifest"]["files"])}
    return all(res.values()), res


def check_run_settings(ctx):
    bad = []
    want = set()
    for ev in EVENTS:
        for g in GRAPHS:
            for t in ["n80", "n64", "n96", "K32", "lam5", "a5n80", "a5n64", "a5n96", "a5K32", "a3n80"]:
                want.add(f"{g}_{ev}_metric_{t}")
            for t in ["n80", "n64", "n96", "K32", "lam5"]:
                want.add(f"{g}_{ev}_longW_{t}")
                if g in ("D144", "D156"):
                    want.add(f"{g}_{ev}_long_{t}")
            want.add(f"{g}_{ev}_longWnu1_n80")
    for k, r in list(ctx["runs"].items()) + list(ctx["smoke"].items()):
        s = r["settings"]
        if (s["npts"], s["K"], s["rho"], s["lam"]) != SETTINGS[r["tag"]] or abs(s["m_t"] - MT[r["event"]]) > 1e-12 * MT[r["event"]]:
            bad.append(k)
    smoke_only = all(r["tag"] == "test32" for r in ctx["smoke"].values()) and not any(r["tag"] == "test32" for r in ctx["runs"].values())
    ok = set(ctx["runs"]) == want and not bad and smoke_only
    return ok, {"runs": len(ctx["runs"]), "expected": len(want), "missing": sorted(want - set(ctx["runs"]))[:5],
                "settings_mismatched": bad[:5], "smoke_tests_separate": smoke_only}


def check_colour(ctx):
    c = ctx["colour"]
    bad = [g for g in GRAPHS if abs(c[g] - (-1 / 6 if g in SPANNING else 4 / 3)) > 1e-15]
    return not bad, {"colour": c, "rule": "spanning (C_F - C_A/2) T_F x 2 = -1/6, side C_F T_F x 2 = 4/3", "mismatched": bad,
                     "note": "the checker's floats are used as shipped (4/3 -> 1.3333333333333337); with an exact 4/3 the worst longitudinal ratio is 0.99985 instead of 0.99995"}


def check_table_preregistered(ctx):
    rows, *_ = cache(ctx, False)
    bad = same_rows(rows, ctx["pre"]["rows"])
    c = counts(rows)
    ok = not bad and c == ctx["pre"]["summary"]["counts"] and len(rows) == 2640
    return ok, {"rows": len(rows), "mismatched": bad[:5], "n_mismatched": len(bad), "counts": c}


def check_table_a1(ctx):
    rows, *_ = cache(ctx, True)
    pre_rows, *_ = cache(ctx, False)
    metric = [r for r in rows if r["part"] == "metric"]
    bad = same_rows(metric, ctx["a1"]["rows"])
    long_same = [r for r in rows if r["part"] == "long"] == [r for r in pre_rows if r["part"] == "long"]
    c = counts(rows)
    ok = not bad and long_same and c == ctx["a1"]["summary"]["counts"] and len(metric) == 1320
    return ok, {"metric_rows": len(metric), "mismatched": bad[:5], "n_mismatched": len(bad), "long_rows_identical_to_preregistered": long_same, "counts": c}


def check_eps_m3_rule(ctx):
    _, e_pre, _, _ = cache(ctx, False)
    _, e_a1, _, _ = cache(ctx, True)
    res = {"preregistered_max_ratio": max(e["ratio"] for e in e_pre), "a1_max_ratio": max(e["ratio"] for e in e_a1),
           "long_passes_both": all(e["pass"] for e in e_pre + e_a1 if e["part"] == "long"),
           "long_max_ratio": max(e["ratio"] for e in e_pre if e["part"] == "long")}
    ok = (res["long_passes_both"] and not all(e["pass"] for e in e_pre) and all(e["pass"] for e in e_a1)
          and res["preregistered_max_ratio"] == ctx["pre"]["summary"]["eps_m3"]["max_ratio"]
          and res["a1_max_ratio"] == ctx["a1"]["summary"]["eps_m3"]["max_ratio"])
    return ok, res


def check_internal_direct_vs_ward(ctx):
    _, _, internal, _ = cache(ctx, False)
    mr, ml = max(x["ratio"] for x in internal), max(x["rel"] for x in internal)
    ref = ctx["pre"]["summary"]["internal_direct_vs_ward"]
    return mr <= 1 and mr == ref["max_ratio"] and ml == ref["max_rel"], {"max_ratio": mr, "max_rel": ml, "entries": len(internal)}


def check_negative_controls(ctx):
    out, ok = {}, True
    for name, amended in (("preregistered", False), ("a1", True)):
        _, _, _, neg = cache(ctx, amended)
        out[name] = {k: {"fails_all_events": v["fails_all_events"], "min_worst_ratio": min(v["worst_ratio_per_event"].values())} for k, v in neg.items()}
        ok = ok and len(neg) == 5 and all(v["fails_all_events"] for v in neg.values())
        ship = (ctx["pre"] if not amended else ctx["a1"])["summary"]["negative_controls"]
        ok = ok and all(ship[k]["fails_all_events"] for k in neg)
        for k, v in neg.items():
            for ev, w in v["worst_ratio_per_event"].items():
                y = ship[k]["per_event"][ev]["worst_ratio"]
                ok = ok and abs(w - y) <= 1e-9 * max(abs(w), abs(y))
    return ok, out


def check_a1_informative(ctx):
    rows, *_ = cache(ctx, True)
    cells = {}
    for r in rows:
        if r["chart"] != "raw_mu2=1" or not r["component"].startswith("full") or r["order"] == "-3":
            continue
        k = f"{r['part']}/{r['event']}/{r['graph']}"
        c = cells.setdefault(k, {"max_released": 0.0, "max_d_mine": 0.0, "max_absdiff": 0.0})
        c["max_released"] = max(c["max_released"], abs(r["released"]))
        c["max_d_mine"] = max(c["max_d_mine"], r["d_mine"])
        c["max_absdiff"] = max(c["max_absdiff"], abs(r["mine"] - r["released"]))
    ship = ctx["a1"]["informative"]["cells"]
    bad = []
    for k, c in cells.items():
        inf = c["max_d_mine"] / c["max_released"] <= 1e-3
        if k not in ship or ship[k]["informative"] != inf or abs(ship[k]["max_d_mine"] - c["max_d_mine"]) > 1e-12 * c["max_d_mine"]:
            bad.append(k)
    metric = {k: c for k, c in cells.items() if k.startswith("metric/")}
    worst = max(metric, key=lambda k: metric[k]["max_d_mine"] / metric[k]["max_released"])
    ok = not bad and len(cells) == 48 and ctx["a1"]["informative"]["n_noninformative"] == 0 and len(metric) == 24 and all(c["max_d_mine"] / c["max_released"] <= 1e-3 for c in metric.values())
    return ok, {"metric_cells": len(metric), "all_informative": ok, "mismatched": bad[:5],
                "least_informative": [worst, metric[worst]["max_d_mine"] / metric[worst]["max_released"]]}


def check_labels(ctx):
    pre, *_ = cache(ctx, False)
    a1, *_ = cache(ctx, True)
    longp = [r for r in pre if r["part"] == "long" and r["order"] != "-3"]
    long3 = [r for r in pre if r["part"] == "long" and r["order"] == "-3"]
    res = {
        "long_eps-2..1_all_PASS": all(r["verdict"] == "PASS" for r in longp) and len(longp) == 1056,
        "long_covers_3_events_incl_1TeV": {r["event"] for r in longp} == set(EVENTS),
        "long_covers_4_charts": {r["chart"] for r in longp} == set(CHARTS),
        "long_through_eps^+1": "1" in {r["order"] for r in longp},
        "long_includes_-C_A/2": any(r["component"] == "mCA2_long" for r in longp),
        "long_eps^-3_UNRESOLVED_not_FAIL": not any(r["verdict"] == "FAIL" for r in long3) and sum(r["verdict"] == "UNRESOLVED" for r in long3) == 110,
        "metric_preregistered_not_all_PASS": any(r["verdict"] != "PASS" for r in pre if r["part"] == "metric" and r["order"] != "-3"),
        "metric_a1_eps-2..1_all_PASS": all(r["verdict"] == "PASS" for r in a1 if r["part"] == "metric" and r["order"] != "-3"),
        "readme_states_labels": all(x in ctx["files"]["README.md"].decode() for x in LABELS),
    }
    return all(res.values()), res


def check_documents(ctx):
    d = ctx["docs"]
    res = {}
    for name, x in d["documents"].items():
        res[f"{name}_shipped_hash"] = sha(ctx["files"]["documents/" + name]) == x["shipped_sha256"]
    res["originals_pinned"] = (d["documents"]["PREREGISTRATION-part1.md"]["original_sha256"] == ORIGINALS["PREREGISTRATION-part1.md"]
                               and d["documents"]["AMENDMENT-part1-metric.md"]["original_sha256"] == ORIGINALS["AMENDMENT-part1-metric.md"])
    res["amendment_verbatim"] = sha(ctx["files"]["documents/AMENDMENT-part1-metric.md"]) == ORIGINALS["AMENDMENT-part1-metric.md"]
    res["preregistration_one_redaction"] = d["documents"]["PREREGISTRATION-part1.md"]["redactions"] == 1 and \
        ctx["files"]["documents/PREREGISTRATION-part1.md"].decode().count("[label redacted]") == 3
    res["preregistration_before_production"] = d["documents"]["PREREGISTRATION-part1.md"]["original_mtime_utc"] < "2026-12-10T22:32:18" \
        < d["documents"]["AMENDMENT-part1-metric.md"]["original_mtime_utc"]
    res["A1_post_hoc"] = d["amendment_A1"]["status"] == "POST HOC" and "Amendment A1" in ctx["files"]["documents/AMENDMENT-part1-metric.md"].decode() \
        and "post hoc" in ctx["files"]["documents/AMENDMENT-part1-metric.md"].decode()
    res["A1_internal_justification"] = "7.3e2" in d["amendment_A1"]["reviewer_justification_internal_only"] and "6.6e-6" in d["amendment_A1"]["reviewer_justification_internal_only"]
    sm = d["smoke_tests_before_preregistration"]
    res["seven_smoke_tests_listed"] = len(sm) == 7 == len(ctx["smoke"]) and {x["run"] for x in sm} == set(ctx["smoke"])
    res["smoke_tests_before_preregistration"] = all(x["written_utc"] < "2026-12-10T22:31:18" for x in sm)
    res["two_undisclosed_named"] = sorted(x["run"] for x in sm if not x["disclosed_in_preregistration"]) == ["D132_archived500_metric_test32", "D156_archived500_long_test32"]
    res["smoke_tests_not_compared"] = not any(k in ctx["runs"] for k in ctx["smoke"])
    return all(res.values()), res


def check_hygiene(ctx):
    hits = []
    texts = dict(ctx["files"])
    texts["provenance.json"] = json.dumps(ctx["prov"]).encode()
    for k, b in texts.items():
        if k.endswith(".gz"):
            b = gzip.decompress(b)
        m = PRIVATE.search(b.decode("utf-8", "replace"))
        if m:
            hits.append([k, m.group(0)])
    return not hits, {"files_scanned": len(texts), "hits": hits}


def check_readme(ctx):
    t = ctx["files"]["README.md"].decode()
    need = LABELS + ["Claude Opus 5.5, independent account", "post hoc", "7.3e2", "6.6e-6", "a7c9433f", "is not the producer of 5623f7e",
                     "22 non-trivial lines", "eps-circle Laurent extraction", "No 5623f7e file was imported or executed",
                     "different method", "D132_archived500_metric_test32", "D156_archived500_long_test32",
                     "python3 -B -I benchmarks/qqbar-topline-eight-bubble/independent-check/verify.py"]
    miss = [x for x in need if x not in t]
    return not miss, {"missing": miss}


CHECKS = [("pins", check_pins), ("release_unchanged", check_release_unchanged), ("run_settings", check_run_settings),
          ("colour", check_colour), ("table_preregistered", check_table_preregistered), ("table_a1_metric", check_table_a1),
          ("eps_m3_rule", check_eps_m3_rule), ("internal_direct_vs_ward", check_internal_direct_vs_ward),
          ("negative_controls_preregistered", check_negative_controls), ("a1_informative", check_a1_informative),
          ("labels", check_labels), ("documents", check_documents), ("hygiene", check_hygiene), ("readme", check_readme)]


# ============================================================ integrity controls (each must make a check fail)
def integrity_controls(ctx):
    out = []

    def run(name, mutate, check):
        c = {k: v for k, v in ctx.items() if not k.startswith("_cmp")}
        c = copy.deepcopy(c)
        mutate(c)
        try:
            ok, _ = check(c)
        except Exception:  # noqa: BLE001
            ok = False
        out.append({"control": name, "check": check.__name__, "fails_as_required": not ok})

    def flip_verdict(c):
        r = next(r for r in c["pre"]["rows"] if r["part"] == "long" and r["order"] == "0")
        r["verdict"] = "FAIL"
    run("i1 a shipped verdict changed", flip_verdict, check_table_preregistered)

    def perturb(c):
        lz = c["runs"]["D144_authors1tev_longW_n80"]["laurent_raw_mu2=1_colour_stripped"]["0"]
        lz[0] *= 1 + 1e-6
    run("i2 one Laurent coefficient changed by 1e-6", perturb, check_table_preregistered)

    def not_post_hoc(c):
        c["docs"]["amendment_A1"]["status"] = "pre-registered"
    run("i3 amendment A1 not labelled post hoc", not_post_hoc, check_documents)

    def late_smoke(c):
        c["docs"]["smoke_tests_before_preregistration"][0]["written_utc"] = "2026-12-10T22:35:00+00:00"
        c["docs"]["smoke_tests_before_preregistration"].pop()
    run("i4 smoke-test list incomplete", late_smoke, check_documents)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output")
    a = ap.parse_args()
    ctx = load_ctx()
    res = []
    for name, f in CHECKS:
        try:
            ok, detail = f(ctx)
        except Exception as e:  # noqa: BLE001
            ok, detail = False, {"exception": repr(e)[:300]}
        res.append({"check": name, "pass": bool(ok), "detail": detail})
        print(f"{'PASS' if ok else 'FAIL'}  {name}")
    neg = next(r for r in res if r["check"] == "negative_controls_preregistered")["detail"]
    if isinstance(neg, dict) and "preregistered" in neg:
        for k, v in neg["preregistered"].items():
            print(f"{'ok  ' if v['fails_all_events'] else 'BAD '}  negative control {k} -> fails at all 3 events (min worst ratio {v['min_worst_ratio']:.3g})")
    ctl = integrity_controls(ctx)
    for c in ctl:
        print(f"{'ok  ' if c['fails_as_required'] else 'BAD '}  integrity control {c['control']} -> {c['check']} "
              f"{'fails as required' if c['fails_as_required'] else 'DID NOT FAIL'}")
    allok = all(r["pass"] for r in res) and all(c["fails_as_required"] for c in ctl)
    receipt = {"verifier": "benchmarks/qqbar-topline-eight-bubble/independent-check/verify.py", "python": sys.version.split()[0],
               "checks": res, "integrity_controls": ctl, "checks_passed": sum(r["pass"] for r in res), "checks_total": len(res),
               "negative_controls_preregistered_failing": sum(v["fails_all_events"] for v in neg["preregistered"].values()) if isinstance(neg, dict) and "preregistered" in neg else 0,
               "integrity_controls_failing_as_required": sum(c["fails_as_required"] for c in ctl), "integrity_controls_total": len(ctl),
               "pass": allok}
    if a.output:
        Path(a.output).write_text(json.dumps(receipt, indent=1) + "\n")
    print(json.dumps({k: receipt[k] for k in ("checks_passed", "checks_total", "negative_controls_preregistered_failing",
                                              "integrity_controls_failing_as_required", "integrity_controls_total", "pass")}))
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
