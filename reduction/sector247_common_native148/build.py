"""Steward-side extraction of the public native-148 (T1[7], T1[8]) fixtures from the frozen, private campaign.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) coefficients of the complete grouped native-247 row on the two raw directions
                           X148 = T1[7]/eps^2 and Y148 = T1[8]/eps^2 and of every other function of the same four-level
                           chain fit (all 152 functions of the column-16 fit: total and induced, both flavours; all 114
                           functions of the spin fit: n_l^0 and n_l^1 column 19 and c' column 1, total kind), with the CRT
                           prime lists, heights and degrees
    ledger.json.gz         EXTRACT of the independent review's fresh-field evaluations (its own eliminator and driver,
                           primes 2^61-1 and 1152921504606846883, regulators 271828 and 314159265, none used by any
                           producer record): every function in six column-16 runs (default ordering, k-alt ordering,
                           alternate plans), the single-parent shares of two runs and the W-basis route
    paper-tables.json      the literal T1 propagators and all 111 literal basis.m rows of arXiv:2312.08131v2
    producer.json          EXTRACT of the producer's own numbers and check summaries (comparison only), including the
                           argument lists and outcomes of every cross-check job, the two failed ones included
    review.json            EXTRACT of the independent reviewer's numbers and statements (comparison / disclosure only)
    provenance.json        digests of every private source, the chain inputs and the code by role and product, cluster
                           jobs in UTC, the public row union counted from Git objects at the release parent, costs

were cut from the read-only campaign directories.  It needs the untracked campaign tree and the repository, passed
explicitly:

    python3 -B -I reduction/sector247_common_native148/build.py --campaign CHECKS_DIR --parent COMMIT [--output-dir DIR]

Only numbers and short structured statements are copied; no log, receipt, script, job script or path of the private
campaign is shipped (private sources are named by role and pinned by SHA-256).  Binary products (pickles) are not shipped.
"""
import argparse
import ast
import gzip
import hashlib
import json
import pickle
import re
import subprocess
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
Q = "148"
PROD = "native-campaign/gg-common-native148-Nwc4D9s9"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW = f"{PM}/gg-common-native148-independent-20261210T0730Z"
ORACLE = "oracle/two-loop/2312.08131v2"
MILESTONES = {
    "producer": (f"{PM}/milestones/gg-common-native148.json",
                 "56d7118917bbb788e7cfb5b236618963ebaeb2d44381b92a0f902810493687a5"),
    "cluster": (f"{PM}/milestones/gg-common-native148-cluster.json",
                "df42a2d80d8c3c70b07bbe483166fb0425078b6ff3d6f0d149f7c510f5c20997"),
    "independent": (f"{PM}/milestones/gg-common-native148-independent.json",
                    "0a0850f875093ce3f1563db89dab9414ceef522722b41bd3974554b687b57f79"),
}
BASIS_SHA = "fa7168145d785bdf970283720fc45a851d102572af2122be3756d788c86106a4"
TARGET_NAMES = ("X148", "Y148")
REVIEW_RUNS = ("def-p61-e1", "def-p61-e2", "def-p60-sh", "kalt-p61", "kalt-p60-sh", "alt-p60")
CFG_ROLES = {"cfg148": "main ordering k, default plans (fit148 column 16)",
             "cfg148-alt": "main ordering k, alternate plans 182/180/150/149/148-alt and 212-alt (cross-check)",
             "cfg148-kalt": "other 247 ordering k-alt with its own source rows and plans (cross-check)",
             "cfg148-kalt-defaultplans": "k-alt rows and mids with the default new plans (cross-check s43)",
             "cfg148-order": "main ordering with another processing order of the mids (cross-check s44)",
             "cfg148-spinT": "spin fit: total-only source rows (rows183-spinT is new to this chain)",
             "cfgKA212": "four-line 212 known answer against the archived fit212"}
REVIEWER_CREDIT = "Claude Opus 5.5, fresh context, separate account, single-model review"
STRIP = ("fit", "config")                        # absolute cluster or local paths in the xcheck records


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frac_list(xs):
    return [str(Fraction(x)) for x in xs]


# ---------------------------------------------------------------------------------------------- coefficients
def coefficient_fixture(camp):
    d = camp / PROD
    rec, fits = {}, {}
    main = pickle.load(open(d / "fit/fit148.pkl", "rb"))        # trusted: the producer's own frozen product (plain data)
    spin = pickle.load(open(d / "fit/spin148.pkl", "rb"))
    for fit, tag in ((main, "main"), (spin, "spin")):
        for k, (num, den) in fit["rec"].items():
            if len(k) == 3:
                (f, col, kind, part), cls, name = k
                assert cls == "all", k
            else:
                (f, col, kind, part), name = k
                assert name in ("alpha245", "beta245", "alpha215", "beta215"), k
            fl = "cprime" if f == "cp^0" else f
            r = rec.setdefault(f"{Q}|{fl}|{col}|{kind}|{name}", {})
            assert ("re" if part == 0 else "im") not in r
            r["re" if part == 0 else "im"] = [frac_list(num), frac_list(den)]
        j = json.loads((d / f"fit/{'fit' if tag == 'main' else 'spin'}148.json").read_text())
        fits[tag] = {
            "crt_primes": [str(p) for p in fit["primes"]],
            "stability_primes": [str(p) for p in j["stability_primes_beyond_crt"]],
            "fresh_primes": [str(p) for p in fit["fresh"]], "fresh_primes_pass": j["fresh_primes"],
            "columns": list(fit["cols"]), "fit_points_per_prime": fit["NFIT"], "holdout_points_per_prime": fit["NHOLD"],
            "functions_in_fit": len(fit["rec"]), "recorded_crt_bits": j["crt_bits"], "recorded_max_degrees": j["max_degrees"],
            "functions_shipped": len(fit["rec"]),
            "max_height_bits_all_functions": max(max(abs(Fraction(x).numerator), Fraction(x).denominator).bit_length()
                                                 for nd in fit["rec"].values() for x in nd[0] + nd[1])}
    assert len(main["rec"]) == 152 and len(spin["rec"]) == 114
    fx = json.loads(gzip.decompress((d / "out/top148-coefficients.json.gz").read_bytes()))
    n = 0
    for key, v in fx["rows"].items():
        _, f, col, kind, cls = key.split("|")
        for name in TARGET_NAMES:
            for part in ("re", "im"):
                a = rec[f"{Q}|{f}|{col}|{kind}|{name}"][part]
                b = v[f"{'A' if name[0] == 'X' else 'B'}_{part}"] if f"A_{part}" in v else v[f"{name[0]}_{part}"]
                assert [[Fraction(x) for x in y] for y in a] == [[Fraction(x) for x in y] for y in b], (key, part)
                n += 1
    assert n == 16, n
    cfg = json.loads((d / "cfg/cfg148.json").read_text())
    chain = {c["sector"]: c["basis"] for c in cfg["chain"]}
    masters = {"target": [list(m) for m in main["masters"][Q]],
               "mid": {k: [list(m) for m in v] for k, v in main["mid_masters"].items()},
               "chain_sources": list(main["sources"]),
               "chain_order": [c["sector"] for c in cfg["chain"]],
               "raw_directions": {"X148": chain["148"]["X148"], "Y148": chain["148"]["Y148"]},
               "intermediate_directions": {"212": chain["212"], "149": chain["149"],
                                           "244": "unit+dot3", "214": "unit+dot3", "213": "unit+dot3",
                                           "181": "unit+dot3", "151": "unit+dot3",
                                           "182": "no master", "180": "no master", "150": "no master",
                                           "245": "unit (alpha245) + Mu11 dot3 (beta245)",
                                           "215": "unit (alpha215) + Mu11 dot3 (beta215)"}}
    assert main["masters"] == spin["masters"] and main["mid_masters"] == spin["mid_masters"]
    return {
        "schema": "ttH-common247-native148-exact-coefficients-v1",
        "convention": ("top(native 148) = A * X148 + B * Y148 on the fixed archived 500 GeV crossed paper chart (m_t = 1); "
                       "X148 = (1 + v34) W37 = T1[7] / eps^2 and Y148 = 2 W37 - v34 W57 = T1[8] / eps^2, W37 = native 148 "
                       "(D3 D5 D8) with D8 and D5 dotted, W57 = with D3 and D5 dotted. Records hold (re, im) of each "
                       "coefficient as exact [numerator, denominator] lists ascending in eps. Key "
                       "target|flavour|column|kind|function; flavour n_l^1 = D0937+D0939, n_l^0 = D0496, cprime = c' "
                       "chain; column 16 = Born route A central value, 19 = n_l^1 D0939-D0937 orientation / n_l^0 packed "
                       "2c'+3c'eps, cprime column 1 = c'. Kind total = all weighted 247 words, induced = eight-line "
                       "upper-row tails; direct = total - induced is formed exactly by the replay (column 16 only; the "
                       "spin fit is total kind: its inputs are total-only). Only the complete grouped class is shipped. "
                       "Every function of both fits is shipped: X148, Y148; the five-line mids A/B 244, 214, 213, 181, "
                       "151 (UNIT, DOT3); X/Y 212; X149 (coefficient of D3dot149, the released T1[17] direction without "
                       "its c17 factor); the source functions alpha/beta 245 and 215 (UNIT, Mu11 DOT3). Mids 182, 180 "
                       "and 150 have no master."),
        "native_masters": masters,
        "fits": fits,
        "records": dict(sorted(rec.items())),
    }


# ---------------------------------------------------------------------------------------------- review ledger extract
def ledger_fixture(camp):
    r = camp / REVIEW / "runs"
    out = {"schema": "ttH-common247-native148-fresh-field-ledger-v1",
           "note": ("EXTRACT of the independent review's fresh-field evaluations: its own modular sparse elimination and "
                    "driver (own source/MU handling, interleaved processing order 151, 213, 181, 149, 244, 214, 182, 212, "
                    "180, 150, 148 with superset, no-revisit and nothing-left guards, literal directions built from "
                    "basis.m) on the stored plan IBP systems, at primes and regulators that appear in no producer "
                    "record. values[i] belongs to eps[i]; key 'flavour|column|kind|part' -> class -> function -> value "
                    "mod prime. Class 'all' is the complete class (the source functions alpha/beta 245, 215 are listed "
                    "under it); 'fromS' is the single-parent share of source S (an ordering-dependent ledger); X148viaW "
                    "and Y148viaW are the target directions obtained through {W37, W57} and the exact change of basis. "
                    "The review's logs, timings and plan internals are not shipped."),
           "runs": {}}
    for name in REVIEW_RUNS:
        p = r / f"{name}.json"
        j = json.loads(p.read_text())
        assert j["cols"] == [16]
        points = []
        for pt in j["points"]:
            vals = {}
            for k, v in pt["values"].items():
                t = ast.literal_eval(k)                     # repr of ((flavour, column, kind, part), [class,] name)
                key = "|".join(map(str, t[0]))
                cls, fn = ("all", t[1]) if len(t) == 2 else (t[1], t[2])
                vals.setdefault(key, {}).setdefault(cls, {})[fn] = v
            points.append(vals)
        assert [pt["eps"] for pt in j["points"]] == j["eps"]
        out["runs"][name] = {"variant": j["variant"], "prime": str(j["prime"]), "eps": [str(x) for x in j["eps"]],
                             "shares": any("from246" in v for pt in points for v in pt.values()),
                             "source_file_sha256": sha(p), "values": points}
    return out


# ---------------------------------------------------------------------------------------------- literal tables
def basis_rows(text):
    return [line.strip().rstrip(",").rstrip() for line in text.splitlines() if "Topology[" in line]


def paper_tables(camp):
    anc = camp / ORACLE
    assert sha(anc / "anc/T1/basis.m") == BASIS_SHA
    rows = basis_rows((anc / "anc/T1/basis.m").read_text())
    assert len(rows) == 111
    tex = (anc / "integral_families.tex").read_text().splitlines()
    i = next(k for k, line in enumerate(tex) if "label{eq:T1props}" in line)
    return {
        "schema": "ttH-common247-native148-paper-tables-v1",
        "source": ("arXiv:2312.08131v2 ancillary file anc/T1/basis.m (all 111 rows, literal text, trailing comma "
                   "removed) and the T1 propagator definition eq:T1props of integral_families.tex (literal text)"),
        "basis_sha256": sha(anc / "anc/T1/basis.m"), "tex_sha256": sha(anc / "integral_families.tex"),
        "T1_propagators_tex": [" ".join(x.split()) for x in tex[i - 1:i + 2]],
        "T1_propagators": {"rho1": ["l1", 0], "rho2": ["l1+p1", 1], "rho3": ["l1+p1+p2", 1], "rho4": ["l1+p1+p2+p3", 0],
                           "rho5": ["l1+l2", 0], "rho6": ["l2", 0], "rho7": ["l2+p5", 0], "rho8": ["l2+p4+p5", 0]},
        "rows": {str(k): r for k, r in enumerate(rows, 1)},
    }


# ---------------------------------------------------------------------------------------------- producer extract
def xcheck_summary(j):
    g = j.get("groups", {})
    out = {"mutate": j["mutate"], "primes": [str(p) for p in j["primes"]], "eps": [str(x) for x in j["eps"]],
           "error": j.get("error"), "groups": len(g), "compared": sum(v["compared"] for v in g.values()),
           "equal": sum(v["equal"] for v in g.values())}
    t = {k: v for k, v in g.items() if k.endswith(TARGET_NAMES)}
    out["target_cells_equal"] = f"{sum(v['equal'] for v in t.values())}/{sum(v['compared'] for v in t.values())}" if t else None
    assert not set(j) - {"groups", "shares", "seconds", "wall_s", "mutate", "primes", "eps", "error"} - set(STRIP), set(j)
    return out


def producer_reference(camp):
    d = camp / PROD
    top = json.loads((d / "out/top148.json").read_text())
    spin = json.loads((d / "out/spin148.json").read_text())
    ms = json.loads((camp / MILESTONES["producer"][0]).read_text())
    keep = ("laurent_complex_s4", "s4_minus_s0_complex_max", "propagated_T1_bound_complex", "missing_T1_weights_beyond_4",
            "born_GeV_minus2_s4", "born_GeV_minus2_s0", "born_finite_exp_2gammaE_s4", "born_finite_exp_2gammaE_s0",
            "born_s4_minus_s0_max", "born_bound_finite", "born_by_direction_s4")

    def born(doc, keys=keep):
        return {col.split("|")[1]: {kind: {k: e[k] for k in keys} for kind, e in by["all"].items()}
                for col, by in doc["columns"].items()}

    controls = {}
    for name, f in (("bank", "top148-bank"), ("uncrossed", "ctl-uncrossed"), ("flipX", "neg-flipX"), ("flipY", "neg-flipY"),
                    ("rowswap", "neg-rowswap")):
        j = json.loads((d / f"out/{f}.json").read_text())
        controls[name] = born(j, ("born_GeV_minus2_s4", "born_finite_exp_2gammaE_s4"))
    scal = {}
    for name in ("scalar148", "scalar148-rejected-minus", "scalar148-rejected-uncrossed"):
        j = json.loads((d / f"controls/{name}.json").read_text())
        scal[name] = {k: j[k] for k in ("check", "Qsq_variant", "v34", "cauchy_points", "radius",
                                        "max_scaled_diff_weights_le_4")}
    s95 = {}
    for name in ("s95-row7-8", "s95-row7-8-uncrossed"):
        j = json.loads((d / f"controls/{name}.json").read_text())
        s95[name] = {k: j[k] for k in ("control", "v34_used", "chart", "max_relative_difference", "passed", "orders_compared")}
    checks = d / "checks"
    xc = {}
    for name in ("x-main", "x-alt", "x-kalt", "x-kalt-defaultplans", "x-order", "x-order-p62", "x-kalt-defaultplans-p62",
                 "ka212-cluster", "ka-fit212-in-148", "ka-fit165-in-148"):
        xc[name] = xcheck_summary(json.loads((checks / f"{name}.json").read_text()))
    xc["x-order-p31-local"] = xcheck_summary(json.loads((d / "wk/x-order-p31-local.json").read_text()))
    negs = {p.stem: xcheck_summary(json.loads(p.read_text())) for p in sorted(checks.glob("neg-*.json"))}
    poles = {}
    for name in ("poles-main", "poles-kalt"):
        j = json.loads((checks / f"{name}.json").read_text())
        poles[name] = {k: j[k] for k in ("prime", "points", "holdouts", "holdout_failures",
                                         "sum_of_shares_equals_all_laurent_coeffs", "lowest_order_over_all_keys") if k in j}
    routing = {}
    for name in ("routing148", "routing148-kalt"):
        routing[name] = json.loads((checks / f"{name}.json").read_text())["words_routed_upstream_to_sector_class_all_summed_over_keys"]
    cen = json.loads((d / "census/census148.json").read_text())
    census = {"nf247_masks_k": cen["nf247_k"]["masks_all"], "nf247_masks_kalt": cen["nf247_kalt"]["masks_all"],
              "masks_containing_148_k": cen["nf247_k"]["masks_containing_148"],
              "masks_containing_148_kalt": cen["nf247_kalt"]["masks_containing_148"],
              "n_removal_orderings_247_to_148": cen["n_removal_orderings_247_to_148"],
              "T1_rows_on_target_sector": cen["T1_basis_m"]["rows_on_target_T1_sector"]}
    led = {n: {k: v for k, v in json.loads((checks / f"{n}.json").read_text()).items() if k in ("compared", "equal", "order",
                                                                                                "directions", "missing_columns")}
           for n in ("ledger215-k", "ledger215-kalt")}
    sh = json.loads((checks / "shares-k-vs-kalt.json").read_text())["target_shares_default_vs_kalt"]
    return {"schema": "ttH-common247-native148-producer-reference-v1",
            "note": ("EXTRACT of the producer's own numbers (decimal strings as printed by the producer, 16 significant "
                     "digits) and check summaries; used only for comparison by release.py. Cross-check records keep "
                     "their argument lists (mutate, primes, eps) and outcome; their absolute file paths are dropped."),
            "born_column16": born(top),
            "spin": {k: v for k, v in spin.items() if k not in ("spin_fit", "target")},
            "contraction_controls": controls, "closed_form_controls": scal, "s95_controls": s95, "routing": routing,
            "xchecks": xc, "negatives": negs, "share_poles": poles, "census": census, "ledger215": led,
            "shares_default_vs_kalt": sh,
            "milestone_literal_basis": ms["literal_basis"],
            "milestone_verification": ms["verification"],
            "milestone_contraction_controls": ms["contraction_controls"],
            "milestone_spin_orientation": {k: v for k, v in ms["spin_orientation"].items() if k != "file"},
            "milestone_open_as_written": ms["open"],
            "corrected_wording": {
                "cluster_transient": ("WRONG as written ('2 engine threads; cause not identified'): the cluster jobs s43 "
                                      "and s44 were called without the empty MUTATE slot, so the check script read "
                                      "MUTATE = '1210039931', PRIMES = [13, 901] and the default eps list; at p = 13 the "
                                      "regulator eps = 13 is 0 mod p, and 901 = 17 * 53 is not prime (see xchecks "
                                      "x-order and x-kalt-defaultplans); the script recorded the error and exited 0"),
                "open_item_149_101": ("OUTDATED: fit148 contains X149 as a fitted function; it equals the released T1[17] "
                                      "coefficient of the 149/101 package exactly (replay check)"),
                "local_replacements": ("x-order was rerun locally at p = 4611686018427387761 and at p = 1210039931; "
                                       "x-kalt-defaultplans only at p = 4611686018427387761 (the handoff says both primes "
                                       "for both)"),
                "routing_edges": ("'all 32 upstream->sector edges' are 28 adjacent lattice edges below the six-line "
                                  "sources plus 4 single-word MU skip feeds (215->212, 215->150, 215->149, 245->180), "
                                  "not the 32 Hasse edges of [148, 247]")}}


# ---------------------------------------------------------------------------------------------- review extract
def review_reference(camp):
    r = camp / REVIEW
    ind = json.loads((camp / MILESTONES["independent"][0]).read_text())
    assert ind["reviewed"]["handoff gg-common-native148.json"] == MILESTONES["producer"][1]
    assert ind["reviewed"]["cluster record gg-common-native148-cluster.json"] == MILESTONES["cluster"][1]
    for name, digest in ind["evidence_sha256"].items():
        assert sha(r / name) == digest, name
    sun = json.loads((r / "out/sunset_feynman.json").read_text())
    con = {"default": json.loads((r / "out/mycontract.json").read_text())}
    for m in ("ROWSWAP", "SIGNX", "SIGNY"):
        con[m] = json.loads((r / f"out/mycontract-{m}.json").read_text())
    ibp = json.loads((r / "out/ibpcheck.json").read_text())
    ibp_plans = {k.split("/")[-1]: {kk: v[kk] for kk in ("rows", "checked", "not_an_ibp_relation")}
                 for k, v in ibp.get("plans", {}).items()}
    ov = json.loads((r / "out/overlaps.json").read_text())
    cmp_fit = json.loads((r / "out/cmp-fit.json").read_text())
    out = {"schema": "ttH-common247-native148-review-reference-v1",
           "reviewer": REVIEWER_CREDIT,
           "note": ("EXTRACT of the independent reviewer's numbers and statements (comparison and disclosure only; nothing "
                    "here is an input of the published values). The reviewer froze its criteria before opening any result "
                    "file; the four headline finite values and the spin magnitudes were in its brief (not blind)."),
           "verdict": ind["verdict"], "failed_or_unmet_first": ind["failed_or_unmet_first"], "checks": ind["checks"],
           "headline_reproduced": ind["headline_reproduced"], "unanchored": ind["unanchored"],
           "coverage_at_review_time": ind["coverage"], "never_add_to_this_class": ind["never_add_to_this_class"],
           "release_gates": ind["release_gates"], "costs": ind["costs"],
           "sunset_feynman": {"method": sun["method"], "t13": sun["t13"],
                              "scaled": {k: (v if isinstance(v, str) else v["scaled"]) for k, v in sun["cmp"].items()}},
           "s95_anchor": json.loads((r / "out/s95_anchor.json").read_text()),
           "contraction": con, "spin": json.loads((r / "out/myspin.json").read_text()),
           "overlaps": ov, "fresh_field_summary": cmp_fit,
           "ordering_dependence": json.loads((r / "out/shares-k-vs-kalt-mine.json").read_text()),
           "ibp_identities": {"plans": ibp_plans,
                              "summary": ind["checks"]["ibp_identities_own_generator"]},
           "sources_private_pinned": {"review_milestone": MILESTONES["independent"][1],
                                      "REVIEW.md": sha(r / "REVIEW.md"), "CRITERIA.md": sha(r / "CRITERIA.md")}}
    return out


# ---------------------------------------------------------------------------------------------- provenance
def git(*a):
    return subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, text=True, check=True).stdout


def _rows_targets(j):
    return sorted(r for t in j["targets"].values() for r in t["T1_rows"])


def _rows_structure_targets(j):
    return sorted(r for t in j["structure"]["targets"].values() for r in t["T1_rows"])


# Released native-247 row packages and how their T1 rows are read from Git objects. An unknown sector247_common_*
# package at the parent stops the build (the union must never silently miss one).
PUBLIC_PACKAGES = {
    "reduction/sector247_common_five_line/projections.json": (_rows_targets, "targets[*].T1_rows"),
    "reduction/sector247_common_four_line/projections.json": (
        lambda j: sorted(map(int, re.search(r"onto T1\[(\d+),(\d+)\] and T1\[(\d+),(\d+)\]", j["scope"]).groups())),
        "scope 'onto T1[a,b] and T1[c,d]'"),
    "reduction/sector247_common_native165/projections.json": (lambda j: sorted(j["structure"]["T1_rows"]),
                                                              "structure.T1_rows"),
    "reduction/sector247_common_native23_86/projections.json": (_rows_structure_targets, "structure.targets[*].T1_rows"),
    "reduction/sector247_common_native149_101/projections.json": (_rows_structure_targets, "structure.targets[*].T1_rows"),
    "reduction/sector247_common_native100/projections.json": (lambda j: sorted(j["structure"]["target"]["T1_rows"]),
                                                              "structure.target.T1_rows"),
    "reduction/sector247_common_native84/projections.json": (lambda j: sorted(j["structure"]["target"]["T1_rows"]),
                                                             "structure.target.T1_rows"),
}
README_PACKAGES = {
    "reduction/sector247_feed/README.md": (r"Fixed T1\[78\]\+T1\[79\] contribution", [78, 79]),
    "reduction/sector245_feed/README.md": (r"T1\[85\] and T1\[86\]", [85, 86]),
}


def public_union(parent, exclude=f"reduction/sector247_common_native{Q}"):
    listed = {line.split("\t")[1] for line in git("ls-tree", "-d", parent, "reduction/").splitlines()}
    known = {p.rsplit("/", 1)[0] for p in list(PUBLIC_PACKAGES) + list(README_PACKAGES)}
    unknown = sorted(p for p in listed if re.fullmatch(r"reduction/sector24[57]_(common_.*|feed)", p) and p not in known
                     and p != exclude)
    assert not unknown, f"unknown released 247-row packages at {parent}: {unknown}"
    pk = {}
    for path, (rows, how) in PUBLIC_PACKAGES.items():
        if path.rsplit("/", 1)[0] in listed:
            pk[path] = (rows(json.loads(git("show", f"{parent}:{path}"))), how)
    for path, (rx, rows) in README_PACKAGES.items():
        assert re.search(rx, git("show", f"{parent}:{path}"))
        pk[path] = (rows, f"literal '{rx}'")
    allrows = sorted({r for v, _ in pk.values() for r in v})
    return {"parent": git("rev-parse", parent).strip(), "parent_subject": git("log", "-1", "--format=%s", parent).strip(),
            "packages": {p: {"rows": v, "how": how, "blob": git("rev-parse", f"{parent}:{p}").strip()}
                         for p, (v, how) in sorted(pk.items())},
            "public_rows_at_parent": allrows, "public_count_at_parent": len(allrows),
            "statement": ("counted from the Git objects at the parent (tracked projections and READMEs of every released "
                          "native-247 row package; an unknown package stops the count); private or in-review work is "
                          "never counted")}


def provenance(camp, parent, fixture_shas):
    d = camp / PROD
    ms = json.loads((camp / MILESTONES["producer"][0]).read_text())
    prov = json.loads((d / "provenance.json").read_text())["files"]
    assert len(prov) == 91
    bad = [rel for rel, h in prov.items() if sha(d / rel) != h]
    assert not bad, bad
    fitk, chaink = sha(d / "scripts/fitK.py"), sha(d / "scripts/chainK.py")
    assert prov["scripts/fitK.py"] == fitk and prov["scripts/chainK.py"] == chaink
    copied = {line.split()[1].split("/")[-1]: line.split()[0]
              for line in (d / "scripts/COPIED-FROM-native84.sha256").read_text().splitlines() if line.strip()}
    assert copied["fitK.py"] == fitk and copied["chainK.py"] == chaink
    inputs = {}

    def pin(rel, tag, role):
        name, digest = rel.split("/")[-1], sha((d / "cfg" / rel).resolve())
        key = name if inputs.get(name, {}).get("sha256", digest) == digest else f"{name} ({tag})"
        e = inputs.setdefault(key, {"sha256": digest, "role": role, "used_by": []})
        assert e["sha256"] == digest and e["role"] == role, key
        e["used_by"].append(tag)

    for tag in CFG_ROLES:
        cfg = json.loads((d / f"cfg/{tag}.json").read_text())
        for s, v in cfg["sources"].items():
            pin(v["plan"], tag, f"source {s} plan (IBP system)")
            pin(v["rows"], tag, f"source {s} rows (weighted 247 words)")
        for c in cfg["chain"]:
            pin(c["plan"], tag, f"sector {c['sector']} plan (IBP system)")
    assert inputs["rows183-spinT.pkl"]["sha256"] == sha(d / "spin/rows183-spinT.pkl") == \
        "6392b2f3407caff635e829de7c38bc175cdd7670ebbee9f59983b9f02a48ada8"
    code_pins = {}
    for rel, h in sorted(prov.items()):
        if rel.endswith(".py") and not rel.startswith("cluster/"):
            code_pins[rel.split("/")[-1]] = h
    private = {"producer_milestone": MILESTONES["producer"][1], "cluster_milestone": MILESTONES["cluster"][1],
               "review_milestone": MILESTONES["independent"][1],
               "fit148.pkl": sha(d / "fit/fit148.pkl"), "spin148.pkl": sha(d / "fit/spin148.pkl"),
               "top148.json": sha(d / "out/top148.json"), "top148-coefficients.json.gz": sha(d / "out/top148-coefficients.json.gz"),
               "spin148.json": sha(d / "out/spin148.json"), "census148.json": sha(d / "census/census148.json"),
               "provenance.json (producer, 91 files)": sha(d / "provenance.json"),
               "job script (private: names account, partition and QOS)": sha(next((d / "cluster").glob("job148.*"))),
               "basis.m (arXiv:2312.08131v2 anc/T1)": BASIS_SHA}
    for k in ("fit148.pkl", "spin148.pkl", "top148.json", "top148-coefficients.json.gz", "spin148.json"):
        assert prov[("fit/" if k.endswith(".pkl") else "out/") + k] == private[k], k
    return {
        "schema": "ttH-common247-native148-provenance-v1",
        "fixtures": fixture_shas,
        "private_sources_pinned": private,
        "code_by_product": {
            "fit148.pkl (column 16, 152 functions)": {"fitK.py": fitk, "chainK.py": chaink},
            "spin148.pkl (columns 19 and c', 114 functions)": {"fitK.py": fitk, "chainK.py": chaink},
            "statement": ("both products come from the same fitK.py and chainK.py, byte-identical copies (same SHA-256) "
                          "of the native-84 producer's chain scripts, kept in the native-148 producer directory "
                          "together with their copy record")},
        "chain_inputs_by_file": dict(sorted(inputs.items())),
        "chain_inputs_by_configuration": CFG_ROLES,
        "public_digest_pins_requested": {
            "files": ["rows183-spinT.pkl"],
            "statement": ("the reviewer found no public pin of the total-only spin rows of source 183 (byte-identical to "
                          "a private copy of another lane); pinned here by file name and SHA-256, the file stays "
                          "private. The other three spinT inputs are pinned in sector247_common_four_line")},
        "private_code_pins": code_pins,
        "public_row_union": public_union(parent),
        "cluster_jobs_utc": {
            "allocation": "cost-free (the scheduler reports no charge); account, partition, QOS and node names not recorded here",
            "attempt_1": {"job": "24748510", "submitted": "2026-12-09T17:11:00Z", "cancelled": "2026-12-09T17:32:19Z",
                          "result": "import failure before any computation (a module missing from the staging manifest), "
                                    "cancelled by the owner; no science impact"},
            "pilot": {"job": "24748824", "submitted": "2026-12-09T17:33:15Z", "completed": "2026-12-09T18:02:10Z",
                      "cpus": 8, "memory_reserved": "32G", "cgroup_peak_GB": 6.05},
            "full": {"job": "24751066", "start": "2026-12-09T18:27:03Z", "end": "2026-12-10T06:40:33Z",
                     "elapsed": "12:13:30", "cpu_time": "2-08:48:20", "cpus": 16, "memory_reserved": "64G",
                     "max_rss_bytes": 30343017 * 1024, "state": "COMPLETED, exit 0"},
            "fetch": {"utc": "2026-12-10T06:50:25Z", "files_verified": "63/63"},
            "note": ("the scheduler accounting prints local CET (UTC+1) without a zone suffix; the full-run start and end "
                     "above are those local times minus one hour; the record's history has a placeholder submission "
                     "time for the full run and two pilot entries out of order; none of it is shipped")},
        "timestamps_utc": {"producer_milestone": ms["utc"],
                           "review_criteria_frozen": "2026-12-10T07:35Z",
                           "review_milestone": json.loads((camp / MILESTONES["independent"][0]).read_text())["utc"]},
        "costs_kept_separate": {
            "producer_cluster": ("full run 16 CPUs, 12:13:30 wall, 56.8 CPU-h, max RSS 30.3 GB (cgroup peak 33.0 GB); pilot "
                                 "8 CPUs about 28 min (6.05 GB); attempt 1 cancelled after about 21 min without "
                                 "computation; cost-free allocation"),
            "producer_local": ("one-prime cross-check reruns 42-95 s each at <= 2.3 GB; contraction, spin, S95 and closed "
                               "form controls a few seconds each"),
            "independent_review_local": ("about 13,800 s single-thread: own chain evaluations 11,386 s (9 points), IBP "
                                         "identity check 2,304 s, the rest about 120 s; at most two workers, 1.5 GB each; "
                                         "no cluster job"),
            "release": "measured on the clean archive; see clean-replay.json"},
        "private_defects_not_edited": [
            "the cluster check stages s43/s44 omit the empty MUTATE slot (job script); the check script exits 0 after an "
            "error and the job gated only s01/s22, so both stages were marked done holding an error and no comparison",
            "the handoff's disclosure of that failure ('two engine threads, cause not identified') is wrong; corrected here",
            "the handoff says both local replacements ran at two primes; x-kalt-defaultplans ran at one",
            "the handoff's open item on the 149/101 overlap is outdated (X149 is a fitted function; checked here)",
            "fit148.json carries a schema label naming native 84 (copied script); its content is native 148",
            "the producer provenance hashes 91 files, the brief said 90 (all 91 match)",
            "the cluster record has unlabelled local scheduler times, a placeholder time, out-of-order history entries and "
            "infrastructure names; the job script names account, partition and QOS; neither is shipped",
            "the producer's replay script needs a temporary directory (mktemp) and private sibling directories; it is not "
            "shipped (release.py is the verifier)",
        ],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path, help="the untracked checks/ directory")
    ap.add_argument("--parent", required=True, help="the release parent commit (public row union)")
    ap.add_argument("--output-dir", type=Path, default=HERE)
    a = ap.parse_args()
    camp = a.campaign.resolve()
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)
    for k, (rel, pin) in MILESTONES.items():
        assert sha(camp / rel) == pin, f"{k} milestone changed"

    def gzdump(obj, name):
        (out / name).write_bytes(gzip.compress(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode(), 9, mtime=0))

    gzdump(coefficient_fixture(camp), "coefficients.json.gz")
    gzdump(ledger_fixture(camp), "ledger.json.gz")
    for name, obj in (("paper-tables.json", paper_tables(camp)), ("producer.json", producer_reference(camp)),
                      ("review.json", review_reference(camp))):
        (out / name).write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    names = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "review.json")
    shas = {p: sha(out / p) for p in names}
    (out / "provenance.json").write_text(json.dumps(provenance(camp, a.parent, shas), indent=1, sort_keys=True) + "\n")
    print(json.dumps(shas | {"provenance.json": sha(out / "provenance.json")}, indent=1))


if __name__ == "__main__":
    main()
