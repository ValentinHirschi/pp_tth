"""Steward-side extraction of the public native-84 (T1[5], T1[6]) fixtures from the frozen, private campaign.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) coefficients of the complete grouped native-247 row on the two raw directions
                           X84 = T1[5]/eps^2 and Y84 = T1[6]/eps^2 and of every other function of the same four-level
                           chain fit (all 152 functions of the column-16 fit: total and induced, both flavours; all 114
                           functions of the spin fit: n_l^0 and n_l^1 column 19 and c' column 1, total kind), with the CRT
                           prime lists, heights and degrees
    ledger.json.gz         EXTRACT of the independent review's fresh-field evaluations (its own driver, primes and
                           regulators that no producer record uses): every function in seven column-16 runs and two spin
                           runs, the single-source X84/Y84 shares, and its three route-corruption controls
    paper-tables.json      the literal T1 propagators and all 111 literal basis.m rows of arXiv:2312.08131v2
    producer.json          EXTRACT of the producer's own numbers and check summaries (comparison only)
    review.json            EXTRACT of the independent reviewer's numbers and statements (comparison / disclosure only)
    provenance.json        digests of every private source, the chain inputs and the code by role and product, cluster
                           jobs in UTC, the public row union counted from Git objects at the release parent, costs

were cut from the read-only campaign directories.  It needs the untracked campaign tree and the repository, passed
explicitly:

    python3 -B -I reduction/sector247_common_native84/build.py --campaign CHECKS_DIR --parent COMMIT [--output-dir DIR]

Only numbers and short structured statements are copied; no log, receipt, script or path of the private campaign is
shipped (private sources are named by role and pinned by SHA-256).  Binary products (pickles) are not shipped.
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
Q = "84"
PROD = "native-campaign/gg-common-native84-bTGpZI8A"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW = f"{PM}/gg-common-native84-independent-20261210T0730Z"
ORACLE = "oracle/two-loop/2312.08131v2"
MILESTONES = {
    "producer": (f"{PM}/milestones/gg-common-native84.json",
                 "05dcac04e5b12ba4498e714d878edd30decfec95201c571ca677a751355f18b7"),
    "cluster": (f"{PM}/milestones/gg-common-native84-cluster.json",
                "1449e9e731518e8b3a9262b51e6eabe393b25edba1811585c3911e36e438e3cc"),
    "independent": (f"{PM}/milestones/gg-common-native84-independent.json",
                    "a98ad68c38be986573d2259f9401b3e4a68063303fe5f1d79ba60f3daea0fef7"),
}
BASIS_SHA = "fa7168145d785bdf970283720fc45a851d102572af2122be3756d788c86106a4"
TARGET_NAMES = ("X84", "Y84")
REVIEW_CLASS_RUNS = ("main-pA", "main-pB", "alt-pA", "alt-pB", "kalt-pA", "kalt-pB", "main-pA-fwd")
REVIEW_SPIN_RUNS = ("spin-pA", "spin-pB")
REVIEW_SHARE_RUNS = ("share215-main-pA", "share215-main-pB", "share215-kalt-pA", "share215-kalt-pB",
                     "share245-main-pA", "share246-main-pA", "share119-main-pA")
REVIEW_CONTROL_RUNS = {"neg-span244-pA": "mid 244 rotated onto span{UNIT, D5dot}",
                       "neg-drop118-pA": "master-free sector 118 silently dropped",
                       "neg-droprow212-pA": "row words routed to 212 lost"}
CFG_ROLES = {"cfg84": "main ordering k, default plans (fit84 column 16)",
             "cfg84-alt": "main ordering k, alternative lower plans (cross-check)",
             "cfg84-kalt": "other 247 ordering k-alt with its own source rows and plans (cross-check)",
             "cfg84-kalt-defaultplans": "k-alt rows with the default plan212 (the KeyError run)",
             "cfg84-spinT": "spin fit: total-only source rows (amended rows119-spinT)",
             "cfgKA212": "four-line 212 check against the released four-line fixture"}
REVIEWER_CREDIT = "Claude Opus 5.5, fresh context, separate account, single-model review acting as release gate"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frac_list(xs):
    return [str(Fraction(x)) for x in xs]


def fit_name(review_name):
    """The review's direction names -> the fit's function names (as in the review's own comparison script)."""
    special = {"UNIT245": "alpha245", "MU245": "beta245", "UNIT215": "alpha215", "MU215": "beta215"}
    if review_name in special:
        return special[review_name]
    if review_name.startswith("UNIT"):
        return "A" + review_name[4:]
    if review_name.startswith("DOT3"):
        return "B" + review_name[4:]
    return review_name


# ---------------------------------------------------------------------------------------------- coefficients
def coefficient_fixture(camp):
    d = camp / PROD
    rec, fits = {}, {}
    main = pickle.load(open(d / "fit/fit84.pkl", "rb"))         # trusted: the producer's own frozen product (plain data)
    spin = pickle.load(open(d / "fit/spin84.pkl", "rb"))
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
        j = json.loads((d / f"fit/{'fit' if tag == 'main' else 'spin'}84.json").read_text())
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
    # the producer's own X/Y fixture must be the same rational functions
    fx = json.loads(gzip.decompress((d / "out/top84-coefficients.json.gz").read_bytes()))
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
    cfg = json.loads((d / "cfg/cfg84.json").read_text())
    chain = {c["sector"]: c["basis"] for c in cfg["chain"]}
    masters = {"target": [list(m) for m in main["masters"][Q]],
               "mid": {k: [list(m) for m in v] for k, v in main["mid_masters"].items()},
               "chain_sources": list(main["sources"]),
               "chain_order": [c["sector"] for c in cfg["chain"]],
               "raw_directions": {"X84": chain["84"]["X84"], "Y84": chain["84"]["Y84"]},
               "intermediate_directions": {"212": chain["212"], "86": chain["86"],
                                           "244": "unit+dot3", "214": "unit+dot3", "213": "unit+dot3",
                                           "117": "unit+dot3", "87": "unit+dot3",
                                           "245": "unit (alpha245) + Mu11 dot3 (beta245)",
                                           "215": "unit (alpha215) + Mu11 dot3 (beta215)"}}
    assert main["masters"] == spin["masters"] and main["mid_masters"] == spin["mid_masters"]
    return {
        "schema": "ttH-common247-native84-exact-coefficients-v1",
        "convention": ("top(native 84) = A * X84 + B * Y84 on the fixed archived 500 GeV crossed paper chart (m_t = 1); "
                       "X84 = (1 + v15) W57 = T1[5] / eps^2 and Y84 = 2 W57 - v15 W35 = T1[6] / eps^2, W57 = native 84 "
                       "(D3 D5 D7) with D5 and D7 dotted, W35 = with D3 and D5 dotted. Records hold (re, im) of each "
                       "coefficient as exact [numerator, denominator] lists ascending in eps. Key "
                       "target|flavour|column|kind|function; flavour n_l^1 = D0937+D0939, n_l^0 = D0496, cprime = c' "
                       "chain; column 16 = Born route A central value, 19 = n_l^1 D0939-D0937 orientation / n_l^0 packed "
                       "2c'+3c'eps, cprime column 1 = c'. Kind total = all weighted 247 words, induced = eight-line "
                       "upper-row tails; direct = total - induced is formed exactly by the replay (column 16 only; the "
                       "spin fit is total kind: its inputs are total-only). Only the complete grouped class is shipped. "
                       "Every function of both fits is shipped: X84, Y84; the five-line mids A/B 244, 214, 213, 117, 87 "
                       "(UNIT, DOT3); X/Y 212; X86 (coefficient of D3dot86, without the c21 factor of the released "
                       "T1[21] direction); the source functions alpha/beta 245 and 215 (UNIT, Mu11 DOT3)."),
        "native_masters": masters,
        "fits": fits,
        "records": dict(sorted(rec.items())),
    }


# ---------------------------------------------------------------------------------------------- review ledger extract
def ledger_fixture(camp):
    r = camp / REVIEW / "runs"
    out = {"schema": "ttH-common247-native84-fresh-field-ledger-v1",
           "note": ("EXTRACT of the independent review's fresh-field evaluations: its own driver (dynamic sector "
                    "discovery, one global block-triangular basis change, sector 84 solved in the changed basis W57, W35) "
                    "on the shared reduction engine and stored plan IBP systems, at primes and regulators that appear in "
                    "no producer record. values[i] belongs to eps[i]; key repr((flavour, column, kind, part)) -> "
                    "{review direction name: value mod prime}; the review's names map to the fit's as UNITs -> As, "
                    "DOT3s -> Bs, UNIT/MU 245, 215 -> alpha/beta 245, 215. 'only' = single-source share run (X84/Y84 "
                    "kept). 'controls' are the review's route corruptions (X84/Y84 kept). The review's plan internals, "
                    "word ledgers and logs are not shipped."),
           "runs": {}, "controls": {}}

    def load(name):
        j = json.loads((r / f"{name}.json").read_text())
        return j, sha(r / f"{name}.json")

    for name in REVIEW_CLASS_RUNS + REVIEW_SPIN_RUNS + REVIEW_SHARE_RUNS:
        j, digest = load(name)
        keep_all = j["only"] is None
        vals = [{k: ({n: v for n, v in nv.items()} if keep_all else {n: nv[n] for n in TARGET_NAMES})
                 for k, nv in point.items()} for point in j["values"]]
        out["runs"][name] = {"set": j["set"], "prime": str(j["prime"]), "eps": [str(x) for x in j["eps"]],
                             "only": j["only"], "sweep_order": [str(s) for s in j["sweep_order"]],
                             "source_file_sha256": digest, "values": vals}
    for name, what in REVIEW_CONTROL_RUNS.items():
        j, digest = load(name)
        vals = [{k: {n: nv[n] for n in TARGET_NAMES} for k, nv in point.items()} for point in j["values"]]
        out["controls"][name] = {"corruption": what, "set": j["set"], "prime": str(j["prime"]),
                                 "eps": [str(x) for x in j["eps"]], "sweep_order": [str(s) for s in j["sweep_order"]],
                                 "source_file_sha256": digest, "values": vals}
    j, digest = load("kaltdef-pA")
    word = "(0, 0, 1, 0, 2, 0, 1, 2, 0, -2, -4)"
    out["kalt_default_plans"] = {
        "set": j["set"], "prime": str(j["prime"]), "error": j["error"], "uncovered_words": j["n_uncovered_words"],
        "uncovered_origin_labels": sorted({lab for ws in j["uncovered"].values() for labs in ws.values() for lab in labs}),
        "producer_keyerror_word_among_them": word in j["uncovered"]["212"], "source_file_sha256": digest}
    assert out["kalt_default_plans"]["producer_keyerror_word_among_them"]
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
        "schema": "ttH-common247-native84-paper-tables-v1",
        "source": ("arXiv:2312.08131v2 ancillary file anc/T1/basis.m (all 111 rows, literal text, trailing comma "
                   "removed) and the T1 propagator definition eq:T1props of integral_families.tex (literal text)"),
        "basis_sha256": sha(anc / "anc/T1/basis.m"), "tex_sha256": sha(anc / "integral_families.tex"),
        "T1_propagators_tex": [" ".join(x.split()) for x in tex[i - 1:i + 2]],
        "T1_propagators": {"rho1": ["l1", 0], "rho2": ["l1+p1", 1], "rho3": ["l1+p1+p2", 1], "rho4": ["l1+p1+p2+p3", 0],
                           "rho5": ["l1+l2", 0], "rho6": ["l2", 0], "rho7": ["l2+p5", 0], "rho8": ["l2+p4+p5", 0]},
        "rows": {str(k): r for k, r in enumerate(rows, 1)},
    }


# ---------------------------------------------------------------------------------------------- producer extract
def producer_reference(camp):
    d = camp / PROD
    top = json.loads((d / "out/top84.json").read_text())
    spin = json.loads((d / "out/spin84.json").read_text())
    ms = json.loads((camp / MILESTONES["producer"][0]).read_text())
    keep = ("laurent_complex_s4", "s4_minus_s0_complex_max", "propagated_T1_bound_complex", "missing_T1_weights_beyond_4",
            "born_GeV_minus2_s4", "born_GeV_minus2_s0", "born_finite_exp_2gammaE_s4", "born_finite_exp_2gammaE_s0",
            "born_s4_minus_s0_max", "born_bound_finite", "born_by_direction_s4")

    def born(doc, keys=keep):
        return {col.split("|")[1]: {kind: {k: e[k] for k in keys} for kind, e in by["all"].items()}
                for col, by in doc["columns"].items()}

    controls = {}
    for name in ("bank", "uncrossed", "flipX", "flipY"):
        j = json.loads((d / f"out/top84-{name}.json").read_text())
        controls[name] = born(j, ("born_GeV_minus2_s4", "born_finite_exp_2gammaE_s4"))
    scal = json.loads((d / "controls/scalar84.json").read_text())
    s95 = {}
    for name in ("s95-row5-6", "s95-row5-6-uncrossed"):
        j = json.loads((d / f"controls/{name}.json").read_text())
        s95[name] = {k: j[k] for k in ("control", "v15_used", "chart", "max_relative_difference", "passed")}
    checks = d / "checks"
    groups = {}
    for name in ("x-main", "x-alt", "x-kalt", "x-kalt-defaultplans", "ka212", "anchor215-k", "anchor215-kalt-cluster"):
        j = json.loads((checks / f"{name}.json").read_text())
        if "groups" in j:
            g = j["groups"]
            groups[name] = {"mutate": j["mutate"], "primes": j["primes"], "eps": j["eps"], "error": j.get("error"),
                            "compared": sum(v["compared"] for v in g.values()),
                            "equal": sum(v["equal"] for v in g.values()), "groups": len(g)}
        else:
            groups[name] = {k: j[k] for k in ("compared", "equal", "order", "directions") if k in j}
    negs = {}
    for p in sorted(checks.glob("neg-*.json")):
        j = json.loads(p.read_text())
        g = j.get("groups", {})
        t = {k: v for k, v in g.items() if k.endswith(TARGET_NAMES)}
        negs[p.stem] = {"mutate": j["mutate"], "error": j.get("error"),
                        "target_cells_equal": f"{sum(v['equal'] for v in t.values())}/{sum(v['compared'] for v in t.values())}"
                        if t else None}
    poles = {}
    for name in ("poles-main", "poles-kalt"):
        j = json.loads((checks / f"{name}.json").read_text())
        poles[name] = {k: j[k] for k in ("prime", "points", "holdouts", "holdout_failures",
                                         "sum_of_shares_equals_all_laurent_coeffs", "lowest_order_over_all_keys") if k in j}
    routing = {}
    for name in ("routing84", "routing84-kalt"):
        routing[name] = json.loads((checks / f"{name}.json").read_text())["words_routed_upstream_to_sector_class_all_summed_over_keys"]
    cen = json.loads((d / "census/census84.json").read_text())
    census = {"nf247_masks_k": cen["nf247_k"]["masks_all"], "nf247_masks_kalt": cen["nf247_kalt"]["masks_all"],
              "n_paths_247_to_84": cen["n_paths_247_to_84"],
              "masks_containing_84_k": {k: v for k, v in cen["nf247_k"].get("masks_containing", {}).items()}
              if isinstance(cen["nf247_k"].get("masks_containing"), dict) else cen["nf247_k"].get("masks_containing")}
    out = {"schema": "ttH-common247-native84-producer-reference-v1",
           "note": ("EXTRACT of the producer's own numbers (decimal strings as printed by the producer, 16 significant "
                    "digits) and check summaries; used only for comparison by release.py."),
           "born_column16": born(top),
           "spin": {k: v for k, v in spin.items() if k not in ("spin_fit", "target")},
           "contraction_controls": controls,
           "closed_form_control": {k: scal[k] for k in ("check", "rejected", "v15", "cauchy_points", "radius",
                                                         "max_scaled_diff_weights_le_4")},
           "s95_controls": s95, "routing": routing, "fresh_field_runs": groups, "negatives": negs, "share_poles": poles,
           "census": census,
           "milestone_literal_basis": ms["literal_basis"],
           "milestone_verification": {k: v for k, v in ms["verification"].items()},
           "milestone_spin_orientation": ms["spin_orientation"],
           "milestone_disjointness": ms["disjointness_and_double_counting"],
           "milestone_coverage_as_written_STALE": ms["coverage"],
           "corrected_wording": {
               "coverage": ("the producer's '22/36 at bd1fb45 -> 24/36' is stale; the public union is recounted from Git "
                            "at the release parent by release.py"),
               "bank": ("the native planar bank is built from the s0 boundary: a transport-route check (s0 lineage), not "
                        "an independent master source")}}
    return out


# ---------------------------------------------------------------------------------------------- review extract
def review_reference(camp):
    r = camp / REVIEW
    ind = json.loads((camp / MILESTONES["independent"][0]).read_text())
    assert ind["reviewed"]["handoff"]["sha256"] == MILESTONES["producer"][1]
    assert ind["reviewed"]["cluster_record"]["sha256"] == MILESTONES["cluster"][1]
    for name, digest in ind["review_files_sha256"].items():
        assert sha(r / name) == digest, name
    sunset = json.loads((r / "sunset.json").read_text())
    ov = json.loads((r / "overlap.json").read_text())
    overlaps = {}
    for k, v in ov.items():
        if not isinstance(v, dict):
            overlaps[k] = v
        elif k.startswith("sibling148"):
            overlaps["private sibling fit in review (shared functions with this fit)"] = v
        elif k.startswith("sibling100"):
            overlaps["native 100 package (released after the review): A/B 117, 244 and alpha/beta 245"] = v
        else:
            overlaps[k] = v
    c4 = dict(ind["checks"]["C4_released_overlap"])
    cells = dict(c4["exact_function_cells"])
    cells["private_sibling_in_review"] = cells.pop("sibling148")
    cells["native100_released_after_the_review"] = cells.pop("sibling100")
    c4["exact_function_cells"] = cells
    rs = {}
    for name in ("rsolve84-r2d1", "rsolve84-r3d2"):
        j = json.loads((r / "runs" / f"{name}.json").read_text())
        rs[name] = j
    out = {"schema": "ttH-common247-native84-review-reference-v1",
           "reviewer": REVIEWER_CREDIT,
           "note": ("EXTRACT of the independent reviewer's numbers and statements (comparison and disclosure only; nothing "
                    "here is an input of the published values). The reviewer froze its criteria before opening any result "
                    "value and derived the target, basis and routing blind."),
           "verdict": ind["verdict"], "conventions": ind["conventions"],
           "failed_or_unmet_first": ind["failed_or_unmet_first"],
           "objections_release_gates": ind["objections_release_gates"], "not_checked": ind["not_checked"],
           "C1_target_basis": ind["checks"]["C1_target_basis"], "C2_routing": ind["checks"]["C2_routing"],
           "C3_exactness": {k: v for k, v in ind["checks"]["C3_exactness"].items()},
           "C4_released_overlap": c4, "overlaps_by_fixture": overlaps,
           "C5_numbers": ind["checks"]["C5_numbers"], "C6_spin": ind["checks"]["C6_spin"],
           "C7_coverage_at_review_time": ind["checks"]["C7_coverage"],
           "C8_bounds_cluster": ind["checks"]["C8_bounds_cluster"],
           "closed_form_sunset": sunset,
           "s95_control": json.loads((r / "s95-control.json").read_text()),
           "contraction": json.loads((r / "contract-s4s0.json").read_text()),
           "spin_recontraction": json.loads((r / "spin-recontract.json").read_text()),
           "own_sector84_solver": rs,
           "comparison_summaries": {n: {k: v for k, v in json.loads((r / n).read_text()).items()
                                        if k not in ("files", "mismatches", "first_mismatches")}
                                    for n in ("cmp-fit-all.json", "cmp-spin-fit.json", "cmp-share215.json", "cmp-sharesum.json")},
           "sources_private_pinned": {"review_milestone": MILESTONES["independent"][1],
                                      "REVIEW.md": sha(r / "REVIEW.md"), "CRITERIA.md": sha(r / "CRITERIA.md")}}
    return out


# ---------------------------------------------------------------------------------------------- provenance
def git(*a):
    return subprocess.run(["git", "-C", str(REPO), *a], capture_output=True, text=True, check=True).stdout


# Released native-247 row packages and how their T1 rows are read from Git objects. An unknown sector247_common_*
# package at the parent stops the build (the union must never silently miss one).
def _rows_targets(j):
    return sorted(r for t in j["targets"].values() for r in t["T1_rows"])


def _rows_structure_targets(j):
    return sorted(r for t in j["structure"]["targets"].values() for r in t["T1_rows"])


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
    prov_now = json.loads((d / "provenance-inputs.json").read_text())["files"]
    prov_a1 = json.loads((d / "provenance-inputs-attempt1.json").read_text())["files"]

    def code(rel):
        return prov_now[rel]["sha256"]

    pre = prov_a1["checks/native-campaign/gg-common-native84-bTGpZI8A/scripts/fitK.py"]["sha256"]
    post = sha(d / "scripts/fitK.py")
    assert post == code("checks/native-campaign/gg-common-native84-bTGpZI8A/scripts/fitK.py") != pre
    # a byte-identical copy of the pre-amendment fitK.py exists in a sibling producer directory
    sib = camp / "native-campaign/gg-common-native100-H5le9YJz/scripts/fitK.py"
    pre_copy = sha(sib) == pre
    chain_k = code("checks/native-campaign/gg-common-native84-bTGpZI8A/scripts/chainK.py")
    assert chain_k == prov_a1["checks/native-campaign/gg-common-native84-bTGpZI8A/scripts/chainK.py"]["sha256"] == sha(d / "scripts/chainK.py")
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
    requested = [n for n in inputs if re.fullmatch(r"(rows246|plan214|plan87|plan(118|116|86|85|84)(-alt)?|rows119-spinT"
                                                       r"|\w+-kalt)\.pkl", n)]
    assert {"rows246.pkl", "plan214.pkl", "plan87.pkl", "rows119-spinT.pkl"} <= set(requested)
    assert all(f"plan{s}{a}.pkl" in requested for s in (118, 116, 86, 85, 84) for a in ("", "-alt"))
    assert sum(n.endswith("-kalt.pkl") for n in requested) >= 8
    code_pins = {}
    for rel, v in sorted(prov_now.items()):
        if rel.endswith(".py"):
            role = rel.split("/")[-1] if "gg-common-native84" in rel else "upstream " + rel.split("/")[-1]
            if role in code_pins:
                role = f"{role} ({len(code_pins)})"
            code_pins[role] = v["sha256"]
    code_pins["fitK.py"] = f"{post} (amended; used for spin84 only)"
    private = {"producer_milestone": MILESTONES["producer"][1], "cluster_milestone": MILESTONES["cluster"][1],
               "review_milestone": MILESTONES["independent"][1],
               "fit84.pkl": sha(d / "fit/fit84.pkl"), "spin84.pkl": sha(d / "fit/spin84.pkl"),
               "top84.json": sha(d / "out/top84.json"), "top84-coefficients.json.gz": sha(d / "out/top84-coefficients.json.gz"),
               "spin84.json": sha(d / "out/spin84.json"), "census84.json": sha(d / "census/census84.json"),
               "provenance.json (producer)": sha(d / "provenance.json"),
               "provenance-inputs.json (producer, overwritten after the spin amendment)": sha(d / "provenance-inputs.json"),
               "provenance-inputs-attempt1.json (producer)": sha(d / "provenance-inputs-attempt1.json"),
               "basis.m (arXiv:2312.08131v2 anc/T1)": BASIS_SHA}
    for k in ("fit84.pkl", "spin84.pkl", "top84.json", "top84-coefficients.json.gz", "spin84.json", "provenance.json"):
        assert ms["provenance"][("fit/" if k.endswith(".pkl") else "out/" if k != "provenance.json" else "") + k] == \
            private[k if k != "provenance.json" else "provenance.json (producer)"], k
    end = {}
    for line in (camp / REVIEW / "hashes-end.txt").read_text().splitlines():
        h, rel = line.split(None, 1)
        end[rel.strip()] = h
    for rel, key in (("fit/fit84.pkl", "fit84.pkl"), ("fit/spin84.pkl", "spin84.pkl"), ("out/top84.json", "top84.json"),
                     ("out/top84-coefficients.json.gz", "top84-coefficients.json.gz"), ("out/spin84.json", "spin84.json"),
                     ("census/census84.json", "census84.json")):
        assert end[f"gg-common-native84-bTGpZI8A/{rel}"] == private[key], rel
    return {
        "schema": "ttH-common247-native84-provenance-v1",
        "fixtures": fixture_shas,
        "private_sources_pinned": private,
        "code_by_product": {
            "fit84.pkl (column 16, 152 functions)": {
                "fitK.py": pre, "chainK.py": chain_k,
                "statement": ("produced by the pre-amendment fitK.py (recorded in the producer's provenance-inputs-attempt1 "
                              "and its staging receipts). That version is not kept in the native-84 directory; a "
                              f"byte-identical copy (same SHA-256) {'exists' if pre_copy else 'does NOT exist'} in a "
                              "sibling producer directory. The producer's provenance-inputs.json was overwritten after the "
                              "spin amendment and lists the amended fitK.py for every product, which is wrong for fit84. "
                              "fit84 was validated independently of fitK.py by the review's fresh-prime evaluations "
                              "(2128/2128) and is re-checked here against them")},
            "spin84.pkl (columns 19 and c', 114 functions)": {
                "fitK.py": post, "chainK.py": chain_k,
                "statement": ("produced by the amended fitK.py (a fail-fast row-key precheck) from the rerun job, with the "
                              "amended total-only spin rows of source 119; the amendment changed no number of the main fit")},
        },
        "chain_inputs_by_file": dict(sorted(inputs.items())),
        "chain_inputs_by_configuration": CFG_ROLES,
        "public_digest_pins_requested": {"files": sorted(requested) + ["sec.py"],
                                         "sec.py": code_pins["upstream sec.py"],
                                         "statement": ("rows246, plan214, plan87, every k-alt input, the five new plans "
                                                       "118/116/86/85/84 and their -alt variants, the amended total-only "
                                                       "rows119-spinT and sec.py, by file name and SHA-256; the files stay "
                                                       "private")},
        "private_code_pins": code_pins,
        "public_row_union": public_union(parent),
        "cluster_jobs_utc": {
            "allocation": "cost-free (the scheduler reports no charge); account, partition and node names not recorded here",
            "pilot_attempt_1": {"job": "24748569", "submitted": "2026-12-09T17:16:50Z",
                                "result": "failed after 9 s on a staging omission (a module missing from the manifest); no computation"},
            "pilot": {"job": "24748651", "submitted": "2026-12-09T17:19:49Z", "completed": "2026-12-09T17:29:22Z",
                      "wall": "8:19", "cpus": 4, "cgroup_peak_GB": 5.96},
            "full": {"job": "24748793", "submitted": "2026-12-09T17:29:22Z", "cancelled": "2026-12-10T02:48:44Z",
                     "elapsed_at_cancel": "9:14:49", "cpus": 16, "memory_reserved": "96G",
                     "stages": "s00..s61 complete (fit 15126 s, cgroup peak 43.5 GB); s70 spin crash-looped in a pool "
                               "initializer (spin rows of source 119 carried induced and total keys) and was cancelled; "
                               "about 4.1 h of the job were lost (cost-free)"},
            "spin_rerun": {"job": "24776120", "start": "2026-12-10T02:49:23Z", "end": "2026-12-10T06:02:55Z",
                           "elapsed": "3:13:32", "cpu_time": "1-00:59:46", "cpus": 16, "memory_reserved": "96G",
                           "max_rss_bytes": 27324627 * 1024, "stage": "s70 spin fit only (11604 s), after amend 1"},
            "fetch": {"utc": "2026-12-10T06:05:30Z", "files_verified": "28/28"},
            "note": ("the scheduler accounting prints local CET (UTC+1) without a zone suffix: spin rerun "
                     "2026-12-10T03:49:23 .. 07:02:55 local = the UTC times above; other times are from the record's own "
                     "UTC history and attempts log")},
        "timestamps_utc": {"producer_milestone": ms["utc"] + ("" if ms["utc"].endswith("Z") else "Z"),
                           "review_criteria_frozen": "2026-12-10T07:45Z",
                           "review_milestone": json.loads((camp / MILESTONES["independent"][0]).read_text())["utc"]},
        "costs_kept_separate": {
            "producer_local": ms["costs"]["local_plans"],
            "producer_cluster": ("pilot 4 CPUs 8:19 (5.96 GB); full job 16 CPUs (fit 15126 s, 43.5 GB; cancelled at the "
                                 "spin stage after 9:14:49); spin rerun 16 CPUs 3:13:32 (spin fit 11604 s, 29.7 GB); "
                                 "cost-free allocation"),
            "independent_review_local": ("about 900 s of driver and solver runs, about 1200 s lost to a faulty solver run "
                                         "of its own (killed by its timeout) and a rank-4 solver run stopped unfinished after "
                                         "40 CPU-min; at most two single-thread workers; no cluster job"),
            "release": "measured on the clean archive; see clean-replay.json"},
        "private_defects_not_edited": [
            "the producer's provenance-inputs.json was overwritten after the spin amendment and names the amended fitK.py "
            "for every product; corrected here per product",
            "the producer milestone, README and summary give a stale coverage (22/36 -> 24/36); recounted here from Git",
            "the cluster record carries a stale job kind next to the spin-rerun job id, a refresh command naming the failed "
            "pilot, unlabelled local scheduler times, thread and account labels, and a check file with an absolute cluster "
            "path containing the user name; none of it is shipped",
            "the producer's replay script needs a package runner, a temporary directory and four private sibling "
            "directories; it is not shipped (release.py is the verifier)",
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
