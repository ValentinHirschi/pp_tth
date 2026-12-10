"""Steward-side extraction of the public native-100 (T1[9], T1[10]) fixtures from the frozen, private campaign.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) coefficients of the complete grouped native-247 row on the two raw directions
                           X100 = T1[9]/eps^2 and Y100 = T1[10]/eps^2 (column 16 total and induced, both flavours; the
                           spin / orientation columns: n_l^0 and n_l^1 column 19 and c' column 1, total kind), the
                           intermediate functions of the same chain that released packages also carry (A/B 244, 229, 117
                           = UNIT/DOT3, X/Y 228, X101), the CRT prime lists, heights and degrees
    ledger.json.gz         EXTRACT of the independent review's fresh-field evaluations (its own driver, primes and
                           regulators that no producer record uses): complete-class values of every shipped function and
                           the single-source shares of X100 and Y100, two 247 orderings, two plan sets
    paper-tables.json      the literal T1 propagators and all 111 literal basis.m rows of arXiv:2312.08131v2
    producer.json          EXTRACT of the producer's own numbers and check summaries (comparison only)
    review.json            EXTRACT of the independent reviewer's numbers and statements (comparison / disclosure only)
    provenance.json        digests of every private source, the chain inputs by role, cluster jobs in UTC, the public
                           row union counted from Git objects at the release parent, costs kept separate

were cut from the read-only campaign directories.  It needs the untracked campaign tree and the repository, passed
explicitly:

    python3 -B -I reduction/sector247_common_native100/build.py --campaign CHECKS_DIR --parent COMMIT [--output-dir DIR]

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
from datetime import datetime, timedelta, timezone
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
Q = "100"
PROD = "native-campaign/gg-common-native100-H5le9YJz"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW = f"{PM}/gg-common-native100-independent-20261210T0731Z"
ORACLE = "oracle/two-loop/2312.08131v2"
MILESTONES = {
    "producer": (f"{PM}/milestones/gg-common-native100.json",
                 "46b49f62bb99d7f07f2d101bfde4a5b75acd9d655bce15b2e7229b5f31446d00"),
    "cluster": (f"{PM}/milestones/gg-common-native100-cluster.json",
                "c63c67c518df1bf8e766463affdd93dfc7dae9a468ad214310fdf8589a2a2206"),
    "independent": (f"{PM}/milestones/gg-common-native100-independent.json",
                    "2ba3adc390c2d9cb9ee3fced746f305d3b4b8e385e5429358abeb24eb1ba8d06"),
}
BASIS_SHA = "fa7168145d785bdf970283720fc45a851d102572af2122be3756d788c86106a4"
TARGET_NAMES = ("X100", "Y100")
OVERLAP_NAMES = ("A244", "B244", "A229", "B229", "A117", "B117", "X228", "Y228", "X101")
NAMES = TARGET_NAMES + OVERLAP_NAMES
REVIEW_RUNS = {"A_k_default": "run-A-k-default.json", "B_kalt_alternate_plans": "run-B-kalt-alt.json",
               "C1_k_default": "run-C1-k.json", "C2_k_default": "run-C2-k.json",
               "C3_kalt_alternate_plans": "run-C3-kalt.json", "C4_kalt_alternate_plans": "run-C4-kalt.json"}
CET = timezone(timedelta(hours=1))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frac_list(xs):
    return [str(Fraction(x)) for x in xs]


def numeric_leaves(o, out):
    if isinstance(o, dict):
        for v in o.values():
            numeric_leaves(v, out)
    elif isinstance(o, list):
        for v in o:
            numeric_leaves(v, out)
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        out.append(o)
    return out


def pick(src, keys):
    out = {k: src[k] for k in keys}
    assert numeric_leaves(out, []) == numeric_leaves({k: src[k] for k in keys}, [])
    return out


# ---------------------------------------------------------------------------------------------- coefficients
def coefficient_fixture(camp):
    d = camp / PROD
    rec, fits = {}, {}
    main = pickle.load(open(d / "fit/fit100.pkl", "rb"))       # trusted: the producer's own frozen product (plain data)
    spin = pickle.load(open(d / "fit/spin100.pkl", "rb"))
    for fit, tag in ((main, "main"), (spin, "spin")):
        for k, (num, den) in fit["rec"].items():
            if len(k) != 3:                                      # alpha245 / beta245: not shipped (no public counterpart)
                assert k[1] in ("alpha245", "beta245"), k
                continue
            (f, col, kind, part), cls, name = k
            assert cls == "all" and name in NAMES, k
            fl = "cprime" if f == "cp^0" else f
            r = rec.setdefault(f"{Q}|{fl}|{col}|{kind}|{name}", {})
            r["re" if part == 0 else "im"] = [frac_list(num), frac_list(den)]
        j = json.loads((d / f"fit/{'fit' if tag == 'main' else 'spin'}100.json").read_text())
        fits[tag] = {
            "crt_primes": [str(p) for p in fit["primes"]],
            "stability_primes": [str(p) for p in j["stability_primes_beyond_crt"]],
            "fresh_primes": [str(p) for p in fit["fresh"]], "fresh_primes_pass": j["fresh_primes"],
            "columns": list(fit["cols"]), "fit_points_per_prime": fit["NFIT"], "holdout_points_per_prime": fit["NHOLD"],
            "functions_in_fit": j["functions"], "recorded_crt_bits": j["crt_bits"], "recorded_max_degrees": j["max_degrees"],
            "functions_shipped": sum(1 for k in fit["rec"] if len(k) == 3),
            "functions_not_shipped": sorted({f"{k[1]}" for k in fit["rec"] if len(k) != 3}),
            "max_height_bits_all_functions": max(max(abs(Fraction(x).numerator), Fraction(x).denominator).bit_length()
                                                 for nd in fit["rec"].values() for x in nd[0] + nd[1])}
    # the producer's own X/Y fixture must be the same rational functions
    fx = json.loads(gzip.decompress((d / "out/top100-coefficients.json.gz").read_bytes()))
    n = 0
    for key, v in fx["rows"].items():
        _, f, col, kind, cls = key.split("|")
        for name in TARGET_NAMES:
            for part in ("re", "im"):
                a = rec[f"{Q}|{f}|{col}|{kind}|{name}"][part]
                b = v[f"{name[0]}_{part}"]
                assert [[Fraction(x) for x in y] for y in a] == [[Fraction(x) for x in y] for y in b], (key, part)
                n += 1
    assert n == 16, n
    cfg = json.loads((d / "cfg/cfg100.json").read_text())
    chain = {c["sector"]: c["basis"] for c in cfg["chain"]}
    masters = {"target": [list(m) for m in main["masters"][Q]],
               "mid": {k: [list(m) for m in v] for k, v in main["mid_masters"].items()},
               "chain_sources": list(main["sources"]),
               "chain_order": [c["sector"] for c in cfg["chain"]],
               "raw_directions": {"X100": chain["100"]["X100"], "Y100": chain["100"]["Y100"]},
               "intermediate_directions": {"228": chain["228"], "101": chain["101"],
                                           "244": "unit+dot3", "229": "unit+dot3", "117": "unit+dot3"}}
    assert main["masters"] == spin["masters"] and main["mid_masters"] == spin["mid_masters"]
    return {
        "schema": "ttH-common247-native100-exact-coefficients-v1",
        "convention": ("top(native 100) = A * X100 + B * Y100 on the fixed archived 500 GeV crossed paper chart (m_t = 1); "
                       "X100 = (1 + u) W76 = T1[9] / eps^2 and Y100 = 2 W76 - u W36 = T1[10] / eps^2 with u = qsq + v23, "
                       "W76 = native 100 (D3 D6 D7) with D7 and D6 dotted, W36 = with D3 and D6 dotted. Records hold (re, im) "
                       "of each coefficient as exact [numerator, denominator] lists ascending in eps. Key "
                       "target|flavour|column|kind|function; flavour n_l^1 = D0937+D0939, n_l^0 = D0496, cprime = c' "
                       "chain; column 16 = Born route A central value, 19 = n_l^1 D0939-D0937 orientation / n_l^0 packed "
                       "2c'+3c'eps, cprime column 1 = c'. Kind total = all weighted 247 words, induced = eight-line "
                       "upper-row tails; direct = total - induced is formed exactly by the replay (column 16 only; the "
                       "spin fit is total kind). Only the complete grouped class is shipped. A/B 244, 229, 117 (UNIT, "
                       "DOT3), X/Y 228 and X101 are intermediate functions of the same chain, shipped only for the exact "
                       "identity with the released packages; alpha/beta 245 are not shipped."),
        "native_masters": masters,
        "fits": fits,
        "records": dict(sorted(rec.items())),
    }


# ---------------------------------------------------------------------------------------------- review ledger extract
def ledger_fixture(camp):
    r = camp / REVIEW
    out = {"schema": "ttH-common247-native100-fresh-field-ledger-v1",
           "note": ("EXTRACT of the independent review's fresh-field evaluations: its own driver (sources from the nf247 "
                    "rows, dynamic routing, rotation, Gauss-Jordan, Horner) on the shared lap247 engine and stored plan IBP "
                    "systems, at primes and regulators that appear in no producer record. Key repr((flavour, column, kind, "
                    "part), class, function) -> value mod prime; class 'all' = complete row, 'fromS' = single-source "
                    "share (X100/Y100 only). The review's alpha/beta 245 values and its plan internals are not shipped."),
           "runs": {}}
    for tag, name in REVIEW_RUNS.items():
        j = json.loads((r / name).read_text())
        pts = {}
        for p, by in j["points"].items():
            for x, vals in by.items():
                keep = {}
                for k, v in vals.items():
                    key, cls, fn = ast.literal_eval(k)
                    if fn not in NAMES or (cls != "all" and fn not in TARGET_NAMES):
                        continue
                    keep[k] = v
                pts.setdefault(p, {})[x] = keep
        fc = j["fit_compare"]
        out["runs"][tag] = {"source_file_sha256": sha(r / name), "ordering": "k" if "_k_" in f"_{tag}_" else "kalt",
                            "processing_order": j["order"], "sources": j["sources"],
                            "fit_compare_recorded": {k: {"compared": v["compared"], "equal": v["equal"]}
                                                     for k, v in fc.items() if k in NAMES},
                            "points": pts}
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
        "schema": "ttH-common247-native100-paper-tables-v1",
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
    top = json.loads((d / "out/top100.json").read_text())
    spin = json.loads((d / "out/spin100.json").read_text())
    cen = json.loads((d / "census/census100.json").read_text())
    ms = json.loads((camp / MILESTONES["producer"][0]).read_text())
    keep = ("laurent_complex_s4", "s4_minus_s0_complex_max", "propagated_T1_bound_complex", "missing_T1_weights_beyond_4",
            "born_GeV_minus2_s4", "born_GeV_minus2_s0", "born_finite_exp_2gammaE_s4", "born_finite_exp_2gammaE_s0",
            "born_s4_minus_s0_max", "born_bound_finite", "born_by_direction_s4")

    def born(doc):
        return {col.split("|")[1]: {kind: pick(e, keep) for kind, e in by["all"].items()} for col, by in doc["columns"].items()}

    controls = {}
    for name in ("bank", "uncrossed", "flipX", "flipY", "rowswap"):
        j = json.loads((d / f"controls/ctl-{name}.json").read_text())
        controls[name] = {col.split("|")[1]: {kind: pick(e, ("born_GeV_minus2_s4", "born_finite_exp_2gammaE_s4"))
                                              for kind, e in by["all"].items()} for col, by in j["columns"].items()}
    scal = {}
    for name in ("scalar100", "scalar100-s0", "scalar100-rejected-minus", "scalar100-rejected-uncrossed",
                 "scalar100-s0-rejected-minus"):
        j = json.loads((d / f"controls/{name}.json").read_text())
        scal[name] = {k: j[k] for k in j if k in ("check", "Qsq_variant", "q_plus_v23", "cauchy_points", "radius",
                                                  "max_scaled_diff_weights_le_4")}
    routing = {}
    for name in ("routing100", "routing100-kalt"):
        j = json.loads((d / f"checks/{name}.json").read_text())
        routing[name] = j["words_routed_upstream_to_sector_class_all_summed_over_keys"]
    checks = d / "checks"
    groups = {}
    for name in ("x-main", "x-alt", "x-kalt", "x-kalt-defaultplans", "x-order"):
        j = json.loads((checks / f"{name}.json").read_text())
        g = j["groups"]
        groups[name] = {"mutate": j["mutate"], "primes": j["primes"], "eps": j["eps"], "error": j.get("error"),
                        "compared": sum(v["compared"] for v in g.values()), "equal": sum(v["equal"] for v in g.values()),
                        "groups": len(g)}
    negs = {}
    for p in sorted(checks.glob("neg-*.json")):
        j = json.loads(p.read_text())
        g = j["groups"]
        t = {k: v for k, v in g.items() if k.endswith(("X100", "Y100"))}
        negs[p.stem] = {"mutate": j["mutate"], "error": j.get("error"),
                        "target_cells_equal": f"{sum(v['equal'] for v in t.values())}/{sum(v['compared'] for v in t.values())}"
                        if t else None}
    poles = {}
    for name in ("poles-main", "poles-kalt"):
        j = json.loads((checks / f"{name}.json").read_text())
        poles[name] = {k: j[k] for k in ("prime", "points", "holdouts", "holdout_failures",
                                         "sum_of_shares_equals_all_laurent_coeffs", "lowest_order_over_all_keys") if k in j}
    ka = {p.stem: {k: json.loads(p.read_text())[k] for k in ("compared", "equal", "order", "planset", "passed")}
          for p in sorted(checks.glob("ka231-*.json"))}
    out = {"schema": "ttH-common247-native100-producer-reference-v1",
           "note": ("EXTRACT of the producer's own numbers (decimal strings as printed by the producer, 16 significant "
                    "digits) and check summaries; used only for comparison by release.py."),
           "born_column16": born(top), "spin": {k: v for k, v in spin.items() if k not in ("spin_fit", "target")},
           "contraction_controls": controls, "closed_form_controls": scal, "routing": routing,
           "fresh_field_runs": groups, "negatives": negs, "share_poles": poles, "mask231_ledger": ka,
           "census": {"sources": cen.get("sources", ms["census"]["sources"]),
                      "nf247_masks_containing_100": ms["census"]["nf247_masks_containing_100"],
                      "non_sources_proof": ms["census"]["non_sources_proof"],
                      "directed_feeds": ms["census"]["directed_feeds_from_existing_plans"],
                      "master_free_intermediates": ms["census"]["master_free_intermediates"],
                      "master_intermediates": ms["census"]["master_intermediates"]},
           "literal_basis_checks": ms["literal_basis"]["checks"],
           "milestone_checks": {k: v for k, v in ms["checks"].items() if k != "exact_identity_other_fits"},
           "milestone_spin_orientation": ms["result"]["spin_orientation_finite"],
           "milestone_orders": ms["result"]["orders"],
           "corrected_wording": {
               "third_master_source": ("the producer called the native planar bank a 'third master source'; it is built "
                                       "from the s0 boundary and is a transport-route check (s0 lineage), not an "
                                       "independent master source"),
               "amplification": ("the producer wrote that a common numerator bias is amplified about 165x in the n_l^1 "
                                 "exp total; a bias common to all classes only rescales the total, the ~165x applies to "
                                 "a class-specific (induced vs direct) bias")}}
    return out


# ---------------------------------------------------------------------------------------------- review extract
# Private fits are labelled by role only; the in-review sibling lanes are lettered in order of appearance and never
# named here.
KNOWN_FIT_LABELS = {"fit228": "private sibling fit A (the four-line 228 campaign)",
                    "fit101": "private fit of the released T1[17]/T1[22] campaign"}


def private_fit_label(key, seen):
    m = re.search(r"\bfit(\d+)\b", key)
    assert m, key
    known = KNOWN_FIT_LABELS.get(m.group(0))
    if known:
        return known
    seen.setdefault(m.group(1), "BCDEFG"[len(seen)])
    return f"private sibling fit {seen[m.group(1)]} (in review)"


def review_reference(camp):
    r = camp / REVIEW
    ind = json.loads((camp / MILESTONES["independent"][0]).read_text())
    res = ind["results"]
    sunset = json.loads((r / "sunset_rv_hp.json").read_text())
    rc = json.loads((r / "recontract_rv.json").read_text())
    ov = json.loads((r / "overlap_rv.json").read_text())
    overlaps, seen = {}, {}
    for k, v in ov.items():
        label = private_fit_label(k, seen) if k.startswith("private ") else k
        overlaps[label] = {"compared": v["compared"], "equal": v["equal"]}
    c4 = {k: v for k, v in res["C4_overlaps"].items() if k.startswith(("public", "mask231"))}
    c4["private_sibling_fits"] = "four private fits share functions with fit100: every shared function equal (240/240)"
    out = {"schema": "ttH-common247-native100-review-reference-v1",
           "note": ("EXTRACT of the independent reviewer's numbers and statements (comparison and disclosure only; nothing "
                    "here is an input of the published values). The reviewer worked in a fresh context on a different "
                    "account, wrote and hashed its criteria before opening producer results, and re-derived the literal "
                    "basis, the routing lattice, the closed-form sunset and the contraction without producer code."),
           "verdict": ind["verdict"], "failed_or_unmet_first": ind["failed_or_unmet_first"],
           "objections": ind["objections"], "release_gates": ind["release_gates"],
           "criteria_written_before_results": ind["criteria"]["written_before_results"],
           "blindness": ind["criteria"]["blindness"], "conventions": ind["conventions"],
           "C1_closed_form_sunset": {k: v["cmp"] for k, v in sunset.items()},
           "C1_u_exact": res["C1_basis"]["u_exact"],
           "C2_routing": res["C2_routing"],
           "C3_exactness": {k: res["C3_exactness"][k] for k in ("fresh_unused_primes", "pilot_k_default",
                                                                 "A_k_default_4p_x_4eps", "B_kalt_altplans_3p_x_4eps",
                                                                 "ordering_independence_all_vs_shares", "crt_margin_bits",
                                                                 "max_degree_num_den", "own_plan_100",
                                                                 "closed_form_check_of_sector100_plans", "corrective_job")},
           "C4_overlaps": c4, "overlaps_by_fixture": overlaps,
           "C5_numbers_GeV-2": res["C5_numbers_GeV-2"],
           "C5_recontraction_by_direction": rc["results"],
           "C6_spin_finite_GeV-2": res["C6_spin_finite_GeV-2"],
           "C7_coverage": res["C7_coverage"],
           "C8_records": {k: v for k, v in res["C8_records"].items() if k != "jobs"},
           "sources_private_pinned": {"review_milestone": MILESTONES["independent"][1],
                                      "REVIEW_REPORT.md": sha(r / "REVIEW_REPORT.md"),
                                      "CRITERIA.md": sha(r / "CRITERIA.md"),
                                      "sunset_rv_hp.json": sha(r / "sunset_rv_hp.json"),
                                      "recontract_rv.json": sha(r / "recontract_rv.json"),
                                      "overlap_rv.json": sha(r / "overlap_rv.json")}}
    assert ind["reviewed"]["handoff_sha256"] == MILESTONES["producer"][1]
    assert ind["reviewed"]["cluster_record_sha256"] == MILESTONES["cluster"][1]
    return out


# ---------------------------------------------------------------------------------------------- provenance
def cet_to_utc(s):
    return datetime.fromisoformat(s).replace(tzinfo=CET).astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def public_union(parent):
    def show(path):
        return subprocess.run(["git", "-C", str(REPO), "show", f"{parent}:{path}"], capture_output=True, text=True,
                              check=True).stdout

    def blob(path):
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", f"{parent}:{path}"], capture_output=True, text=True,
                              check=True).stdout.strip()

    pk = {}
    j = json.loads(show("reduction/sector247_common_five_line/projections.json"))
    pk["reduction/sector247_common_five_line/projections.json"] = (
        sorted(r for t in j["targets"].values() for r in t["T1_rows"]), "targets[*].T1_rows")
    j = json.loads(show("reduction/sector247_common_four_line/projections.json"))
    m = re.search(r"onto T1\[(\d+),(\d+)\] and T1\[(\d+),(\d+)\]", j["scope"])
    pk["reduction/sector247_common_four_line/projections.json"] = (sorted(map(int, m.groups())),
                                                                    "scope 'onto T1[a,b] and T1[c,d]'")
    j = json.loads(show("reduction/sector247_common_native165/projections.json"))
    pk["reduction/sector247_common_native165/projections.json"] = (sorted(j["structure"]["T1_rows"]), "structure.T1_rows")
    j = json.loads(show("reduction/sector247_common_native23_86/projections.json"))
    pk["reduction/sector247_common_native23_86/projections.json"] = (
        sorted(r for t in j["structure"]["targets"].values() for r in t["T1_rows"]), "structure.targets[*].T1_rows")
    j = json.loads(show("reduction/sector247_common_native149_101/projections.json"))
    pk["reduction/sector247_common_native149_101/projections.json"] = (
        sorted(r for t in j["structure"]["targets"].values() for r in t["T1_rows"]), "structure.targets[*].T1_rows")
    t = show("reduction/sector247_feed/README.md")
    assert re.search(r"Fixed T1\[78\]\+T1\[79\] contribution", t)
    pk["reduction/sector247_feed/README.md"] = ([78, 79], "literal 'Fixed T1\\[78\\]\\+T1\\[79\\] contribution'")
    t = show("reduction/sector245_feed/README.md")
    assert re.search(r"T1\[85\] and T1\[86\]", t)
    pk["reduction/sector245_feed/README.md"] = ([85, 86], "literal 'T1\\[85\\] and T1\\[86\\]'")
    rows = sorted({r for v, _ in pk.values() for r in v})
    subject = subprocess.run(["git", "-C", str(REPO), "log", "-1", "--format=%s", parent], capture_output=True, text=True,
                             check=True).stdout.strip()
    return {"parent": subprocess.run(["git", "-C", str(REPO), "rev-parse", parent], capture_output=True, text=True,
                                     check=True).stdout.strip(),
            "parent_subject": subject,
            "packages": {p: {"rows": v, "how": how, "blob": blob(p)} for p, (v, how) in sorted(pk.items())},
            "public_rows_at_parent": rows, "public_count_at_parent": len(rows),
            "statement": ("counted from the Git objects at the parent (tracked projections and READMEs of the released "
                          "native-247 packages); private or in-review work is never counted")}


def provenance(camp, parent, fixture_shas):
    d = camp / PROD
    cl = json.loads((camp / MILESTONES["cluster"][0]).read_text())
    ms = json.loads((camp / MILESTONES["producer"][0]).read_text())
    cfg_main = json.loads((d / "cfg/cfg100.json").read_text())
    cfg_spin = json.loads((d / "cfg/cfg100-spinT.json").read_text())

    def resolve(rel, base):
        return (d / base / rel).resolve()

    chain = {}
    for tag, cfg in (("main", cfg_main), ("spin", cfg_spin)):
        for s, v in cfg["sources"].items():
            chain[f"{tag}: source {s} plan"] = sha(resolve(v["plan"], "cfg"))
            chain[f"{tag}: source {s} rows"] = sha(resolve(v["rows"], "cfg"))
        for c in cfg["chain"]:
            chain[f"{tag}: sector {c['sector']} plan"] = sha(resolve(c["plan"], "cfg"))
    sacct = {r["jobid"]: r for r in cl["latest"]["sacct"]}
    full = sacct["24752529"]
    private = {"producer_milestone": MILESTONES["producer"][1], "cluster_milestone": MILESTONES["cluster"][1],
               "review_milestone": MILESTONES["independent"][1],
               "fit100.pkl": sha(d / "fit/fit100.pkl"), "spin100.pkl": sha(d / "fit/spin100.pkl"),
               "top100.json": sha(d / "out/top100.json"), "top100-coefficients.json.gz": sha(d / "out/top100-coefficients.json.gz"),
               "spin100.json": sha(d / "out/spin100.json"), "census100.json": sha(d / "census/census100.json"),
               "provenance.json (producer)": sha(d / "provenance.json"),
               "basis.m (arXiv:2312.08131v2 anc/T1)": BASIS_SHA}
    assert private["fit100.pkl"] == ms["fit"]["sha256"] and private["spin100.pkl"] == ms["fit"]["spin"]["sha256"]
    assert private["top100.json"] == ms["pins"]["out_top100"]
    assert private["top100-coefficients.json.gz"] == ms["pins"]["out_coefficients"]
    assert ms["pins"]["provenance"].endswith(private["provenance.json (producer)"])
    assert private["spin100.json"] == ms["pins"]["out_spin100"]
    # every pinned producer file is byte-identical to the review's end-of-review hash list
    end = {}
    for line in (camp / REVIEW / "hashes-end-producer.txt").read_text().splitlines():
        h, rel = line.split(None, 1)
        end[rel.strip()] = h
    for rel, key in (("./fit/fit100.pkl", "fit100.pkl"), ("./fit/spin100.pkl", "spin100.pkl"), ("./out/top100.json", "top100.json"),
                     ("./out/top100-coefficients.json.gz", "top100-coefficients.json.gz"), ("./out/spin100.json", "spin100.json"),
                     ("./census/census100.json", "census100.json"), ("./provenance.json", "provenance.json (producer)")):
        assert end[rel] == private[key], rel
    return {
        "schema": "ttH-common247-native100-provenance-v1",
        "fixtures": fixture_shas,
        "private_sources_pinned": private,
        "private_chain_inputs_by_role": dict(sorted(chain.items())),
        "public_row_union": public_union(parent),
        "cluster_jobs_utc": {
            "allocation": "cost-free (the scheduler reports no charge); account, partition and node names not recorded here",
            "pilot": {"job": "24750419", "submitted": "2026-12-09T17:57:44Z", "completed_by": "2026-12-09T18:28:21Z",
                      "wall": "30:16", "cpus": 8, "cgroup_peak_GB": 5.7,
                      "scope": "plans, static coverage, routing, probe, known answers; stopped after the known answers by design"},
            "full": {"job": full["jobid"], "start": cet_to_utc(full["start"]), "end": cet_to_utc(full["end"]),
                     "elapsed": full["elapsed"], "cpu_time": full["totalcpu"], "cpus": int(full["alloccpus"]),
                     "memory_reserved": full["reqmem"], "cgroup_peak_bytes": 29808922624,
                     "stage_walls_s": cl["stage_costs_full_s"]},
            "corrective": {"job": "24767984", "start": "2026-12-10T00:36:24Z", "end": "2026-12-10T00:41:05Z",
                           "elapsed": "4:46", "cpus": 4,
                           "reason": ("the full job's cross-check stages s43/s44 passed the primes and regulators in the "
                                      "MUTATE slot of the producer's cross-check script, aborted with ValueError and still "
                                      "exited 0 (the script records the exception and returns 0); the corrective job reran "
                                      "them with the intended arguments: k-alt rows with default plans 208/208 and the "
                                      "other processing order 1248/1248")},
            "note": ("the scheduler accounting prints local CET (UTC+1) without a zone suffix: full job "
                     f"{full['start']} .. {full['end']} local = the UTC times above; stage times are from the job's own "
                     "UTC attempts log")},
        "timestamps_utc": {"cluster_staged": cl["run"]["staged_utc"], "outputs_fetched_and_verified": cl["fetch"]["utc"],
                           "producer_milestone": ms["utc"], "review_started": "2026-12-10T07:31Z",
                           "review_milestone": json.loads((camp / MILESTONES["independent"][0]).read_text())["utc"]},
        "costs_kept_separate": {
            "producer_local": ms["resources"]["local"],
            "producer_cluster": "pilot 8 CPUs 30:16 (peak 5.7 GB); full 16 CPUs 5:52:04 elapsed, 31:06:06 CPU (fit 10672 s, "
                                "spin 7892 s, peak 29.8 GB); corrective 4 CPUs 4:46; cost-free allocation",
            "independent_review_local": ("single-threaded local runs, no cluster job; two own sector-100 plan discoveries "
                                         "stopped at 30 CPU-min each"),
            "release": "measured on the clean archive; see clean-replay.json"},
        "private_defects_not_edited": [
            "the cluster milestone names a workstation host although it states that none is recorded; it is kept "
            "byte-identical, not shipped, and no host name appears in this package",
            "the cluster milestone prints the scheduler start/end in local CET without a zone suffix; converted to UTC here",
            "60 producer files (fetched logs, check outputs and cluster scripts) embed absolute remote paths containing the "
            "user name; none of them is shipped (only numbers and short statements are extracted)",
            "the producer's cross-check script exits 0 on an exception; the two affected stages carry stage markers "
            "although they aborted; it is not shipped and the corrective job's outputs are what count",
            "the producer milestone calls the native planar bank a 'third master source' and says a 'common numerator "
            "bias' is amplified about 165x; corrected here (transport-route check with s0 lineage; class-specific bias)",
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
