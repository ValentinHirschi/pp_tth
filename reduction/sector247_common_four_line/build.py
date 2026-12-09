"""Steward-side extraction of the public common-247 four-line fixtures from the frozen campaign products.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) top-level coefficients of the grouped class on the raw directions X, Y
    paper-tables.json      literal T1 basis.m rows 18, 19, 25, 26 and the roots.m radicands used by the contraction
    producer.json          the producer's own Born numbers, fit and plan records (comparison only)
    review.json            the independent review's numbers and receipts (comparison and evidence only)
    spin-coefficients.json.gz  every exact Q(eps) function of the two spin/orientation chain fits (columns 19 and c'),
                           and the producer's fresh-prime smoke evaluations of the 212 fit (cross-check fixture)
    spin.json              the producer's spin/orientation numbers, fit receipts and cross-check receipts

were cut from the read-only campaign directories.  It needs the untracked campaign tree, passed explicitly:

    python -B -I reduction/sector247_common_four_line/build.py --campaign /path/to/checks [--output-dir DIR]

The producer fitted only the grouped class 'all' (CHAIN_SHARES=0): single-daughter shares exist only as evaluated
fresh-field cells inside the independent review and are not exported.
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRODUCER = "native-campaign/gg-common-lower-YCXvWH4s"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW_DIR = f"{PM}/common-247-four-line-independent-SsRvFsoh"
REVIEW = f"{PM}/milestones/common-247-four-line-independent.json"
REVIEW_SHA = "e70c4dc797705465675e131202a62e19b4e40ccccf1a781881aaa31a40dd4142"
HANDOFF = f"{PM}/milestones/gg-common-lower.json"
# native target -> (T1 sector, (X row, Y row))
TARGETS = {212: (86, (18, 19)), 228: (150, (25, 26))}
ROOTS = ("sqrtG5", "sqrtG2", "sqrtC1")
FLAVOURS = ("n_l^1", "n_l^0")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rel(camp, p):
    return "checks/" + str(Path(p).resolve().relative_to(camp))


def basis_rows(text):
    text = re.sub(r"\(\*.*?\*\)", "", text, flags=re.S)
    body = text[text.index("{") + 1:text.rindex("}")]
    items, depth, cur = [], 0, ""
    for ch in body:
        depth += ch in "{[("
        depth -= ch in "}])"
        if ch == "," and depth == 0:
            items.append(" ".join(cur.split()))
            cur = ""
        else:
            cur += ch
    items.append(" ".join(cur.split()))
    return {i: it for i, it in enumerate(items, 1)}


def roots_defs(text):
    text = re.sub(r"\(\*.*?\*\)", "", text, flags=re.S)
    out = {}
    for m in re.finditer(r"(sqrt\w+)\s*->\s*root\[(.*?)\]\s*,\s*(?=sqrt|\n\s*\}|$)", text, flags=re.S):
        out[m.group(1)] = " ".join(m.group(2).split())
    return out


SPIN = "native-campaign/gg-common-lower-replay-spin-1Mp07FBQ"
SPIN_MILESTONE = f"{PM}/milestones/gg-common-lower-replay-spin.json"


def fkey(k):
    """chain record key ((flavour, column, kind, part), *labels) -> 'flavour|column|kind|part|labels'."""
    (f, c, kind, part), *rest = k
    return "|".join([f, str(c), kind, str(part), *rest])


def build_spin(camp, out):
    import pickle
    sd = camp / SPIN
    fix = {"schema": "ttH-common247-four-line-spin-coefficients-v1",
           "convention": ("Exact Q(eps) functions of the producer's spin/orientation chain fits (chainL.py fit loop, "
                          "grouped class 'all', kind 'total' only), key 'flavour|column|kind|part|labels', part 0 = re, "
                          "1 = im, [numerator, denominator] ascending in eps. Columns: n_l^1 19 = D0939 - D0937 "
                          "(route A); n_l^0 19 = packed 2c' + 3c' eps; cp^0 1 = c'. Top-level records "
                          "'...|all|X<Q>', '...|all|Y<Q>' are the coefficients of the raw directions X, Y as in "
                          "coefficients.json.gz; the remaining records are the chain's source (alpha/beta) and mid "
                          "(A/B) functions, shipped for completeness."),
           "targets": {}}
    ref = {"schema": "ttH-common247-four-line-spin-reference-v1",
           "note": "Producer's own spin/orientation numbers and receipts (private replay/spin campaign); comparison only.",
           "targets": {}}
    for T in ("212", "228"):
        pk = sd / f"spin/run{T}/fit/spin{T}.pkl"
        S = pickle.load(open(pk, "rb"))
        fj = json.loads((sd / f"spin/run{T}/fit/spin{T}.json").read_text())
        recs = {fkey(k): [[str(x) for x in n], [str(x) for x in d]] for k, (n, d) in S["rec"].items()}
        entry = {"functions": dict(sorted(recs.items())), "cols": list(S["cols"]), "fresh_primes": [str(p) for p in S["fresh"]],
                 "sources": {rel(camp, pk): sha(pk), rel(camp, sd / f"spin/run{T}/fit/spin{T}.json"):
                             sha(sd / f"spin/run{T}/fit/spin{T}.json")}}
        smoke = sd / "spin/smoke/smokeT212.json"
        if T == "212":
            sm = json.loads(smoke.read_text())
            entry["smoke"] = {"prime": str(sm["prime"]), "eps": sm["eps"],
                              "values": [{fkey(ast_key(k)): str(v) for k, v in vals.items()} for vals in sm["values"]],
                              "source": {rel(camp, smoke): sha(smoke)}}
        fix["targets"][T] = entry
        res = json.loads((sd / f"spin/spin{T}.json").read_text())
        ref["targets"][T] = {
            "result": res,
            "fit": {k: fj[k] for k in ("functions", "crt_primes", "crt_bits", "fresh_primes", "max_degrees")}
                   | {"wall_seconds": round(fj["seconds"]["wall"], 1),
                      "per_prime_mean_seconds": round(fj["seconds"]["per_prime_mean"]["total"], 1),
                      "nproc": 2, "fitter": "private scripts/chainLp.py (fit_loop repair of chainL.py)"},
            "sources": {rel(camp, sd / f"spin/spin{T}.json"): sha(sd / f"spin/spin{T}.json")}}
    ms = json.loads((camp / SPIN_MILESTONE).read_text())
    full = json.loads((sd / "spin/smoke/smoke212.json").read_text())
    sT = json.loads((sd / "spin/smoke/smokeT212.json").read_text())
    sP = json.loads((sd / "spin/smoke/smokeT212-patched.json").read_text())
    same = lambda a, b: sum(1 for i in range(len(b["values"])) for k, v in b["values"][i].items() if a["values"][i].get(k) == v)  # noqa: E731
    ref["cross_checks"] = {
        "row_inputs_cprime_col0_equals_main_nl0_col19": {
            s: json.loads((sd / f"spin/rows{s}-spin.json").read_text())["cprime_col0_equals_main_nl0_col19"]
            for s in ("245", "246", "215", "231")},
        "restricted_total_config_vs_full_12_key_config_cells": [same(full, sT), sum(len(v) for v in sT["values"])],
        "repaired_fit_loop_vs_original_chain_cells": [same(sT, sP), sum(len(v) for v in sP["values"])],
        "selftest_column16_through_spin_path": {
            k: json.loads((sd / "spin/selftest/fake212.json").read_text())["n_l^0" if "0" in k else "n_l^1"][k2][f]
            for k, k2, f in (("n_l^0_finite_raw", "packed_col19|total", "finite_raw"),
                             ("n_l^0_radius_raw", "packed_col19|total", "own_transport_radius_finite_raw"),
                             ("n_l^1_finite_raw", "orientation_D0939_minus_D0937_col19|total", "finite_raw"),
                             ("n_l^1_radius_raw", "orientation_D0939_minus_D0937_col19|total", "own_transport_radius_finite_raw"))},
        "low_worker_repair": {k: ms["low_worker_repair"][k] for k in ("defect", "repair", "known_example_test", "note")},
        "sources": {rel(camp, p): sha(p) for p in (sd / "spin/smoke/smoke212.json", sd / "spin/smoke/smokeT212-patched.json",
                                                  sd / "spin/selftest/fake212.json",
                                                  *(sd / f"spin/rows{s}-spin.json" for s in ("245", "246", "215", "231")))}}
    data = json.dumps(fix, sort_keys=True, separators=(",", ":")).encode()
    (out / "spin-coefficients.json.gz").write_bytes(gzip.compress(data, 9, mtime=0))
    (out / "spin.json").write_text(json.dumps(ref, indent=1, sort_keys=True) + "\n")


def ast_key(text):
    import ast
    return ast.literal_eval(text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path, help="the untracked checks/ directory")
    ap.add_argument("--output-dir", type=Path, default=HERE)
    a = ap.parse_args()
    camp = a.campaign.resolve()
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)
    prod = camp / PRODUCER
    assert sha(camp / REVIEW) == REVIEW_SHA, "independent review receipt changed"

    anc = camp / "oracle/two-loop/2312.08131v2/anc"
    rows = basis_rows((anc / "T1/basis.m").read_text())
    rdefs = roots_defs((anc / "roots.m").read_text())
    wanted = sorted(r for t in TARGETS.values() for r in t[1])
    tables = {
        "schema": "ttH-common247-four-line-paper-tables-v1",
        "source": "arXiv:2312.08131v2 ancillary files anc/T1/basis.m and anc/roots.m (literal row text)",
        "basis_sha256": sha(anc / "T1/basis.m"), "roots_sha256": sha(anc / "roots.m"),
        "definitions": {str(r): rows[r] for r in wanted},
        "radicands": {k: rdefs[k] for k in ROOTS},
    }
    (out / "paper-tables.json").write_text(json.dumps(tables, indent=1, sort_keys=True) + "\n")

    coeff = {"schema": "ttH-common247-four-line-exact-coefficients-v1",
             "convention": ("top(D_Q) = A*X + B*Y on the fixed 500 GeV crossed paper chart, with the raw native "
                            "directions X and Y given literally as dotted native words with Q[eps] coefficients "
                            "('directions'; word = 11 native exponents D1..D8, x, y, z). Each record stores (re, im) of "
                            "A and B as exact [numerator, denominator] coefficient lists ascending in eps. Column 16 "
                            "(Born route A). Classes: total = all weighted native-247 words, induced = eight-line "
                            "upper-row tails; direct = total - induced is formed exactly by the replay. 'combined' = the "
                            "grouped class 'all' of the producer (every contributing parent remainder grouped by label "
                            "before each reduction level); no single-parent share is fitted or shipped."),
             "targets": {}}
    producer = {"schema": "ttH-common247-four-line-producer-reference-v1",
                "note": "Producer's own numbers; used only for comparison by release.py.", "targets": {}}
    for T, (sec, pair) in TARGETS.items():
        fx = prod / f"out/top{T}-coefficients.json.gz"
        F = json.loads(gzip.decompress(fx.read_bytes()))
        cfg_p = prod / f"cfg{T}.json"
        cfg = json.loads(cfg_p.read_text())
        recs = {}
        for key, v in F["rows"].items():
            q, f, col, cls, src = key.split("|")
            assert q == str(T) and src == "all" and col == "16", key
            recs[f"{f}|16|{cls}|combined"] = v
        tgt = cfg["targets"][str(T)]
        coeff["targets"][str(T)] = {
            "native_mask": T, "T1_sector": sec, "T1_rows": list(pair),
            "directions": {"X": tgt["X"], "Y": tgt["Y"]},
            "producer_definitions": F["definitions"][str(T)],
            "native_masters": F["native_masters"][str(T)],
            "contributing_parents": sorted(int(s) for s in cfg["sources"]),
            "mids": {m: sorted(int(x) for x in v["from"]) for m, v in cfg["mid"].items()},
            "records": dict(sorted(recs.items())),
            "sources": {rel(camp, fx): sha(fx), rel(camp, cfg_p): sha(cfg_p)},
        }
        tj = json.loads((prod / f"out/top{T}.json").read_text())
        fj = json.loads((prod / f"fit/fit{T}.json").read_text())
        pj = json.loads((prod / f"plans/plan{T}.json").read_text())
        ref = {}
        for f in FLAVOURS:
            for cls, e in tj["columns"][f"{T}|{f}|16"]["all"].items():
                ref[f"{f}|{cls}|combined"] = {
                    "born_s4": e["born_GeV_minus2_s4"], "born_s0": e["born_GeV_minus2_s0"],
                    "finite_exp_s4": e["born_finite_exp_2gammaE_s4"], "finite_exp_s0": e["born_finite_exp_2gammaE_s0"],
                    "bound_finite": e["born_bound_finite"], "s4_minus_s0_max": e["born_s4_minus_s0_max"],
                    "by_direction_s4": e["born_by_direction_s4"]}
        producer["targets"][str(T)] = {
            "born_column16": ref,
            "fit": {k: fj[k] for k in ("crt_primes", "crt_bits", "functions", "fit_points_per_prime",
                                        "holdout_points_per_prime", "stability_primes_beyond_crt", "fresh_primes",
                                        "max_degrees")} | {"wall_seconds": round(fj["seconds"]["wall"], 1),
                                                           "per_prime_mean_seconds": round(fj["seconds"]["per_prime_mean"]["total"], 1)},
            "target_plan": {k: pj[k] for k in ("sector", "seed_rank", "seed_dots", "extra_seed_families", "seeds",
                                                "equations", "pruned_equations", "masters", "targets", "order",
                                                "normal_form_support_by_mask")}
                           | {"discovery_wall_seconds": round(pj["seconds"]["wall"], 1)},
            "sources": {rel(camp, p): sha(p) for p in (prod / f"out/top{T}.json", prod / f"fit/fit{T}.json",
                                                       prod / f"fit/fit{T}.pkl", prod / f"plans/plan{T}.json",
                                                       prod / f"plans/plan{T}.pkl")},
        }
    hand = json.loads((camp / HANDOFF).read_text())
    producer["handoff"] = {"receipt": f"checks/{HANDOFF}", "sha256": sha(camp / HANDOFF),
                           "verification": hand["verification"], "costs": hand["costs"],
                           "not_established": hand["not_established"], "disjointness": hand["disjointness"]}
    s95 = json.loads((prod / "controls/s95-row18-19.json").read_text())
    producer["s95_control"] = {"max_relative_difference": s95["max_relative_difference"], "passed": s95["passed"],
                               "sha256": sha(prod / "controls/s95-row18-19.json")}
    for name in ("chainL.py", "planL.py", "contractL.py", "replay.sh", "OWNER.json", "plans/plan230.json"):
        producer.setdefault("code_and_receipts_sha256", {})[rel(camp, prod / name)] = sha(prod / name)

    rv = json.loads((camp / REVIEW).read_text())
    rd = camp / REVIEW_DIR
    con = json.loads((rd / "contraction.json").read_text())
    anc32 = json.loads((rd / "anchor-N32.json").read_text())
    review = {
        "schema": "ttH-common247-four-line-review-reference-v1",
        "note": ("Independent review (credited: review sub-agent, " + rv["review_directory"] + "). Its own family, IBP "
                 "generator, eliminator, chain and parametric anchor share no code with the producer. Used for "
                 "comparison and as evidence; the parametric anchor is re-implemented portably in anchor.py."),
        "receipt": f"checks/{REVIEW}", "receipt_sha256": REVIEW_SHA,
        "verdict": rv["verdict"], "counts": rv["counts"], "uncertainty": rv["uncertainty"],
        "second_chart_inputs_needed": rv["second_chart_inputs_needed"], "not_done": rv["not_done"],
        "process": rv["process"], "reproduced_numbers": rv["reproduced_numbers"],
        "ibp_rows": {k: rv["independent_checks"]["ibp_rows"][k] for k in ("plans", "rows", "matched_exact")},
        "fresh_field_primes": rv["independent_checks"]["fresh_field_chains"]["primes"],
        "fresh_field_runs": rv["independent_checks"]["fresh_field_chains"]["runs"],
        "different_elimination": {k: [{x: p[x] for x in ("p", "masters_seen_in_UNIT_X_Y", "XY_rotation_det_nonzero")}
                                      | ({"compared": p["vs_producer_plan"]["compared_target_words"],
                                          "equal": p["vs_producer_plan"]["equal_XY_projection"]}
                                         if "vs_producer_plan" in p else {}) for p in v["points"]]
                                  for k, v in rv["independent_checks"]["different_elimination_probes"].items()},
        "share_invariance": rv["independent_checks"]["share_invariance"],
        "parametric_anchor": rv["independent_checks"]["parametric_anchor"],
        "anchor_taylor": {e: {s: {k: v[k] for k in ("invariants_S7_S8_S78", "eps3_X", "eps2_Y", "circle_radius",
                                                    "circle_points")} for s, v in secs.items()}
                          for e, secs in anc32["events"].items()},
        "finite_born": {T: {key: {src: ({"raw": v[src]["born_laurent"]["0"], "exp": v[src]["finite_exp"],
                                         "by_direction": v[src]["by_direction_finite"]}
                                        if "born_laurent" in v[src] else {"raw": v[src]["finite_raw"]})
                                  for src in ("s4", "s0", "bank", "anchor")}
                            for key, v in t.items() if "|" in key}
                        for T, t in con["targets"].items()},
        "sources": {rel(camp, p): sha(p) for p in (rd / "contraction.json", rd / "anchor-N32.json", rd / "anchor.py",
                                                   rd / "anchor_compare.py", rd / "REPORT.md", rd / "inputs.sha256")},
    }
    data = json.dumps(coeff, sort_keys=True, separators=(",", ":")).encode()
    (out / "coefficients.json.gz").write_bytes(gzip.compress(data, 9, mtime=0))
    (out / "producer.json").write_text(json.dumps(producer, indent=1, sort_keys=True) + "\n")
    (out / "review.json").write_text(json.dumps(review, indent=1, sort_keys=True) + "\n")
    build_spin(camp, out)
    print(json.dumps({p: sha(out / p) for p in ("coefficients.json.gz", "paper-tables.json", "producer.json",
                                                 "review.json", "spin-coefficients.json.gz", "spin.json")}, indent=1))


if __name__ == "__main__":
    main()
