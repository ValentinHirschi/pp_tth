"""Maintainer: copy the independent physics review into tracked fixtures (verbatim milestone + extracted tables).

  python -B one_loop_squared/eps1_500gev/digest_review.py REVIEW_MILESTONE REVIEW_DIR
  python -B one_loop_squared/eps1_500gev/digest_review.py --refinement REFINEMENT_MILESTONE REFINEMENT_DIR

REVIEW_MILESTONE is checks/native-campaign/post-maintenance-20261209T0909Z/milestones/
one-loop-square-500-positive-review.json (SHA-256 0c1c322e...), REVIEW_DIR the evidence directory next to it.
Writes
  fixtures/review_milestone.json   the review milestone, original bytes
  fixtures/review_tables.json      per-column independent tadpole/bubble values eps^3..eps^5 (part 4a, zero
                                   secdec1l), the coherent raw-record error drivers and flavour error bars (part 3)
The review evidence scripts themselves stay private; their SHA-256 values are listed in the milestone.

--refinement takes the follow-up milestone one-loop-square-500-seven-pentagon-refinement.json (SHA-256 0bb44312...)
and its evidence directory, and writes
  fixtures/refinement_milestone.json  the refinement milestone, original bytes
  fixtures/refinement_boxes.json      the pre-frozen (blind) independent eps^3 values and error model of the 21 shared
                                      boxes gg 49..69 and the post-unblinding ultrafine re-verification of gg 49, 54, 60
"""
import hashlib
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REVIEW_SHA256 = "0c1c322e5f17c5e13d6ca29aa729eca2afca17620f81d0f43edef46410a98ecb"
REFINEMENT_SHA256 = "0bb4431262736295a28d3d328de0fc39a9ccae8505cbb2500ec30ba234c8f06a"


def refinement(milestone, rdir):
    b = milestone.read_bytes()
    if hashlib.sha256(b).hexdigest() != REFINEMENT_SHA256:
        raise SystemExit("refused: refinement milestone hash differs from the delivered refinement")
    m = json.loads(b)
    for name, h in m["evidence_files_sha256"].items():
        if hashlib.sha256((rdir / name).read_bytes()).hexdigest() != h:
            raise SystemExit(f"refused: refinement evidence {name} differs from the milestone pin")
    pre = json.loads((rdir / "prefrozen_21_shared_boxes.json").read_text())
    if hashlib.sha256((rdir / "prefrozen_21_shared_boxes.json").read_bytes()).hexdigest() != \
            m["prefreezing_protocol_and_disclosed_seen_targets"]["prefrozen_21_shared_boxes_sha256"]:
        raise SystemExit("refused: pre-frozen box file differs from its pre-freeze hash")
    uf = json.loads((rdir / "box_exceedances_ultrafine_verification.json").read_text())["boxes"]
    out = HERE / "fixtures"
    (out / "refinement_milestone.json").write_bytes(b)
    boxes = {
        "schema": "one_loop_squared.eps1_500gev.refinement_boxes/1",
        "refinement_milestone_sha256": REFINEMENT_SHA256,
        "prefrozen_sha256": hashlib.sha256((rdir / "prefrozen_21_shared_boxes.json").read_bytes()).hexdigest(),
        "blind_to_candidate_eps3_and_raw": pre["blind_to_candidate_eps3_and_raw"],
        "error_model_formula": pre["error_model_formula"],
        "gg": {c: {"key": x["key"], "eps3_independent": x["orders"]["3"]["indep"],
                   "eps3_sigma_independent": x["orders"]["3"]["sigma_indep"]} for c, x in pre["boxes"].items()},
        "ultrafine_post_unblinding": {c: {k: v for k, v in x.items() if k in (
            "key", "prefrozen_eps3", "ultrafine_eps3", "abs_ultrafine_minus_prefrozen", "tri_pinch_self_diff_ultrafine",
            "d6_C_minus_B_at_eps3")} for c, x in uf.items()},
    }
    (out / "refinement_boxes.json").write_text(json.dumps(boxes, indent=1, sort_keys=True) + "\n")
    print("wrote refinement_milestone.json and refinement_boxes.json")


def main(argv=None):
    argv = argv or sys.argv[1:]
    if argv[0] == "--refinement":
        return refinement(Path(argv[1]), Path(argv[2]))
    milestone, rdir = Path(argv[0]), Path(argv[1])
    b = milestone.read_bytes()
    if hashlib.sha256(b).hexdigest() != REVIEW_SHA256:
        raise SystemExit("refused: review milestone hash differs from the delivered review")
    m = json.loads(b)
    for name, h in m["evidence_files_sha256"].items():
        if hashlib.sha256((rdir / name).read_bytes()).hexdigest() != h:
            raise SystemExit(f"refused: review evidence {name} differs from the milestone pin")
    out = HERE / "fixtures"
    (out / "review_milestone.json").write_bytes(b)
    p4a = json.loads((rdir / "part4a_independent_elementary.json").read_text())
    p3 = json.loads((rdir / "part3_error_model_correlations_sheet.json").read_text())
    tables = {
        "schema": "one_loop_squared.eps1_500gev.review_tables/1",
        "review_milestone_sha256": REVIEW_SHA256,
        "elementary_independent": {
            "method": p4a.get("summary", {}).get("method", m["independent_zero_secdec1l_eps4_and_eps3_evidence"]
                                                 ["elementary_eps4_and_eps5"]["method"]),
            "channels": {ch: {j: {q: {"value": o["indep_direct_log"], "two_method_diff": o["two_method_diff"]}
                                  for q, o in col["orders"].items() if int(q) >= 3}
                              for j, col in cols.items()} for ch, cols in p4a["channels"].items()}},
        "raw_record_correlation": {ch: {s: {k: v for k, v in x.items() if k in (
            "correlated_raw_record_L1_error", "correlated_raw_record_mod_error", "correlated_raw_record_quad_error",
            "exact_complex_modulus_L1_error", "uncorrelated_quadrature_L2_error", "eps3_only_candidate_L1",
            "eps3_only_correlated_raw_L1", "gg44_shared_pinch_cancellation", "top_6_raw_records_coherent",
            "flavour_piece_linear_errors")} for s, x in sch.items()}
            for ch, sch in p3["channel_error_and_sheet_audits"].items()},
    }
    (out / "review_tables.json").write_text(json.dumps(tables, indent=1, sort_keys=True) + "\n")
    print("wrote review_milestone.json and review_tables.json")


if __name__ == "__main__":
    main()
