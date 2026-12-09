"""Steward-side provenance writer (not needed for the replay).

Collects the digests of every frozen campaign input, the independent review receipt and its replay, the
reconciliation of the reviewer's prose counts against the underlying receipts, and the separately measured
producer / audit / replay timings into provenance.json.

    python -B -I reduction/sector247_common_five_line/provenance.py --campaign /path/to/checks \
        --replay-dir /path/to/checks/native-campaign/post-maintenance-20261209T0909Z/common-247-replay-<stamp>
"""
import argparse
import glob
import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REPO_INPUTS = ("benchmarks/two-loop-D0409-matched-masters.json", "benchmarks/two-loop-D0409-independent-sources.json",
               "reduction/fixtures/two-loop-gg-d0409-below215-matched-masters.json",
               "reduction/fixtures/two-loop-gg-d0409-below215-master-coefficients.json.gz",
               "reduction/sector245_feed/lower-default.json.gz", "reduction/sector245_feed/lower-alternate.json.gz",
               "reduction/sector245_feed/proper-correction.json", "reduction/sector247_feed/feed.json",
               "reduction/sector247_common_five_line/coefficients.json.gz",
               "reduction/sector247_common_five_line/paper-tables.json",
               "reduction/sector247_common_five_line/producer.json")
PM = "native-campaign/post-maintenance-20261209T0909Z"
AUDIT = f"{PM}/common-247-audit-X1R7yxZe"
MILESTONE = f"{PM}/milestones/common-247-independent.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def plan_receipts(camp):
    files = ("validate_plans.json", "validate_plans-rest.json", "v246.json")
    per, keys = {}, set()
    for f in files:
        d = json.loads((camp / AUDIT / f).read_text())
        assert not keys & set(d), "plan receipt files overlap"
        keys |= set(d)
        per[f] = {"sha256": sha(camp / AUDIT / f), "plans": len(d), "pruned_rows": sum(v["pruned_rows"] for v in d.values()),
                  "matched": sum(v["matched"] for v in d.values()),
                  "identical_normalisation": sum(v["matched_with_identical_normalisation"] for v in d.values()),
                  "cpu_seconds": round(sum(v["seconds"] for v in d.values()), 1)}
    return per


def fresh_points(camp, runs_dir):
    rows = {}
    for f in sorted(glob.glob(str(runs_dir / "*.json"))):
        name = Path(f).stem
        d = json.loads(Path(f).read_text())
        rows[name] = {"points": len(d["points"]),
                      "combined_components_agreeing": sum(p["fixture_agreement"]["all"][0] for p in d["points"]),
                      "combined_components": sum(p["fixture_agreement"]["all"][1] for p in d["points"]),
                      "cpu_seconds": round(sum(p["seconds"]["total"] for p in d["points"]), 1)}
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path)
    ap.add_argument("--replay-dir", type=Path)
    a = ap.parse_args()
    camp = a.campaign.resolve()
    ms = json.loads((camp / MILESTONE).read_text())
    m244 = camp / "native-campaign/mask244-common-L6sjfdrL"
    old = HERE / "provenance.json"
    prev = json.loads(old.read_text()) if old.exists() else {}

    plans = plan_receipts(camp)
    runs = fresh_points(camp, camp / AUDIT / "runs")
    default = {k: v for k, v in runs.items() if "kalt" not in k and "alt" not in k}
    kalt = {k: v for k, v in runs.items() if "kalt" in k}
    alt = {k: v for k, v in runs.items() if k.endswith("-alt")}
    t244_late = {k: v for k, v in runs.items() if k in ("t244-default-1", "t244-default-2", "t244-default-3")}

    doc = {
        "schema": "ttH-common247-five-line-provenance-v1",
        "repository_inputs": {p: sha(ROOT / p) for p in REPO_INPUTS},
        "independent_review": {
            "receipt": f"checks/{MILESTONE}", "receipt_sha256": sha(camp / MILESTONE),
            "audit_directory": f"checks/{AUDIT}", "verdict": ms["verdict"]["overall"],
            "conditions": ms["verdict"]["conditions"], "release_conditions": ms["release_conditions"],
            "finite_born_s4_combined": {
                str(p["native_target"]): {f: {k: v for k, v in p["born_GeV^-2_combined_total_col16"][f].items()
                                              if k in ("raw_finite_s4", "exp_finite_s4", "induced_raw_finite_s4")}
                                          for f in ("n_l^1", "n_l^0")}
                for p in ms["pairs"].values()},
        },
        "count_reconciliation": {
            "plan_validation": {
                "receipt_files": plans,
                "plans": sum(v["plans"] for v in plans.values()),
                "pruned_rows_matched": sum(v["matched"] for v in plans.values()),
                "pruned_rows": sum(v["pruned_rows"] for v in plans.values()),
                "receipt_milestone_value": ms["independent_evidence"]["IBP_identities"]["rows_checked"],
                "narrative_value_101437": ("not reproducible from any receipt: it is no file's total, no ordering "
                                           "class (default 72,690 in 14 plans; k-alt 37,445 in 14; alternate 12,143 "
                                           "in 3; ctl215 2,957 in 1) and no natural union; the release quotes the "
                                           "receipt value 125,235 rows in 32 plans"),
                "note": ("lower/plan215.pkl and mask245 ctl215/plan215.pkl both have 2,957 pruned rows but different "
                         "SHA-256; they are counted as two plans, as in the receipts"),
            },
            "fresh_field_points": {
                "per_run": runs,
                "total_points": sum(v["points"] for v in runs.values()),
                "default_ordering_points": sum(v["points"] for v in default.values()),
                "default_ordering_combined_components": sum(v["combined_components"] for v in default.values()),
                "k_alt_points": sum(v["points"] for v in kalt.values()),
                "k_alt_combined_components": sum(v["combined_components"] for v in kalt.values()),
                "alternate_plan_points": sum(v["points"] for v in alt.values()),
                "manifest_value": ms["costs"]["fresh_field_chain_points"],
                "narrative_value_47": ("not a receipt total; 47 is reproduced if the six 244 default-ordering points of "
                                       "t244-default-1/2/3 (2 each) are left out, presumably counted before those runs "
                                       "were aggregated; the receipts give 53: 36 default points (incl. t244-test) x 16 "
                                       "= 576 combined components, 16 k-alt points x 16 = 256, 1 alternate-plan point "
                                       "x 16 = 16; every point is a distinct (target, ordering, prime, regulator)"),
                "late_244_runs": t244_late,
                "distinct_points": True,
            },
            "label_counts_244": ("milestone pair entry 244 quotes M/X/shared = 2099/802/698, which are the "
                                 "alternate-plan run's labels (t244-alt); the default-plan runs and the producer's "
                                 "counts244.json give 2008/1529/484; the release publishes the default counts"),
        },
        "timings_seconds": {
            "producer": {
                "note": "historical production on a shared 384-core node (load 200-330); separate from audit and replay",
                "plan244_discovery": 461, "exact_fit_wall": {}, "cprime_fit_wall": {},
                "clean_full_replay_244": json.loads((m244 / "replay/replay-receipt.json").read_text())["total_seconds"],
                "clean_lower_replays": {k: v["total_seconds"] for k, v in json.loads(
                    (m244 / "replay/replay-receipt.json").read_text())["lower_replays"].items()},
            },
            "independent_audit": ms["costs"],
        },
        "existing_scalar_checks_outside_T1": (
            "reduction/sector215_born/README.md: direct numerical checks outside the T1 transport cover masters 5-8, "
            "17, 20 and 39-44 through weight four; reduction/NONPLANAR_SECTOR87.md (rows 41/42 corners) and "
            "NONPLANAR_SECTOR151.md (rows 43/44 corners). These check individual master inputs, not the pair "
            "projections of this release. In this eight-pair audit rows 41-46 have literal-definition checks only "
            "(no D0409 anchor); 45/46 have no direct scalar check yet (independent follow-up)."),
    }
    prod = json.loads((HERE / "producer.json").read_text())
    for T, t in prod["targets"].items():
        doc["timings_seconds"]["producer"]["exact_fit_wall"][T] = t["fit"]["wall_seconds"]
        doc["timings_seconds"]["producer"]["cprime_fit_wall"][T] = t["fit"]["cprime_wall_seconds"]
    frozen = {}
    for line in (camp / AUDIT / "inputs.sha256").read_text().splitlines():
        h, p = line.split(None, 1)
        frozen[p] = h
    coef = json.loads(gzip.decompress((HERE / "coefficients.json.gz").read_bytes()))
    for t in coef["targets"].values():
        frozen.update({k.removeprefix("checks/native-campaign/"): v for k, v in t["sources"].items()})
    for t in prod["targets"].values():
        frozen.update({k.removeprefix("checks/native-campaign/"): v for k, v in t["sources"].items()})
    doc["frozen_campaign_inputs_relative_to_checks"] = {"base": "checks/native-campaign", "sha256": dict(sorted(frozen.items()))}
    if a.replay_dir:
        rr = json.loads((a.replay_dir / "replay-receipt.json").read_text())
        doc["audit_replay"] = {"receipt": f"checks/{a.replay_dir.resolve().relative_to(camp)}/replay-receipt.json",
                               "receipt_sha256": sha(a.replay_dir / "replay-receipt.json"),
                               **{k: v for k, v in rr.items() if k not in ("per_run", "output_sha256")}}
    elif "audit_replay" in prev:
        doc["audit_replay"] = prev["audit_replay"]
    if "clean_archive" in prev:
        doc["clean_archive"] = prev["clean_archive"]
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(json.dumps(doc["count_reconciliation"]["plan_validation"], indent=1)[:600])


if __name__ == "__main__":
    main()
