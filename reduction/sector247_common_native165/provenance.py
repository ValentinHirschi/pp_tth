"""Steward-side provenance writer (not needed for the replay).

Collects the digests of every repository input and package fixture, the public row union read from the Git objects
of the release parent, the reviewed receipts and their resolution of the five publication conditions, the separately
measured producer / reviewer / release timings and the timestamp notes into provenance.json.

    python -B -I reduction/sector247_common_native165/provenance.py --campaign CHECKS_DIR --parent <commit>
"""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_native165"
REPO_INPUTS = ("benchmarks/two-loop-D0409-matched-masters.json", "benchmarks/two-loop-D0409-independent-sources.json",
               "benchmarks/two-loop-D0409-subsector-roots.json", "benchmarks/oracle/native_planar/events.json",
               "benchmarks/oracle/native_planar/bank-archived.json.gz", "benchmarks/oracle/native_planar/bank-fresh.json.gz",
               "benchmarks/oracle/native_planar/bank-paper1.json.gz",
               "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
               "reduction/sector247_common_five_line/coefficients.json.gz")
FIXTURES = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "evidence.json.gz")
PM = "native-campaign/post-maintenance-20261209T0909Z"
PROD = "native-campaign/gg-common-native165-0fVWgoID"
FOUR_LINE_CANDIDATE = "35b2128"
REVIEWED_NOT_PUBLIC = [18, 19, 25, 26]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True, text=True).stdout


def public_union(parent):
    """Rows below T1 223 whose complete fixed-basis 247 projection is public at `parent`, read from its Git objects."""
    parent = git("rev-parse", parent).strip()
    entries = {}
    five = json.loads(git("show", f"{parent}:reduction/sector247_common_five_line/projections.json"))
    entries["reduction/sector247_common_five_line/projections.json"] = {
        "blob": git("rev-parse", f"{parent}:reduction/sector247_common_five_line/projections.json").strip(),
        "rows": sorted(r for t in five["targets"].values() for r in t["T1_rows"]), "how": "targets[*].T1_rows"}
    for path, rx, rows in (("reduction/sector245_feed/README.md", r"T1\[85\] and T1\[86\]", [85, 86]),
                           ("reduction/sector215_born/README.md", r"signed feed to T1\[78,79\]", [78, 79])):
        text = git("show", f"{parent}:{path}")
        assert re.search(rx, text), (path, rx)
        entries[path] = {"blob": git("rev-parse", f"{parent}:{path}").strip(), "rows": rows, "how": f"literal '{rx}'"}
    rows = sorted({r for e in entries.values() for r in e["rows"]})
    statement = git("show", f"{parent}:reduction/sector247_common_five_line/README.md")
    assert "20 of the 36 directions are projected" in statement and len(rows) == 20
    readmes = [p for p in git("ls-tree", "-r", "--name-only", parent, "reduction").split() if p.endswith("README.md")]
    claims = {}
    for p in readmes:
        t = git("show", f"{parent}:{p}")
        hit = sorted(set(re.findall(r"T1\[(18|19|23|24|25|26)\b", t)))
        if hit:
            claims[p] = hit
    ancestor = subprocess.run(["git", "-C", str(ROOT), "merge-base", "--is-ancestor", FOUR_LINE_CANDIDATE, parent]).returncode == 0
    assert not ancestor, "the four-line candidate is public: recompute the union"
    after = sorted(set(rows) | {23, 24})
    return {"parent": parent, "packages": entries, "public_rows_at_parent": rows, "public_count_at_parent": len(rows),
            "parent_statement": "reduction/sector247_common_five_line/README.md: '20 of the 36 directions are projected'",
            "readme_mentions_of_rows_18_19_23_24_25_26_at_parent": claims,
            "four_line_candidate_is_ancestor_of_parent": ancestor,
            "reviewed_not_public": REVIEWED_NOT_PUBLIC, "public_count_after_release": len(after),
            "private_union_count": len(set(after) | set(REVIEWED_NOT_PUBLIC)),
            "rule": ("count only the two new directions 23/24; if rows 18, 19, 25, 26 are published before this release, "
                     "recompute from the actual public Git objects (rerun this script with the new parent)")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path)
    ap.add_argument("--parent", default="HEAD")
    a = ap.parse_args()
    camp = a.campaign.resolve()
    old = HERE / "provenance.json"
    prev = json.loads(old.read_text()) if old.exists() else {}
    ev = json.loads(gzip.decompress((HERE / "evidence.json.gz").read_bytes()))
    f = ev["files"]

    def J(rel):
        return json.loads(f["checks/" + rel]["text"])

    prod_ms = J(f"{PM}/milestones/gg-common-native165.json")
    clus = J(f"{PM}/milestones/gg-common-native165-cluster.json")
    ind = J(f"{PM}/milestones/gg-common-native165-independent.json")
    costs = J(f"{PROD}/checks/costs.json")
    walls = ind["reviewer_cost_and_artifacts"]["stage_wall_seconds"]
    review_stages = {k: v for k, v in walls.items() if k.startswith("step")}
    doc = {
        "schema": "ttH-common247-native165-provenance-v1",
        "repository_inputs": {p: sha(ROOT / p) for p in REPO_INPUTS} | {f"{PKG}/{n}": sha(HERE / n) for n in FIXTURES},
        "immutable_private_originals": {
            "receipts": {k: {"path": f"checks/{PM}/milestones/{n}", "sha256": f[f"checks/{PM}/milestones/{n}"]["original_sha256"]}
                         for k, n in (("producer", "gg-common-native165.json"), ("cluster", "gg-common-native165-cluster.json"),
                                      ("independent_review", "gg-common-native165-independent.json"))},
            "producer_directory": f"checks/{PROD}", "review_directory": f"checks/{PM}/gg-common-native165-independent-review",
            "evidence_files_shipped_sanitized": len(f), "binary_products_pinned_not_shipped": len(ev["binary_products_not_shipped"]),
            "verified_by_steward": {"reused_inputs": "45/45", "producer_files": "52/52", "fetched_cluster_outputs": "23/23",
                                    "reviewer_artifacts": "19/19", "contraction_fields_checked_against_fixtures": 36,
                                    "crt_modulus_bits": [10540, 10292]},
        },
        "public_row_union": public_union(a.parent),
        "upstream_credit_and_shared_inputs": {
            "signed_weights": ("native-247 signed normal forms nf247 (k and k-alt orderings) and weights247 of the released "
                               "247 feed (reduction/sector247_feed); rows245 with the corrected MU membership of "
                               "reduction/sector245_feed; rows231/rows183 and plans 181/229/231/183 shared with the released "
                               "five-line package reduction/sector247_common_five_line (9740de1)"),
            "native_numerator_precision": ("binary64 numerator packets D0937, D0939 (n_l^1) and D0496 (n_l^0); the D0496 "
                                           "spin dependence is a binary64 quadratic fit through D_s = 6, 7, 8 (affine L68 plus c')"),
            "reduced_master_sources": {"s4": REPO_INPUTS[0], "s0": REPO_INPUTS[1],
                                       "bank": "benchmarks/oracle/native_planar (e951f88), archived/fresh/paper1"},
            "literal_tables": "arXiv:2312.08131v2 ancillary basis.m, roots.m and integral_families.tex (eq:T1props)",
            "prior_exposure": ("no public value of the rows 23/24 projection existed before this release; the private "
                               "mask231-ShUi8GU2 campaign exposed the order-dependent 231-only share of rows 23/24 "
                               "(contained here, never to be added); the e951f88 bank published the masters T1[23,24] "
                               "themselves (not coefficients); the producer handoff and the independent review are the "
                               "immediate private predecessors"),
            "shared_blind_direction": ("the upstream signed weights and binary64 numerators are common to every check of "
                                       "this package; no external complete-247 coefficient anchor (D0409/S95 do not reach rho8) "
                                       "and no second Born point exist"),
        },
        "timestamps": {
            "convention": "UTC throughout this package; local scheduler accounting is CET (UTC+1)",
            "cluster_job": {"attempts_log_utc": ["2026-12-09T12:30:48Z", "2026-12-09T14:00:17Z"],
                            "sacct_local_cet": [clus["latest"]["sacct"][0]["start"], clus["latest"]["sacct"][0]["end"]],
                            "sacct_converted_utc": ["2026-12-09T12:30:48Z", "2026-12-09T14:00:18Z"],
                            "elapsed": clus["latest"]["sacct"][0]["elapsed"]},
            "manual_skew": ("the handoff 'utc' fields (producer 14:55Z, cluster history 14:58Z) were typed by hand and lie "
                            "10-13 min after the files' modification times (producer receipt 14:45:22Z, cluster receipt "
                            "14:45:47Z, top165.json 14:42:41Z, spin165.json 14:43:01Z); the review receipt states 15:25Z "
                            "and was written at 15:24:58Z. The modification times are quoted as measured; no freeze "
                            "order beyond 'cluster outputs, then producer receipts, then review' is inferred."),
        },
        "costs": {
            "producer_cluster_job": {"job": costs["job"], "allocation_cpus": costs["sacct"]["alloc_cpus"],
                                     "elapsed": costs["sacct"]["elapsed"], "totalcpu": costs["sacct"]["totalcpu"],
                                     "reserved_memory": costs["sacct"]["reqmem"], "cgroup_peak_GiB": costs["cgroup_peak_GiB"],
                                     "stages": len(costs["stages"]), "stage_wall_s": {k: v["wall_s"] for k, v in costs["stages"].items()},
                                     "fit_wall_s": costs["stages"]["s40_fit165"]["wall_s"],
                                     "spin_fit_wall_s": costs["stages"]["s60_spin165"]["wall_s"],
                                     "fit_cpu_s": round(costs["stages"]["s40_fit165"]["user_s"] + costs["stages"]["s40_fit165"]["sys_s"], 2),
                                     "spin_fit_cpu_s": round(costs["stages"]["s60_spin165"]["user_s"] + costs["stages"]["s60_spin165"]["sys_s"], 2),
                                     "failed_attempt_1": "18 s (launcher bug, 8 CPUs reserved)",
                                     "producer_local_s": "seconds (census ~5, contraction <2 each, spin contraction 1)"},
            "independent_review": {"stage_wall_seconds": review_stages,
                                   "summed_stage_wall_s": round(sum(review_stages.values()), 2),
                                   "producer_contract_replay_wall_s": walls["producer_replay_contract"],
                                   "scope": ("sum of the nine Python stage wall times (perf_counter); up to two stages ran "
                                             "concurrently, so this is neither CPU time nor end-to-end elapsed time; the "
                                             "receipt's total_cpu_seconds_approx = 2272.7 is labelled approximate")},
            "not_measured": ("no end-to-end cost of a cold reproduction (new 247 rows, plans and fits) and no cost of a "
                             "second physical point were measured; none is quoted"),
        },
    }
    for k in ("release_replay", "clean_archive", "scalar_anchor_replay"):
        if k in prev:
            doc[k] = prev[k]
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(json.dumps(doc["public_row_union"], indent=1)[:1500])


if __name__ == "__main__":
    main()
