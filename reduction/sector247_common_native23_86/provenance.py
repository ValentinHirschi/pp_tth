"""Steward-side provenance writer (not needed for the replay).

Collects the digests of every repository input, code dependency and package fixture, the public row union read from the
Git objects of the release parent, the reviewed receipts, the separately measured producer / reviewer / release timings
and the timestamp notes into provenance.json.  Re-run it with the actual parent immediately before committing.

    python -B -I reduction/sector247_common_native23_86/provenance.py --parent <commit>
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
PKG = "reduction/sector247_common_native23_86"
REPO_INPUTS = ("benchmarks/two-loop-D0409-matched-masters.json", "benchmarks/two-loop-D0409-independent-sources.json",
               "benchmarks/oracle/native_planar/events.json", "benchmarks/oracle/native_planar/bank-archived.json.gz",
               "benchmarks/oracle/native_planar/bank-fresh.json.gz", "benchmarks/oracle/native_planar/bank-paper1.json.gz",
               "benchmarks/two-loop-D0496-D0937-family-scalar-requests.json",
               "reduction/sector247_common_five_line/coefficients.json.gz",
               "reduction/fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz",
               "reduction/sector247_common_native165/release.py", "reduction/sector247_common_native165/build.py")
FIXTURES = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "review.json", "anchor.json",
            "evidence.json.gz")
PM = "native-campaign/post-maintenance-20261209T0909Z"
PROD = "native-campaign/gg-common-native23-86-Sfwrqqxk"
REVIEW = f"{PM}/gg-common-native23-86-independent-20261209T1740Z"
FOUR_LINE_CANDIDATE = "35b2128"          # the reviewed private candidate of rows 18, 19, 25, 26
FOUR_LINE = "reduction/sector247_common_four_line"   # their public release (ae42e20), if present at the parent
REVIEWED = [18, 19, 25, 26]              # reviewed rows of that lane: counted only once public in Git objects
KNOWN_247_PACKAGES = {"reduction/sector247_feed", "reduction/sector247_common_five_line",
                      "reduction/sector247_common_native165", FOUR_LINE, PKG}
ROWS_36 = [5, 6, 7, 8, 9, 10, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 39, 40, 41, 42, 43, 44, 45, 46, 53, 54, 68, 69, 70,
           71, 72, 73, 78, 79, 85, 86]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True, text=True).stdout


def public_union(parent):
    """Rows below T1 223 whose complete fixed-basis 247 projection is public at `parent`, read from its Git objects."""
    parent = git("rev-parse", parent).strip()
    entries = {}

    def blob(path):
        return git("rev-parse", f"{parent}:{path}").strip()

    five = json.loads(git("show", f"{parent}:reduction/sector247_common_five_line/projections.json"))
    entries["reduction/sector247_common_five_line/projections.json"] = {
        "blob": blob("reduction/sector247_common_five_line/projections.json"),
        "rows": sorted(r for t in five["targets"].values() for r in t["T1_rows"]), "how": "targets[*].T1_rows"}
    n165 = json.loads(git("show", f"{parent}:reduction/sector247_common_native165/projections.json"))
    entries["reduction/sector247_common_native165/projections.json"] = {
        "blob": blob("reduction/sector247_common_native165/projections.json"), "rows": n165["structure"]["T1_rows"],
        "how": "structure.T1_rows"}
    dirs = set(git("ls-tree", "-d", "--name-only", parent, "reduction/").split())
    if FOUR_LINE in dirs:
        four = json.loads(git("show", f"{parent}:{FOUR_LINE}/projections.json"))
        m = re.search(r"onto T1\[(\d+),(\d+)\] and T1\[(\d+),(\d+)\]", four["scope"])
        assert m, "four-line scope statement changed"
        frows = sorted(int(x) for x in m.groups())
        sectors = sorted(t["certificate"]["T1_sector"] for t in four["targets"].values())
        assert frows == REVIEWED and sectors == [86, 150], (frows, sectors)   # T1 sector 86 = rows 18/19, 150 = 25/26
        entries[f"{FOUR_LINE}/projections.json"] = {"blob": blob(f"{FOUR_LINE}/projections.json"), "rows": frows,
                                                   "how": "scope 'onto T1[a,b] and T1[c,d]', certificate T1 sectors 86, 150"}
    for path, rx, rows in (("reduction/sector245_feed/README.md", r"T1\[85\] and T1\[86\]", [85, 86]),
                           ("reduction/sector215_born/README.md", r"signed feed to T1\[78,79\]", [78, 79])):
        text = git("show", f"{parent}:{path}")
        assert re.search(rx, text), (path, rx)
        entries[path] = {"blob": blob(path), "rows": rows, "how": f"literal '{rx}'"}
    rows = sorted({r for e in entries.values() for r in e["rows"]})
    assert set(rows) <= set(ROWS_36)
    assert set(n165["coverage"]["public_rows_after_release"]) <= set(rows), "native165 statement not in the union"
    p247 = sorted(d for d in dirs if "247" in d)
    unknown = sorted(set(p247) - KNOWN_247_PACKAGES)
    assert not unknown, f"unknown 247 packages at the parent (a concurrent release?): {unknown}; recompute by hand"
    assert PKG not in dirs, "this package is already public at the parent"
    readmes = [p for p in git("ls-tree", "-r", "--name-only", parent, "reduction").split() if p.endswith("README.md")]
    open_rows = sorted(set(ROWS_36) - set(rows))
    claims = {}
    for p in readmes:
        t = git("show", f"{parent}:{p}")
        hit = sorted({int(x) for x in re.findall(r"T1\[(\d+)\]", t)} & set(open_rows))
        if hit:
            claims[p] = hit
    ancestor = subprocess.run(["git", "-C", str(ROOT), "merge-base", "--is-ancestor", FOUR_LINE_CANDIDATE, parent],
                              capture_output=True).returncode == 0
    assert not ancestor or FOUR_LINE in dirs, "the four-line candidate is public without its package: recompute"
    reviewed_not_public = sorted(set(REVIEWED) - set(rows))
    after = sorted(set(rows) | {20, 21})
    return {"parent": parent, "packages": entries, "public_rows_at_parent": rows, "public_count_at_parent": len(rows),
            "native247_package_directories_at_parent": p247,
            "readme_mentions_of_open_rows_at_parent (not counted; other graphs, parents or diagnostics)": claims,
            "four_line_candidate_is_ancestor_of_parent": ancestor,
            "four_line_release_public_at_parent": FOUR_LINE in dirs,
            "reviewed_not_public": reviewed_not_public, "public_count_after_release": len(after),
            "private_union_count": len(set(after) | set(REVIEWED)),
            "rule": ("count only the two new directions 20/21; in-progress private lanes are never counted; if any other "
                     "247 row is published before this release, rerun this script with the new parent")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parent", default="HEAD")
    a = ap.parse_args()
    old = HERE / "provenance.json"
    prev = json.loads(old.read_text()) if old.exists() else {}
    ev = json.loads(gzip.decompress((HERE / "evidence.json.gz").read_bytes()))
    f = ev["files"]

    def J(rel):
        e = f["checks/" + rel]
        return json.loads((f[e["duplicate_of"]] if "duplicate_of" in e else e)["text"])

    prod = J(f"{PM}/milestones/gg-common-native23-86.json")
    clus = J(f"{PM}/milestones/gg-common-native23-86-cluster.json")
    ind = J(f"{PM}/milestones/gg-common-native23-86-independent.json")
    stages = prod["costs"]["stages"]
    sacct = clus["latest"]["sacct"][0]
    doc = {
        "schema": "ttH-common247-native23-86-provenance-v1",
        "repository_inputs": {p: sha(ROOT / p) for p in REPO_INPUTS} | {f"{PKG}/{n}": sha(HERE / n) for n in FIXTURES},
        "immutable_private_originals": {
            "receipts": {k: {"path": f"checks/{PM}/milestones/{n}", "sha256": f[f"checks/{PM}/milestones/{n}"]["original_sha256"]}
                         for k, n in (("producer", "gg-common-native23-86.json"), ("cluster", "gg-common-native23-86-cluster.json"),
                                      ("independent_review", "gg-common-native23-86-independent.json"))},
            "frozen_blind_predictions": {"path": f"checks/{REVIEW}/blind_predictions.json",
                                         "sha256": f[f"checks/{REVIEW}/blind_predictions.json"]["original_sha256"]},
            "producer_directory": f"checks/{PROD}", "review_directory": f"checks/{REVIEW}",
            "evidence_files_pinned": len(f), "evidence_texts_shipped": sum(1 for v in f.values() if "text" in v),
            "binary_products_pinned_not_shipped": len(ev["binary_products_not_shipped"]),
        },
        "public_row_union": public_union(a.parent),
        "upstream_credit_and_shared_inputs": {
            "signed_weights": ("native-247 signed normal forms nf247 (k and k-alt orderings) of the released 247 feed "
                               "(reduction/sector247_feed); rows215 with the corrected MU membership of reduction/sector245_feed "
                               "lineage; rows119/183/246 and plans 87/151/214 shared with the released five-line package "
                               "(reduction/sector247_common_five_line)"),
            "native_numerator_precision": ("binary64 numerator packets D0937, D0939 (n_l^1) and D0496 (n_l^0); the D0496 spin "
                                           "dependence is a binary64 quadratic fit through D_s = 6, 7, 8"),
            "reduced_master_sources": {"s4": REPO_INPUTS[0], "s0": REPO_INPUTS[1],
                                       "bank": "benchmarks/oracle/native_planar (e951f88), archived/fresh/paper1",
                                       "anchor": f"{PKG}/scalar_anchor.py -> anchor.json"},
            "code": ("exact algebra, basis.m parser and crossing from reduction/sector247_common_native165/release.py; the "
                     "sanitizer and forbidden patterns from its build.py (both pinned above)"),
            "literal_tables": "arXiv:2312.08131v2 ancillary basis.m and integral_families.tex (eq:T1props), as paper-tables.json",
            "prior_exposure": ("no public value of the rows 20/21 projection of the 247 row existed; the S95 release publishes "
                               "rows 20/21 of ANOTHER graph (D0409) and the e951f88 bank the masters themselves; the producer "
                               "handoff and the independent review are the immediate private predecessors"),
            "shared_blind_direction": ("the upstream signed weights, the binary64 numerator packets and the archived chart "
                                       "are common to every check of this package; no external complete-247 coefficient "
                                       "anchor and no second physical Born event exist"),
        },
        "timestamps": {
            "convention": "UTC throughout this package; the scheduler accounting is local CET (UTC+1) without a suffix",
            "cluster_job": {"attempts_log_utc_node_clock": ["2026-12-09T15:34:57Z", "2026-12-09T17:28:19Z"],
                            "sacct_local_cet": [sacct["start"], sacct["end"]],
                            "sacct_converted_utc": ["2026-12-09T15:34:56Z", "2026-12-09T17:28:20Z"],
                            "elapsed": sacct["elapsed"], "totalcpu": sacct["totalcpu"]},
            "skew": ("the workstation records submission at 15:35:07Z while the scheduler start converts to 15:34:56Z and the "
                     "node's first attempts-log line is 15:34:57Z: the workstation clock (or its hand-entered history time) "
                     "runs ~11 s behind the cluster clocks"),
            "receipts": {"producer_utc_field": prod["utc"], "producer_mtime_utc": "2026-12-09T17:29:40Z",
                         "cluster_updated_utc": clus["updated_utc"], "cluster_mtime_utc": "2026-12-09T17:29:39Z",
                         "blind_predictions_frozen_utc": "2026-12-09T18:23:59Z (field and mtime agree)",
                         "review_utc_field": ind["utc"], "review_mtime_utc": "2026-12-09T18:39:19Z"},
            "order": ("cluster outputs (by 17:28:20Z), producer receipts (17:29:40Z), reviewer blind freeze (18:23:59Z), "
                      "review receipt (18:39:19Z); the producer contracted early-fetched fits at 16:16Z-16:45Z while the "
                      "job ran; no stronger freeze order is inferred"),
        },
        "costs": {
            "producer_cluster_job": {"allocation_cpus": int(sacct["alloccpus"]), "reserved_memory": sacct["reqmem"],
                                     "elapsed": sacct["elapsed"], "totalcpu": sacct["totalcpu"],
                                     "cgroup_peak_GiB": max(v["cgroup_peak_after_GiB"] for v in stages.values()),
                                     "stages": len(stages), "fit23_wall_s": stages["s40_fit23"]["wall_s"],
                                     "fit86_wall_s": stages["s41_fit86"]["wall_s"], "spin23_wall_s": stages["s60_spin23"]["wall_s"],
                                     "spin86_wall_s": stages["s61_spin86"]["wall_s"],
                                     "plan_wall_s": {k: stages[k]["wall_s"] for k in stages if k.startswith(("s1", "s2"))},
                                     "allocation": "cost-free preemptable allocation (no charge)"},
            "producer_local": {"direct_reference_mpmath_wall_s": 196, "contract_and_spin_replay_wall_s": 1.3,
                               "census": "seconds"},
            "independent_review_local": ind["reproducibility_provenance_and_costs"]["independent_review_local_costs"],
            "not_measured": ("no end-to-end cost of a cold reproduction (new 247 rows, plans and fits) and no cost of a "
                             "second physical point were measured; none is quoted"),
        },
    }
    for k in ("release_replay", "clean_archive", "scalar_anchor_replay"):
        if k in prev:
            doc[k] = prev[k]
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(json.dumps(doc["public_row_union"], indent=1)[:2500])


if __name__ == "__main__":
    main()
