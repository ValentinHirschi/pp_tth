"""Steward-side provenance and manifest writer (not needed for the replay).

    python3 -B -I reduction/sector247_common_native149_101/provenance.py --parent <commit> --campaign CHECKS_DIR
    python3 -B -I reduction/sector247_common_native149_101/provenance.py --manifest

The first form writes provenance.json: the SHA-256 of every repository input and package fixture, the public parent-247
row union recounted from the Git objects of the release parent, the private originals (pinned, not shipped) and why they
stay private, the private sibling dependencies and the upstream inputs without a predecessor hash record (with their public
re-anchoring where one exists), UTC-labelled timestamps and the separately measured producer / reviewer costs.  Re-run it
with the actual parent immediately before committing.  The second form writes MANIFEST.sha256 over every shipped file and
every repository input (sha256sum format, paths relative to the package directory).
"""
import argparse
import gzip
import hashlib
import importlib.util
import json
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_native149_101"
PM = "native-campaign/post-maintenance-20261209T0909Z"
PROD = "native-campaign/gg-common-native149-101-8RqVkuB4"
REVIEW = f"{PM}/gg-common-native149-101-independent-20261209T1942Z"
KNOWN_247_PACKAGES = {"reduction/sector247_feed", "reduction/sector247_common_five_line",
                      "reduction/sector247_common_native165", "reduction/sector247_common_four_line",
                      "reduction/sector247_common_native23_86"}
ROWS_36 = [5, 6, 7, 8, 9, 10, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 39, 40, 41, 42, 43, 44, 45, 46, 53, 54, 68, 69, 70,
           71, 72, 73, 78, 79, 85, 86]
PRIVATE_SIBLINGS = {
    "gg-common-lower-YCXvWH4s": "frozen three-level chain driver (chainLp / planL / contractL) that chainN.py and contractN.py extend",
    "gg-common-lower-replay-spin-1Mp07FBQ": "spin-transposed six-line rows of parents 215, 231, 245 (rows*-spinT.pkl) and chainLp.py",
    "mask231-ShUi8GU2": "known-answer cross-check only: its own 231 plans and its exact 231-only T1[22] share",
    "mask244-common-L6sjfdrL": "parent plans/rows 183, 231, 119 and the five-line mid plans 151, 181, 213, 117, 229 (both orderings), sector map sec.py",
    "mask245-xvxxQWfK": "parent 245 plan/rows, rows215ctl.pkl (parent 215 rows) and the 245 fit/sector code",
    "mask247-cG2lN7Gs": "native-247 row weights weights247.json and the lap247 normal-form binary",
    "mask254-m96HSNLx": "family / Laporta / system code of the native family (family254.py, laporta254.py, sys254.py)",
}
WHY_PRIVATE = ("binary pickles and build products of unpublished campaign lanes (hundreds of MB, plain-data pickles that "
               "are unsafe to load from an untrusted source, and lanes that are not themselves reviewed releases); they are "
               "needed only to RE-DERIVE the exact coefficients on the cluster, not to replay this package, which ships the "
               "exact rational coefficients themselves")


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

    def show(path):
        return git("show", f"{parent}:{path}")

    five = json.loads(show("reduction/sector247_common_five_line/projections.json"))
    entries["reduction/sector247_common_five_line/projections.json"] = {
        "blob": blob("reduction/sector247_common_five_line/projections.json"),
        "rows": sorted(r for t in five["targets"].values() for r in t["T1_rows"]), "how": "targets[*].T1_rows"}
    n165 = json.loads(show("reduction/sector247_common_native165/projections.json"))
    entries["reduction/sector247_common_native165/projections.json"] = {
        "blob": blob("reduction/sector247_common_native165/projections.json"), "rows": n165["structure"]["T1_rows"],
        "how": "structure.T1_rows"}
    four = json.loads(show("reduction/sector247_common_four_line/projections.json"))
    m = re.search(r"onto T1\[(\d+),(\d+)\] and T1\[(\d+),(\d+)\]", four["scope"])
    assert m, "four-line scope statement changed"
    entries["reduction/sector247_common_four_line/projections.json"] = {
        "blob": blob("reduction/sector247_common_four_line/projections.json"), "rows": sorted(int(x) for x in m.groups()),
        "how": "scope 'onto T1[a,b] and T1[c,d]'"}
    n2386 = json.loads(show("reduction/sector247_common_native23_86/projections.json"))
    entries["reduction/sector247_common_native23_86/projections.json"] = {
        "blob": blob("reduction/sector247_common_native23_86/projections.json"),
        "rows": sorted(r for t in n2386["structure"]["targets"].values() for r in t["T1_rows"]),
        "how": "structure.targets[*].T1_rows"}
    for path, rx, rows in (("reduction/sector245_feed/README.md", r"T1\[85\] and T1\[86\]", [85, 86]),
                           # rows 78/79 are published by the native-247 feed (via native 215); the sector-215 Born
                           # release only cross-references them (attribution corrected 2026-12-09, count unchanged)
                           ("reduction/sector247_feed/README.md", r"Fixed T1\[78\]\+T1\[79\] contribution", [78, 79])):
        assert re.search(rx, show(path)), (path, rx)
        entries[path] = {"blob": blob(path), "rows": rows, "how": f"literal '{rx}'"}
    rows = sorted({r for e in entries.values() for r in e["rows"]})
    assert set(rows) <= set(ROWS_36)
    assert set(n2386["coverage"]["public_rows_after_release"]) <= set(rows), "native23_86 statement not in the union"
    dirs = set(git("ls-tree", "-d", "--name-only", parent, "reduction/").split())
    p247 = sorted(d for d in dirs if "247" in d)
    unknown = sorted(set(p247) - KNOWN_247_PACKAGES)
    assert not unknown, f"unknown 247 packages at the parent (a concurrent release?): {unknown}; recompute by hand"
    assert PKG not in dirs, "this package is already public at the parent"
    assert not {17, 22} & set(rows), "rows 17/22 already public"
    after = sorted(set(rows) | {17, 22})
    return {"parent": parent, "parent_subject": git("log", "-1", "--format=%s", parent).strip(), "packages": entries,
            "public_rows_at_parent": rows, "public_count_at_parent": len(rows),
            "native247_package_directories_at_parent": p247, "public_count_after_release": len(after),
            "open_rows_after_release": sorted(set(ROWS_36) - set(after)),
            "rule": ("recounted from the Git objects of the parent commit; only the two new directions 17/22 are added; "
                     "in-progress private work is never counted; if any other 247 row is published first, rerun with the "
                     "new parent")}


def private_inventory(camp):
    prod_prov = json.loads((camp / PROD / "provenance.json").read_text())["inputs"]
    co = json.loads(gzip.decompress((HERE / "coefficients.json.gz").read_bytes()))
    pr = json.loads((HERE / "producer.json").read_text())
    rv = json.loads((HERE / "review.json").read_text())
    led = json.loads(gzip.decompress((HERE / "ledger.json.gz").read_bytes()))
    originals = {}
    for k, (rel, pin) in {"producer milestone": (f"{PM}/milestones/gg-common-native149-101.json", None),
                          "cluster handoff": (f"{PM}/milestones/gg-common-native149-101-cluster.json", None),
                          "independent review milestone": (f"{PM}/milestones/gg-common-native149-101-independent.json", None),
                          "coordinator readback": (f"{PM}/coordinator-native149-101-signed-fetch-readback.json", None),
                          "fetched outputs manifest": (f"{PROD}/cluster/fetched/outputs.sha256", None),
                          "producer provenance": (f"{PROD}/provenance.json", None)}.items():
        originals[f"checks/{rel}"] = {"what": k, "sha256": sha(camp / rel)}
    for src in (co["sources_private_pinned"], pr["sources_private_pinned"], rv["sources_private_pinned"]):
        for rel, h in src.items():
            originals.setdefault(rel, {"what": "fixture source", "sha256": h})
    for v in list(led["runs"].values()) + list(led["drops"].values()) + list(led["poles"].values()):
        originals.setdefault(v["file"], {"what": "fresh-field ledger / pole file (shipped as ledger.json.gz)", "sha256": v["sha256"]})
    chain_inputs = {}
    for q, nm in co["native_masters"].items():
        for k, v in nm["chain_inputs_private_pinned"].items():
            chain_inputs[v["file"]] = v["sha256"]
    unhashed = {}
    public_pins = {
        "119b8c08e4a8f9236e340e5000c7747c026d8c958e925208e3c8133e891b2680":
            "pinned in the public reduction/sector247_common_four_line/replay-spin-manifest.json (ae42e20)",
        "575f986b7a66746bf68ccb2f2fc9943640360fe0df5cfef78171941c092b71de":
            ("byte-identical to mask244-common-L6sjfdrL/lower/rows231.pkl (recorded by 4 predecessors) and pinned in the "
             "public reduction/sector247_common_native165/evidence.json.gz"),
    }
    for rel in json.loads((camp / PROD / "provenance.json").read_text())["inputs_used_as_found_without_prior_hash_record"]:
        h = prod_prov[rel]["sha256"]
        used_in_fit = rel in chain_inputs or "spinT" in rel
        unhashed[rel] = {"sha256": h,
                         "public_re_anchor": public_pins.get(h, "none: no public Git object pins this file"),
                         "role": ("input of the spin fits (parent-215 spin-transposed rows, stage s60_spin149)" if "spinT" in rel else
                                  "known-answer one-master-rotation cross-check only (stage s02_ka231_101); not an input of "
                                  "any shipped fit (the main 101 chain uses the mask244-common 231 plan/rows and its own plan103)"),
                         "input_of_shipped_fit": used_in_fit}
    return originals, chain_inputs, unhashed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parent", default="HEAD")
    ap.add_argument("--campaign", type=Path, help="the untracked checks/ directory")
    ap.add_argument("--manifest", action="store_true", help="write MANIFEST.sha256 only")
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location("release_149_101", HERE / "release.py")
    rel = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rel)
    if a.manifest:
        (HERE / rel.MANIFEST).write_text(rel.manifest_text(rel.read_files()))
        print(sha(HERE / rel.MANIFEST))
        return
    camp = a.campaign.resolve()
    originals, chain_inputs, unhashed = private_inventory(camp)
    prov = {
        "schema": "ttH-common247-native149-101-provenance-v1",
        "repository_inputs": {r: sha(ROOT / r) for r in rel.INPUTS.values()},
        "fixtures": {n: sha(HERE / n) for n in rel.FIXTURES},
        "public_row_union": public_union(a.parent),
        "private_not_shipped": {
            "why": WHY_PRIVATE,
            "originals_pinned": originals,
            "chain_inputs_of_the_shipped_fits_pinned": chain_inputs,
            "private_sibling_campaign_dependencies": PRIVATE_SIBLINGS,
            "upstream_inputs_without_predecessor_hash_record": unhashed,
            "statement": ("the clean replay needs none of these: it reads only the tracked package files and tracked "
                          "repository inputs; these digests let a holder of the private tree verify that the shipped "
                          "exact coefficients and ledgers were cut from exactly the reviewed products"),
        },
        "private_handoff_defects_not_edited": [
            "the producer milestone and the cluster handoff (both private, pinned above) each contain a workstation host "
            "name although they state that none is recorded; the private files are kept byte-identical and no host name "
            "appears in this package",
            "the cluster handoff prints the scheduler start/end in local CET without a zone suffix and keeps two "
            "placeholder history times; neither is copied here (UTC times below)",
            "the producer milestone quotes the T1[22] eps^-3 bound as a dimensionless raw product (1.16e-24) next to "
            "Born bounds and calls the weight-1 zero 'tabulated'; corrected here (Born bound in GeV^-2, analytic zero)",
            "the producer milestone's coverage sentence ('26 earlier rows, 20/21 open') is stale; recounted here from Git",
            "the producer milestone prints sqrtG3 as 1.8305622720348248...; the exact principal root of the same radicand "
            "is 1.8305622721963441... (the producer's contraction used the correct root: all numbers agree)",
        ],
        "timestamps_utc": {
            "cluster_staged": "2026-12-09T16:08:26Z",
            "pilot_job_stages": "2026-12-09T16:08:58Z .. 2026-12-09T16:21:35Z (attempts log, UTC)",
            "full_job_stages": "2026-12-09T16:22:33Z .. 2026-12-09T18:54:37Z (attempts log, UTC)",
            "full_job_scheduler_accounting": ("start 2026-12-09T16:22:29Z, end 2026-12-09T18:54:38Z (the scheduler printed "
                                              "17:22:29 .. 19:54:38 local CET, UTC+1, without a zone suffix)"),
            "outputs_fetched_and_verified": "2026-12-09T19:34:15Z",
            "producer_milestone": "2026-12-09T19:55Z",
            "coordinator_readback": "2026-12-09T19:45:52Z",
            "review_blind_predictions_frozen": "2026-12-09T21:41:16Z",
            "review_milestone": "2026-12-09T21:54:00Z",
        },
        "costs_kept_separate": {
            "producer_cluster": {"allocation": "cost-free (the scheduler reports no charge)", "cpus_reserved": 8,
                                 "memory_reserved": "48 GB", "full_job_elapsed_s": 9129, "full_job_cpu_s": 25953,
                                 "full_job_stage_wall_sum_s": 9115.6, "pilot_stage_wall_sum_s": 752.2, "stages": 45,
                                 "cgroup_peak_bytes": {"pilot": 2991894528, "full": 10193969152},
                                 "fits_wall_s": {"fit149": 2311.0, "fit101": 1844.2, "spin149": 1854.2, "spin101": 1630.8}},
            "producer_local": {"census_s": 51.6, "replay_contract_s": 7.7},
            "independent_review_local": {"total_measured_compute_wall_s": 2725.78, "workers": "at most 2 single-threaded",
                                         "cluster_jobs": 0},
            "release": "measured on the clean archive; see clean-replay.json",
        },
    }
    (HERE / "provenance.json").write_text(json.dumps(prov, indent=1, sort_keys=True) + "\n")
    print(json.dumps(prov["public_row_union"], indent=1)[:2000])


if __name__ == "__main__":
    main()
