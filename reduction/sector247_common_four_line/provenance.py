"""Steward-side provenance writer (not needed for the replay).

Pins the SHA-256 of every repository input and tracked fixture, the frozen producer and review files, and records
the release gates (producer clean replay through the corrected final check, spin/c'/column-19 diagnostics), an
immutable manifest of the private replay/spin products with an external final digest (the rolling summary that
pins itself is excluded by construction), observed modification times kept apart from self-reported timestamps,
and the public T1 row union read from the Git objects of the release parent:

    python -B -I reduction/sector247_common_four_line/provenance.py --campaign /path/to/checks --parent origin/main
"""
import argparse
import datetime
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PKG = "reduction/sector247_common_four_line"
REPO_INPUTS = ("benchmarks/two-loop-D0409-matched-masters.json", "benchmarks/two-loop-D0409-independent-sources.json",
               "benchmarks/two-loop-D0409-subsector-roots.json", "benchmarks/oracle/native_planar/events.json",
               "benchmarks/oracle/native_planar/bank-archived.json.gz",
               "benchmarks/oracle/native_planar/bank-fresh.json.gz",
               "benchmarks/oracle/native_planar/bank-paper1.json.gz",
               "reduction/fixtures/two-loop-gg-d0409-complete-95-ordinary.json.gz",
               f"{PKG}/coefficients.json.gz", f"{PKG}/paper-tables.json", f"{PKG}/producer.json",
               f"{PKG}/review.json", f"{PKG}/anchor.json", f"{PKG}/spin-coefficients.json.gz", f"{PKG}/spin.json",
               f"{PKG}/replay-evidence.json.gz", f"{PKG}/replay-check.json")
PM = "native-campaign/post-maintenance-20261209T0909Z"
REPLAY_SPIN = f"{PM}/milestones/gg-common-lower-replay-spin.json"
PRODUCER = "native-campaign/gg-common-lower-YCXvWH4s"
REVIEW_DIR = f"{PM}/common-247-four-line-independent-SsRvFsoh"
SPIN_DIR = "native-campaign/gg-common-lower-replay-spin-1Mp07FBQ"
BASIS = "oracle/two-loop/2312.08131v2/anc/T1/basis.m"
NEW_ROWS = [18, 19, 25, 26]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def utc_mtime(p):
    return datetime.datetime.fromtimestamp(Path(p).stat().st_mtime, datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def gates(camp):
    """Release gates: the producer's cold replays checked by the corrected final stage (replay-check.json, run from
    the retained full products), with the historical strict exit kept unchanged, and the spin diagnostics."""
    p = camp / REPLAY_SPIN
    d = json.loads(p.read_text())
    rc = json.loads((HERE / "replay-check.json").read_text())
    rep, spin = d["replay"], d["spin"]
    out = {"receipt": f"checks/{REPLAY_SPIN}", "receipt_sha256": sha(p), "producer_status": d["status"],
           "producer_self_reported_utc": d["utc"], "receipt_observed_mtime_utc": utc_mtime(p),
           "clean_end_to_end_replay": {}, "spin_cprime_column19": {}}
    for q in ("212", "228"):
        r, c = rep[q], rc["targets"][q]
        out["clean_end_to_end_replay"][q] = {
            "historical_replay_sh_rc": int(r["replay_sh_rc"]),
            "historical_failure": ("strict same_json of out/top212.json: metadata only (convention, basis_rows); "
                                   "preserved, not edited" if q == "212" else None),
            "producer_compare_ALL_EQUAL": r["compare"]["ALL_EQUAL"],
            "corrected_final_check_exit": rc["exit"], "corrected_final_check_passed": c["passed"],
            "rational_functions_identical": c["rational_functions"]["identical"],
            "fixture_byte_identical": c["fixture_cmp_equal"],
            "passed": bool(r["compare"]["ALL_EQUAL"] and c["passed"] and rc["exit"] == 0)}
        out["spin_cprime_column19"][q] = {"result_present": spin[q].get("result") is not None,
                                          "passed": spin[q].get("result") is not None}
    return out


def manifest(camp):
    """Immutable manifest of the private replay/spin products.  Every non-self pin of the final milestone is
    rehashed; the rolling summary.json (a byte copy of the milestone, which therefore cannot contain its own
    digest) is excluded by construction and its final digest is recorded here, outside it."""
    ms_path = camp / REPLAY_SPIN
    ms_bytes = ms_path.read_bytes()
    d = json.loads(ms_bytes)
    sd = camp / SPIN_DIR
    pins = dict(d["sha256"])
    for k, v in d["low_worker_repair"]["sha256"].items():
        pins.setdefault(str(Path(k)), v) if not k.startswith("..") else None
    self_names = [k for k in pins if (sd / k).exists() and (sd / k).read_bytes() == ms_bytes]
    files, mismatch = {}, {}
    n_top, n_lwr = len(d["sha256"]), len(d["low_worker_repair"]["sha256"])
    top_self = [k for k in self_names if k in d["sha256"]]
    top_match = sum(1 for k, v in d["sha256"].items() if k not in self_names and sha(sd / k) == v)
    total = len(pins)
    for k, v in sorted(pins.items()):
        if k in self_names:
            continue
        h = sha(sd / k)
        files[f"checks/{SPIN_DIR}/{k}"] = {"sha256": h, "observed_mtime_utc": utc_mtime(sd / k)}
        if h != v:
            mismatch[k] = {"pinned": v, "actual": h}
    ext = {}
    for k, v in d["low_worker_repair"]["sha256"].items():
        if k.startswith(".."):
            q = (sd / k).resolve()
            ext[str(q.relative_to(camp.parent))] = v
            if sha(q) != v:
                mismatch[k] = {"pinned": v, "actual": sha(q)}
    extra = [f"spin/run{t}/fit/spin{t}.{x}" for t in ("212", "228") for x in ("pkl", "json")]
    extra += [f"logs/{n}" for n in ("replay212np4.rc", "replay228np4.rc", "replay212np4.time", "replay228np4.time",
                                    "spin212.time", "spin228.time", "inputs-before.sha256", "inputs-after.sha256")]
    extra += [f"runs/replay{t}-np4/{n}" for t in ("212", "228") for n in ("stamps.txt", "fit.log")]
    for k in extra:
        files[f"checks/{SPIN_DIR}/{k}"] = {"sha256": sha(sd / k), "observed_mtime_utc": utc_mtime(sd / k),
                                           "note": "not pinned by the milestone; pinned here"}
    frozen = (sd / "logs/inputs-after.sha256").read_text().splitlines()
    prod = camp / "native-campaign/gg-common-lower-YCXvWH4s"
    unchanged = sum(1 for ln in frozen if sha((prod / ln.split(None, 1)[1]).resolve()) == ln.split(None, 1)[0])
    doc = {"schema": "ttH-common247-four-line-replay-spin-manifest-v1",
           "milestone": {"path": f"checks/{REPLAY_SPIN}", "final_sha256": sha(ms_path),
                         "observed_mtime_utc": utc_mtime(ms_path), "self_reported_utc": d["utc"]},
           "milestone_sha_fields": {"sha256": n_top, "low_worker_repair.sha256": n_lwr,
                                    "sha256_non_self_matching": f"{top_match}/{n_top - len(top_self)}",
                                    "distinct_paths_after_merging_duplicates": total},
           "self_excluded": {k: {"pinned_in_milestone": pins[k], "reason": "byte copy of the milestone itself (rolling "
                                 "summary); its pinned value is the digest of an earlier version", "final_sha256":
                                 sha(sd / k)} for k in self_names},
           "non_self_pins_matching": f"{total - len(self_names) - len(mismatch)}/{total - len(self_names)}",
           "mismatches": mismatch, "files": files, "frozen_producer_inputs_outside": ext,
           "original_frozen_inputs": {"list": f"checks/{SPIN_DIR}/logs/inputs-after.sha256",
                                      "list_sha256": sha(sd / "logs/inputs-after.sha256"),
                                      "unchanged": f"{unchanged}/{len(frozen)}"}}
    return doc


def observed_costs(camp):
    """Producer cold-replay and spin-fit costs as measured by its own tooling (GNU time and the cgroup monitor);
    elapsed includes the periods the host-memory guard kept the job frozen, which are given separately."""
    sd = camp / SPIN_DIR / "logs"
    out = {}
    for name in ("replay212np4", "replay228np4", "spin212", "spin228"):
        samples = [json.loads(x) for x in (sd / f"{name}.mon.jsonl").read_text().splitlines() if x.strip()]
        samples = [x for x in samples if "t" in x]
        frozen = sum(b["t"] - a["t"] for a, b in zip(samples, samples[1:]) if a.get("frozen"))
        freezes = sum(1 for a, b in zip(samples, samples[1:]) if b.get("frozen") and not a.get("frozen"))
        tv = {}
        for ln in (sd / f"{name}.time").read_text().splitlines():
            k, _, v = ln.strip().partition(": ")
            tv[k] = v
        out[name] = {"start_utc": (sd / f"{name}.start").read_text().strip(), "end_utc": (sd / f"{name}.end").read_text().strip(),
                     "elapsed_including_freezes": tv["Elapsed (wall clock) time (h:mm:ss or m:ss)"],
                     "frozen_seconds": round(frozen, 1), "freeze_episodes": freezes,
                     "tree_cpu_seconds": round(samples[-1]["cpu"]["usage_usec"] / 1e6, 1),
                     "tree_peak_GiB": round(max(x.get("mem_peak", 0) for x in samples) / 2 ** 30, 3),
                     "top_process_user_plus_system_seconds": round(float(tv["User time (seconds)"]) + float(tv["System time (seconds)"]), 2),
                     "top_process_max_rss_kB": int(tv["Maximum resident set size (kbytes)"]),
                     "exit_status": int(tv.get("Exit status", "0")),
                     "sources": {f"checks/{SPIN_DIR}/logs/{name}.{x}": sha(sd / f"{name}.{x}") for x in ("mon.jsonl", "time")}}
    out["note"] = ("measured by the producer's GNU time and cgroup monitor on a shared node (host load 170-3,100 on 384 "
                   "cores); elapsed includes frozen periods; tree CPU and peak memory are separate quantities and must "
                   "not be added across jobs")
    return out


def public_union(parent, new_rows=NEW_ROWS):
    """T1 rows below T1 223 whose complete fixed-basis 247 projection is public at `parent` (its Git objects)."""
    git = lambda *a: subprocess.run(["git", "-C", str(ROOT), *a], check=True, capture_output=True,  # noqa: E731
                                    text=True).stdout
    parent = git("rev-parse", parent).strip()
    entries = {}
    for path in git("ls-tree", "-r", "--name-only", parent, "reduction").split():
        if path.endswith("projections.json") and not path.startswith(PKG):
            doc = json.loads(git("show", f"{parent}:{path}"))
            rows = sorted({r for t in (doc.get("targets") or {}).values() if isinstance(t, dict)
                           for r in t.get("T1_rows", [])})
            rows += (doc.get("coverage") or {}).get("new_directions", [])
            if rows:
                entries[path] = {"blob": git("rev-parse", f"{parent}:{path}").strip(), "rows": sorted(set(rows))}
    for path, rx, rows in (("reduction/sector245_feed/README.md", r"T1\[85\] and T1\[86\]", [85, 86]),
                           ("reduction/sector215_born/README.md", r"signed feed to T1\[78,79\]", [78, 79])):
        text = git("show", f"{parent}:{path}")
        assert re.search(rx, text), (path, rx)
        entries[path] = {"blob": git("rev-parse", f"{parent}:{path}").strip(), "rows": rows, "how": f"literal '{rx}'"}
    pub = sorted({r for e in entries.values() for r in e["rows"]})
    overlap = sorted(set(pub) & set(new_rows))
    after = sorted(set(pub) | set(new_rows))
    return {"parent": parent, "packages": entries, "public_rows_at_parent": pub, "public_count_at_parent": len(pub),
            "this_release_rows": new_rows, "already_public_overlap": overlap,
            "public_rows_after_release": after, "public_count_after_release": len(after),
            "rule": ("union of the targets[*].T1_rows / coverage.new_directions of every public projections.json and "
                     "the literal 78/79, 85/86 releases at the parent; private or concurrent packages count only once "
                     "they are on the parent")}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path)
    ap.add_argument("--parent", default="origin/main", help="release parent for the public row union")
    a = ap.parse_args()
    camp = a.campaign.resolve()
    old = HERE / "provenance.json"
    prev = json.loads(old.read_text()) if old.exists() else {}
    coef = json.loads(gzip.decompress((HERE / "coefficients.json.gz").read_bytes()))
    prod = json.loads((HERE / "producer.json").read_text())
    review = json.loads((HERE / "review.json").read_text())
    frozen = {}
    for t in coef["targets"].values():
        frozen.update(t["sources"])
    for t in prod["targets"].values():
        frozen.update(t["sources"])
    frozen.update(prod["code_and_receipts_sha256"])
    frozen[prod["handoff"]["receipt"]] = prod["handoff"]["sha256"]
    frozen.update(review["sources"])
    frozen[review["receipt"]] = review["receipt_sha256"]
    for line in (camp / REVIEW_DIR / "inputs.sha256").read_text().splitlines():
        h, p = line.split(None, 1)
        p = p.split(" (")[0]          # e.g. 'nf247.pkl (hashed in extract-k.json)'
        frozen[str((camp / REVIEW_DIR / p).resolve().relative_to(camp.parent))] = h
    drift = {p: ("missing" if not (camp.parent / p).exists() else "changed")
             for p, h in frozen.items() if not (camp.parent / p).exists() or sha(camp.parent / p) != h}
    doc = {
        "schema": "ttH-common247-four-line-provenance-v1",
        "repository_inputs": {p: sha(ROOT / p) for p in REPO_INPUTS},
        "frozen_campaign_files": {"base": "pp_tth checkout containing checks/", "sha256": dict(sorted(frozen.items())),
                                  "changed_since_extraction": drift},
        "producer": {"directory": f"checks/{PRODUCER}", "owner": "producer research sub-agent of the native campaign",
                     "handoff": prod["handoff"]["receipt"]},
        "independent_review": {"receipt": review["receipt"], "receipt_sha256": review["receipt_sha256"],
                               "directory": f"checks/{REVIEW_DIR}",
                               "credit": "independent review sub-agent (own family, IBP, eliminator, chain, parametric anchor)"},
        "gates": gates(camp),
        "public_row_union": public_union(a.parent),
        "producer_observed_costs": observed_costs(camp),
    }
    man = manifest(camp)
    man_text = json.dumps(man, indent=1, sort_keys=True) + "\n"
    (HERE / "replay-spin-manifest.json").write_text(man_text)
    doc["replay_spin_manifest"] = {"file": f"{PKG}/replay-spin-manifest.json", "sha256": sha(HERE / "replay-spin-manifest.json"),
                                   "note": "external final digest of the manifest; the manifest does not contain it"}
    doc["clean_archive"] = {"receipt": f"{PKG}/clean-replay.json",
                            "note": "written by verify_archive.py on a git archive of the release commit"}
    (HERE / "provenance.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(json.dumps({"frozen_files": len(frozen), "drift": drift, "gates": doc["gates"],
                      "manifest": {k: man[k] for k in ("milestone", "milestone_sha_fields", "non_self_pins_matching",
                                                        "mismatches", "original_frozen_inputs")},
                      "public_row_union": {k: v for k, v in doc["public_row_union"].items() if k != "packages"}},
                     indent=1))


if __name__ == "__main__":
    main()
