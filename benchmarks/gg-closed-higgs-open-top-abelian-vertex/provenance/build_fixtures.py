"""Build fixtures/ from the frozen producer campaign, the independent review and the coordinator readbacks.

Maintainer tool; the package itself never reads outside the repository.  Every fixture is a deterministic gzip
(mtime 0, level 9) of the source bytes.  Files are copied byte for byte, except that an absolute checkout root or
interpreter store path is replaced by a placeholder (<PP_TTH_ROOT>, <PYTHON_ENV>); for those files the original
SHA-256 and the placeholders are recorded in fixtures/pins.json, so each copy remains verifiable against the
milestone hashes by anyone holding the original bytes.

Usage (from the repository root, with the campaign directories present under checks/):
    python -B benchmarks/gg-closed-higgs-open-top-abelian-vertex/provenance/build_fixtures.py --root .
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
PRODUCER = "checks/native-campaign/gg-closed-higgs-open-top-abelian28-20261209-yg2eovpI"
W = "checks/native-campaign/post-maintenance-20261209T0909Z"
REVIEW = W + "/gg-closed-higgs-open-top-abelian28-independent-20261209T1835Z"
SINGLE = {  # destination -> source (relative to the checkout root)
    "producer/milestone.json": W + "/milestones/gg-closed-higgs-open-top-abelian28.json",
    "producer/coordinator-producer-readback.json": W + "/coordinator-gg-closed-higgs-abelian28-producer-readback.json",
    "review/milestone.json": W + "/milestones/gg-closed-higgs-open-top-abelian28-independent.json",
    "review/coordinator-review-readback.json": W + "/coordinator-class-b28-review-readback.json",
    "review/coordinator-six-box-2d-default-receipt.json": W + "/coordinator-class-b28-six-box-2d-replay.json",
    "review/coordinator-six-box-2d-primary-receipt.json": W + "/coordinator-class-b28-six-box-2d-production-grid-replay.json",
}
PRODUCER_FILES = (["README.md", "MANIFEST.sha256", "PYTHON.txt", "results/census28.json", "results/summary.json",
                   "results/tables.md", "results/input_pins.sha256", "results/checks/cross_checks.json",
                   "results/checks/vertex_checks.json"]
                  + [f"results/production/{p}-{s}.json" for p in ("archived", "authors1TeV") for s in ("mt", "mu1")]
                  + [f"results/variations/{p}-{v}.json" for p in ("archived", "authors1TeV")
                     for v in ("mt-quad_m48_m4_64", "mu1-quad_m48_m4_64", "ref_top-mt")]
                  + [f"scripts/{s}" for s in ("census28.py", "cross_checks.py", "make_summary.py", "run_b.py",
                                              "tables.py", "vertex_checks.py", "vertex.py")]
                  + [f"logs/{s}" for s in ("run-archived.log", "run-authors1TeV.log", "var-archived-quad_m48_m4_64.log",
                                           "var-archived-ref_top.log", "var-authors1TeV-quad_m48_m4_64.log",
                                           "var-authors1TeV-ref_top.log", "vertex_checks.log")])
REVIEW_FILES = (["results/blinded_predictions.json", "results/indep_census28.json", "results/indep_parents_check.json",
                 "results/post_unblind_audit.json", "results/post_unblind_refinements.json",
                 "pins/blinded_predictions.sha256", "pins/blinded_producer_files.sha256",
                 "pins/blinded_producer_milestone.sha256", "pins/unblinding_log.json"]
                + [f"scripts/{s}" for s in ("build_final_milestone.py", "indep_box2d.py", "indep_census_and_colour.py",
                                            "indep_full28.py", "indep_parents.py", "indep_vertex.py",
                                            "post_unblind_audit.py", "post_unblind_refinements.py")])
STORE = rb"/" + rb"nix" + rb"/store/[A-Za-z0-9._+-]+"
REDACT = []


def gz(data):
    return gzip.compress(data, compresslevel=9, mtime=0)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def redact(b):
    for pat, rep in REDACT:
        b = re.sub(pat, rep, b)
    return b


def put(dst, original, label, pins):
    data = redact(original)
    out = PKG / "fixtures" / (dst + ".gz")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(gz(data))
    rec = {"source": label, "sha256": sha(data), "bytes": len(data)}
    if data != original:
        rec["original_sha256"] = sha(original)
        rec["redactions"] = sorted({p.decode() for _, p in REDACT if p in data})
    pins[dst] = rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    a = ap.parse_args()
    root = Path(a.root).resolve()
    REDACT[:] = [(re.escape(str(root)).encode(), b"<PP_TTH_ROOT>"), (STORE, b"<PYTHON_ENV>")]
    pins = {}
    for f in PRODUCER_FILES:
        put("producer/" + f, (root / PRODUCER / f).read_bytes(), "producer:" + f, pins)
    for f in REVIEW_FILES:
        put("review/" + f, (root / REVIEW / f).read_bytes(), "review:" + f, pins)
    for dst, src in SINGLE.items():
        put(dst, (root / src).read_bytes(), "W:" + src.split(W + "/", 1)[1], pins)
    (PKG / "fixtures" / "pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
    print(len(pins), "fixtures")


if __name__ == "__main__":
    main()
