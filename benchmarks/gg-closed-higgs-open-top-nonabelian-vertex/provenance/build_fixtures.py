"""Build fixtures/ from the frozen producer campaign, the independent review and the release runs (maintainer tool).

Every fixture is a deterministic gzip (mtime 0, level 9) of the source bytes.  Producer and review files are copied
byte for byte, except that an absolute checkout root or interpreter path is replaced by a placeholder in the files
listed in REDACT (the original SHA-256, the redacted SHA-256 and the exact replacement are recorded in pins.json, so
the copy is verifiable against the review milestone by anyone holding the original bytes).

Usage (from the repository root, with the campaign directories present under checks/):
    python -B benchmarks/gg-closed-higgs-open-top-nonabelian-vertex/provenance/build_fixtures.py --root . \
        --release-dir checks/native-campaign/<release work directory>
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
PRODUCER = "checks/native-campaign/gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG"
W = "checks/native-campaign/post-maintenance-20261209T0909Z"
REVIEW = W + "/gg-closed-higgs-open-top-nonabelian32-independent-review-V4kR8nWp"
PRODUCER_MILESTONE = W + "/milestones/gg-closed-higgs-open-top-nonabelian32.json"
REVIEW_MILESTONE = W + "/milestones/gg-closed-higgs-open-top-nonabelian32-independent.json"
READBACK = W + "/coordinator-class-c-32-producer-readback.json"

PRODUCER_FILES = (["README.md", "MANIFEST.sha256", "PYTHON.txt", "results/census32.json", "results/summary.json",
                   "results/tables.md", "results/checks/controls_vertex.json", "results/checks/cross_checks.json"]
                  + [f"results/integrals/{p}.json" for p in ("archived", "authors1TeV")]
                  + [f"results/production/{p}-{s}.json" for p in ("archived", "authors1TeV") for s in ("mt", "mu1")]
                  + [f"results/variations/{p}-mt-{v}.json" for p in ("archived", "authors1TeV")
                     for v in ("n56", "ref_top", "cplx_m36_m4_48")]
                  + [f"scripts/{s}" for s in ("census32.py", "checks_c.py", "controls_vertex.py", "cross_checks_c.py",
                                              "integrals_c.py", "make_milestone_c.py", "make_summary_c.py",
                                              "make_tables_c.py", "run_c.py", "variations_chain.sh", "vertex_c.py")])
REVIEW_FILES = ["MANIFEST.sha256", "indep_blind_predictions.json", "indep_blind_predictions.sha256",
                "indep_post_unblind_audit.json", "indep_parent_anchors.json", "indep_inventory.json",
                "indep_assemble_blind.py", "indep_box_2d.py", "indep_closed_parents.py", "indep_inventory.py",
                "indep_kin_born.py", "indep_open_vertices.py", "indep_parent_anchors.py", "indep_post_unblind_audit.py",
                "indep_sign_controls.py", "indep_unblind_compare.py", "make_independent_milestone.py",
                "spot_replay/census32.json", "spot_replay/controls_vertex.json"]
# absolute paths that must not be published: (regex, placeholder)
REDACT = []   # set in main(): the checkout root given by --root -> <PP_TTH_ROOT>; interpreter store paths -> <PYTHON_ENV>
STORE = rb"/" + rb"nix" + rb"/store/[A-Za-z0-9._+-]+"


def gz(data):
    return gzip.compress(data, compresslevel=9, mtime=0)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def put(dst, data, src_label, original, pins):
    out = PKG / "fixtures" / (dst + ".gz")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(gz(data))
    rec = {"source": src_label, "sha256": sha(data), "bytes": len(data)}
    if original is not None and original != data:
        rec["original_sha256"] = sha(original)
        rec["redactions"] = sorted({p.decode() for _, p in REDACT if p in data})
    pins[dst] = rec


def redact(b):
    for pat, rep in REDACT:
        b = re.sub(pat, rep, b)
    return b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--release-dir", required=True)
    a = ap.parse_args()
    root = Path(a.root).resolve()
    REDACT[:] = [(re.escape(str(root)).encode(), b"<PP_TTH_ROOT>"), (re.escape(a.root.rstrip("/")).encode(), b"<PP_TTH_ROOT>"),
                 (STORE, b"<PYTHON_ENV>")]
    rel = root / a.release_dir
    pins = {}
    for f in PRODUCER_FILES:
        b = (root / PRODUCER / f).read_bytes()
        put("producer/" + f, redact(b), "producer:" + f, b, pins)
    b = (root / PRODUCER_MILESTONE).read_bytes()
    put("producer/milestone.json", redact(b), "W:milestones/gg-closed-higgs-open-top-nonabelian32.json", b, pins)
    b = (root / READBACK).read_bytes()
    put("producer/coordinator-readback.json", redact(b), "W:coordinator-class-c-32-producer-readback.json", b, pins)
    for f in REVIEW_FILES:
        b = (root / REVIEW / f).read_bytes()
        put("review/" + f, redact(b), "review:" + f, b, pins)
    b = (root / REVIEW_MILESTONE).read_bytes()
    put("review/milestone.json", redact(b), "W:milestones/gg-closed-higgs-open-top-nonabelian32-independent.json", b, pins)
    for p in sorted((rel / "release").glob("*.json")):
        b = p.read_bytes()
        assert redact(b) == b, f"private path in {p.name}"
        put("release/" + p.name, b, "release:" + p.name, None, pins)
    (PKG / "fixtures" / "pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
    print(len(pins), "fixtures")


if __name__ == "__main__":
    main()
