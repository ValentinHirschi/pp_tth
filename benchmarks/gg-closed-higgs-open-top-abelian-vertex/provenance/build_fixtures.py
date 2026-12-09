"""Build fixtures/ from the frozen producer campaign, the independent review and the coordinator readbacks.

Maintainer tool; the package itself never reads outside the repository.  Every fixture is a deterministic gzip
(mtime 0, level 9) of a scrubbed copy of the source bytes.  The scrub replaces
  - the absolute checkout root by <PP_TTH_ROOT> and an interpreter store path by <PYTHON_ENV>;
  - the build host's name by <HOST> and an orchestrator thread id by <THREAD_ID>;
  - the private campaign root by <CAMPAIGN_ROOT> and every dated campaign-directory name that occurs in the copied
    bytes by a neutral label <DIR:name-without-date-and-suffix>.
For every scrubbed file, fixtures/pins.json records the SHA-256 of the original bytes and the placeholders used, so
each copy remains verifiable against the milestone hashes by anyone holding the original bytes.  The private
directory names are not stored here: they are given on the command line.

Usage (from the repository root, with the campaign directories present):
    python -B benchmarks/gg-closed-higgs-open-top-abelian-vertex/provenance/build_fixtures.py --root . \
        --campaign-root <campaign root> --producer <producer dir> --coordination <coordination dir> \
        --review <review dir, inside the coordination dir>
"""
import argparse
import gzip
import hashlib
import json
import re
import socket
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
SINGLE = {  # destination -> source (relative to the coordination directory)
    "producer/milestone.json": "milestones/gg-closed-higgs-open-top-abelian28.json",
    "producer/coordinator-producer-readback.json": "coordinator-gg-closed-higgs-abelian28-producer-readback.json",
    "review/milestone.json": "milestones/gg-closed-higgs-open-top-abelian28-independent.json",
    "review/coordinator-review-readback.json": "coordinator-class-b28-review-readback.json",
    "review/coordinator-six-box-2d-default-receipt.json": "coordinator-class-b28-six-box-2d-replay.json",
    "review/coordinator-six-box-2d-primary-receipt.json": "coordinator-class-b28-six-box-2d-production-grid-replay.json",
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
THREAD = rb"(orchestrator thread )[0-9a-f]{8}(?:-[0-9a-f]{4}){0,3}(?:-[0-9a-f]{12})?"
DATED = re.compile(r"^(?P<base>[a-z0-9][a-z0-9-]*?)-20\d{6}(?:T\d{4}Z)?(?:-[A-Za-z0-9]{8})?$")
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
        rec["redactions"] = sorted({p.decode().replace("\\1", "") for _, p in REDACT
                                    if p.replace(b"\\1", b"") in data})
    pins[dst] = rec


def dated_labels(campaign_root, extra_dirs):
    """Neutral labels for every dated directory name under the campaign root (and the given extra directories)."""
    names = {d.name for d in campaign_root.iterdir() if d.is_dir()}
    for d in extra_dirs:
        names |= {x.name for x in d.iterdir() if x.is_dir()}
    out = {}
    for n in sorted(names):
        m = DATED.match(n)
        if m:
            out[n] = "<DIR:" + m.group("base") + ">"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, help="checkout root")
    ap.add_argument("--campaign-root", required=True, help="campaign root, relative to --root")
    ap.add_argument("--producer", required=True, help="producer campaign directory, relative to --root")
    ap.add_argument("--coordination", required=True, help="coordination directory, relative to --root")
    ap.add_argument("--review", required=True, help="review directory, relative to --root")
    a = ap.parse_args()
    root = Path(a.root).resolve()
    camp, coord = root / a.campaign_root, root / a.coordination
    labels = dated_labels(camp, [coord])
    REDACT[:] = [(re.escape(str(root)).encode(), b"<PP_TTH_ROOT>"), (STORE, b"<PYTHON_ENV>"),
                 (re.escape(a.campaign_root.strip("/")).encode(), b"<CAMPAIGN_ROOT>"),
                 (rb"\b" + re.escape(socket.gethostname()).encode() + rb"\b", b"<HOST>"), (THREAD, b"\\1<THREAD_ID>")]
    REDACT.extend((rb"\b" + re.escape(n).encode() + rb"\b", lab.encode())
                  for n, lab in sorted(labels.items(), key=lambda t: -len(t[0])))
    pins = {}
    for f in PRODUCER_FILES:
        put("producer/" + f, (root / a.producer / f).read_bytes(), "producer:" + f, pins)
    for f in REVIEW_FILES:
        put("review/" + f, (root / a.review / f).read_bytes(), "review:" + f, pins)
    for dst, src in SINGLE.items():
        put(dst, (coord / src).read_bytes(), "coordination:" + src, pins)
    (PKG / "fixtures" / "pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
    print(len(pins), "fixtures")


if __name__ == "__main__":
    main()
