"""Assemble the release fixtures from the private producer campaign (maintainer step; the verifier never needs it).

Every shipped producer file is stored gzip-compressed with a zero timestamp; its decompressed bytes must equal the
producer MANIFEST.sha256 entry, and the manifest and the producer handoff are themselves pinned by sha256.
Small text files (README, scripts, checks, GNU time logs) go into one record whose entries are pinned the same way.

  python -B build.py PRODUCER_CAMPAIGN_DIR PRODUCER_HANDOFF_JSON
  python -B build.py --review REVIEW_MILESTONE REVIEW_DIR      ship the independent review and its evidence (pinned bytes)
"""
import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
MANIFEST_SHA256 = "395b660ee695556fa3a42cae33881f86393da660dba273af18a3c06b256440f8"
HANDOFF_SHA256 = "73ce0207a303d36f0f841b897db7c105862a8f7b96ce010f5f1acd61a90d987b"
EVENTS, SCALES = ("archived", "1TeV"), ("mt", "mu1")
SHIPPED = ([f"results/methodA/all18-{e}-{m}.json" for e in EVENTS for m in SCALES]
           + [f"results/controls/A-all18-{c}.json" for c in ("archived-mt-ref_top", "archived-mt-ref_shift",
                                                             "archived-mt-eps_generic", "archived-mt-eps1_to_p1",
                                                             "1TeV-mt-ref_top", "1TeV-mt-eps_generic")]
           + ["results/controls/A-real8-archived-mt-wrong_sym.json"]
           + [f"results/methodB/B-{e}-{m}.json" for e in EVENTS for m in SCALES]
           + [f"results/methodB/B-{e}-mt-n48.json" for e in EVENTS]
           + ["results/selection.json", "results/summary.json"])
RECORD_PREFIXES = ("README.md", "PYTHON.txt", "results/checks/", "scripts/", "logs/")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def key_of(name):
    return "producer-" + name.replace("results/", "").replace("/", "-") + ".gz"


def gz(raw):
    return gzip.compress(raw, compresslevel=9, mtime=0)


def main(src, handoff):
    src = Path(src)
    man_raw = (src / "MANIFEST.sha256").read_bytes()
    assert sha(man_raw) == MANIFEST_SHA256, "producer manifest bytes"
    ho = Path(handoff).read_bytes()
    assert sha(ho) == HANDOFF_SHA256, "producer handoff bytes"
    man = {}
    for line in man_raw.decode().splitlines():
        h, n = line.split(None, 1)
        man[n.strip().lstrip("./")] = h
    FIX.mkdir(exist_ok=True)
    pins = {"manifest_sha256": MANIFEST_SHA256, "handoff_sha256": HANDOFF_SHA256, "manifest_entries": len(man),
            "shipped": {}, "record_files": {}, "not_shipped": {}}
    for n in SHIPPED:
        raw = (src / n).read_bytes()
        assert sha(raw) == man[n], n
        k = key_of(n)
        (FIX / k).write_bytes(gz(raw))
        pins["shipped"][k] = {"source": n, "sha256": man[n], "bytes": len(raw)}
    rec = {"MANIFEST.sha256": man_raw.decode()}
    for n, h in sorted(man.items()):
        if n in SHIPPED:
            continue
        if n.startswith(RECORD_PREFIXES):
            raw = (src / n).read_bytes()
            assert sha(raw) == h, n
            rec[n] = raw.decode()
            pins["record_files"][n] = h
        else:
            pins["not_shipped"][n] = h
    (FIX / "producer-record.json.gz").write_bytes(gz(json.dumps(rec, sort_keys=True, indent=0).encode()))
    (FIX / "producer-handoff.json").write_bytes(ho)
    (FIX / "producer-pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
    print(len(pins["shipped"]), "shipped,", len(pins["record_files"]), "record,", len(pins["not_shipped"]), "pinned only")


REVIEW_SHA256 = "1a710bda973d17ad1330da3e707a439ec1fe6f547f6eac87e3d4fda338054beb"
REVIEW_MANIFEST_SHA256 = "ccada02d8c22e6c98e9cd9bc15f35de546b769b284703722f364cdb4adf1f5af"
REVIEW_EVIDENCE = ("README.md", "results/review_data.json",
                   "results/run-archived-mt2-nominal+ref_top+ref_shift+eps_generic+ref_q+generic_new-n64-S24x8-lam0.0,2.0-none.json",
                   "results/run-1TeV-mt2-nominal+ref_top+ref_shift+eps_generic+ref_q+generic_new-n64-S32x8-lam0.0,1.0-none.json",
                   "results/run-archived-1-nominal-n64-S32x8-lam0.0,1.0-none.json",
                   "results/run-1TeV-1-nominal-n64-S32x8-lam0.0,1.0-none.json")
REVIEW_KEYS = {"README.md": "review-README.md.gz", "results/review_data.json": "review-data.json.gz",
               REVIEW_EVIDENCE[2]: "review-run-archived-mt-chosen-contour.json.gz",
               REVIEW_EVIDENCE[3]: "review-run-1TeV-mt-chosen-contour.json.gz",
               REVIEW_EVIDENCE[4]: "review-run-archived-mu1-nominal.json.gz",
               REVIEW_EVIDENCE[5]: "review-run-1TeV-mu1-nominal.json.gz"}


def review(milestone, review_dir):
    """Ship the independent review milestone and the evidence the verifier re-reads (bytes pinned to its MANIFEST)."""
    rd = Path(review_dir)
    ms = Path(milestone).read_bytes()
    assert sha(ms) == REVIEW_SHA256, "review milestone bytes"
    man_raw = (rd / "MANIFEST.sha256").read_bytes()
    assert sha(man_raw) == REVIEW_MANIFEST_SHA256, "review manifest bytes"
    man = {}
    for line in man_raw.decode().splitlines():
        h, n = line.split(None, 1)
        man[n.strip().lstrip("./")] = h
    out = FIX / "review"
    out.mkdir(exist_ok=True)
    pins = {"milestone_sha256": REVIEW_SHA256, "manifest_sha256": REVIEW_MANIFEST_SHA256, "manifest_entries": len(man),
            "files": {}}
    (out / "review-milestone.json.gz").write_bytes(gz(ms))
    (out / "review-MANIFEST.sha256").write_bytes(man_raw)
    for n in REVIEW_EVIDENCE:
        raw = (rd / n).read_bytes()
        assert sha(raw) == man[n], n
        (out / REVIEW_KEYS[n]).write_bytes(gz(raw))
        pins["files"][REVIEW_KEYS[n]] = {"source": n, "sha256": man[n], "bytes": len(raw)}
    (out / "review-pins.json").write_text(json.dumps(pins, indent=1, sort_keys=True) + "\n")
    print(len(pins["files"]), "review evidence files shipped")


if __name__ == "__main__":
    if sys.argv[1] == "--review":
        review(*sys.argv[2:])
    else:
        main(*sys.argv[1:3])
