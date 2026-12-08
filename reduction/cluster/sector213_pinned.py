"""Pinned external references of the sector-213 release, in one tracked file.

reduction/fixtures/two-loop-gg-sector213-pinned-inputs.json.gz holds exact
extracts of two inputs that live only in campaign directories, each with the
SHA-256 of its source files:

  blackbox         the mask-213 entries of the independent five-line black box
                   (own one-loop IBP + direct Feynman-parameter controls): both
                   endpoints, s4 'value' and s0 's0_value', per-entry
                   tolerances, chart and conventions, plus the SHA-256 of the
                   original reference files and of its checker.
                   sector213_blackbox_reference.py is that checker's comparison
                   logic reading these entries;
  first_run_n_l1   the n_l^1 increment and cumulative of the first sector-213
                   run (continuity control for the release cumulative).

`python -B sector213_pinned.py build OUT --blackbox DIR --first-run FILE` writes
the file from the original sources; `verify` with the same sources rebuilds it
and requires byte equality.  The replay only reads the packed file.  Needs only
the standard library.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PINNED = ROOT / "reduction/fixtures/two-loop-gg-sector213-pinned-inputs.json.gz"
SCHEMA = "ttH-sector213-pinned-inputs-v2"
BLACKBOX_FILES = ("check_blackbox.py", "reference-500_GeV.json", "reference-fixed_mass_paper1.json")

_CACHE = {}


def load():
    if "doc" not in _CACHE:
        raw = PINNED.read_bytes()
        doc = json.loads(gzip.decompress(raw))
        if doc["schema"] != SCHEMA:
            raise ValueError("unexpected pinned-input schema")
        _CACHE["doc"] = doc
        _CACHE["sha256"] = hashlib.sha256(raw).hexdigest()
    return _CACHE["doc"]


def pinned_sha256():
    load()
    return _CACHE["sha256"]


def blackbox_reference(point):
    return load()["blackbox"]["references"][point]


def first_run_n_l1():
    return load()["first_run_n_l1"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_doc(blackbox_dir, first_run_path):
    refs = {}
    for point in ("500_GeV", "fixed_mass_paper1"):
        ref = json.loads((blackbox_dir / f"reference-{point}.json").read_bytes())
        refs[point] = {k: ref[k] for k in ("schema", "point", "chart_h_s_t13_t14_t23_t24", "conventions")}
        refs[point]["words"] = [w for w in ref["words"] if w["mask"] == 213]
        refs[point]["words_with_other_masks_omitted"] = sorted({w["mask"] for w in ref["words"] if w["mask"] != 213})
    first = json.loads(first_run_path.read_bytes())
    return {
        "schema": SCHEMA,
        "blackbox": {
            "source": "independent five-line black box (own IBP + direct Feynman-parameter controls), mask-213 entries",
            "source_sha256": {f: sha(blackbox_dir / f) for f in BLACKBOX_FILES},
            "references": refs,
        },
        "first_run_n_l1": {
            "source": "first sector-213 run, cumulative-born.json (n_l^1 only)",
            "source_sha256": sha(first_run_path),
            "previous_cumulative_sha256": first["previous_cumulative_sha256"],
            "boundaries": {b: {k: first["boundaries"][b][k] for k in ("sector213_new_increment", "cumulative")} for b in ("s4", "s0")},
        },
    }


def encode(doc):
    return gzip.compress(json.dumps(doc, separators=(",", ":")).encode() + b"\n", mtime=0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=("build", "verify"))
    ap.add_argument("output", type=Path, nargs="?", default=PINNED)
    ap.add_argument("--blackbox", type=Path, required=True, help="black-box directory with the reference files and checker")
    ap.add_argument("--first-run", type=Path, required=True, help="cumulative-born.json of the first sector-213 run")
    args = ap.parse_args()
    data = encode(build_doc(args.blackbox, args.first_run))
    if args.mode == "build":
        args.output.write_bytes(data)
        print(args.output, len(data), hashlib.sha256(data).hexdigest())
    else:
        same = args.output.read_bytes() == data
        print(json.dumps({"pinned": str(args.output), "rebuilt_from_sources_byte_identical": same,
                          "sha256": hashlib.sha256(data).hexdigest()}))
        if not same:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
