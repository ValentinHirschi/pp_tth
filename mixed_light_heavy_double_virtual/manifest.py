#!/usr/bin/env python3
"""Hash public inputs, sources and products, or compare alternative heavy data by physical identity."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import mixed
import positive_cross

HERE = Path(__file__).resolve().parent
UPSTREAM = "2182f8bb61ff6820ab17510b7750af131def6161"
FIXTURES = (
    "results.json",
    "cdr.json",
    "checks.json",
    "monomials.json",
    "audit.json",
    "replay-times.json",
    "independent-review.json",
    "gg-positive-cross.json",
    "gg-positive-review.json",
)
SOURCES = (
    "arithmetic.py",
    "mixed.py",
    "cdr.py",
    "errors.py",
    "check.py",
    "audit.py",
    "positive_cross.py",
    "monomials.py",
    "manifest.py",
    "test_mixed.py",
    "regenerate.sh",
    "README.md",
)
EXTRAS = (
    "benchmarks/oracle/qq_heavy.csv",
    "benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv",
    positive_cross.SOURCE,
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def identity(events):
    values = {}
    if isinstance(events, dict):
        event_list = [(key, e) for key, e in events.items()]
    else:
        event_list = [(e["event"], e) for e in events]
    if sorted(a for a, _ in event_list) != sorted(mixed.EVENTS):
        raise ValueError("invalid heavy event set")
    for ev, row in event_list:
        for channel in ("qqbar", "gg"):
            for hel in mixed.helicities(row[channel]["helicities"], "helicity"):
                spin = "".join("+" if i == 1 else "-" for i in hel["helicity"])
                if channel == "gg":
                    families = {"M1_ordered": hel["M1_ordered"]}
                else:
                    families = {s: [hel[s]] for s in ("M1_bare", "M1_uv")}
                for field, cols in families.items():
                    if len(cols) != (3 if channel == "gg" else 1):
                        raise ValueError("wrong number of colours")
                    for col, ser in enumerate(cols):
                        powers = (0, 1) if channel == "gg" else (-1, 0, 1, 2)
                        if sorted(c["power"] for c in ser) != list(powers):
                            raise ValueError("wrong Laurent support")
                        for c in ser:
                            key = f"{ev}/{channel}/{spin}/{field}/{col}/{c['power']}"
                            values[key] = [c["re"], c["im"]]
    return values


def identity_digest(table):
    return hashlib.sha256(json.dumps(table, separators=(",", ":"), sort_keys=True).encode()).hexdigest()


def json_input(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as stream:
        return json.load(stream)


def build():
    root = HERE.parent
    ins = {}
    for path in sorted((*mixed.INPUTS.values(), *EXTRAS)):
        raw = (root / path).read_bytes()
        ins[path] = {
            "sha256": hashlib.sha256(raw).hexdigest(),
            "git_blob_sha1": hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest(),
        }
    heavy = identity(mixed.load("heavy_fixed")["events"])
    return {
        "schema": "pp_tth.mixed_light_heavy_double_virtual.manifest/2",
        "immutable_upstream_commit": UPSTREAM,
        "upstream_blobs": ins,
        "heavy_one_loop_identity": {
            "complex_coefficients": len(heavy),
            "sha256": identity_digest(heavy),
            "keys": "event/channel/four physical helicities/field/colour/Laurent power",
        },
        "sources_sha256": {name: digest(HERE / name) for name in SOURCES},
        "fixtures_sha256": {name: digest(HERE / "fixtures" / name) for name in FIXTURES},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument(
        "--compare-heavy",
        type=Path,
        help="compare M1 physics cells in a raw heavy export or historical subset",
    )
    args = ap.parse_args()
    if args.compare_heavy:
        other = identity(json_input(args.compare_heavy)["events"])
        current = identity(mixed.load("heavy_fixed")["events"])
        bad = [k for k in sorted(current.keys() | other.keys()) if current.get(k) != other.get(k)]
        print(
            json.dumps(
                {
                    "complex_coefficients": len(current),
                    "mismatches": len(bad),
                    "first_mismatches": bad[:8],
                    "public_logical_sha256": identity_digest(current),
                    "comparison_logical_sha256": identity_digest(other),
                    "comparison_raw_sha256": digest(args.compare_heavy),
                },
                indent=1,
            )
        )
        return int(bool(bad))
    src = HERE / "fixtures" / "manifest.json"
    now = build()
    if args.check:
        was = json.loads(src.read_text())
        bad = [k for k in sorted(was.keys() | now.keys()) if was.get(k) != now.get(k)]
        print("Manifest", "PASS" if not bad else "DIFFERS " + str(bad))
        return 3 if bad else 0
    src.write_text(json.dumps(now, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
