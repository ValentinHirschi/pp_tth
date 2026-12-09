#!/usr/bin/env python3
"""Prepare the two fixed native scalar sources without running transport or graph reduction."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
UPSTREAM = "https://raw.githubusercontent.com/Philipp-Alexander-Kreer/TTH/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow"
SOLUTION = "one_loop_squared/fixtures/squared_transport_500gev.json.gz"
FIELDS = (
    "schema",
    "event",
    "channel",
    "point",
    "masters",
    "first_power",
    "last_power",
    "working_bits",
    "verified_digits",
    "accepted_charts",
    "values",
)


def verified(data, digest, name):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def output(path, data):
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"existing file differs: {path}")
    else:
        with path.open("xb") as f:
            f.write(data)


def prepare(destination, directory):
    manifest = json.loads((HERE / "manifest.json").read_bytes())
    sources = manifest["originals_sha256"]
    target = destination / "one_loop_amflow"
    target.mkdir(parents=True, exist_ok=True)
    for name in ("calc.wl", "config", "results"):
        expected = sources["checks/authors-amf-point/" + name]
        if (target / name).is_file():
            data = (target / name).read_bytes()
        elif directory is not None:
            data = (directory / name).read_bytes()
        else:
            with urlopen(f"{UPSTREAM}/{name}", timeout=30) as response:
                data = response.read()
        output(target / name, verified(data, expected, name))
    archive = verified((ROOT / SOLUTION).read_bytes(), manifest["tracked_sources_sha256"][SOLUTION], SOLUTION)
    entry = json.loads(gzip.decompress(archive))["channels"]["gg"]
    expected = sources[
        "checks/native-campaign/pp-loop-squared-500gev-20261208/transport/archived-gg-2-cold.json"
    ]
    if entry["raw_sha256"] != expected:
        raise ValueError("500 GeV master source mismatch")
    packet = {key: entry["solution"][key] for key in FIELDS}
    data = (json.dumps(packet, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n").encode()
    output(
        destination / "archived-gg.json",
        verified(data, manifest["native_prepared_solution_sha256"], "archived-gg.json"),
    )
    print(f"Verified 1 TeV published measurements and 500 GeV gg masters in {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--published-boundary", type=Path, help="read the three published files from this local directory"
    )
    options = parser.parse_args()
    try:
        prepare(options.directory, options.published_boundary)
    except (ValueError, OSError, KeyError) as exc:
        parser.exit(1, f"prepare failed: {exc}\n")
