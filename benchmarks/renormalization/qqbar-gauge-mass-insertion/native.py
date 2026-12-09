"""Regenerate both fixed events, their IBP tables and the previous Born and closed-top controls."""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time
from urllib.request import urlopen

from replay import EVENTS, HERE, ROOT, check, check_tables, read


UPSTREAM = ("https://raw.githubusercontent.com/Philipp-Alexander-Kreer/TTH/"
            "13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow")


def checked(data, expected, name):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"{name}: SHA-256 differs")
    return data


def prepare_scalars(work, boundary, golden):
    archive = ROOT / "one_loop_squared/fixtures/squared_transport_500gev.json.gz"
    data = checked(archive.read_bytes(), golden["transport_archive_sha256"], archive)
    transport = json.loads(gzip.decompress(data))
    target = work / "one_loop_amflow"
    target.mkdir()
    for name, expected in transport["boundary"]["files_sha256"].items():
        if boundary is None:
            with urlopen(f"{UPSTREAM}/{name}", timeout=30) as stream:
                data = stream.read()
        else:
            data = (boundary / name).read_bytes()
        (target / name).write_bytes(checked(data, expected, name))
    member = transport["channels"]["qqbar"]
    data = json.dumps(member["solution"], sort_keys=True, ensure_ascii=False, allow_nan=False,
                      separators=(",", ":")).encode()
    physical = work / "archived-qqbar.json"
    physical.write_bytes(checked(data, "8f299de304c059f449b46baa051f21ee7a3dd20f7b3bdeb11e53e1832b1192ec", physical))
    return target, physical


def reproduce(work, boundary, offline, bundled_tables):
    golden = read(HERE / "golden.json")
    published, archived = prepare_scalars(work, boundary, golden)
    durations = {}
    env = dict(os.environ, RAYON_NUM_THREADS="1", SYMBOLICA_HIDE_BANNER="1")

    def cargo(label, example, *args, reduction=False):
        command = ["cargo", "run", "--locked", "--release"]
        if offline:
            command.append("--offline")
        if reduction:
            command.extend(["--manifest-path", "reduction/Cargo.toml"])
        command.extend(["--example", example, "--", *map(str, args)])
        start = time.perf_counter()
        subprocess.run(command, cwd=ROOT, env=env, check=True)
        durations[label] = time.perf_counter() - start

    prior = work / "previous-born-and-closed-top.json"
    cargo("prior", "native_campaign_mass_second_derivative", prior)
    producer = "native_campaign_gauge_mass_insertion"
    tables = []
    signed = read(HERE / "signed-tables.json.gz") if bundled_tables else None
    for event in EVENTS:
        manifest = work / f"manifest-{event}.json"
        table = work / f"table-{event}.json"
        cargo("manifest_" + event, producer, "manifest", event, manifest)
        if signed is None:
            cargo("table_" + event, "point_table", manifest, table, reduction=True)
        else:
            table.write_text(json.dumps(signed[event]["table"], separators=(",", ":"), allow_nan=False))
        check_tables(work, event, golden["events"][event])
        tables.append(table)
    output = work / "native-report.json"
    cargo("native", producer, "run", output, prior, published, archived, *tables)
    (work / "command-wall-seconds.json").write_text(json.dumps(durations, indent=2) + "\n")
    check(read(output), work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-parent", type=Path, help="parent of a new replay directory")
    parser.add_argument("--published-boundary", type=Path, help="local pinned one_loop_amflow directory, for offline use")
    parser.add_argument("--offline", action="store_true", help="use only locally cached Cargo dependencies")
    parser.add_argument("--bundled-tables", action="store_true", help="use the pinned RustRed rows; still regenerate both native signed manifests and compare all rows to the exact recurrence")
    args = parser.parse_args()
    work = Path(tempfile.mkdtemp(prefix="pp-tth-qqbar-gauge-", dir=args.output_parent)).resolve()
    print(f"Native inputs and results: {work}", flush=True)
    try:
        reproduce(work, args.published_boundary, args.offline, args.bundled_tables)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"native replay failed: {exc}\n")
