"""Pack the completed campaign's original UTF-8 records into a deterministic, lossless archive."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

PRIMARY = (
    "frozen/definitions.json",
    "frozen/definitions_1tev.json",
    "results/sensitivity.json",
    "results/recurrence_calibration.json",
    "results/comparison.json",
    "results/comparison_independent_2.json",
    "results/comparison_1tev.json",
    "logs/sensitivity-shard0.jsonl",
    "logs/sensitivity-shard1.jsonl",
)
FREEZES = [
    (
        "results/frozen_independent.json",
        "845049db1e37e18db48da9db8c59603f41da2ad880c4541c546bd47741282736",
    ),
    (
        "results/frozen_independent_2.json",
        "cd2c319f703c386c6c2590769af8e3247804eead165d044a942dcf979dcb52a8",
    ),
]


def pack(root, output):
    records = {name: (root / name).read_bytes() for name in PRIMARY}
    for name, digest in FREEZES:
        raw = (root / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Changed original freeze {name}")
        for master in json.loads(raw)["masters"].values():
            for method in master["methods"].values():
                key = "results/raw/" + method["file"]
                data = (root / key).read_bytes()
                if hashlib.sha256(data).hexdigest() != method["sha256"]:
                    raise ValueError(f"Changed raw master {key}")
                records[key] = data
    for path in sorted((root / "results/postfreeze").glob("*.json")):
        records[str(path.relative_to(root))] = path.read_bytes()
    for name, raw in list(records.items()):
        if name.startswith(("results/raw/", "results/postfreeze/")):
            for part, digest in (
                json.loads(raw).get("info", {}).get("parts", {}).items()
            ):
                key = "results/parts/" + part
                buf = (root / key).read_bytes()
                if hashlib.sha256(buf).hexdigest() != digest:
                    raise ValueError(f"Changed recurrence input {key}")
                records[key] = buf
    write_records(records, output)


def pack_review(root, output):
    name = "neon_review_summary.json"
    report = (root / name).read_bytes()
    records = {name: report}
    for filename, digest in json.loads(report)["evidence_files_sha256"].items():
        original = (root / filename).read_bytes()
        if hashlib.sha256(original).hexdigest() != digest:
            raise ValueError(f"Independent review source differs: {filename}")
        if (
            filename.endswith(".json")
            and filename != "part5_independent_analytic_spot.json"
        ):
            records[filename] = original
    write_records(records, output)


def write_records(records, output):
    body = json.dumps(
        {k: v.decode() for k, v in records.items()},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    # Suppress the filename and use the same OS header on Python 3.11 and later.
    with (
        output.open("xb") as stream,
        gzip.GzipFile(
            filename="", mode="wb", fileobj=stream, compresslevel=9, mtime=0
        ) as packed,
    ):
        packed.write(body)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("new_output", type=Path)
    parser.add_argument(
        "--review", action="store_true", help="Pack the independent audit directory."
    )
    args = parser.parse_args()
    (pack_review if args.review else pack)(args.campaign, args.new_output)
