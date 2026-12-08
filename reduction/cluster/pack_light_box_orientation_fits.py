"""Preserve the separate D0937 and D0939 fits by storing their exact difference beside their sum."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from time import perf_counter

from project_light_box_helicities import decode
from project_light_box_pair import IDS
from shared_triangle_chain import ROOT, native_weights

SUM_FILE = ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
DIFFERENCE_FILE = (
    ROOT / "benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz"
)


def build(directory, output):
    start = perf_counter()
    summed_bytes = gzip.decompress(SUM_FILE.read_bytes())
    summed = json.loads(summed_bytes)
    spin_sums = decode(summed)
    differences = {w: [] for w in spin_sums[0]}
    row_hashes = {}
    anchors = [
        json.loads(
            gzip.decompress(
                (
                    ROOT / f"benchmarks/two-loop-{name}-uncut-scalar-numerator.json.gz"
                ).read_bytes()
            )
        )
        for name in ("D0937", "D0939")
    ]
    for h, spin_sum in enumerate(spin_sums):
        pair = []
        for name, identity, anchor in zip(
            ("D0937", "D0939"), IDS, anchors, strict=True
        ):
            source = json.loads((directory / f"{name}-h{h}.json").read_bytes())
            if (
                (
                    source["native_id"],
                    source["helicity_index"],
                    source["ordered_colour_index"],
                )
                != (identity, h, 2)
                or source["exact_kinematic_chart"] != summed["chart"]
                or source["cubic_spin_degree_certificate"]["maximum_degree"] != 1
                or any(
                    source[k] != anchor[k]
                    for k in (
                        "point",
                        "model_fingerprint",
                        "physical_edge_order",
                        "isp_forms",
                        "isp_constants",
                    )
                )
                or (h == 11 and source["rows"] != anchor["rows"])
            ):
                raise ValueError(
                    f"inconsistent routing, fit or point for {name} helicity {h}"
                )
            rows = json.dumps(
                source["rows"], sort_keys=True, separators=(",", ":"), allow_nan=False
            ).encode()
            row_hashes[f"{name}-h{h}"] = hashlib.sha256(rows).hexdigest()
            weights = native_weights(source)
            if weights.keys() != spin_sum.keys():
                raise ValueError(f"native support differs for {name} helicity {h}")
            pair.append(weights)
        for word, expected in spin_sum.items():
            left, right = (source[word] for source in pair)
            if any(any(z) for z in (*left[2:], *right[2:])):
                raise ValueError("nonzero quadratic term in an affine fit")
            for a, b, total in zip(left[:2], right[:2], expected, strict=True):
                for x, y, s in zip(a, b, total, strict=True):
                    if x + y != s:
                        raise ValueError(
                            f"separate fits do not reconstruct the archived sum at {h}, {word}"
                        )
                    differences[word].append(y - x)
    checked = perf_counter()
    packed = []
    for word, vals in sorted(differences.items()):
        den = max(v.denominator for v in vals)
        if len(vals) != 64 or den & (den - 1):
            raise ValueError("invalid all-helicity binary-rational coefficient")
        packed.append([word, den.bit_length() - 1, [int(v * den) for v in vals]])
    doc = {
        k: summed[k]
        for k in (
            "point",
            "chart",
            "native_graphs",
            "model_fingerprint",
            "Cartesian_sha256",
            "spin_order",
            "regulator_degree",
            "flavour",
            "colour_multipliers",
            "row_encoding",
            "word_counts_left_right_sum_per_helicity",
        )
    }
    doc.update(
        schema="ttH-D0939-minus-D0937-all-spin-singlet-numerator-v1",
        orientation_difference="D0939 minus D0937 in the common scalar basis.",
        pair_sum_logical_sha256=hashlib.sha256(summed_bytes).hexdigest(),
        native_rows_sha256=row_hashes,
        words=packed,
    )
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    output.write_bytes(gzip.compress(raw, mtime=0))
    return {
        "difference_logical_sha256": hashlib.sha256(raw).hexdigest(),
        "words_per_helicity": len(packed),
        "exact_real_component_sums_checked": len(packed) * 64,
        "read_and_check_32_native_fits_seconds": checked - start,
        "encode_and_write_seconds": perf_counter() - checked,
        "total_in_process_seconds": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native_scalar_directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(build(args.native_scalar_directory, args.output), indent=2))
