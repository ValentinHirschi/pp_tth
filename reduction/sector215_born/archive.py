"""Extract the ordinary rational coefficients, six-line coefficients and check values."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ORIGINAL = [
    f"n_l{flavour}-{suffix}"
    for flavour in (0, 1)
    for suffix in ("induced-16", "total-16", "total-17", "total-18", "total-19")
]
ADDITIONAL = ["cprime-total", "cprime-induced", "col18-induced"]
BASIS = ROOT / "reduction/fixtures/two-loop-gg-d0409-e10-bubble-physical.json"
BASIS_FIELD = "linear_map_from_raw_directions_to_published_T1"
PRIME = 1400000023
EPSILON = "23/71"


def load(path):
    return json.loads(path.read_bytes())


def coefficient(term):
    return [term["numerator"], term["denominator"]]


def extract(campaign, spin_fits, probes):
    columns = {}
    lower_links = load(BASIS)["D0409_all"][BASIS_FIELD]
    chart = names = None
    for column in ORIGINAL + ADDITIONAL:
        original = column in ORIGINAL
        source = campaign if original else spin_fits
        fit = load(source / "results" / f"{column}-fit.json")
        outer = load(source / "merged" / f"{column}.json")
        values = load(source / "results" / f"{column}-value.json")
        top = load(source / "results" / f"{column}-top.json")
        test = load(
            probes / f"{column}-at.json"
            if original
            else spin_fits / f"{column}-at-{PRIME}.json"
        )
        chart = chart or fit["event"]
        names = names or fit["raw_labels"]
        if not (
            chart
            == fit["event"]
            == outer["event"]
            == test["event"]
            == values["event"]["coordinates"]
            and names == fit["raw_labels"] == test["names"]
            and test["prime"] == PRIME
            and test["epsilon"] == EPSILON
            and lower_links == values[BASIS_FIELD]
            and PRIME not in fit["primes"]
            and all(f["prime"] != PRIME for f in fit["final_independent_fields"])
        ):
            raise ValueError(f"Inconsistent reduction or holdout at {column}")
        terms = {(t["raw_master"], t["component"]): t for t in fit["terms"]}
        if len(terms) != len(fit["terms"]) or len(terms) != len(names) * 2:
            raise ValueError(f"Incorrect ordinary basis in {column}")
        lower = [
            [coefficient(terms[name, c]) for c in ("real", "imaginary")]
            for name in names
        ]
        six = {
            str(t["T1_row"]): [
                t["divide_by"],
                [coefficient(v) for v in t["coefficient"]],
            ]
            for t in outer["canonical_terms"]
        }
        # Separate lower and six-line check amplitudes retain precision when they cancel.
        check = {}
        for entry in values["laurent"]:
            k = str(entry["epsilon"])
            if int(k) > 0:
                continue
            if entry["missing_master_orders"]:
                raise ValueError(f"Missing physical master orders in {column}/{k}")
            lo = entry["full_180_source_S95_oriented_component"]
            hi = top["total"][k]
            check[k] = {
                "s4": [lo["decimal"], hi["s4"]],
                "s0": [lo["alternate_decimal"], hi["s0"]],
            }
        columns[column] = {
            "ordinary": lower,
            "six_line": six,
            "fresh_field": test["weights_real_imaginary"],
            "amplitude_check": check,
        }
    return {
        "schema": "pp-tth-mask215-signed-coefficients-v1",
        "event": chart,
        "ordinary_directions": names,
        "fresh_prime": PRIME,
        "fresh_epsilon": EPSILON,
        "columns": columns,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "campaign", type=Path, help="original ten-column campaign directory"
    )
    parser.add_argument(
        "spin_fits", type=Path, help="three additional curvature reductions"
    )
    parser.add_argument(
        "primary_probes",
        type=Path,
        help="independent field probes for the original columns",
    )
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    payload = (
        json.dumps(
            extract(args.campaign, args.spin_fits, args.primary_probes),
            separators=(",", ":"),
            sort_keys=True,
        ).encode()
        + b"\n"
    )
    # A fixed gzip header also permits different working directories and output names.
    with (
        args.output.open("wb") as target,
        gzip.GzipFile(
            filename="", fileobj=target, mode="wb", mtime=0, compresslevel=9
        ) as out,
    ):
        out.write(payload)
    print(hashlib.sha256(args.output.read_bytes()).hexdigest(), args.output.name)


if __name__ == "__main__":
    main()
