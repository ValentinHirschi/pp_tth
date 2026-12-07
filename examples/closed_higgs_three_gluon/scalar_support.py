"""Print native closed-top scalar corners and the independent finite controls."""
import argparse
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path


def read_rows(path):
    with path.open() as source:
        return {(r["point"], int(r["column"])): r for r in csv.DictReader(source) if r["channel"] == "gg"}


def points(directory):
    probes = json.loads((directory / "one-loop-probes.json").read_text())["ttH_MadLoop"]["runs"]
    for event in probes:
        mt = Fraction("173.3")
        p = [[Fraction(x) / mt for x in row] for row in event["momenta_E_px_py_pz_GeV"]]
        def twice(i, j):
            return 2 * (p[i][0] * p[j][0] - sum(p[i][k] * p[j][k] for k in (1, 2, 3)))
        yield event["id"], [1, (125 / mt) ** 2, twice(0, 1), 1 - twice(0, 2),
                            1 - twice(0, 3), 1 - twice(1, 2), 1 - twice(1, 3)]
    anchor = json.loads((directory / "oracle/authors_mixed_path.json").read_text())
    yield "authors", [1, Fraction(anchor["higgs_mass_squared_over_mt_squared"]),
                      *map(Fraction, anchor["source_coordinates"])]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark_dir", type=Path)
    parser.add_argument("--physical", type=Path, help="verified native 1 TeV parent weights")
    args = parser.parse_args()
    directory = args.benchmark_dir
    keys = json.loads((directory / "master-bank-keys.json").read_text())["gg"]
    values = read_rows(directory / "oracle/ordered_scalar_bank.csv")
    bounds = read_rows(directory / "oracle/ordered_scalar_errors.csv")
    native = {}
    if args.physical:
        calc, = json.loads(args.physical.read_text())["measurements"]
        if calc["ward_beam"] is not None:
            raise ValueError("expected physical weights")
        for group in calc["groups"]:
            for row in group["master_columns"]:
                native.setdefault(row["column"], {})[group["class"]] = row["first_weight_power"]
    columns = [j for j, k in enumerate(keys) if all(m == "top" for m in k["masses"])]
    if native and set(columns) != set(native):
        raise ValueError(f"actual native support differs from the all-top catalogue {set(columns)^set(native)}")
    events = []
    for event, chart in points(directory):
        rows = []
        for col in columns:
            row, err = values[event, col], bounds[event, col]
            digest = hashlib.sha256(json.dumps(keys[col], sort_keys=True, separators=(",", ":")).encode()).hexdigest()
            if digest != row["key_sha256"] or digest != err["key_sha256"]:
                raise ValueError(f"incorrect scalar key for {event}/{col}")
            corner = [float(sum(a*b for a,b in zip(interval, chart))) for interval in keys[col]["intervals"]]
            rows.append({"column": col, "lines": len(keys[col]["masses"]), "key_sha256": digest,
                         "intervals_over_mt2": corner,
                         "raw_finite_re_im": [float(row["raw_0_re"]), float(row["raw_0_im"])],
                         "finite_absolute_error": float(err["err_0"])})
        events.append({"point": event, "columns": rows})
    print(json.dumps({"basis": "gg frozen 82; all masses mt; intervals row-major i<j; raw d^Dk/(i*pi^(D/2))",
                      "native_first_weight_power_by_parent": native, "events": events},indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
