"""Extract the graph projections from five additional native convergence runs into a portable fixture."""
import argparse
from pathlib import Path

from inventory import read, require, write

CASES = [("le4",34,4),("q5zr",34,4),("archived",52,6),("le4",52,6),("q5zr",52,6)]


def extract(directory):
    result = {}
    for event, n, lam in CASES:
        record = read(directory / f"{event}-{n}-{lam}.json.gz")
        require(record["scope"]=="current" and record["basis"]=="helicity" and record["quadrature"]["N_box"]==n and
                record["quadrature"]["lambda"]==[lam]*3, "Wrong quadrature run")
        result[f"{event}_N{n}_lambda{lam}"] = {k:record[k] for k in ("event","quadrature","mu2_GeV2","timing_seconds")}
        result[f"{event}_N{n}_lambda{lam}"]["graphs"] = {g:v["graphwise"] for g,v in record["graphs"].items()}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    require(not args.out.exists(), "Use a fresh output path")
    write(args.out, extract(args.directory))
