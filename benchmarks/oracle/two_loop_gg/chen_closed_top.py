#!/usr/bin/env python3
"""Measure the full signed, closed-top one-loop gg interference at the Chen points."""
import argparse
import csv
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import shutil
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "two_loop"))
from check_leading_poles import momenta
from reproduce import close, evaluate, generate
from reproduce_full import install_projections


def without_top(mg5, work):
    source = mg5.parent.parent / "models" / "loop_sm"
    model = work / "no_closed_top_model"
    model.mkdir()
    for source_file in [*source.glob("*.py"), source / "restrict_no_b_mass.dat"]:
        shutil.copyfile(source_file, model / source_file.name)
    # Both counterterms come from the heavy vacuum polarization. Preserve the
    # field/mass/Yukawa counterterms for the external top and every tree coupling.
    with (model / "CT_parameters.py").open("a") as f:
        f.write("\nG_UVt.value = {-1:'0.0', 0:'0.0'}\nGWcft_UV_t.value = {-1:'0.0', 0:'0.0'}\n")
    return str(model) + "-no_b_mass"


def process(mg5, work, label, jobs):
    fixed = list((work / label / "SubProcesses").glob("P*_ttxh"))
    if fixed and (fixed[0] / "projectors-complete").is_file():
        return fixed[0]
    selector = "set(loop_pdgs)==set([6])" if label == "only_top" else "set(loop_pdgs)!=set([6])"
    model = "loop_sm-no_b_mass" if label == "only_top" else without_top(mg5, work)
    sub = generate(mg5, work, label, "g g", selector, jobs, model=model)
    install_projections(sub, True, jobs, work / (label + "-projectors.log"))
    (sub / "projectors-complete").touch()
    return sub


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    args = parser.parse_args()
    os.environ["OMP_NUM_THREADS"] = "1"
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    points = json.loads((HERE.parent / "two_loop/amplitude_points.json").read_text())["points"]
    with (HERE.parent / "two_loop/chen_gg_one_loop.csv").open() as f:
        five = {(r["point"], r["helicity"]): r for r in csv.DictReader(f)}
    top = process(args.mg5.resolve(), work, "only_top", args.jobs)
    no_top = process(args.mg5.resolve(), work, "without_top", args.jobs)
    rows = []
    max_residual = 0.
    for name, info in points.items():
        if not name.startswith("chen"):
            continue
        mh = math.sqrt(Fraction(info["higgs_mass_squared_over_mt_squared"]))
        event = [(name, 1., momenta(info))]
        values = {}
        for part, mode in [("re", 0), ("im", 1)]:
            values["direct", part] = evaluate(top, event, 1., mh, work / f"{name}-bare-{part}.log", 64, projector=mode+2)
            values["no_top", part] = evaluate(no_top, event, 1., mh, work / f"{name}-no-top-{part}.log", 64, projector=mode)
        for key, direct in values["direct", "re"].items():
            born = direct[0]
            row = {"point": name, "helicity": key[1], "born": born}
            for part in ("re", "im"):
                for j, power in enumerate(("m2", "m1", "0"), 1):
                    raw = values["direct", part][key][j]
                    ren = float(five[key][f"five_light_one_top_{part}_{power}"]) - values["no_top", part][key][j]
                    close(raw, ren, born, tol=2e-9)
                    if power != "0":
                        close(raw, 0., born, tol=1e-10)
                    max_residual = max(max_residual, abs(raw-ren)/born)
                    row[f"bare_{part}_{power}"] = raw
                    row[f"ren_{part}_{power}"] = ren
            rows.append(row)
    with (work / "chen_closed_top_one_loop.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({key: format(v, ".16e") if isinstance(v, float) else v for key, v in row.items()})
    print(f"{len(rows)} closed-top Born interferences. Maximum direct/difference residual divided by Born {max_residual:.5g}.")


if __name__ == "__main__":
    main()
