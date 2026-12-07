#!/usr/bin/env python3
"""Compare a complete set of native gg CDR poles at four Chen or three boosted events."""
import argparse
import csv
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("set",choices=("chen","boosted"))
    p.add_argument("candidate",type=Path)
    p.add_argument("--through",choices=("-4","-3","-2","-1"),default="-1")
    p.add_argument("--scheme",choices=("five_flavour","six_flavour"),required=True)
    p.add_argument("--report",type=Path)
    opt=p.parse_args()
    raw=json.loads(opt.candidate.read_text())
    powers=range(-4,int(opt.through)+1)
    data={"chen":("chen_poles.csv",1.),"boosted":("boosted_interferences.csv",2*.173**2)}
    name,scale=data[opt.set]
    with (HERE/name).open() as f:
        ref={(r["point"],int(r["epsilon_power"])):r for r in csv.DictReader(f) if r["evaluation"]=="exact"}
    with (HERE/("boosted_gg_one_loop.csv" if opt.set=="boosted" else "../two_loop/chen_gg_one_loop.csv")).open() as f:
        born={r["point"]:float(r["born"]) for r in csv.DictReader(f) if r["helicity"]=="sum"}
    indices={k:i for i,k in enumerate(raw["epsilon_powers"])}
    if not set(powers)<=indices.keys():
        p.error("some requested Laurent orders are missing")
    if opt.set=="boosted" and "boosted_independent_wang" in raw:
        points={r["point"]:r["native"] for r in raw["boosted_independent_wang"]["points"]}
    else:
        points={r["point"]:r["prediction"] for r in raw["points"]}
    if not set(born)<=points.keys():
        p.error("some requested physical events are missing")
    result=[]
    for point,B in born.items():
        for power in powers:
            row=ref[point,power]
            value=scale*float(row["sum_5l_1h"])
            if opt.scheme=="five_flavour" and power==-1:
                value-=4*math.pi**2*B/3
            candidate=float(points[point][indices[power]]["re"])
            if not math.isfinite(candidate):
                p.error(f"non-finite candidate at {point}/{power}")
            delta=abs(candidate-value)
            rounding=scale*float(row["rounding_sum_5l_1h"])
            # The boosted source specifies the transfers to only four decimal places in TeV.
            kinematics=1e-6*max(abs(value),B) if opt.set=="boosted" else 0.
            allowance=rounding+kinematics+2e-11*B
            result.append(dict(point=point,epsilon_power=power,prediction=candidate,
                               reconstructed_reference=value,absolute_difference=delta,born=B,
                               difference_over_born=delta/B,source_rounding=rounding,
                               kinematic_allowance=kinematics,allowance_fraction=delta/allowance))
    worst=max(r["allowance_fraction"] for r in result)
    peak=max(r["difference_over_born"] for r in result)
    report=dict(set=opt.set,scheme=opt.scheme,n_light=5,n_heavy=1,orders=list(powers),rows=result,
                maximum_residual_over_born=peak,maximum_allowance_fraction=worst)
    if opt.report:
        opt.report.parent.mkdir(parents=True,exist_ok=True)
        opt.report.write_text(json.dumps(report,indent=2)+"\n")
    print(f"{len(result)} full-colour CDR gg coefficients. Maximum |difference|/Born {peak:.5g}. Maximum comparison allowance fraction {worst:.5g}.")
    raise SystemExit(worst>1)


if __name__=="__main__":
    main()
