#!/usr/bin/env python3
"""Measure the one-loop colour interferences at two further renormalization scales."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import sys
import time

sys.dont_write_bytecode=True
from colour_interferences import COLOURS, METRIC, POWERS, build, evaluate, input_points


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mg5",type=Path)
    p.add_argument("colour_campaign",type=Path,help="same prepared output as colour_interferences.py")
    p.add_argument("work",type=Path)
    opt=p.parse_args()
    os.environ["OMP_NUM_THREADS"]="1"
    work=opt.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    campaign=opt.colour_campaign.resolve()
    campaign.mkdir(parents=True,exist_ok=True)
    start=time.perf_counter()
    sub=build(opt.mg5.resolve(),campaign,2)
    setup=time.perf_counter()-start
    points,ref=input_points()
    rows=[]
    worst=0.
    timings=[]
    for point,(mt,mh,central_mu,momenta) in points.items():
        for ratio in (.5,2.):
            timing=dict(point=point,mu_over_mt=ratio)
            runs=[]
            for cfg in (("CutTools",1,1),("COLLIER",7,1)):
                start=time.perf_counter()
                group=evaluate(sub,work,point+("-half" if ratio<1 else "-twice"),cfg,
                               (mt,mh,ratio*central_mu,momenta))
                timing[cfg[0]+"_seconds"]=time.perf_counter()-start
                runs.append(group)
            timings.append(timing)
            helicities=list(dict.fromkeys(k[0] for k in runs[0]))
            for group in runs:
                for i in range(2):
                    for j in range(3):
                        group["sum",i,j]=[sum(group[h,i,j][k] for h in helicities) for k in range(4)]
            for h in [*helicities,"sum"]:
                B=ref[point,h][0]
                for i in range(2):
                    for j in range(3):
                        first,second=(group[h,i,j] for group in runs)
                        error=max(abs(x-y) for x,y in zip(first,second))
                        worst=max(worst,error/B)
                        row=dict(point=point,mu_over_mt=ratio,helicity=h,born_colour=COLOURS[i],
                                 loop_colour=COLOURS[j],COLLIER_difference_abs=error)
                        for label,z in zip(POWERS,first):
                            row[f"raw_{label}_re"]=z.real
                            row[f"raw_{label}_im"]=z.imag
                        hard=16*math.pi**2*(first[3]-math.pi**2*first[1]/12)
                        row["stripped_ms_H1_0_re"]=hard.real
                        row["stripped_ms_H1_0_im"]=hard.imag
                        rows.append(row)
    if len(rows)!=1632 or worst>5e-8:
        raise ValueError(f"wrong number or inconsistent independent reduction {len(rows)}, {worst}")
    with (work/"scale_one_loop_bilinears.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    report=dict(rows=len(rows),max_complex_backend_difference_over_helicity_born=worst,
                setup_seconds=setup,build="reuses the existing colour-flow executable if present",
                batches=timings,scope="one fresh stand-alone process per event/scale/backend, 16 individual helicity evaluations, file I/O and initialization included",
                threads=1,colour_metric=METRIC)
    (work/"scale_one_loop_cost.json").write_text(json.dumps(report,indent=2)+"\n")
    print(len(rows),worst,sum(v["CutTools_seconds"]+v["COLLIER_seconds"] for v in timings))


if __name__=="__main__":
    main()
