#!/usr/bin/env python3
"""Compare the full closed-top gluon interference at mu=mt to a second, UV-on flavour subtraction."""
import argparse
import csv
import json
from pathlib import Path
import sys

sys.dont_write_bytecode=True
from closed_higgs_boxes import HERE, events
from reproduce import evaluate


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("top",type=Path)
    parser.add_argument("full",type=Path)
    parser.add_argument("without_top",type=Path)
    parser.add_argument("work",type=Path)
    args=parser.parse_args()
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    _,mt,mh,original=events()[0]
    points=[(key,mt,mom) for key,_,mom in original]
    values={}
    for tag,process,bare in (("bare",args.top,True),("full",args.full,False),("no_top",args.without_top,False)):
        sub,=(process.resolve()/"SubProcesses").glob("P*_ttxh")
        for mode in (0,1):
            values[tag,mode]=evaluate(sub,points,mt,mh,work/f"{tag}-{mode}.log",64,projector=mode+(2 if bare else 0))
    rows=[]
    max_uv=max_scale=0.
    with (HERE/"closed_higgs_colours.csv").open() as f:
        ref={(r["point"],r["helicity"]):r for r in csv.DictReader(f)}
    for k,bare in values["bare",0].items():
        B=bare[0]
        row=dict(point=k[0],helicity=k[1],born=B,mu_GeV=mt)
        for i,power in enumerate(("m2","m1","0"),1):
            direct=complex(*(values["bare",part][k][i] for part in (0,1)))
            delta=complex(*(values["full",part][k][i]-values["no_top",part][k][i] for part in (0,1)))
            max_uv=max(max_uv,abs(direct-delta)/B)
            if power=="0":
                old=complex(float(ref[k]["finite_all_closed_top_re"]),float(ref[k]["finite_all_closed_top_im"]))
                max_scale=max(max_scale,abs(old-direct)/B)
            for name,z in (("bare",direct),("ren",delta)):
                row[name+"_re_"+power]=z.real
                row[name+"_im_"+power]=z.imag
        rows.append(row)
    if max(max_uv,max_scale)>1e-8 or len(rows)!=85:
        raise ValueError("closed-top scale or active-flavour subtraction failed")
    with (work/"physical_closed_top_mu_mt.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n");w.writeheader()
        for row in rows:
            w.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    report=dict(rows=len(rows),mt_GeV=mt,mh_GeV=mh,mu_GeV=mt,full_difference_over_born=max_uv,
                bare_finite_vs_mu_1GeV_over_born=max_scale)
    (work/"physical_closed_top_mu_mt_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report)


if __name__=="__main__":
    main()
