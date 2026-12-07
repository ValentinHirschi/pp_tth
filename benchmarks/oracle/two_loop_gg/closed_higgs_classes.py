#!/usr/bin/env python3
"""Isolate the massive Hgg triangle/Compton currents and their matched R2 terms in compiled MadLoop."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import sys

sys.dont_write_bytecode=True
from closed_higgs_boxes import HERE, events
from reproduce import evaluate

# One-based colour numerator rows. The 43 R2/CT rows precede the 26 closed-top
# diagrams. R2 Hgg follows the same attached external wavefunctions as each pair.
GROUPS={
    "Box": [56,57,60,62,63,64],
    "TriangleS": [44,45,1],
    "TriangleR1": [61,65,26],
    "TriangleR2": [68,69,27],
    "ComptonR1": [52,53,54,55,6,7],
    "ComptonR2": [48,49,50,51,4,5],
}


def run(src,work,label,sym):
    target=work/("symmetric" if sym else "full")
    if not target.is_dir():
        shutil.copytree(src,target,symlinks=True)
    origin,=(src/"SubProcesses").glob("P*_ttxh")
    sub,=(target/"SubProcesses").glob("P*_ttxh")
    table=Path("MadLoop5_resources/ML5_0_ColorNumFactors.dat")
    cf=(origin/table).read_text().splitlines()
    if len(cf)!=69 or not all(len(row.split())==8 for row in cf):
        raise ValueError("expected 26 loops plus 43 counterterms and eight Born diagrams")
    ids=GROUPS[label]
    (sub/table).write_text("\n".join(row if n in ids else "0 0 0 0 0 0 0 0" for n,row in enumerate(cf,1))+"\n")
    result={}
    for tag,mt,mh,points in events():
        for part in (0,1):
            data=evaluate(sub,points,mt,mh,work/f"{label}-{sym}-{tag}-{part}.log",64,projector=part+2,
                          zero_tolerance=1e-12)
            for key,vals in data.items():
                result[key,part]=vals
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("closed_top",type=Path,help="compiled 26-diagram closed-top process")
    p.add_argument("symmetric_born",type=Path,help="compiled 26-diagram process with the symmetric Born projector")
    p.add_argument("work",type=Path)
    args=p.parse_args()
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    with (HERE/"closed_higgs_colours.csv").open() as f:
        totals={(r["point"],r["helicity"]):r for r in csv.DictReader(f)}
    full_sum={k:0j for k in totals}
    anti_sum={k:0j for k in totals}
    rows=[]
    poles=0.
    for cls in GROUPS:
        full=run(args.closed_top.resolve(),work,cls,False)
        sym=run(args.symmetric_born.resolve(),work,cls,True) if cls.startswith("Compton") else None
        for k,ref in totals.items():
            B=float(ref["born"])
            value=complex(full[k,0][3],full[k,1][3])
            symmetric=complex(sym[k,0][3],sym[k,1][3]) if sym else 0j
            full_sum[k]+=value
            anti_sum[k]+=value-symmetric
            for p in (1,2):
                poles=max(poles,abs(complex(full[k,0][p],full[k,1][p]))/B)
            rows.append([*k,cls,B,value.real,value.imag,(value-symmetric).real,(value-symmetric).imag])
    errors={}
    for tag,observed in (("closed_higgs",full_sum),("closed_antisymmetric",anti_sum)):
        errors[tag]=max(abs(value-complex(float(totals[k]["finite_"+tag+"_re"]),float(totals[k]["finite_"+tag+"_im"])))
                        /float(totals[k]["born"]) for k,value in observed.items())
    if max(errors.values())>1e-8 or poles>1e-8:
        raise ValueError(f"subsets fail the closed-Higgs currents {errors} {poles}")
    with (work/"closed_higgs_classes.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(("point","helicity","class","born","full_re","full_im","antisymmetric_re","antisymmetric_im"))
        for row in rows:
            w.writerow([*row[:3],*(format(v,".16e") for v in row[3:])])
    summary=dict(rows=len(rows),runtime_colour_rows=GROUPS,max_signed_residual_over_born=errors,
                 max_signed_pole_over_born=poles,bridge_definition="S=(p1+p2)^2, K=(pt+ptbar)^2, Ri=(pi-pH)^2")
    (work/"closed_higgs_classes_validation.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(summary)


if __name__=="__main__":
    main()
