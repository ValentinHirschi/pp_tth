#!/usr/bin/env python3
"""Isolate both Born-colour interferences of the closed-top, closed-Higgs one-loop diagrams."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from authors_madloop import kinematics
from reproduce import evaluate, paper_point
from reproduce_bank import charts


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("top_process",type=Path,help="complete only_top process from chen_closed_top.py")
    p.add_argument("open_process",type=Path,help="restricted massive spectator from gg_open_heavy.py")
    p.add_argument("symmetric_process",type=Path,help="only_top with symmetric Born from gg_closed_higgs_compton.py")
    p.add_argument("work",type=Path)
    args=p.parse_args()
    args.work.mkdir(parents=True,exist_ok=True)
    runs=json.loads((HERE.parent.parent/"one-loop-probes.json").read_text())["ttH_MadLoop"]["runs"]
    physical=[(r["id"],1.,r["momenta_E_px_py_pz_GeV"]) for r in runs]
    mt_a,mh_a,p_a=kinematics(charts()["authors"])
    groups=[("archived",173.3,125.,physical),("authors",mt_a,mh_a,[("authors",mt_a,p_a)])]
    with (HERE.parent/"published.csv").open() as f:
        groups.append(("paper",1.,math.sqrt(12/23),[paper_point(r) for r in csv.DictReader(f)]))
    data={}
    for tag,process in (("full",args.top_process),("open",args.open_process),("symmetric",args.symmetric_process)):
        sub,=(process.resolve()/"SubProcesses").glob("P*_ttxh")
        for group,mt,mh,events in groups:
            # The reference spectator's separately configured MB remains fixed at 173.3 GeV.
            # Use an overall dimensional rescaling for the other groups so that MB=MT also there.
            scale=173.3/mt if tag=="open" else 1.
            pts=[(key,mu*scale,[[float(c)*scale for c in v] for v in momenta]) for key,mu,momenta in events]
            for mode in (2,3):
                raw=evaluate(sub,pts,mt*scale,mh*scale,args.work/f"{group}-{tag}-{mode}.log",64,
                             projector=mode,zero_tolerance=1e-12)
                for key,values in raw.items():
                    if max(abs(values[1]),abs(values[2]))>4e-9*values[0]:
                        raise ValueError(f"unexpected massive closed-top pole at {key}/{tag}")
                    data[key,tag,mode]=[x*scale**2 for x in values]
    header=["point","helicity","born"]
    for tag in ("all_closed_top","open_higgs","closed_higgs","closed_symmetric","closed_antisymmetric"):
        header+=["finite_"+tag+"_re","finite_"+tag+"_im"]
    with (args.work/"closed_higgs_colours.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        for key in dict.fromkeys(k for k,tag,mode in data):
            vals={tag:complex(data[key,tag,2][3],data[key,tag,3][3]) for tag in ("full","open","symmetric")}
            closed=vals["full"]-vals["open"]
            anti=closed-vals["symmetric"]
            numbers=[data[key,"full",2][0]]
            for value in [vals["full"],vals["open"],closed,vals["symmetric"],anti]:
                numbers.extend([value.real,value.imag])
            w.writerow([*key,*(format(x,".16e") for x in numbers)])
    print("Nine complete points, 153 fixed-helicity and spin-summed signed colour projections.")


if __name__=="__main__":
    main()
