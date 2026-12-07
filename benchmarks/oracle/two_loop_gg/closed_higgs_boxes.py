#!/usr/bin/env python3
"""Project the six top Hggg boxes with the runtime interference colours of an existing MadLoop executable."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import shutil
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from authors_madloop import charts, kinematics
from reproduce import evaluate, paper_point


def events():
    probes=json.loads((HERE.parent.parent/"one-loop-probes.json").read_text())["ttH_MadLoop"]["runs"]
    mt,mh,p=kinematics(charts()["authors"])
    with (HERE.parent/"published.csv").open() as f:
        paper=[paper_point(r) for r in csv.DictReader(f)]
    return [("physical",173.3,125.,[(r["id"],1.,r["momenta_E_px_py_pz_GeV"]) for r in probes]),
            ("authors",mt,mh,[("authors",mt,p)]),("paper",1.,math.sqrt(12/23),paper)]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("closed_top_process",type=Path,help="compiled only_top process from chen_closed_top.py")
    parser.add_argument("work",type=Path)
    opt=parser.parse_args()
    work=opt.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    source,=(opt.closed_top_process/"SubProcesses").glob("P*_ttxh")
    generated=(source/"loop_CT_calls_1.f").read_text()
    boxgroups=re.findall(r"CutTools call for loop numbers ([0-9,]+)\s+CALL ML5_0_LOOP_4",generated)
    loops={int(v) for g in boxgroups for v in g.split(",")}
    nct=int(re.search(r"NLOOPS=26, NLOOPGROUPS=8, NCTAMPS=(\d+)",(source/"loop_matrix.f").read_text())[1])
    original=(source/"MadLoop5_resources/ML5_0_ColorNumFactors.dat").read_text().splitlines()
    if len(loops)!=6 or len(boxgroups)!=3 or len(original)!=nct+26:
        raise ValueError("the generated process differs from the documented 26-graph closed-top process")
    boxrows={nct+k for k in loops}
    terms={}
    for label in ("boxes","complement"):
        # Copying the small process leaves the existing binary and parameter cards private to each run.
        target=work/label
        if not (target/"SubProcesses").is_dir():
            shutil.copytree(opt.closed_top_process,target,symlinks=True)
        sub,=(target/"SubProcesses").glob("P*_ttxh")
        masked=[line if ((i in boxrows)==(label=="boxes")) else " ".join("0" for _ in line.split())
                for i,line in enumerate(original,1)]
        (sub/"MadLoop5_resources/ML5_0_ColorNumFactors.dat").write_text("\n".join(masked)+"\n")
        for group,mt,mh,points in events():
            for part,mode in (("re",2),("im",3)):
                values=evaluate(sub,points,mt,mh,work/f"{group}-{label}-{part}.log",64,projector=mode,
                                zero_tolerance=1e-24)
                for key,coefficients in values.items():
                    terms[*key,label,part]=coefficients
    result=[]
    check=0.
    with (HERE/"closed_higgs_colours.csv").open() as f:
        for r in csv.DictReader(f):
            key=r["point"],r["helicity"]
            born=float(r["born"])
            row=dict(point=key[0],helicity=key[1],born=born)
            differences=[]
            for part in ("re","im"):
                boxes=terms[*key,"boxes",part]
                other=terms[*key,"complement",part]
                value=float(r["finite_all_closed_top_"+part])
                differences.append(boxes[3]+other[3]-value)
                for tag,v in zip(("m2","m1","0"),boxes[1:]):
                    row[f"box_{part}_{tag}"]=v
            check=max(check,abs(complex(*differences))/born)
            result.append(row)
    if check>1e-8 or len(result)!=153:
        raise ValueError(f"runtime box/complement sum mismatch {check}")
    with (work/"closed_higgs_boxes.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=result[0],lineterminator="\n")
        writer.writeheader()
        for row in result:
            writer.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    max_pole=max(abs(complex(r["box_re_"+n],r["box_im_"+n]))/r["born"] for r in result for n in ("m2","m1"))
    if max_pole>1e-8:
        raise ValueError("massive box sum should be finite")
    report=dict(selected_loop_diagrams=sorted(loops),one_based_colour_rows=sorted(boxrows),
                source_colour_rows=len(original),max_box_plus_complement_finite_difference_over_born=check,
                max_complex_pole_over_born=max_pole,signed_rows=len(result),
                normalization="MadLoop conventions, two times Born-interfered, no initial average, fixed helicities and sum; all UV off")
    (work/"closed_higgs_boxes_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report)


if __name__=="__main__":
    main()
