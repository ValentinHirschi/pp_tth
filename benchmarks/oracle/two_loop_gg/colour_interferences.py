#!/usr/bin/env python3
"""Extract the complete 2 by 3 complex external-colour interference from independent MadLoop flows."""
import argparse
import csv
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"two_loop"))
from check_leading_poles import momenta
from reproduce import edit_once, set_parameters
from authors_madloop import kinematics, charts

METRIC=((16/3,-2/3,4),(-2/3,16/3,4))
COLOURS=("TaTb","TbTa","delta")
POWERS=("born","m2","m1","0")


def configure(sub,values):
    path=sub/"MadLoop5_resources/MadLoopParams.dat"
    txt=path.read_text()
    for key,value in values.items():
        txt=edit_once(txt,rf"^(#{key}\n)[^\n]+",lambda m:m[1]+str(value))
    path.write_text(txt)


def build(mg5,work,jobs):
    proc=work/"colours"
    if not (proc/"SubProcesses").is_dir():
        card=work/"colours.mg5"
        card.write_text("set automatic_html_opening False --no_save\nset auto_update 0 --no_save\n"
                        "set output_dependencies external --no_save\nset fortran_compiler gfortran --no_save\n"
                        "set loop_color_flows True --no_save\nimport model loop_sm-no_b_mass\n"
                        "generate g g > t t~ h QCD=2 QED=1 [virt=QCD]\noutput standalone colours\n")
        with (work/"generation.log").open("w") as f:
            subprocess.run([sys.executable,str(mg5),str(card)],cwd=work,stdout=f,stderr=subprocess.STDOUT,check=True)
    sub,=(proc/"SubProcesses").glob("P*_ttxh")
    data=sub/"MadLoop5_resources"
    def expressions(prefix):
        return [v.split("expr. ")[-1] for v in (data/f"ML5_0_{prefix}ColorFlowCoefs.dat").read_text().splitlines() if "expr." in v]
    ordered=["1 T(1,2,3,4)","1 T(2,1,3,4)"]
    if expressions("Born")!=ordered or expressions("Loop")!=[*ordered,"1 T(3,4) Tr(1,2)"]:
        raise ValueError("unexpected MadLoop colour basis")
    configure(sub,dict(HelicityFilterLevel=0,MLStabThres="1.0d-9",UseLoopFilter=".false."))
    driver=sub/"check_sa.f"
    if driver.read_bytes()!=(HERE/"colour_driver.f").read_bytes() or not (sub/"check").is_file():
        shutil.copyfile(HERE/"colour_driver.f",driver)
        with (work/"build.log").open("w") as f:
            subprocess.run(["make",f"-j{jobs}","SHELL=/bin/sh","check"],cwd=sub,stdout=f,stderr=subprocess.STDOUT,check=True)
    return sub


def input_points():
    with (HERE.parent/"authors_madloop.csv").open() as f:
        allrows=list(csv.DictReader(f))
    rows={("authors",r["helicity"]):[float(r["born"]),
            *(complex(float(r[f"full_ren_re_eps_{p}"]),float(r[f"full_ren_im_eps_{p}"])) for p in POWERS[1:])]
          for r in allrows if r["channel"]=="gg" and r["scale"]=="mu_mt"}
    mt,mh,anchor=kinematics(charts()["authors"])
    points={"authors":(mt,mh,mt,anchor)}
    for path in (HERE.parent/"two_loop/chen_gg_one_loop.csv", HERE/"boosted_gg_one_loop.csv"):
        with path.open() as f:
            for r in csv.DictReader(f):
                rows[r["point"],r["helicity"]]=[float(r["born"]),
                    *(complex(float(r[f"five_light_one_top_re_{p}"]),float(r[f"five_light_one_top_im_{p}"])) for p in POWERS[1:])]
    for key,r in json.loads((HERE.parent/"two_loop/amplitude_points.json").read_text())["points"].items():
        if key.startswith("chen"):
            points[key]=(1.,math.sqrt(Fraction(r["higgs_mass_squared_over_mt_squared"])),1.,momenta(r))
    for r in json.loads((HERE/"boosted_born.json").read_text())["events"]:
        points[r["point"]]=(1.,125/173,1.,[[c/173 for c in q] for q in r["momenta_E_px_py_pz_GeV"]])
    return points,rows


def evaluate(sub,work,point,config,mom):
    tag,backend,mode=config
    configure(sub,dict(MLReductionLib=backend,CTModeRun=mode))
    mt,mh,mu,p=mom
    set_parameters(sub,mt,mh)
    path=work/f"{point}-{tag}.log"
    inp="\n".join([str(mu),*(" ".join(map(str,v)) for v in p)])+"\n"
    with path.open("w") as f:
        subprocess.run([str(sub/"check")],cwd=sub,input=inp,text=True,stdout=f,stderr=subprocess.STDOUT,check=True)
    helicities={i:"".join("+" if v=="1" else "-" for v in line.split()[:4]) for i,line in
        enumerate((sub/"MadLoop5_resources/ML5_0_HelConfigs.dat").read_text().splitlines(),1)}
    entries={}
    for line in path.read_text().splitlines():
        v=line.split()
        if v[:1]==["ORACLECOL"]:
            h,i,j=map(int,v[1:4])
            c=list(map(float,v[4:]))
            entries[helicities[h],i-1,j-1]=[complex(*c[k:k+2]) for k in range(0,8,2)]
    if len(entries)!=96:
        raise ValueError(f"incomplete colour products in {path}")
    return entries


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mg5",type=Path)
    p.add_argument("work",type=Path)
    p.add_argument("--jobs",type=int,default=2)
    p.add_argument("--authors-only",action="store_true")
    opt=p.parse_args()
    os.environ["OMP_NUM_THREADS"]="1"
    work=opt.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    sub=build(opt.mg5.resolve(),work,opt.jobs)
    points,ref=input_points()
    results=[]
    worst=dict(CutTools_ordering=0.,COLLIER_difference=0.,archived_total=0.)
    for point,mom in points.items():
        if opt.authors_only and point!="authors":
            continue
        runs=[evaluate(sub,work,point,config,mom) for config in
              (("cut-direct",1,1),("cut-reversed",1,2),("collier",7,1))]
        first=runs[0]
        helicities=list(dict.fromkeys(k[0] for k in first))
        for data in runs:
            for i in range(2):
                for j in range(3):
                    data["sum",i,j]=[sum(data[h,i,j][n] for h in helicities) for n in range(4)]
        for h in [*helicities,"sum"]:
            born,*loopref=ref[point,h]
            total=[sum(METRIC[i][j]*first[h,i,j][k] for i in range(2) for j in range(3)) for k in range(4)]
            for z,q in zip(total,[2*born,*loopref]):
                worst["archived_total"]=max(worst["archived_total"],abs(z-q)/born)
            for i in range(2):
                for j in range(3):
                    vals=first[h,i,j]
                    row=dict(point=point,helicity=h,born_colour=COLOURS[i],loop_colour=COLOURS[j])
                    for key,values in zip(("CutTools_ordering","COLLIER_difference"),runs[1:]):
                        err=max(abs(z-v) for z,v in zip(vals,values[h,i,j]))
                        worst[key]=max(worst[key],err/born)
                        row[key+"_abs"]=err
                    # The tree column is deliberately also multiplied by two.
                    # The virtual entries are before multiplying by any colour metric.
                    for k,z in zip(POWERS,vals):
                        row["raw_"+k+"_re"]=z.real
                        row["raw_"+k+"_im"]=z.imag
                    hard=16*math.pi**2*(vals[3]-math.pi**2*vals[1]/12)
                    row["stripped_ms_H1_0_re"]=hard.real
                    row["stripped_ms_H1_0_im"]=hard.imag
                    results.append(row)
    limits=dict(CutTools_ordering=5e-8,COLLIER_difference=5e-8,archived_total=1e-8)
    if any(worst[k]>limits[k] for k in limits):
        raise ValueError(f"colour products disagree with independent controls {worst}")
    with (work/"gg_one_loop_colour_bilinears.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=results[0].keys(),lineterminator="\n")
        w.writeheader()
        for row in results:
            w.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    (work/"gg_colour_validation.json").write_text(json.dumps({"rows":len(results),"basis":COLOURS,
        "loop_versus_born_colour_metric":METRIC,"max_absolute_complex_disagreement_over_unprojected_born":worst,
        "raw_born":"2 conjugate(B_i) B_j","raw_loop":"2 conjugate(B_i) L_j before contracting the colour metric, MadLoop normalisation",
        "H1_finite":"16π² (raw_finite − π² raw_double/12), α_s/(4π) stripped, five-flavour MS coupling and HV external states."},indent=2)+"\n")
    print(len(results),worst,flush=True)


if __name__=="__main__":
    main()
