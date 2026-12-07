#!/usr/bin/env python3
"""Check the three boosted-table normalizations and four-vector reconstructions with MadLoop."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from reproduce import evaluate


def event(energy_tev, theta_top):
    mt, mh = .173, .125
    qmax = math.sqrt((energy_tev**2-(2*mt+mh)**2)*(energy_tev**2-(2*mt-mh)**2))/(2*energy_tev)
    qh = 20*qmax/29
    theta_h = 15*math.pi/29
    phi_t = 34*math.pi/29
    nt = (math.sin(theta_top)*math.sin(phi_t), math.sin(theta_top)*math.cos(phi_t), math.cos(theta_top))
    nh = (math.sin(theta_h), 0., math.cos(theta_h))
    angular = qh*sum(a*b for a,b in zip(nt,nh))
    eh = math.hypot(mh,qh)
    available=energy_tev-eh
    a = (available**2-qh**2)/2
    b = available**2-angular**2
    qt = (-a*angular+math.sqrt((a*angular)**2+b*(a**2-available**2*mt**2)))/b
    top = [math.hypot(mt,qt),*(qt*c for c in nt)]
    higgs = [eh,*(qh*c for c in nh)]
    antitop=[energy_tev-top[0]-eh,*(-x-y for x,y in zip(top[1:],higgs[1:]))]
    def beam(sign):
        return [energy_tev/2,0.,0.,sign*energy_tev/2]
    return [beam(1),beam(-1),top,antitop,higgs]


def norm(v):
    return v[0]**2-sum(x*x for x in v[1:])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full_process",type=Path,help="complete gluons process from reproduce_full.py")
    parser.add_argument("work",type=Path)
    parser.add_argument("--four-light-process",type=Path,help="optional separately compiled four-light gluon process")
    opt=parser.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    with (HERE/"boosted_points.csv").open() as f:
        points=list(csv.DictReader(f))
    with (HERE/"boosted_interferences.csv").open() as f:
        pole={r["point"]:float(r["sum_5l_1h"]) for r in csv.DictReader(f) if r["evaluation"]=="exact" and r["epsilon_power"]=="-4"}
    sub,=(opt.full_process.resolve()/"SubProcesses").glob("P*_ttxh")
    if opt.four_light_process:
        four,=(opt.four_light_process.resolve()/"SubProcesses").glob("P*_ttxh")
    reports=[]
    lower=[]
    for i,r in enumerate(points):
        id=r["point"]
        e=float(r["sqrt_s12"])
        theta=14*math.pi/29 if i==0 else 5*math.pi/18
        momenta=event(e,theta)
        transfers=[norm([a-b for a,b in zip(momenta[j],momenta[k])]) for j,k in [(0,2),(0,3),(1,2),(1,3)]]
        rounded=[float(r[k]) for k in ("sqrt_abs_t13","sqrt_abs_t14","sqrt_abs_t23","sqrt_abs_t24")]
        if any(abs(math.sqrt(-v)-t)>0.000050001 for v,t in zip(transfers,rounded)):
            raise ValueError(f"reconstructed angular event contradicts the printed point {id}")
        if abs(norm(momenta[3])-.173**2)>1e-12:
            raise ValueError(f"antitop mass disagreement at {id}")
        # Unit mt and Higgs vertex match the common high-energy versus Chen conversion.
        unit=[[x/.173 for x in v] for v in momenta]
        events=[(id,1.,unit)]
        data={}
        for label,proc in [("five",sub),*([("four",four)] if opt.four_light_process else [])]:
            for part,mode in (("re",0),("im",1)):
                data[label,part]=evaluate(proc,events,1.,.125/.173,opt.work/f"{id}-{label}-{part}.log",64,projector=mode)
        born=data["five","re"][id,"sum"][0]
        for key,values in data["five","re"].items():
            row={"point":id,"helicity":key[1],"born":values[0]}
            for part in ("re","im"):
                for j,tag in enumerate(("m2","m1","0"),1):
                    z=data["five",part][key][j]
                    row[f"five_light_one_top_{part}_{tag}"]=z
                    if opt.four_light_process:
                        row[f"zero_light_one_top_{part}_{tag}"]=5*data["four",part][key][j]-4*z
            lower.append(row)
        scale=1/(2*.173**2)
        expected=36*born*scale
        diff=abs(expected-pole[id])/abs(pole[id])
        if diff>2e-6:
            raise ValueError(f"{id}: leading pole {pole[id]} vs predicted {expected}")
        reports.append(dict(point=id,mt_GeV=173,mH_GeV=125,mu_GeV=173,
                            angular_theta3_over_pi=("14/29" if i==0 else "5/18"),
                            angular_phi3_over_pi="34/29",angular_theta5_over_pi="15/29",q5_over_q5max="20/29",
                            native_chart_over_mt2=[e**2/.173**2,*(v/.173**2 for v in transfers)],
                            momenta_E_px_py_pz_GeV=[[1000*x for x in v] for v in momenta],
                            native_born_unit_mt_higgs_vertex=born,
                            table_sum_to_chen_common=1/scale,
                            table_exact_unaveraged_quartic_pole=pole[id],
                            predicted_table_unaveraged_quartic_pole=expected,
                            scaled_difference_quartic_pole=diff))
    output={"angles":"The 2 TeV angle choices agree with the published scan. For 5 and 10 TeV the polar top angle 5π/18 is inferred from the rounded transfers. Four-vector and leading-pole checks verify the reconstruction at the table precision.",
            "normalization":"The inferred table normalization is 1/(2*(0.173)^2) times the dimensionless unit-mass unit-Higgs-vertex convention. Compare an unaveraged table row to the Chen convention by multiplying by 2*(0.173)^2.",
            "events":reports}
    (opt.work/"boosted_born.json").write_text(json.dumps(output,indent=2)+"\n")
    with (opt.work/"boosted_gg_one_loop.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=lower[0].keys(),lineterminator="\n")
        w.writeheader()
        for row in lower:
            w.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    print("Worst reconstructed Born/quartic discrepancy",max(r["scaled_difference_quartic_pole"] for r in reports))


if __name__=="__main__":
    main()
