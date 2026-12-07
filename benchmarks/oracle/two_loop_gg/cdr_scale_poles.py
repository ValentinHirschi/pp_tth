#!/usr/bin/env python3
"""Evolve the primary Chen/Wang CDR tables to two scales using the independent UV renormalization group."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path

from authors_hv_single import HERE, COLOURS
from colour_interferences import METRIC

BETA0=23/3


def shifts(L,values,v1):
    q,t,d=values[:3]
    d1,s1=v1
    return [0, 2*L*q, 2*L*t+2*L**2*q+2*BETA0*L*d1,
            2*L*d+2*L**2*t+4*L**3*q/3+2*BETA0*L*s1+3*BETA0*L**2*d1]


def compare_direct_simple(files,rows):
    """Compare actual native inclusive H1[+1] assemblies with independent real targets."""
    references={(r["point"],r["mu_over_mt"]):r for r in rows if r["epsilon_power"]==-1}
    seen=set()
    results=[]
    provenance={}
    for path in files:
        sample=json.loads(path.read_text())
        point=sample["point"]
        if point in seen:
            raise ValueError(f"duplicate native CDR sample {point}")
        seen.add(point)
        provenance[point]=sha256(path.read_bytes()).hexdigest()
        measurements=[(1.,sample["cdr"]["single"],sample)]
        shifted=sample.get("off_scale_direct_assemblies",[])
        if shifted and sorted(r["mu_over_mt"] for r in shifted)!=[.5,2.]:
            raise ValueError(f"invalid off-scale labels for {point}")
        measurements.extend((r["mu_over_mt"],r["signed"],r) for r in shifted)
        for ratio,value,errors in measurements:
            ref=references[point,ratio]
            real=float(value["re"])
            delta=real-ref["reference_5F"]
            source_error=ref["absolute_comparison_allowance"]
            native_error=errors["scalar_abs_error"]+errors["projection_roundoff_estimate"]
            allowance=source_error+native_error
            if not all(map(math.isfinite,(real,delta,source_error,native_error))) or native_error<0 or abs(delta)>allowance:
                raise ValueError(f"direct CDR simple pole fails at {point}, mu/mt={ratio}: {delta}, allowance {allowance}")
            results.append(dict(point=point,mu_over_mt=ratio,reference_real=ref["reference_5F"],native_real=real,
                                real_difference=delta,absolute_reference_allowance=source_error,
                                native_scalar_and_projection_error=native_error,combined_allowance_fraction=abs(delta)/allowance,
                                scaled_difference=abs(delta)/max(ref["born"],abs(ref["reference_5F"]))))
    return dict(input_sha256=provenance,real_comparisons=results)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("independent_hv",type=Path,help="scale_triparton_poles.csv")
    p.add_argument("--candidate",type=Path,help="independently computed native spin-summed CDR poles")
    p.add_argument("--direct-cdr",type=Path,action="append",default=[],
                   help="native CDR simple-pole JSON from the transported scalar bank, one file per event")
    opt=p.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    one=defaultdict(lambda:[0j,0j])
    with (HERE/"gg_one_loop_colour_bilinears.csv").open() as f:
        for r in csv.DictReader(f):
            ij=COLOURS.index(r["born_colour"]),COLOURS.index(r["loop_colour"])
            weight=16*math.pi**2*METRIC[ij[0]][ij[1]]
            for i,order in enumerate(("m2","m1")):
                one[r["point"],r["helicity"]][i]+=weight*complex(float(r["raw_"+order+"_re"]),float(r["raw_"+order+"_im"]))
    with opt.independent_hv.open() as f:
        hv={(r["point"],r["helicity"],float(r["mu_over_mt"])):r for r in csv.DictReader(f)}
    # First test the change of scale itself against a different construction:
    # the fresh MadLoop finite at that scale and the explicit colour operators.
    residuals=[0.]*4
    def signed(row,tag):
        return complex(float(row[tag+"_re"]),float(row[tag+"_im"]))
    for (point,h,mu),r in hv.items():
        base=hv[point,h,1.]
        B=float(base["born"])
        tags=("hv_m4","hv_m3","hv_m2","delta_hv_m1")
        delta=shifts(2*math.log(mu),[signed(base,t) for t in tags],one[point,h])
        for n,(tag,z) in enumerate(zip(tags,delta)):
            other=signed(r,tag)-signed(base,tag)
            err=abs(z-other)/max(B,abs(z),abs(other))
            residuals[n]=max(residuals[n],err)
    if max(residuals)>5e-8:
        raise ValueError(f"pole evolution failed direct scale check {residuals}")
    tables=defaultdict(dict)
    for name,scale in (("chen_poles.csv",1.),("boosted_interferences.csv",2*.173**2)):
        with (HERE/name).open() as f:
            for r in csv.DictReader(f):
                if r["evaluation"]=="exact":
                    point=r["point"]
                    n=int(r["epsilon_power"])
                    value=scale*float(r["sum_5l_1h"])
                    if n==-1:
                        value-=4*math.pi**2*float(hv[point,"sum",1.]["born"])/3
                    tables[point][n]=value,scale*float(r["rounding_sum_5l_1h"])
    rows=[]
    for point,source in tables.items():
        base=hv[point,"sum",1.]
        B=float(base["born"])
        four=[source[n][0] for n in range(-4,0)]
        errors=[source[n][1] for n in range(-4,0)]
        # At leading order as a function of epsilon, V2[-4]=36 B(eps).
        # Its first evanescent spin coefficient is the CDR/HV V2[-3] difference.
        # The corresponding V1[-2]=-12 B(eps) contributes to the one-loop single.
        spin1=(four[1]-signed(base,"hv_m3").real)/36
        lower=[one[point,"sum"][0].real,one[point,"sum"][1].real-12*spin1]
        for mu in (.5,1.,2.):
            L=2*math.log(mu)
            ds=shifts(L,four,lower)
            # Absolute propagation of primary rounding; the spin1 estimate shares
            # source V2[-3], so treating its occurrences independently is conservative.
            errs=shifts(abs(L),errors,(0,errors[1]/3))
            for i,n in enumerate(range(-4,0)):
                value=four[i]+ds[i]
                allowance=errors[i]+errs[i]
                if point.startswith("boost"):
                    allowance+=1e-6*max(B,abs(value),abs(four[i]),abs(ds[i]))
                rows.append(dict(point=point,mu_over_mt=mu,epsilon_power=n,born=B,reference_5F=value,
                                 absolute_comparison_allowance=allowance+5e-10*B,
                                 central_CDR_one_loop_double=lower[0],central_CDR_one_loop_single=lower[1],
                                 central_inferred_CDR_born_epsilon_one=spin1))
    with (opt.work/"cdr_scale_poles.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    report=dict(evolved_CDR_entries=len(rows),scales=[.5,1.,2.],active_flavours=5,
                signed_HV_scale_change_normalized_differences=residuals,
                input_sha256={path.name:sha256(path.read_bytes()).hexdigest() for path in
                              (HERE/"gg_one_loop_colour_bilinears.csv",HERE/"chen_poles.csv",
                               HERE/"boosted_interferences.csv",opt.independent_hv)},
                comparison="Four signed changes from the scalar coupling RGE against explicit colour-space evolution with independent direct MadLoop finite measurements, for 8 events × 17 spin labels × 3 scales.",
                CDR_input="Primary 6F CDR poles converted to 5F at the central scale before evolution. Shifted references use no two-loop amplitude evaluation.",
                errors="Primary printed absolute rounding propagated linearly. Boosted reconstruction allowance 1e-6 max(B, |target|, |central|, |shift|).")
    if opt.candidate:
        report["native_input_sha256"]=sha256(opt.candidate.read_bytes()).hexdigest()
        with opt.candidate.open() as f:
            supplied=list(csv.DictReader(f))
        candidate={(r["point"],float(r["mu_over_mt"])):r for r in supplied}
        if set(candidate)!={(r["point"],r["mu_over_mt"]) for r in rows} or len(candidate)!=len(supplied):
            raise ValueError("missing or duplicate CDR point or scale")
        checks=defaultdict(list)
        for r in rows:
            n=r["epsilon_power"]
            field=f"cdr_re_m{-n}"
            record=candidate[r["point"],r["mu_over_mt"]]
            if n==-1 and not record.get(field):
                continue
            got=float(record[field])
            error=abs(got-r["reference_5F"])
            checks[n].append((error/r["absolute_comparison_allowance"],error/max(r["born"],abs(r["reference_5F"]))))
        report["native_comparison"]={n:dict(rows=len(x),worst_allowance_fraction=max(y[0] for y in x),
                                       worst_scaled=max(y[1] for y in x)) for n,x in checks.items()}
        if any(not math.isfinite(e) or e>1 for x in checks.values() for e,_ in x):
            raise ValueError(f"native CDR scale mismatch {report['native_comparison']}")
    if opt.direct_cdr:
        report["direct_native_simple_comparison"]=compare_direct_simple(opt.direct_cdr,rows)
    (opt.work/"cdr_scale_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
