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


def imaginary_upper_controls(hv,candidate,one):
    """The epsilon-dependent Born spin sum shifts the two upper poles by real numbers."""
    errors=defaultdict(list)
    for (point,ratio),target in candidate.items():
        fixed=hv[point,"sum",ratio]
        central=hv[point,"sum",1.]
        born=float(fixed["born"])
        for power in (4,3):
            expected=float(fixed[f"hv_m{power}_im"])
            actual=float(target[f"cdr_im_m{power}"])
            errors[f"absolute_imaginary_m{power}"].append(abs(actual-expected)/max(born,abs(expected)))
        if ratio!=1.:
            top=[float(central[f"hv_m{power}_im"]) for power in (4,3)]+[0.]
            expected=shifts(2*math.log(ratio),top,[v.imag for v in one[point,"sum"]])[2]
            actual=float(target["cdr_im_m2"])-float(candidate[point,1.]["cdr_im_m2"])
            errors["imaginary_m2_change"].append(abs(actual-expected)/max(born,abs(expected),abs(actual)))
    if any(not math.isfinite(x) or x>5e-8 for values in errors.values() for x in values):
        raise ValueError(f"independent CDR imaginary upper-pole check failed {errors}")
    return {k:dict(comparisons=len(v),worst_scaled=max(v)) for k,v in errors.items()}


def compare_direct_simple(files,rows,one,lower_errors,upper,hv):
    """Compare actual native inclusive H1[+1] assemblies with independent real targets."""
    references={(r["point"],r["mu_over_mt"]):r for r in rows if r["epsilon_power"]==-1}
    seen=set()
    results=[]
    imaginary_changes=[]
    provenance={}
    preparation={}
    samples=[]
    for path in files:
        document=json.loads(path.read_text())
        digest=sha256(path.read_bytes()).hexdigest()
        if "events" in document:
            # The public native aggregate also has a Buccioni event, for which
            # the papers give an HV reference. These direct targets use CDR.
            samples.extend((point,event,digest) for point,event in document["events"].items() if point!="authors")
        else:
            samples.append((document["point"],document,digest))
    if not samples:
        raise ValueError("no native CDR event at a Chen or Wang paper point")
    for point,sample,digest in samples:
        if point in seen:
            raise ValueError(f"duplicate native CDR sample {point}")
        seen.add(point)
        provenance[point]=digest
        if "seconds" in sample:
            preparation[point]=sample["seconds"]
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
                                native_imaginary_without_absolute_paper_reference=value["im"],
                                real_difference=delta,absolute_reference_allowance=source_error,
                                independent_reference_allowance_fraction=abs(delta)/source_error,
                                native_scalar_and_projection_error=native_error,combined_allowance_fraction=abs(delta)/allowance,
                                scaled_difference=abs(delta)/max(ref["born"],abs(ref["reference_5F"]))))
            if ratio!=1:
                # The evanescent spin shift to V1[-1] is the real scalar -12 B1.
                # Its imaginary part, and that of V1[-2], are measured in HV.
                # The central CDR double is the only native imaginary input:
                # the CDR leading and next-to-leading imaginary poles equal HV.
                lower_imag=[z.imag for z in one[point,"sum"]]
                assembled_upper=[sample["cdr"][key]["im"] for key in ("fourth","third","double")]
                central_hv=hv[point,"sum",1.]
                central_double=assembled_upper[2] if upper is None else float(upper[point,1.]["cdr_im_m2"])
                upper_imag=[float(central_hv["hv_m4_im"]),float(central_hv["hv_m3_im"]),central_double]
                log_mu2=2*math.log(ratio)
                predicted=shifts(log_mu2,upper_imag,lower_imag)[3]
                measured=value["im"]-sample["cdr"]["single"]["im"]
                residual=abs(predicted-measured)/max(ref["born"],abs(predicted),abs(measured))
                centre_error=sample["scalar_abs_error"]+sample["projection_roundoff_estimate"]
                upper_weights=(4*abs(log_mu2)**3/3,2*log_mu2**2,2*abs(log_mu2))
                upper_spread=sum(w*abs(a-b) for w,a,b in zip(upper_weights,upper_imag,assembled_upper))
                lower_spread=BETA0*(2*abs(log_mu2)+3*log_mu2**2)*lower_errors[point]
                scale=max(ref["born"],abs(value["im"]),abs(sample["cdr"]["single"]["im"]),
                          sum(w*abs(z) for w,z in zip(upper_weights,upper_imag)),abs(predicted))
                bound=native_error+centre_error+upper_spread+lower_spread+64*math.ulp(scale)
                if not math.isfinite(residual) or abs(predicted-measured)>bound:
                    raise ValueError(f"CDR imaginary scale-change mismatch at {point}, mu/mt={ratio}: {residual}")
                imaginary_changes.append(dict(point=point,mu_over_mt=ratio,predicted_change=predicted,
                                              assembled_change=measured,scaled_difference=residual,
                                              propagated_lower_backend_spread=lower_spread,
                                              propagated_upper_assembly_spread=upper_spread,
                                              combined_empirical_allowance=bound))
    return dict(input_sha256=provenance,native_evaluation_seconds=preparation,
                real_comparisons=results,imaginary_change_comparisons=imaginary_changes,
                central_imaginary_double_input=("Separate native upper-pole run with the independent central MadLoop finite input" if upper is not None
                                                else "Same native run as the signed simple-pole assemblies"),
                imaginary_change_inputs="Only the central CDR imaginary double-pole projection shares its evanescent Born-spin and infrared operators with native. The fourth and triple imaginary CDR poles equal HV, which we compute from explicit SU(3); the signed one-loop poles come from MadLoop. Subtraction removes the unknown absolute imaginary simple pole.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("independent_hv",type=Path,help="scale_triparton_poles.csv")
    p.add_argument("--candidate",type=Path,help="independently computed native spin-summed CDR poles")
    p.add_argument("--direct-cdr",type=Path,action="append",default=[],
                   help="native CDR simple-pole JSON from the transported scalar bank, one file per event or an events dictionary")
    p.add_argument("--signed-cdr",action="store_true",help="write the separate imaginary upper-pole and scale-change report")
    opt=p.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    one=defaultdict(lambda:[0j,0j])
    lower_errors=defaultdict(float)
    with (HERE/"gg_one_loop_colour_bilinears.csv").open() as f:
        for r in csv.DictReader(f):
            ij=COLOURS.index(r["born_colour"]),COLOURS.index(r["loop_colour"])
            weight=16*math.pi**2*METRIC[ij[0]][ij[1]]
            if r["helicity"]=="sum":
                lower_errors[r["point"]]+=abs(weight)*max(float(r["CutTools_ordering_abs"]),float(r["COLLIER_difference_abs"]))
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
    candidate=None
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
    if opt.direct_cdr or opt.signed_cdr:
        direct=dict(source_sha256=report["input_sha256"],
                    normalization="Five-flavour MS coupling with one massive top. Dimensionless stripped 2<B|M2>, inclusive CDR spin and colour sum without averages.")
        if candidate is not None:
            direct["native_upper_input_sha256"]=report["native_input_sha256"]
            direct["independent_CDR_imaginary_upper_comparisons"]=imaginary_upper_controls(hv,candidate,one)
        elif opt.signed_cdr:
            raise ValueError("signed upper-pole tests require the --candidate upper table")
        if opt.direct_cdr:
            direct["direct_native_simple_comparison"]=compare_direct_simple(opt.direct_cdr,rows,one,lower_errors,candidate,hv)
            report["direct_native_simple_comparison"]=direct["direct_native_simple_comparison"]
        (opt.work/"cdr_direct_scale_validation.json").write_text(json.dumps(direct,indent=2)+"\n")
    (opt.work/"cdr_scale_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
