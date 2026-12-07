#!/usr/bin/env python3
"""Independent full-colour scale and three-parton tests using explicit SU(3) external charges."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import time

import numpy as np

from authors_hv_single import CA, CF, COLOURS, HERE, NL, PI, TF, ZETA3, polylog
from upper_hv import coordinates

BETA0=(11*CA-4*TF*NL)/3
CUSP1=CA*(268/9-4*PI**2/3)-80*TF*NL/9
DERIV0=-8*CA
DERIV1=-2*CA*CUSP1


def charge_matrices():
    """Construct T_i.T_j directly on physical colour indices and solve for the three ordered tensors."""
    t=np.zeros((8,3,3),complex)
    for real,imag,i,j in ((0,1,0,1),(3,4,0,2),(5,6,1,2)):
        t[real,i,j]=t[real,j,i]=.5
        t[imag,i,j]=-.5j
        t[imag,j,i]=.5j
    t[2]=np.diag([1.,-1.,0.])/2
    t[7]=np.diag([1.,1.,-2.])/(2*math.sqrt(3))
    products=np.einsum("aik,bkj->abij",t,t)
    comm=products-products.swapaxes(0,1)
    adj=-2*np.einsum("abij,cji->abc",comm,t)
    basis=np.stack((products,products.swapaxes(0,1),np.einsum("ab,ij->abij",np.eye(8),np.eye(3))))
    flat=basis.reshape(3,-1)
    metric=flat.conj()@flat.T
    def act(leg,g,data):
        if leg==0:
            return np.einsum("aq,vqbij->vabij",adj[g],data)
        if leg==1:
            return np.einsum("bq,vaqij->vabij",adj[g],data)
        if leg==2:
            return np.einsum("ik,vabkj->vabij",t[g],data)
        return -np.einsum("kj,vabik->vabij",t[g],data)
    ward=max(np.max(np.abs(sum(act(leg,g,basis) for leg in range(4)))) for g in range(8))
    charges={}
    closure=0.
    for i in range(4):
        for j in range(i+1,4):
            mapped=sum(act(i,g,act(j,g,basis)) for g in range(8)).reshape(3,-1)
            m=np.linalg.solve(metric,flat.conj()@mapped.T)
            closure=max(closure,np.max(np.abs(mapped-m.T@flat)))
            charges[i,j]=m
    dipole_comm=charges[0,1]@charges[0,2]-charges[0,2]@charges[0,1]
    # Ferroglia et al.: i f^{abc} T_top^a T_antitop^b T_beam^c.
    # Evaluate each massless leg separately on the full external tensor.
    triple_residuals=[]
    for beam,sign in ((0,1),(1,-1)):
        direct=np.zeros_like(basis)
        for a,b,c in np.argwhere(adj!=0):
            direct-=adj[a,b,c]*act(2,a,act(3,b,act(beam,c,basis)))
        triple_residuals.append(float(np.max(np.abs(direct.reshape(3,-1)-sign*dipole_comm.T@flat))))
    # Columns are Chen et al.'s singlet, commutator and symmetric octet in our
    # ordered basis; the leading lightlike cusp coefficient is four.
    chen_basis=np.array([[0,1,1],[0,-1,1],[1,0,-1/3]])
    chen_triparton=4*np.array([[0,1.5,0],[-3,0,0],[0,0,0]])
    chen_error=float(np.max(np.abs(8*dipole_comm@chen_basis-chen_basis@chen_triparton)))
    if max(ward,closure,*triple_residuals,chen_error)>5e-14:
        raise ArithmeticError("external colour tensors fail charge conservation, closure or the published three-parton matrix")
    return metric,charges,float(ward),float(closure),triple_residuals,chen_error


def operators(chart,ratio,d):
    _,h,s,t13,t14,t23,t24=map(float,chart)
    L=2*math.log(ratio)
    u=math.acosh((h+2-s-t13-t14-t23-t24)/2)
    beta=complex(u,-PI)
    coth=1/math.tanh(u)
    x=math.exp(-2*u)
    li2,li3=polylog(2,x),polylog(3,x)
    logx=math.log1p(-x)
    extra=(PI**2/6+ZETA3+beta**2
           +coth**2*(li3+beta*li2-ZETA3+PI**2*beta/6+beta**3/3)
           +coth*(li2-2*beta*logx-PI**2*(1+beta)/6-beta**2-beta**3/3))
    angle=coth*(beta**2+2*beta*logx-li2+PI**2/6)-beta**2-PI**2/6
    log_ratio=math.log((1-t13)*(1-t24)/((1-t14)*(1-t23)))
    dipole=(L-math.log(s)+1j*PI)*d[0,1]-beta*coth*d[2,3]
    for pair,tij in zip(((0,2),(0,3),(1,2),(1,3)),(t13,t14,t23,t24)):
        dipole+=(L/2-math.log1p(-tij))*d[pair]
    gg1=CA**2*(-692/27+11*PI**2/18+2*ZETA3)+CA*TF*NL*(256/27-2*PI**2/9)+4*CF*TF*NL
    gQ1=CF*CA*(-98/9+2*PI**2/3-4*ZETA3)+40*CF*TF*NL/9
    gamma0=4*dipole+2*(-BETA0-2*CF)*np.eye(3)
    # Chen's f2 correlation in Ahrens's convention, after combining the two
    # initial massless legs by colour conservation. The sign follows the
    # physical timelike beta=u-i*pi and the displayed order of the commutator.
    triple=8*angle*log_ratio*(d[0,1]@d[0,2]-d[0,2]@d[0,1])
    gamma1=CUSP1*dipole-8*CA*extra*d[2,3]+2*(gg1+gQ1)*np.eye(3)+triple
    return gamma0,gamma1,triple


def read_bilinears():
    data=defaultdict(dict)
    for file,central in (("gg_one_loop_colour_bilinears.csv",True),("scale_one_loop_bilinears.csv",False)):
        with (HERE/file).open() as f:
            for r in csv.DictReader(f):
                key=r["point"],r["helicity"],1. if central else float(r["mu_over_mt"])
                ij=COLOURS.index(r["born_colour"]),COLOURS.index(r["loop_colour"])
                if ij in data[key]:
                    raise ValueError("duplicate ordered colour entry")
                data[key][ij]=r
    converted={}
    for key,rr in data.items():
        if len(rr)!=6:
            raise ValueError("missing ordered colour entry")
        integrated=[]
        for tag,scale in (("raw_born",1.),("raw_m2",16*PI**2),("raw_m1",16*PI**2),("stripped_ms_H1_0",1.)):
            integrated.append(np.array([[scale*complex(float(rr[i,j][tag+"_re"]),float(rr[i,j][tag+"_im"]))
                                         for j in range(3)] for i in range(2)]))
        converted[key]=integrated
    return converted


def pair(z):
    return {"re":float(z.real),"im":float(z.imag)}


def measure():
    start=time.perf_counter()
    G,charges,ward,closure,triples,chen_error=charge_matrices()
    charge_seconds=time.perf_counter()-start
    start=time.perf_counter()
    charts=coordinates()
    ratios=(.5,1.,2.)
    operators_by_key={(p,r):operators(x,r,charges) for p,x in charts.items() for r in ratios}
    operator_seconds=time.perf_counter()-start
    data=read_bilinears()
    def project(op,bilinear):
        return np.sum((G@op)[:2]*bilinear)
    eye=np.eye(3)
    # The higher-order signed full spin sum comes from the held-out published
    # Buccioni form-factor contraction. Only differences need no H1[+1] anchor.
    source=json.loads((HERE.parent.parent/"full-gluon-ancillary-complex.json").read_text())
    z=source["independent_V1_native"][source["native_epsilon_powers"].index(1)]
    h1_authors=complex(z["re"],z["im"])
    rows=[]
    checked=[]
    start=time.perf_counter()
    for (point,h,ratio),(B,V2,V1,H0) in data.items():
        central_b,central_double,central_single,central_hard=data[point,h,1.]
        gamma0,gamma1,three=operators_by_key[point,ratio]
        gamma0_base,gamma1_base,_=operators_by_key[point,1.]
        L=2*math.log(ratio)
        born_twice=project(eye,B)
        born=born_twice.real/2
        born_complex=project(eye,central_b)
        baseline=project(eye,central_hard)
        d0,s0=project(eye,central_double),project(eye,central_single)
        hard=project(eye,H0)
        delta_hard1=L*baseline+L**2*s0/2+L**3*d0/6+BETA0*L**2*born_complex/2
        predicted_raw=(central_double,central_single+L*central_double,
                       central_hard+L*central_single+L**2*central_double/2+BETA0*L*central_b)
        rg_error=max(np.max(np.abs(a-b)) for a,b in zip((V2,V1,H0),predicted_raw))/born
        signed_check=abs(project(gamma0,B)/2-project(eye,V1))/born
        universal=project(gamma1,B)/4
        triparton=project(three,B)/4
        fourth=DERIV0**2*born_twice/32
        third=DERIV0*project(gamma0-1.5*BETA0*eye,B)/8
        second=project((gamma0@gamma0-2*BETA0*gamma0)/8+DERIV1*eye/16,B)+DERIV0*hard/4
        delta_single=(universal-project(gamma1_base,central_b)/4+
                      (project(gamma0,H0)-project(gamma0_base,central_hard))/2+DERIV0*delta_hard1/4)
        absolute_single=(universal+project(gamma0,H0)/2+DERIV0*(h1_authors+delta_hard1)/4
                         if point=="authors" and h=="sum" else None)
        row=dict(point=point,helicity=h,mu_over_mt=ratio,born=born,one_loop_rg_cell_error_over_born=rg_error,
                 one_loop_signed_single_error_over_born=signed_check)
        values=dict(universal=universal,triparton=triparton,hv_m4=fourth,hv_m3=third,hv_m2=second,
                    delta_hv_m1=delta_single,absolute_hv_m1=absolute_single)
        for key,val in values.items():
            row[key+"_re"]=float(val.real) if val is not None else ""
            row[key+"_im"]=float(val.imag) if val is not None else ""
        rows.append(row)
        checked.append((point,h,ratio,born,values))
    projection_seconds=time.perf_counter()-start
    if len(rows)!=408:
        raise ValueError(f"expected 8 events × 17 spin cases × 3 scales, got {len(rows)}")
    worst_rg=max(r["one_loop_rg_cell_error_over_born"] for r in rows)
    worst_single=max(r["one_loop_signed_single_error_over_born"] for r in rows)
    if max(worst_rg,worst_single)>5e-7:
        raise ValueError(f"fresh signed scale evolution or one-loop pole check failed {worst_rg}, {worst_single}")
    trip_physical=[(abs(v["triparton"])/B,p,h,pair(v["triparton"])) for p,h,r,B,v in checked if r==1 and h!="sum"]
    trip_sum=max(abs(v["triparton"])/B for p,h,r,B,v in checked if h=="sum")
    comm=G@(charges[0,1]@charges[0,2]-charges[0,2]@charges[0,1])
    antisym=float(np.max(np.abs(comm+comm.T)))
    spin_imag=max(float(np.max(np.abs(data[p,"sum",1.][0].imag))/
                   (project(eye,data[p,"sum",1.][0]).real/2)) for p in charts)
    if max(antisym,spin_imag,trip_sum)>2e-13:
        raise ValueError("inclusive cancellation of the three-parton colour trace failed")
    report=dict(points=len(charts),rows=len(rows),scales=ratios,SU3_total_charge_residual=ward,
                SU3_basis_closure_residual=closure,max_RG_on_direct_MadLoop_colour_cells_over_born=worst_rg,
                SU3_direct_three_charge_residuals_by_beam=triples,
                published_Chen_triparton_matrix_absolute_difference=chen_error,
                max_signed_one_loop_pole_difference_over_born=worst_single,
                largest_fixed_helicity_triparton_over_born=max(trip_physical),
                central_fixed_helicities_resolving_triparton=sum(bool(x[0]>1e-8) for x in trip_physical),
                metric_commutator_transpose_antisymmetry_residual=antisym,
                spin_summed_born_density_max_imaginary_over_born=spin_imag,
                max_spin_sum_triparton_over_born=trip_sum,
                reversed_triparton_sign_change_over_born=2*max(trip_physical)[0],
                seconds=dict(charge_preparation=charge_seconds,all_24_operators=operator_seconds,
                             all_408_projections=projection_seconds),
                lower_input_sha256={f:sha256((HERE/f).read_bytes()).hexdigest() for f in
                                      ("gg_one_loop_colour_bilinears.csv","scale_one_loop_bilinears.csv",
                                       "../../full-gluon-ancillary-complex.json")},
                coverage={"upper_absolute":"All helicities and sums at all scales, fresh measured finite colour vectors for each shifted scale.",
                          "simple_absolute":"Buccioni spin sum only, independent published higher-order central amplitude sharing its 82 scalar inputs with native.",
                          "simple_scale_change":"Every fixed helicity and sum. Central H1[+1] cancels identically."},
                sources=["https://arxiv.org/abs/2202.02913","https://arxiv.org/abs/1003.5827",
                         "https://arxiv.org/abs/0908.3676","https://arxiv.org/abs/2312.10015"])
    return rows,checked,report


def compare(path,checked,exclude_authors):
    with path.open() as f:
        supplied=list(csv.DictReader(f))
    native={(r["point"],r["helicity"],float(r["mu_over_mt"])):r for r in supplied}
    reference={(p,h,r):(B,vals) for p,h,r,B,vals in checked if not(exclude_authors and p=="authors")}
    if reference.keys()!=native.keys() or len(native)!=len(supplied):
        raise ValueError("native input omits or duplicates physical point, scale or spin labels")
    errors=defaultdict(list)
    flipped=[]
    flipped_scaled=[]
    for (point,helicity,mu),(B,v) in reference.items():
        src=native[point,helicity,mu]
        central=native[point,helicity,1.]
        born_error=abs(float(src["born"])-B)/B
        errors["born"].append((born_error,born_error,point,helicity,mu))
        if point=="authors" and not (src["hv_re_m1"] and src["hv_im_m1"]):
            raise ValueError(f"missing native signed Buccioni simple pole at {helicity}, {mu}")
        for k,z in v.items():
            if k.startswith("hv_m"):
                power=k.split("_")[1]
                got=complex(float(src["hv_re_"+power]),float(src["hv_im_"+power]))
            elif k in ("delta_hv_m1","absolute_hv_m1"):
                if z is None or not src["hv_re_m1"] or (k=="delta_hv_m1" and mu==1):
                    continue
                got=complex(float(src["hv_re_m1"]),float(src["hv_im_m1"]))
                if k=="delta_hv_m1":
                    got-=complex(float(central["hv_re_m1"]),float(central["hv_im_m1"]))
            else:
                got=complex(float(src[k+"_re"]),float(src[k+"_im"]))
            err=abs(got-z)
            errors[k].append((err/max(B,abs(z)),err/B,point,helicity,mu))
            if k=="universal" and mu==1 and helicity!="sum":
                wrong_sign_error=abs(got-(z-2*v["triparton"]))
                flipped.append((wrong_sign_error/B,point,helicity))
                flipped_scaled.append((wrong_sign_error/max(B,abs(z)),point,helicity))
    report={}
    for k,items in errors.items():
        scaled=max(items)
        born=max(items,key=lambda row:row[1])
        report[k]=dict(compared=len(items),worst_scaled=scaled[0],worst_over_born=born[1],
                       worst_scaled_at=list(scaled[2:]),worst_over_born_at=list(born[2:]))
        if not all(math.isfinite(row[0]) and row[0]<5e-8 for row in items):
            raise ValueError(f"signed native mismatch in {k}: {report[k]}")
    if max(flipped)[0]<2. or report["triparton"]["worst_over_born"]>1e-8:
        raise ValueError("fixed-helicity three-parton sign control failed")
    return dict(records=len(reference),orders=report,input_sha256=sha256(path.read_bytes()).hexdigest(),
                worst_reversed_triparton_in_full_Gamma1_over_born=max(flipped),
                worst_reversed_triparton_in_full_Gamma1_scaled=max(flipped_scaled))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--candidate",type=Path)
    p.add_argument("--exclude-authors",action="store_true",help="compare the seven non-Buccioni events")
    opt=p.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    rows,checked,report=measure()
    if opt.candidate:
        report["native_comparison"]=compare(opt.candidate,checked,opt.exclude_authors)
    with (opt.work/"scale_triparton_poles.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,".16e") if isinstance(v,(float,np.floating)) else v for k,v in row.items()})
    (opt.work/"scale_triparton_validation.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
