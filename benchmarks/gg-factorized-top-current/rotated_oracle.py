"""Recover the longitudinal top current independently from x- and y-beam complex MadLoop projections."""
import argparse
import itertools
from pathlib import Path

import mpmath as mp
import numpy as np

import review_dirac as d
from assembly import expected_events
from inventory import FIXTURES, read, require, write
from madloop_control import beam_momenta

ORDERS = (-2,-1,0)
AXES = {"z":(1,2),"x":(2,3),"y":(1,3)}


def extract_currents(rows, name, point):
    mt = point["mt_GeV"]
    momenta = point["momenta_GeV"]
    p3,p4,p5 = map(np.asarray,momenta[2:])
    s = (momenta[0][0]+momenta[1][0])**2
    conv = d.laurent_from_fn(lambda e: mp.power(mp.mpf(mt**2),e)/mp.gamma(1-e),orders=(0,1,2))
    currents = {}
    max_born, max_axial = 0.,{}
    for axis,components in AXES.items():
        k1,k2 = map(np.asarray,beam_momenta(momenta,axis)[:2])
        label = name if axis=="z" else name+"_"+axis
        currents[axis]={}
        no_current = {0,1,2,3}-set(components)
        max_axial[axis] = 0.
        for h3,h4 in itertools.product((-1,1),repeat=2):
            matrix, rhs = [],{k:[] for k in ORDERS}
            tree = d.J0_tree(p3,p4,p5,mt,h3,h4)
            for h1,h2 in ((1,-1),(-1,1)):
                hel="".join("+" if h==1 else "-" for h in (h1,h2,h3,h4))
                ml = rows[label+"|"+hel]
                re,im = ml["mode2"],ml["mode3"]
                born,Q = d.born_qq_scalar(k1,k2,p3,p4,p5,mt,h1,h2,h3,h4)
                require(re[0]==im[0] and re[0]>0,"Nonphysical MadLoop polarization projection")
                max_born = max(max_born,abs(2*abs(born)**2/re[0]-1))
                max_axial[axis] = max(max_axial[axis],max(abs(Q[c]) for c in no_current))
                row = [Q[c]/s for c in components]
                require(abs(sum(a*tree[c] for a,c in zip(row,components))-born) < 2e-14*abs(born),"Quark-current phase convention")
                matrix.append(row)
                for i,k in enumerate(ORDERS,1):
                    rhs[k].append(complex(re[i],im[i])*born/(2*re[0]))
            solved = {k:np.linalg.solve(matrix,rhs[k]) for k in ORDERS}
            currents[axis][h3,h4] = {comp:d.ser_mul({k:v[i] for k,v in solved.items()},conv,orders=ORDERS)
                                        for i,comp in enumerate(components)}
    require(max_born<1e-12 and max(max_axial.values())<1e-11,"Independent rotated external states or helicity Born changed")
    cross = {}
    for comp,left,right in ((3,"x","y"),(1,"z","y"),(2,"z","x")):
        cross[str(comp)] = {}
        for k in (-1,0):
            a=[c[comp][k] for c in currents[left].values()]
            b=[c[comp][k] for c in currents[right].values()]
            norm=max(map(abs,a))
            ratio=max(abs(x-y) for x,y in zip(a,b))/norm
            require(ratio<1e-9,"Inconsistent component across independent beam orientations")
            cross[str(comp)][str(k)]={"max_abs_difference":max(abs(x-y) for x,y in zip(a,b)),"largest_component":norm,"relative":ratio}
    return currents,{"Born_largest_relative":max_born,"max_quark_time_or_beam_axis_component":max_axial,"cross_axes":cross}


def project(rows, name, point):
    p1,p2,p3,p4,p5 = map(np.asarray,point["momenta_GeV"])
    s = float(d.mdot(p1+p2,p1+p2))
    mt = point["mt_GeV"]
    with mp.workdps(50):
        J, diagnostics = extract_currents(rows,name,point)
        _,W = d.analytic_light_factors(s,mt**2)
        common = d.analytic_D0439_D0447(p1,p2,p3,p4,p5,mt,mt**2)
    require(abs(W[-1])<1e-16,"The matched analytic light form factor should be regular")
    projected = {axis:{k:0j for k in ORDERS} for axis in ("x","y")}
    born_sum = 0.
    for h1,h2,h3,h4 in itertools.product((-1,1),repeat=4):
        e12=d.mdot(d.eps_trans(p1,h1),d.eps_trans(p2,h2))
        born=d.born_gg_colour(p1,p2,p3,p4,p5,mt,h1,h2,h3,h4)
        born_sum += float(np.vdot(born,born).real)
        c=np.vdot(born,d.COL_F)*e12*(p1[3]-p2[3])/s
        for axis,out in projected.items():
            ser=d.ser_mul(W,J[axis][h3,h4][3],orders=ORDERS)
            for k in ORDERS: out[k]+=c*ser[k]
    encode = lambda vals:{str(k):[float(vals[k].real),float(vals[k].imag)] for k in ORDERS}
    return {"event":point,"mu2_GeV2":mt**2,"Born_gg":born_sum,"diagnostics":diagnostics,
            "shared2_independent":encode(common),"current33":{axis:encode(v) for axis,v in projected.items()},
            "new31":{axis:encode({k:v[k]-common[k] for k in ORDERS}) for axis,v in projected.items()}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("madloop",type=Path,help="Regenerated MadLoop output containing z-beam rows and x/y rotated_rows")
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    require(not args.out.exists(),"Use a fresh oracle output path")
    source=read(args.madloop)
    rows={**source["rows"],**source["rotated_rows"]}
    points=expected_events(FIXTURES)
    write(args.out,{name:project(rows,name,points[name]) for name in ("archived","le4","q5zr")})
