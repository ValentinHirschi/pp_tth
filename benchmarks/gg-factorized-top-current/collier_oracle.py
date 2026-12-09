"""Recompute all eleven top-current triplets from the independent COLLIER tensor reduction."""
import argparse
import itertools
from pathlib import Path

import mpmath as mp
import numpy as np

import collier_currents as cll
import review_dirac as d
from assembly import expected_events
from inventory import FIXTURES, by_id, read, require, select, write
from words import word as native_word

SOFT_WORDS = ("ta~G~H~atb","ta~H~G~atb")
BRACKETED = ("ta~G~H~atb","ta~H~G~atb","tH-a~G~atb","ta~G~a-Htb")


def event_result(point, ids):
    p1,p2,p3,p4,p5 = map(np.asarray,point["momenta_GeV"])
    q = p1+p2
    mt = point["mt_GeV"]
    s,mu2 = float(d.mdot(q,q)), mt**2
    top = cll.build_all11_collier(p3,p4,p5,mt,mu2)
    require(len(top)==11,"COLLIER top-current inventory")
    P,W = d.analytic_light_factors(s,mu2)
    T = {k:W[k]-P[k] for k in W}
    results = {word:{-1:0j,0:0j} for word in top}
    poles = {gid:{-2:0j,-1:0j} for gid in ids.values()}
    charge = {word:{k:[] for k in (-1,0)} for word in top}
    insertion = []
    qsl = d.slash(q)
    hg,gh = d.top_prop(p3+p5,mt),d.top_prop(-p4-p5,mt)
    mass_unit = (-1j*d.I4) @ hg @ hg @ (1j*qsl) + (1j*qsl) @ gh @ gh @ (-1j*d.I4)
    for h3,h4 in itertools.product((-1,1),repeat=2):
        ub,v = d.dbar(d.u_dirac(p3,mt,h3)),d.v_dirac(p4,mt,h4)
        insertion.append(ub @ mass_unit @ v)
        for word,J in top.items():
            for k in (-1,0):
                charge[word][k].append(ub @ np.tensordot(q,J[k],axes=([0],[0])) @ v)
        for h1,h2 in itertools.product((-1,1),repeat=2):
            L = d.mdot(d.eps_trans(p1,h1),d.eps_trans(p2,h2))*(p1-p2)
            born = d.born_gg_colour(p1,p2,p3,p4,p5,mt,h1,h2,h3,h4)
            c = np.vdot(born,d.COL_F)*(-1./s)
            cd = np.vdot(born,d.COL_D)*(-1./s)
            for word,J in top.items():
                jl = {k:np.dot(L,np.einsum("i,mij,j->m",ub,J[k],v)) for k in (-1,0)}
                results[word][-1] += c*W[0]*jl[-1]
                results[word][0] += c*(W[0]*jl[0]+W[1]*jl[-1])
                # Tr(Ta Tb Tc)=(d+if)/4. Reversing the closed triangle flow changes the d term's sign.
                for light,form,colour in (("B",P,c),("T(g1 g2 G)",T,(c-1j*cd)/2),
                                          ("T(g1 G g2)",T,(c+1j*cd)/2)):
                    row=poles[ids[light+" x "+word]]
                    row[-2]+=colour*form[-1]*jl[-1]
                    row[-1]+=colour*(form[0]*jl[-1]+form[-1]*jl[0])
    with mp.workdps(45):
        dm = mp.taylor(lambda e: -1j*mt/(16*mp.pi**2)*(3-2*e)/(1-2*e)*mp.gamma(1+e),0,1)
    ward = {}
    for k in (-1,0):
        terms = {w:np.asarray(Q[k]) for w,Q in charge.items()}
        largest = max(np.max(abs(v)) for v in terms.values())
        full = sum(terms.values())
        ca = sum(terms[w] for w in terms if "n" in w) + (-d.CA/2)/(d.CF-d.CA/2)*sum(terms[w] for w in BRACKETED)
        ward[str(k)]={"largest_single":float(largest),"full_over_largest":float(np.max(abs(full-d.CF*complex(dm[k+1])*np.asarray(insertion)))/largest),
                      "CA_over_largest":float(np.max(abs(ca))/largest)}
    pair = lambda z:[float(z.real),float(z.imag)]
    return {"triplets":{w:{str(k):pair(z) for k,z in values.items()} for w,values in results.items()},
            "individual_poles":{gid:{str(k):pair(z) for k,z in values.items()} for gid,values in poles.items()},
            "ward":ward,"event":point,"mu2_GeV2":mu2}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wrapper",type=Path,help="Shared library compiled from collier_wrap.f90 against COLLIER 1.2.9")
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    require(not args.out.exists(),"Use a fresh COLLIER output path")
    cll.initialize(args.wrapper.resolve())
    cll.verify_collier_conventions()
    points = expected_events(FIXTURES)
    native = by_id(read(FIXTURES/"native-one.json.gz")["routes"])
    ids = {native_word(native[g["id"]]):g["id"] for g in select()}
    write(args.out,{key:event_result(points[key],ids) for key in ("archived","le4","q5zr")})
