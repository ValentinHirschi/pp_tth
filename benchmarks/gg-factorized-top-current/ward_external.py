"""Check both external gluon Ward replacements and reference shifts on the complete eleven native triplets."""
import argparse
import math
from pathlib import Path

import numpy as np

import kin
import oneloop as ol
from generate import load_point
from inventory import FIXTURES, read, require, write
from physical_current import dressed_colour, light_current, run


def light_transversality(ev, lights):
    q = ev.pt["momenta"][0]+ev.pt["momenta"][1]
    output = {}
    for key,(_,vectors) in lights.items():
        terms = [np.array([a.coef(k) for a in vec]) for vec in vectors.values() for k in (-2,-1,0,1)]
        # Size the longitudinal residual against the full light tensor over the same orders and helicities.
        numerator = math.sqrt(sum(abs(np.dot(q,v))**2 for v in terms))
        denominator = np.linalg.norm(q)*math.sqrt(sum(np.vdot(v,v).real for v in terms))
        output[key]={"longitudinal_norm":float(numerator),"q_norm_times_vector_norm":float(denominator),"relative":float(numerator/denominator)}
    return output


def hard_ward(ev, graphs, tops):
    p1,p2 = ev.pt["momenta"][:2]
    representatives = {}
    for (light,topword),g in graphs.items():
        if light not in representatives:
            b, = [x for x in g.blocks if x["mode"]=="string"]
            representatives[light]=(g,b,dressed_colour(g,b))
    case_data = {}
    for leg,leg_momentum in ((1,p1),(2,p2)):
        for mode in ("helicity","helicity_ref_top","time_like"):
            polarizations={}
            for x in ev.hel:
                h=x["h"]
                state=kin.states(ev.pt,h,"helicity" if mode=="time_like" else mode)
                other=np.array([1.,0.,0.,0.]) if mode=="time_like" else state["e"+str(3-leg)]
                polarizations[h[:2]]={"g"+str(leg):leg_momentum.astype(complex),"g"+str(3-leg):other}
            lights = {w:light_current(ev,g,b,k,polarizations) for w,(g,b,k) in representatives.items()}
            words = {}
            for topword,(kappa,tensor) in tops.items():
                norm = np.zeros(3)
                bubble_norm = np.zeros(3)
                for x in ev.hel:
                    mat=np.einsum("i,knij,j->kn",x["st"]["ubar"],tensor.c,x["st"]["v"])
                    pieces={}
                    for lw,(light_colour,vectors) in lights.items():
                        colour=np.einsum("abc,cij->abij",light_colour,kappa*kin.TG)
                        L=vectors[x["h"][:2]]
                        val=sum((ol.Ser(mat[:,i])*L[i] for i in range(4)),ol.Ser.const(0.))
                        g=graphs[lw,topword]
                        pieces[lw]=np.array([val.coef(k)*g.weight*(-1j)*colour for k in (-2,-1,0)])
                    amplitude=sum(pieces.values())
                    norm += np.sum(abs(amplitude)**2,axis=(1,2,3,4))
                    bubble_norm += np.sum(abs(pieces["B"])**2,axis=(1,2,3,4))
                require(np.all(bubble_norm>0),"Vanishing hard-Ward comparison denominator")
                words[topword]={"triplet_norm":np.sqrt(norm).tolist(),"bubble_norm":np.sqrt(bubble_norm).tolist(),
                    "ratio":np.sqrt(norm/bubble_norm).tolist()}
            case_data[f"leg{leg}_{mode}"]=words
    return case_data


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    require(not args.out.exists(),"Use a fresh external-Ward output path")
    results={}
    for key in ("archived","archived_mu1","le4","q5zr"):
        pt=load_point("archived" if key=="archived_mu1" else key)
        weights=read(FIXTURES/f"{key}-weights.json.gz")
        main=run(pt,weights,"helicity",checks=True)
        alt=run(pt,weights,"helicity_ref_top")
        results[key]={**main["external"],"standard_graphs":main["graphs"],"alternate_graphs":alt["graphs"],
            "event":main["event"],"mu2_GeV2":main["mu2_GeV2"]}
        print(key,flush=True)
    write(args.out,results)
