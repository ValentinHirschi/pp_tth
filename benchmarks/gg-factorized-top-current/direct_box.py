"""Compare the physical IR-finite box's direct Q^-2 moment integrals with its independent simplex-IBP form."""
import argparse
import time
from pathlib import Path

import numpy as np

import engine
import sectors
from generate import encode_series
from inventory import read, require, write
from kernel_replay import ORDERS, complex_rows, contract_terms


def run(weights):
    require(weights["event"]["name"]=="archived" and weights["quadrature"]["N_box"]==44, "Archived N44 production input required")
    choices=[]
    for name,kernel in weights["families"].items():
        A=np.asarray(kernel["A_GeV2"])
        if len(A)!=4:
            continue
        A=sectors._snap(A,max(np.max(abs(A)),1.))
        if all(sectors.soft_face_info(np.delete(np.delete(A,i,axis=0),i,axis=1)) is None for i in range(4)):
            choices.append((name,kernel))
    require(len(choices)==1,"Expected one IR-finite box")
    name, kernel=choices[0]
    fam=sectors.FamilyKernels(kernel["A_GeV2"],engine.DEG,4,N=44)
    start=time.perf_counter()
    direct=encode_series(fam.direct(-2))
    seconds=time.perf_counter()-start
    reduced=kernel["powers"]["-2"]
    common=sorted(set(direct)&set(reduced),key=int)
    stats={}
    for k in common:
        d=np.array(complex_rows(direct[k]))
        r=np.array(complex_rows(reduced[k]))
        err=abs(d-r)
        stats[k]={"largest_abs":float(np.max(err)), "largest_coefficient_scaled":float(np.max(err)/np.max(abs(r))),
                  "maximum_individual_relative":float(np.max(err/abs(r)))}
    alternative={**kernel,"powers":{**kernel["powers"],"-2":direct}}
    projections={}
    for gid,g in weights["graphs"].items():
        if g["family"]!=name:
            continue
        a=contract_terms([g],kernel,weights["prefactors"])
        b=contract_terms([g],alternative,weights["prefactors"])
        projections[gid]={"complex_difference_abs":[abs(x-y) for x,y in zip(a,b)],
                          "physical_2Re_difference":[2*(y-x).real for x,y in zip(a,b)]}
    return {"native_ids":sorted(projections), "A_GeV2":kernel["A_GeV2"], "direct_N":44, "deformation":8,
            "family":name, "direct_moments":direct, "monomials":len(fam.mons), "orders":list(ORDERS),"moments":stats,"graphs":projections,"integration_wall_seconds":seconds}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    require(not args.out.exists(),"Use a fresh output path")
    write(args.out,run(read(args.weights)))
