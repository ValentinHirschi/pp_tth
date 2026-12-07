"""Cross-check signed mixed-fermion terms from separately measured one-loop classes."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path

from numpy import log, sum as array_sum
from numpy.polynomial.legendre import leggauss


def signed(data):
    return complex(data["re"], data["im"])


def csv_data(path, fields=("point","helicity")):
    with path.open() as f:
        return {tuple(row[v] for v in fields):row for row in csv.DictReader(f)}


def measured(row, prefix):
    return complex(float(row[prefix+"_re"]), float(row[prefix+"_im"]))


def compton_derivative(t, h, n):
    # Physical transverse coefficient of the heavy triangle with one on-shell
    # gluon. Its ε¹/ε⁰ ratio in the MS-bar measure at μ=m_t is ⟨−ln F⟩.
    nodes, weights = leggauss(n)
    x = (1+nodes[:,None])/2
    z = (1-x)*(1+nodes[None,:])/2
    y = 1-x-z
    f = 1-t*y*z-h*x*z
    w = weights[:,None]*weights[None,:]*(1-x)*(1-4*x*z)/f
    return float(-array_sum(w*log(f))/array_sum(w))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--native",type=Path,help="compressed full native ordered-helicity output")
    args=parser.parse_args()
    base=Path(__file__).resolve().parent
    massive={e["point"]:e for e in json.loads((base/"native-gg-open-top-validation.json").read_text())["points"]}
    symmetric={e["point"]:e for e in json.loads((base/"two-loop-closed-higgs-compton.json").read_text())["points"]}
    light=csv_data(base/"oracle/gg_light.csv")
    heavy=csv_data(base/"oracle/two_loop_gg/closed_higgs_colours.csv")
    masks=csv_data(base/"oracle/two_loop_gg/closed_higgs_classes.csv",("point","helicity","class"))
    comm_hard=csv_data(base/"closed-higgs-three-gluon-masked-hard.csv")
    comm=csv_data(base/"closed-higgs-three-gluon-helicities.csv")
    native={}
    if args.native:
        for event in json.load(gzip.open(args.native)):
            for r in event["helicities"]:
                spin="".join("+" if x>0 else "-" for x in r["helicities"])
                native[event["point"],spin] = r
    c=1/(24*math.pi**2)
    rows=[]
    compared=0
    largest={k:0. for k in ("bare_single","bare_finite","uv_renormalized_single","uv_renormalized_finite","hard_finite")}
    for name,s_record in symmetric.items():
        if (name,"sum") not in light:
            continue
        t1,t2,h=s_record["t1_t2_h"]
        s=massive[name]["s_over_mt_squared"]
        beta=math.sqrt(1-4/s)
        bs=2+beta*complex(math.log((1-beta)/(1+beta)),math.pi)
        ph=-c*((1+2/s)*bs-1/3)
        pl=-c*complex(5/3-math.log(s),math.pi)
        w=massive[name]["scalar_weight"]
        # The independent open-H contour was evaluated at the archived μ²=1 GeV².
        open_ratio=signed(w[3])/signed(w[2])+math.log(173.3**2/s_record["mu_squared"])
        ratios=[compton_derivative(t,h,64) for t in (t1,t2)]
        if any(abs(r-compton_derivative(t,h,40))>2e-13 for r,t in zip(ratios,(t1,t2))):
            raise ValueError("unresolved independent massive form-factor derivative")
        for (point,spin),row in light.items():
            if point!=name:
                continue
            wl=complex(float(row["light_bare_re_eps_0"]),float(row["light_bare_im_eps_0"]))
            wl1=wl*complex(11/3-math.log(s),math.pi)
            wh=measured(heavy[name,spin],"finite_open_higgs")
            h0=measured(heavy[name,spin],"finite_all_closed_top")
            h1=open_ratio*wh+measured(comm[name,spin],"one_loop_epsilon_one")
            hard=pl*wh+ph*wl+measured(comm_hard[name,spin],"hard_finite")
            for beam,(t,dlog) in enumerate(zip((t1,t2),ratios),1):
                masked=masks[name,spin,f"ComptonR{beam}"]
                born=measured(masked,"full")-measured(masked,"antisymmetric")
                h1+=born*dlog
                hard-=born*c*(5/3-math.log(abs(t)))
            uv=hard+c*h1
            coeffs={"bare_single":-c*(h0+wl),"bare_finite":uv-c*(2*h1+wl1),
                    "uv_renormalized_single":c*h0,"uv_renormalized_finite":uv,"hard_finite":hard}
            if (name,spin) in native:
                for field,v in coeffs.items():
                    difference=abs(v-signed(native[name,spin][field]["interference"]))
                    scaled=difference/float(row["born"])
                    if scaled>2e-10:
                        raise ValueError(f"mixed {field} on {name} {spin}: {scaled:.3e} of Born")
                    largest[field]=max(largest[field],scaled)
                    compared+=1
            rows.append({"point":name,"helicity":spin,**{f"{k}_{part}":getattr(v,part) for k,v in coeffs.items() for part in ("real","imag")}})
    if len(rows)!=85 or (args.native and compared!=400):
        raise ValueError("missing independent mixed-flavour comparison")
    with args.output.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(json.dumps({"separate_signed_rows":len(rows),"native_complex_coefficients_checked":compared,
                      "maximum_complex_difference_divided_by_fixed_helicity_Born":largest if compared else None},indent=2))


if __name__=="__main__":
    main()
