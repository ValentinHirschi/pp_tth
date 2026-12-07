#!/usr/bin/env python3
"""Nonplanar crossed-vertex and one-mass hexa-box held-out scalar controls."""
import argparse
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import tarfile
from urllib.request import urlopen

import mpmath as mp

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"two_loop"))
from check_planar_masters import clean, expression

SOURCES={
    "hep-ph/0507061v3":"67950d4c6b16155a9e6bd2948836f5f843762dddde4ef9b98e3ba171988dc7d8",
    "2107.14180v1":"45a0b70017bf29f00918854890005c17c5880750ccebe8f0c6596392f850f49b",
}


def source(cache,tag,download):
    p=cache/(tag.replace("/","-")+".src")
    if download and not p.is_file():
        cache.mkdir(parents=True,exist_ok=True)
        data=urlopen("https://arxiv.org/src/"+tag,timeout=60).read()
        if sha256(data).hexdigest()!=SOURCES[tag]:
            raise ValueError("unexpected upstream source checksum")
        p.write_bytes(data)
    if sha256(p.read_bytes()).hexdigest()!=SOURCES[tag]:
        raise ValueError(f"unexpected source checksum for {p}")
    return p


def crossed_coefficients(s):
    # The two factors i in the published (2π)^(-D) measure give the minus sign.
    # Remove the printed S_Gamma^2 and convert to the unit raw Minkowski measure.
    pi=mp.pi
    paper={-4:-1,-3:0,-2:5*pi**2/6,-1:27*mp.zeta(3),0:23*pi**4/36,
           1:117*mp.zeta(5)-8*pi**2*mp.zeta(3),
           2:19*pi**6/315-267*mp.zeta(3)**2}
    if isinstance(s,Fraction):
        s=mp.mpf(s.numerator)/s.denominator
    # Physical +i0 gives log(-s-i0)=log(s)-iπ for the supplied timelike s.
    logfactor=[0,-2*(mp.log(s)-mp.j*pi+mp.euler)]
    logfactor.extend(-2*mp.zeta(k)/k for k in range(2,7))
    expfactor=[mp.mpf(1)]
    for n in range(1,7):
        expfactor.append(sum(k*logfactor[k]*expfactor[n-k] for k in range(1,n+1))/n)
    return {power:-sum(paper[k]*expfactor[power-k] for k in paper if k<=power)/s**2
            for power in range(-4,3)}


def exact_crossed(e):
    # Exact hypergeometric expression immediately preceding the authors' Laurent expansion.
    g=mp.gamma
    f=mp.hyper
    a=-g(1-e)**3*g(1+e)*g(1-2*e)**4*g(1+2*e)**3/(e**4*g(1-4*e)**2*g(1+4*e))
    b=g(1-e)**4*g(1+e)*g(1-2*e)*g(1+2*e)/(2*e**4*g(1-3*e))
    c=-4*g(1-e)**4*g(1-2*e)*g(1+2*e)/(e**2*(1+e)*(1+2*e)*g(1-4*e))
    d=-g(1-e)**5*g(1+2*e)/(2*e**4*g(1-3*e))
    return (a+b*f([1,-4*e,-2*e],[1-3*e,1-2*e],1)
              +c*f([1,1,1+2*e],[2+e,2+2*e],1)
              +d*f([1,1-e,-4*e,-2*e],[1-3*e,1-2*e,1-2*e],1))


def items(text):
    text=text.strip()
    if text[:1]!="{" or text[-1:]!="}":
        raise ValueError("expected a Mathematica list")
    content=text[1:-1]
    result=[]
    start=depth=0
    for i,c in enumerate(content):
        if c=="{":
            depth+=1
        elif c=="}":
            depth-=1
        elif c=="," and depth==0:
            result.append(content[start:i].strip())
            start=i+1
    result.append(content[start:].strip())
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives",type=Path)
    parser.add_argument("work",type=Path)
    parser.add_argument("--download",action="store_true")
    opt=parser.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    mp.mp.dps=65
    crossed=source(opt.archives,"hep-ph/0507061v3",opt.download)
    text=gzip.decompress(crossed.read_bytes()).decode()
    if r"\frac{27}{\e}\zeta_3" not in text or r"(k-l-p_2)^2 (l-p_1)^2" not in text:
        raise ValueError("unexpected A6 source conventions")
    points=json.loads((HERE.parent/"two_loop/amplitude_points.json").read_text())["points"]
    svalues={p:Fraction(row["native_chart"][0]) for p,row in points.items() if p.startswith("chen")}
    with (HERE/"boosted_points.csv").open() as f:
        for row in csv.DictReader(f):
            svalues[row["point"]]=(Fraction(row["sqrt_s12"])*1000/173)**2
    with (opt.work/"crossed_vertex_A6.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["point","s12_over_mt2","epsilon_power","raw_re","raw_im"])
        for label,s in svalues.items():
            for power,value in crossed_coefficients(s).items():
                w.writerow([label,str(s),power,mp.nstr(value.real,39),mp.nstr(value.imag,39)])
    # A finite-regulator check uses all four independent hypergeometric terms.
    # The first omitted term from our Taylor series in ε^4*s²*A6 is of order ε^7.
    checks=[]
    with mp.workdps(36):
        for e in map(mp.mpf,("-0.01","-0.005","-0.0025")):
            s=mp.mpf(7)
            raw=-exact_crossed(e)*mp.exp(-2*e*(mp.log(s)-mp.j*mp.pi))/(s**2*mp.gamma(1-e)**2)
            approx=sum(z*e**p for p,z in crossed_coefficients(s).items())
            delta=abs(e**4*s**2*(raw-approx))
            checks.append(dict(epsilon=str(e),scaled_difference=float(delta)))
    ratios=[checks[i]["scaled_difference"]/checks[i+1]["scaled_difference"] for i in range(2)]
    if min(ratios)<100 or max(ratios)>160:
        raise ValueError(f"unexpected order of the analytic hypergeometric check {ratios}")
    path=source(opt.archives,"2107.14180v1",opt.download)
    hashes={}
    basis={}
    regions={}
    rows=[]
    with tarfile.open(path) as t:
        def read(member):
            data=t.extractfile(member).read()
            hashes[member]=sha256(data).hexdigest()
            return clean(data.decode())
        for family in ("mzz","zmz","zzz"):
            # The first three representatives are the 8-line top sector in the published order.
            pure=read(f"anc/{family}/{family}_pure_basis.m")
            first=items(pure)[0]
            if not re.search(r"Topology\[\{1,\s*1,\s*1,\s*1,\s*1,\s*1,\s*1,\s*1,\s*0,\s*0,\s*0\}\]",first):
                raise ValueError("unexpected crossed hexa-box top sector order")
            read(f"anc/{family}/{family}_input.m")
            read(f"anc/{family}/{family}_connection.m")
            for i,event in enumerate(items(read(f"anc/{family}/{family}_numerics.m")),1):
                label=f"ph-{i}" if i<=6 else "eu-"+family
                point,data=items(event)
                chart={k:v for k,v in re.findall(r"(\w+)\s*->\s*([-\d/]+)",point)}
                if len(chart)!=6 or (label in regions and regions[label]!=chart):
                    raise ValueError("inconsistent one-mass region")
                regions[label]=chart
                orders=items(data)
                if len(orders)!=5:
                    raise ValueError("wrong hexa-box weight range")
                for weight,values in enumerate(orders):
                    array=items(values)
                    if family in basis and basis[family]!=len(array):
                        raise ValueError("inconsistent canonical family ranks")
                    basis[family]=len(array)
                    for j in range(3):
                        z=expression(array[j])
                        rows.append([family,label,j+1,weight,mp.nstr(z.real,39),mp.nstr(z.imag,39)])
    with (opt.work/"one_mass_hexabox_samples.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["family","region","one_based_master","epsilon_power","canonical_re","canonical_im"])
        w.writerows(rows)
    report=dict(sources_sha256=SOURCES,hexa_box_basis_ranks=basis,hexa_box_points=regions,
                hexa_box_members_sha256=hashes,hexa_box_sample_entries=len(rows),
                A6_measure="raw d^Dk/(i*pi^(D/2)) per loop; six massless denominators with +i0; unit top mass",
                A6_hypergeometric_test="abs(epsilon^4*s^2*(exact_hypergeometric - Laurent_through_epsilon^2)) at timelike s=7",
                A6_hypergeometric_differences=checks,A6_halving_ratios_expected_128=ratios)
    (opt.work/"nonplanar_controls.json").write_text(json.dumps(report,indent=2)+"\n")
    print(f"Crossed vertex through ε², exact-formula residual halving factors {ratios}. {len(rows)} nonplanar one-mass weights, ranks {basis}.")


if __name__=="__main__":
    main()
