#!/usr/bin/env python3
"""Extract massless gg→bbH bare partial amplitudes from Badger et al.'s numerical release."""
import argparse
import ast
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import tarfile
from urllib.request import urlopen

URL = "https://zenodo.org/api/records/14328503/files/anc_math.tar.gz/content"
DIGEST = "b67131a38b42158835c09a910b303d3ace6625994b0b9c8ce2da8c00d7def7f1"
DRIVER = "anc_math/Evaluate_BareAmplitudes_2g2bH.wl"
NUMERICS = "anc_math/reference_values_BareAmplitudes_2g2bH.m"


def polynomial(node):
    """Read Mathematica's printed Laurent polynomials using a restricted arithmetic grammar."""
    if isinstance(node,ast.Constant) and isinstance(node.value,(float,int)):
        return {0:complex(node.value)}
    if isinstance(node,ast.Name) and node.id in {"I","eps"}:
        return {0:1j} if node.id=="I" else {1:1}
    if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
        return {n:-v for n,v in polynomial(node.operand).items()}
    if not isinstance(node,ast.BinOp):
        raise ValueError("unexpected numeric expression")
    lhs,rhs = polynomial(node.left),polynomial(node.right)
    if isinstance(node.op,(ast.Add,ast.Sub)):
        sign = -1 if isinstance(node.op,ast.Sub) else 1
        return {n:lhs.get(n,0)+sign*rhs.get(n,0) for n in lhs.keys() | rhs.keys()}
    if isinstance(node.op,ast.Mult):
        out = {}
        for n,x in lhs.items():
            for m,y in rhs.items():
                out[n+m] = out.get(n+m,0)+x*y
        return out
    if isinstance(node.op,ast.Div) and len(rhs)==1:
        (m,y), = rhs.items()
        return {n-m:x/y for n,x in lhs.items()}
    if isinstance(node.op,ast.Pow) and len(lhs)==1 and set(rhs)=={0}:
        (n,x), = lhs.items()
        power = int(rhs[0].real)
        if rhs[0] == power:
            return {n*power:x**power}
    raise ValueError("unexpected Laurent operation")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--download",action="store_true")
    opt = p.parse_args()
    if opt.download and not opt.archive.is_file():
        opt.archive.parent.mkdir(parents=True,exist_ok=True)
        with urlopen(URL,timeout=90) as r, opt.archive.open("wb") as f:
            while block:=r.read(1<<20):
                f.write(block)
    digest = sha256()
    with opt.archive.open("rb") as f:
        while block:=f.read(1<<20):
            digest.update(block)
    if digest.hexdigest()!=DIGEST:
        raise ValueError("unexpected CC-BY-4.0 archive checksum")
    with tarfile.open(opt.archive) as t:
        numerics = t.extractfile(NUMERICS).read()
        driver = t.extractfile(DRIVER).read()
    source = driver.decode()
    colours = re.findall(r'\{"([^"]+)","([^"]+)"',source.split("ampFLlist2L34 = {")[1].split("};")[0])
    helicities = re.findall(r'"([+-]+)"',source.split("indephels = {")[1].split("};")[0])
    groups = re.split(r"\},\s*\{",numerics.decode().strip().removeprefix("{{").removesuffix("}}"))
    amplitudes = groups[2].split(",")
    if len(colours)!=10 or len(helicities)!=3 or len(amplitudes)!=30:
        raise ValueError("unexpected two-loop partial-amplitude layout")
    opt.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for i,entry in enumerate(amplitudes):
        stripped = re.sub(r"\x60[\d.]*","",entry).strip().replace("*^","e").replace("^","**")
        series = polynomial(ast.parse(stripped,mode="eval").body)
        if not set(series)<=set(range(-4,1)):
            raise ValueError("unexpected Laurent order in the authors' two-loop archive")
        colour,multiplier = colours[i//len(helicities)]
        for n in range(-4,1):
            value = series.get(n,0j)
            rows.append((colour,multiplier,helicities[i%len(helicities)],n,
                         format(value.real,".16e"),format(value.imag,".16e")))
    with (opt.output/"massless_bbh_bare.csv").open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(("colour","colour_flavour_multiplier","helicity_bbar_b_g_g","epsilon_power","re","im"))
        w.writerows(rows)
    lines = source.split("pmomin0 = {")[1].split("};")[0]
    momenta = [list(map(float,re.findall(r"[-+]?\d+\.\d+",r))) for r in lines.splitlines() if "{" in r]
    result = dict(source="https://zenodo.org/records/14328503",licence="CC-BY-4.0",archive_sha256=DIGEST,
                  numerics_member_sha256=sha256(numerics).hexdigest(),driver_member_sha256=sha256(driver).hexdigest(),
                  setting="zero bottom mass, HV helicities, five-flavour treatment, nonzero Yukawa",
                  type="bare two-loop partial amplitudes; no Born interference or loop square",
                  normalization={"34":"divide by corresponding colour-ordered tree amplitude",
                                 "dd":"divide by the independent spinor helicity phase in the authors' script"},
                  scale="authors' unaltered bare evaluation script; the hard-function table uses mu=173.2 GeV",
                  external_particles=["g_in","g_in","b_out","bbar_out","H_out"],momenta_E_px_py_pz_GeV=momenta,
                  amplitude_helicity_order=["bbar","b","g","g"],complex_coefficients=len(rows))
    (opt.output/"massless_bbh.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
