#!/usr/bin/env python3
"""Extract full gg two-loop Born interferences and colour/flavour projections from primary TeX."""
import argparse
import csv
from decimal import Decimal as D
from fractions import Fraction as Q
from hashlib import sha256
import math
from pathlib import Path
import re
import sys
import tarfile
from urllib.request import urlopen

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "two_loop"))
from extract_references import archive, as_dec, chen, number, table

BOOSTED_VERSION = "2402.00431v1"
BOOSTED_SHA = "40724ec3329007dc54689117811f1f1d169f047388f47a3073b78c51b5ddaaac"

# Chen's numerical-results colour decomposition, with the common (N²−1)=8.
GROUPS = {
    "nf0": {"A": Q(27), "B": Q(3), "C": Q(1,3), "D": Q(1,27)},
    "nl": {"E_l": Q(9), "F_l": Q(1), "G_l": Q(1,9)},
    "nh": {"E_h": Q(9), "F_h": Q(1), "G_h": Q(1,9)},
    "nl2": {"H_l": Q(3), "I_l": Q(1,3)},
    "nl_nh": {"H_lh": Q(3), "I_lh": Q(1,3)},
    "nh2": {"H_h": Q(3), "I_h": Q(1,3)},
}
MULTIPLICITY = dict(nf0=1, nl=5, nh=1, nl2=25, nl_nh=5, nh2=1)


def projection(data, weights):
    return tuple(sum(8 * as_dec(m) * data[key][j] for key,m in weights.items()) for j in (0,1))


def summarize(point, power, data, kind):
    if set(data) != set().union(*GROUPS.values()):
        raise ValueError(f"missing colour structures at {point}/{power}")
    grouped = {key: projection(data, w) for key, w in GROUPS.items()}
    all_value, all_error = (sum(MULTIPLICITY[k]*v[i] for k,v in grouped.items()) for i in (0,1))
    leading = {"A": Q(27)}
    light_leading = dict(leading, E_l=Q(45), H_l=Q(75))
    fermion_leading = dict(light_leading, E_h=Q(9), H_lh=Q(15), H_h=Q(3))
    row = dict(point=point, epsilon_power=power, scheme="six_flavour_uv_ren", evaluation=kind)
    for key,(value,error) in grouped.items():
        row[key] = value
        row["rounding_"+key] = error
    for key,w in (("strict_leading_N3", leading), ("leading_counting_nl_like_N", light_leading),
                  ("leading_counting_nl_nh_like_N", fermion_leading)):
        row[key],row["rounding_"+key] = projection(data,w)
    row["sum_5l_1h"] = all_value
    row["rounding_sum_5l_1h"] = all_error
    return row


def boost_source(directory, download):
    cache = directory / (BOOSTED_VERSION + ".src")
    if download and not cache.is_file():
        directory.mkdir(parents=True,exist_ok=True)
        with urlopen("https://arxiv.org/src/"+BOOSTED_VERSION, timeout=60) as r:
            data=r.read()
        if sha256(data).hexdigest() != BOOSTED_SHA:
            raise ValueError("unexpected boosted archive checksum")
        cache.write_bytes(data)
    if sha256(cache.read_bytes()).hexdigest() != BOOSTED_SHA:
        raise ValueError("unexpected boosted archive checksum")
    with tarfile.open(cache) as t:
        return t.extractfile("paper.tex").read().decode()


def boosted(text):
    rows, totals, points = {}, {}, []
    for block in text.split(r"\begin{table}")[1:]:
        block = block.split(r"\end{table}")[0]
        tag = re.search(r"\\label\{tab:ggnum(\d)\}",block)
        if not tag:
            continue
        point="boost"+tag[1]
        caption = re.search(r"= \(([\d., ]+)\)\$~TeV",block)[1]
        sigmas = [p.strip() for p in caption.split(",")]
        points.append(dict(point=point, **dict(zip(("sqrt_s12","sqrt_abs_t13","sqrt_abs_t14","sqrt_abs_t23","sqrt_abs_t24"), sigmas))))
        for line in block.splitlines():
            if not line.startswith(r"\multirow{2}*{"):
                continue
            label,left_right = line.split("}  &",1)
            if "Total" in label:
                name="Total"
            else:
                tag=re.search(r"\$([A-I])\^g(?:_(?:\{(lh)\}|([lh])))?\$",label)
                if not tag:
                    raise ValueError(label)
                name=tag[1] + ("_"+(tag[2] or tag[3]) if tag[2] or tag[3] else "")
            for source,segment in zip(("exact","semi_massive"),left_right.split(r"\\ \cline{2-6}  &",1)):
                cells=segment.split(r"\\")[0].split("&")
                if len(cells)!=5:
                    raise ValueError(line)
                for power,field in zip(range(-4,1),cells):
                    if source=="exact" and power==0:
                        if field.strip():
                            raise ValueError("unexpected exact finite amplitude in boosted source")
                        continue
                    key=point,source,power
                    result=number(field.strip().strip("$"))
                    if name=="Total":
                        totals[key]=result
                    else:
                        rows.setdefault(key,{})[name]=result
    if len(rows)!=27 or len(totals)!=27:
        raise ValueError("expected three complete exact and semi-massive gg reference tables")
    return rows,totals,points


def formatted(rows):
    return [{k:(format(v,".17g") if v else "0") if isinstance(v,D) else v for k,v in r.items()} for r in rows]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--download",action="store_true")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    with archive(args.archives,"2202.02913v2",args.download) as t:
        prim,_=chen(t.extractfile("paper.tex").read().decode())
    sets={}
    for row in prim:
        if row["channel"]=="gg":
            sets.setdefault((row["point"],row["epsilon_power"]),{})[row["structure"]]=(D(row["value"]),D(row["absolute_error"]))
    with (HERE.parent/"two_loop/chen_gg_one_loop.csv").open() as f:
        born={r["point"]:r for r in csv.DictReader(f) if r["helicity"]=="sum"}
    results=[]
    for (point,power),data in sorted(sets.items()):
        row=summarize(point,power,data,"exact")
        # d1 starts at ε in the d-dimensional top decoupling at μ=mt.
        tree=float(born[point]["born"])
        double=16*math.pi**2*float(born[point]["five_light_one_top_re_m2"])
        if not math.isclose(double,-12*tree,rel_tol=3e-11):
            raise ValueError(f"Born/double normalization disagreement at {point}")
        shift=-4*math.pi**2*tree/3 if power==-1 else 0.
        row["born"]=tree
        row["five_flavour_minus_six_flavour_nh"]=shift
        row["five_flavour_nh"]=float(row["nh"])+shift
        row["five_flavour_sum_5l_1h"]=float(row["sum_5l_1h"])+shift
        results.append(row)
    table(args.output/"chen_poles.csv",results[0].keys(),formatted(results))
    extracted,totals,points=boosted(boost_source(args.archives,args.download))
    rows=[]
    components=[]
    for (point,source,power),data in sorted(extracted.items()):
        row=summarize(point,power,data,source)
        total,err=totals[point,source,power]
        if abs(row["sum_5l_1h"]/256-total)>err+row["rounding_sum_5l_1h"]/256:
            raise ValueError(f"colour reconstruction disagrees with printed total at {point}/{source}/{power}")
        row["printed_spin_colour_averaged"]=total
        row["rounding_printed_average"]=err
        rows.append(row)
        for key,(v,e) in data.items():
            components.append(dict(point=point,evaluation=source,epsilon_power=power,structure=key,value=v,rounding=e))
    table(args.output/"boosted_points.csv",points[0].keys(),points)
    table(args.output/"boosted_interferences.csv",rows[0].keys(),formatted(rows))
    table(args.output/"boosted_components.csv",components[0].keys(),formatted(components))
    print(f"{len(results)} full Chen poles, {len(rows)} independently colour-reconstructed boosted exact/approximate sums, {len(components)} boosted colour entries.")


if __name__=="__main__":
    main()
