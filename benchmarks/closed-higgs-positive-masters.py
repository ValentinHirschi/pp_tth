"""Run the native massive simplex contour and save the eight columns needed at ε¹."""
import argparse
import csv
import hashlib
import json
import subprocess
from fractions import Fraction
from pathlib import Path


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("integrator",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--results",type=Path,help="use output previously produced by this native integrator")
    ap.add_argument("--published",type=Path,help="authors' raw ordered master bank at 1 TeV")
    ap.add_argument("--chen1",action="store_true",help="evaluate the Chen Table 4 point from its exact invariants")
    args=ap.parse_args()
    base=Path(__file__).resolve().parent
    spec=json.loads((base/"closed-higgs-three-gluon-scalars.json").read_text())
    if args.chen1:
        point=json.loads((base/"oracle/two_loop/amplitude_points.json").read_text())["points"]["chen1"]
        chart=list(map(Fraction,["1",point["higgs_mass_squared_over_mt_squared"],*point["native_chart"]]))
        keys=json.loads((base/"master-bank-keys.json").read_text())["gg"]
        with (base/"oracle/two_loop_gg/ordered_scalar_pole_points.csv").open() as stream:
            finite={int(r["column"]):r for r in csv.DictReader(stream) if r["point"]=="chen1" and r["channel"]=="gg"}
        columns=[]
        for column,key in enumerate(keys):
            n=len(key["masses"])
            if n not in (3,4) or key["masses"]!=["top"]*n:
                continue
            digest=hashlib.sha256(json.dumps(key,sort_keys=True,separators=(",",":")).encode()).hexdigest()
            intervals=[float(sum(a*b for a,b in zip(row,chart))) for row in key["intervals"]]
            if finite[column]["key_sha256"]!=digest:
                raise ValueError(f"Chen1 master key mismatch at column {column}")
            z=[float(finite[column][f"raw_0_{w}"]) for w in ("re","im")]
            columns.append({"column":column,"key_sha256":digest,"lines":n,"intervals_over_mt2":intervals,"raw_finite_re_im":z})
        if len(columns)!=8:
            raise ValueError("expected the five massive triangles and three boxes")
        spec={"events":[{"point":"chen1","columns":columns}]}
    inputs=[]
    rows={}
    for event in spec["events"]:
        for c in event["columns"]:
            if c["lines"] not in (3,4):
                continue
            label=f"{event['point']}_{c['column']}"
            rows[label]=(event["point"],c)
            inputs.append(" ".join(map(str,[label,c["lines"],*c["intervals_over_mt2"],*c.get("raw_finite_re_im",[])])))
    if args.results:
        output=args.results.read_text()
    else:
        output=subprocess.run([args.integrator.resolve()],input="\n".join(inputs)+"\n",text=True,check=True,capture_output=True).stdout
    result=[]
    public=json.loads(args.published.read_text())["master_rows"] if args.published else None
    comparisons=[]
    for row in output.splitlines():
        label,nodes,zr,zi,vr,vi,err,err0,seconds=row.split()
        name,c=rows.pop(label)
        value=complex(float(vr),float(vi))
        finite=complex(float(zr),float(zi))
        if "raw_finite_re_im" in c:
            measured=abs(finite-complex(*c["raw_finite_re_im"]))
            if abs(measured-float(err0))>1e-5*max(measured,1e-28):
                raise ValueError(f"finite comparison mismatch for {label}")
        else:
            err0=""
        if public and name=="authors":
            item=next(x for x in public[c["column"]]["coefficients"] if x["power"]==1)
            difference=abs(value-complex(float(item["re"]),float(item["im"])))
            if difference>float(err)+float(item["absolute_error"]):
                raise ValueError(f"published +ε control failed for {label}")
            comparisons.append(difference)
        result.append([name,"gg",c["column"],c["lines"],c["key_sha256"],vr,vi,err,zr,zi,err0,nodes])
    if rows or not result:
        raise ValueError("incomplete native scalar output")
    with args.output.open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("point,channel,column,lines,key_sha256,raw_p1_re,raw_p1_im,err_p1,raw_0_re,raw_0_im,finite_reference_difference,nodes".split(","))
        w.writerows(result)
    print(json.dumps({"raw_complex_integrals":len(result),"published_epsilon_one_controls":len(comparisons),"largest_published_epsilon_one_difference":max(comparisons,default=None),
        "largest_finite_difference":max((float(row[-2]) for row in result if row[-2]),default=None)},indent=2))


if __name__=="__main__":
    main()
