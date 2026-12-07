#!/usr/bin/env python3
"""Signed two-loop HV poles through epsilon^-2 from the Chen matrices and one-loop colour products."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction
import json
import math
from pathlib import Path

from authors_hv_single import CA, NL, TF, COLOURS, HERE, anomalous_dimensions, charts, ordered_matrix


def coordinates():
    points = {"authors":charts()["authors"]}
    chen = json.loads((HERE.parent/"two_loop/amplitude_points.json").read_text())["points"]
    for name,row in chen.items():
        if name.startswith("chen"):
            points[name] = [1, Fraction(row["higgs_mass_squared_over_mt_squared"]), *map(Fraction,row["native_chart"])]
    for row in json.loads((HERE/"boosted_born.json").read_text())["events"]:
        points[row["point"]] = [1,(125/173)**2,*row["native_chart_over_mt2"]]
    return points


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--candidate",type=Path,help="native signed fixed-helicity and sum table")
    parser.add_argument("--report",type=Path)
    opt = parser.parse_args()
    matrix = defaultdict(dict)
    with (HERE/"gg_one_loop_colour_bilinears.csv").open() as f:
        for row in csv.DictReader(f):
            labels = COLOURS.index(row["born_colour"]),COLOURS.index(row["loop_colour"])
            matrix[row["point"],row["helicity"]][labels] = row
    identity = ordered_matrix([[int(i==j) for j in range(3)] for i in range(3)])
    beta0 = (11*CA-4*TF*NL)/3
    derivative0 = -8*CA
    derivative1 = -2*CA*(CA*(268/9-4*math.pi**2/3)-80*TF*NL/9)
    charts_by_point = coordinates()
    operators = {}
    for point,chart in charts_by_point.items():
        op,_ = anomalous_dimensions(chart)
        square = [[sum(op[i][k]*op[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        operators[point] = ordered_matrix(op),ordered_matrix(square)
    results = []
    for (point,helicity),rows in matrix.items():
        if len(rows)!=6:
            raise ValueError(f"incomplete colour matrix at {point}/{helicity}")
        def project(weight, prefix):
            return sum(weight[i][j]*complex(float(r[prefix+"_re"]),float(r[prefix+"_im"]))
                       for (i,j),r in rows.items())
        born_twice = project(identity,"raw_born")
        gamma0,gamma0_squared = operators[point]
        first = project(gamma0,"raw_born")
        hard0 = project(identity,"stripped_ms_H1_0")
        born = born_twice.real/2
        one_loop_error = abs(first/2-16*math.pi**2*project(identity,"raw_m1"))/born
        if not math.isfinite(one_loop_error) or one_loop_error>5e-7:
            raise ValueError(f"one-loop single pole failed the signed colour check at {point}/{helicity}")
        fourth = derivative0**2*born_twice/32
        third = derivative0*(first-3*beta0*born_twice/2)/8
        second = (project(gamma0_squared,"raw_born")-2*beta0*first)/8
        second += derivative1*born_twice/16 + derivative0*hard0/4
        result = dict(point=point,helicity=helicity,born=born,
                      one_loop_single_signed_difference_over_born=one_loop_error)
        for label,z in zip(("m4","m3","m2"),(fourth,third,second)):
            result["re_eps_"+label] = z.real
            result["im_eps_"+label] = z.imag
        results.append(result)
    if len(results)!=17*len(charts_by_point):
        raise ValueError("missing helicity or spin sum")
    with opt.output.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=results[0],lineterminator="\n")
        w.writeheader()
        for row in results:
            w.writerow({k:format(v,".16e") if isinstance(v,float) else v for k,v in row.items()})
    print(f"{len(results)} spin records; worst one-loop signed pole reconstruction / Born "
          f"{max(r['one_loop_single_signed_difference_over_born'] for r in results):.6g}")
    if opt.candidate:
        with opt.candidate.open() as f:
            candidates={(r["point"],r["helicity"]):r for r in csv.DictReader(f)}
        if len(candidates)!=len(results):
            raise ValueError("incomplete or surplus native two-loop fixed-helicity data")
        report={}
        for label in ("m4","m3","m2"):
            cells=[]
            for row in results:
                ref=complex(row["re_eps_"+label],row["im_eps_"+label])
                r=candidates[row["point"],row["helicity"]]
                value=complex(float(r["hv_re_"+label]),float(r["hv_im_"+label]))
                error=abs(value-ref)
                scaled=error/max(abs(ref),row["born"])
                if not math.isfinite(scaled) or scaled>5e-8:
                    raise ValueError(f"signed mismatch at {row['point']}/{row['helicity']}/{label}")
                cells.append(dict(point=row["point"],helicity=row["helicity"],abs_difference=error,
                                  over_born=error/row["born"],over_max_born_or_reference=scaled))
            report[label]={"worst_over_born":max(cells,key=lambda r:r["over_born"]),
                           "worst_scaled":max(cells,key=lambda r:r["over_max_born_or_reference"])}
        summary=dict(complex_coefficients=3*len(results),physical_points=len(charts_by_point),orders=report)
        if opt.report:
            opt.report.write_text(json.dumps(summary,indent=2)+"\n")
        print("Largest relative-or-Born scaled complex discrepancy",
              max(r["worst_scaled"]["over_max_born_or_reference"] for r in report.values()))


if __name__=="__main__":
    main()
