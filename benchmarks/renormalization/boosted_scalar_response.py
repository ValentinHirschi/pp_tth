"""Propagate independent positive scalar integrations to the native complex hard.

The complex response is the change under unit perturbation of a raw scalar
coefficient. The shift combines equal box columns across pentagon pinches
before calculating any absolute spreads. An integration-refinement spread
measures convergence and is not a rigorous bound on the quadrature.
"""
import argparse
import csv
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np

from boosted_scalar_quadrature import canonical, cayley, distance_matrix, geometries


def z(value):
    if isinstance(value, dict):
        return complex(value["re"], value["im"])
    return complex(*map(float, value[:2]))


def pair(value):
    return {"re": float(value.real), "im": float(value.imag)}


def crossed_box_aliases(point, index):
    # Buccioni (5.4), the equal B-family boxes and their top exchange.
    h = Fraction(point["h"])
    chart = list(map(Fraction, point["coordinates"]))
    m = [0, 0, 1, 1]
    pair_s = dict(zip(combinations(range(4), 2), chart+[4+h-sum(chart)]))
    gram = {(i,j): (s-m[i]-m[j])/2 for (i,j),s in pair_s.items()}
    gram.update({(j,i): v for (i,j),v in gram.copy().items()})
    gram.update({(i,i): mass for i,mass in enumerate(m)})
    for top in [2, 3]:
        two = []
        for beam in [0, 1]:
            qs = [[], [beam], [beam,top], [0,1,top]]
            intervals = []
            for i,j in combinations(range(4), 2):
                v = [qs[i].count(k)-qs[j].count(k) for k in range(4)]
                intervals.append(sum(v[k]*v[l]*g for (k,l),g in gram.items()))
            masses = (1,1,0,0)
            two.append(canonical(masses, distance_matrix(masses, intervals), range(4)))
        representatives = {index[k] for k in two if k in index}
        if len(representatives) != 1:
            raise ValueError("ambiguous representative of the two crossed boxes")
        for k in two:
            index[k] = next(iter(representatives))


def box_reduction(bank):
    geo = geometries(bank)
    index = {canonical(m, distance_matrix(m, p), range(len(m))): i
             for i, (m,p) in enumerate(geo)}
    crossed_box_aliases(bank["point"], index)
    result = {}
    for j, (masses, intervals) in enumerate(geo):
        if len(masses) != 5:
            continue
        b = np.linalg.solve(-cayley(masses, intervals), np.ones(5))
        dist = distance_matrix(masses, intervals)
        boxes = [index[canonical(masses, dist, [j for j in range(5) if j!=i])] for i in range(5)]
        result[j] = (boxes, b)
    return result


def column_values(rows):
    return {r["column"]:z(r["raw"][3]) for r in rows}


def shifted_values(data):
    return {r["column"]:z(r) for r in data["values"]}


def check_coverage(bank, weights, grids):
    ranks = [len(key["masses"]) for key in bank["masters"]]
    labels = [(w["master"], w["positive_scalar_power"]) for w in weights]
    first_orders = sorted(j for j, power in labels if power == 1)
    if len(set(labels)) != len(labels) or first_orders != list(range(len(ranks))):
        raise ValueError("each scalar needs one first-order response and unique higher-order responses")
    if bank["event"] == "boost1" and (len(ranks), len(weights)) != (82, 91):
        raise ValueError("the Wang 2 TeV projections require 91 positive coefficients in 82 sectors")
    for w in weights:
        j = w["master"]
        if (not 0 <= j < len(ranks) or w["propagators"] != ranks[j]
                or w["positive_scalar_power"] not in (1, 2)):
            raise ValueError("a scalar response has an invalid master, rank or Laurent order")
    for precision in ("coarse", "fine"):
        ordinary = grids["ordinary_" + precision]
        shifted = grids["shifted_" + precision]
        if (shifted["event"] != bank["event"] or shifted["dimension"] != 6
                or shifted.get("epsilon_power", 0) != 0):
            raise ValueError("the pentagon grid must contain six-dimensional finite parts at this event")
        for rows, orders in ((ordinary, (3, 4)), (shifted["values"], (5,))):
            expected = [j for j, rank in enumerate(ranks) if rank in orders]
            if sorted(row["column"] for row in rows) != expected:
                raise ValueError("the quadrature grid has missing, duplicate or unexpected scalar columns")


def projection(weight_rows, ordinary, coarse, shifted, lower_shifted, elementary, bank):
    bank_value = lambda j,p: z(bank["values"][p-bank["first_power"]][j])
    by_rank = {}
    source = {}
    alt = {}
    norms = {}
    for (j,p), (value,err) in elementary.items():
        key = ("A0/B0",j,p)
        source[key] = bank_value(j,p)
        alt[key] = value
        norms[key] = err
    for j in ordinary:
        n = len(bank["masters"][j]["masses"])
        key = ("triangle" if n==3 else "box",j,1)
        source[key] = bank_value(j,1)
        alt[key] = ordinary[j]
        norms[key] = abs(ordinary[j]-coarse[j])
    reductions = box_reduction(bank)
    for j,(boxes,b) in reductions.items():
        key = ("6D pentagon",j,0)
        source[key] = (sum(c*bank_value(i,1) for c,i in zip(b,boxes))-bank_value(j,1))/(2*sum(b))
        alt[key] = shifted[j]
        norms[key] = abs(shifted[j]-lower_shifted[j])
    for convention in ("HV","CDR","extra_spin"):
        coefficients = dict.fromkeys(source,0j)
        for row in weight_rows:
            j,p = row["master"], row["positive_scalar_power"]
            weight = z(row[convention])
            rank = row["propagators"]
            if rank < 3:
                coefficients["A0/B0",j,p] += weight
            elif rank == 3:
                coefficients["triangle",j,p] += weight
            elif rank == 4:
                coefficients["box",j,p] += weight
            elif rank == 5 and p==1:
                boxes,b = reductions[j]
                for i,c in zip(boxes,b):
                    coefficients["box",i,1] += c*weight
                coefficients["6D pentagon",j,0] -= 2*sum(b)*weight
            else:
                raise ValueError(f"unsupported positive-order scalar {j} at {p}")
        entries = []
        for family in ["A0/B0","triangle","box","6D pentagon"]:
            keys=[key for key in coefficients if key[0]==family]
            change=sum(coefficients[k]*(alt[k]-source[k]) for k in keys)
            spread=sum(abs(coefficients[k])*norms[k] for k in keys)
            entries.append({"family":family,"signed_change":pair(change),"grid_spread":spread,
                            "largest_individual_response":max(abs(coefficients[k]) for k in keys)})
        total = sum(z(r["signed_change"]) for r in entries)
        by_rank[convention] = {"signed_change":pair(total),"grid_spread":sum(r["grid_spread"] for r in entries),
                               "by_integral_family":entries}
    return by_rank


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("response",type=Path)
    p.add_argument("ordered_bank",type=Path)
    p.add_argument("elementary_csv",type=Path)
    inputs=p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--bundle",type=Path,help="frozen independent quadrature inputs")
    inputs.add_argument("--grids",nargs=4,type=Path,
                        metavar=("ORDINARY_FINE","ORDINARY_COARSE","SHIFTED_FINE","SHIFTED_COARSE"))
    args = p.parse_args()
    bank = json.loads(args.ordered_bank.read_text())
    response = json.loads(args.response.read_text())
    if bank["event"] != response["event"]:
        raise ValueError("the scalar bank and numerator weights refer to different events")
    elementary = {}
    with args.elementary_csv.open() as f:
        for row in csv.DictReader(f):
            if row["point"] == bank["event"] and row["channel"] == "gg":
                for power in (1,2):
                    a = f"raw_p{power}_"
                    elementary[int(row["column"]),power] = (complex(float(row[a+"re"]),float(row[a+"im"])),
                        float(row[f"err_p{power}"]))
    if args.bundle:
        data=json.loads(args.bundle.read_text())
        if data["event"]!=bank["event"]:
            raise ValueError("the independent scalar bundle refers to a different event")
    else:
        a,b,c,d=args.grids
        data={"ordinary_fine":[json.loads(v) for v in a.read_text().splitlines()],
              "ordinary_coarse":[json.loads(v) for v in b.read_text().splitlines()],
              "shifted_fine":json.loads(c.read_text()),"shifted_coarse":json.loads(d.read_text())}
    check_coverage(bank, response["responses"], data)
    full = projection(response["responses"],column_values(data["ordinary_fine"]),column_values(data["ordinary_coarse"]),
                      shifted_values(data["shifted_fine"]),shifted_values(data["shifted_coarse"]),elementary,bank)
    for scheme in ("HV","CDR"):
        native = z(response["physical"][scheme])
        full[scheme]["transported_hard"] = pair(native)
        full[scheme]["independent_positive_scalar_hard"] = pair(native+z(full[scheme]["signed_change"]))
    print(json.dumps({"point":bank["event"],"response_count":len(response["responses"]),
        "observable":"2<B|H1>[epsilon], m_t=mu=1, a stripped, five light flavours and one top",
        "input_scope":"Only positive coefficients of the 82 scalar sectors are replaced. The numerator, lower-order scalar integrals and counterterms are shared. The spread is the sum of absolute responses to independent integration refinements after combining repeated scalar weights.",
        "light_flavour_scope":"Inclusive n_l^0 + 5 n_l^1 at one loop. n_l^2 vanishes at one loop.",
        "complex_linearity_test":response["complex_linearity_maximum_relative_error"],"projection":full},indent=2))


if __name__ == "__main__":
    main()
