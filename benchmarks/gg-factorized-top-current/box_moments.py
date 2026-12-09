"""Validate the complete twenty-moment Q^-2 box control at the archived event, independently of amplitude totals."""
import argparse
import hashlib
import itertools
import json
import math
import sys
from copy import deepcopy
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from inventory import BENCH, FIXTURES, by_id, read, require, select, write
from kernel_replay import check_physical_family, complex_rows

FIXTURE = FIXTURES / "box-moments.json.gz"
MONOMIALS = [list(a) for a in itertools.product(range(4), repeat=4) if sum(a) == 3]


def canonical_box(edges, momenta, mass):
    axis, = {i for edge in edges if abs(edge["pdg"]) == 6 for i, c in enumerate(edge["coeff"][:2]) if c}
    top = [edge for edge in edges if edge["coeff"][axis]]
    if sorted(abs(e["pdg"]) for e in top) != [6, 6, 21, 21]:
        return None
    shifts, masses = [], []
    for edge in top:
        coeff = edge["coeff"]
        require(abs(coeff[axis]) == 1 and coeff[1-axis] == 0, "Expected a single routed massive loop")
        shifts.append([coeff[axis]*sum(a*p[i] for a,p in zip(coeff[2:], momenta[:4])) for i in range(4)])
        masses.append(mass**2 if abs(edge["pdg"]) == 6 else 0.)
    def square(a,b):
        return (a[0]-b[0])**2 - sum((x-y)**2 for x,y in zip(a[1:],b[1:]))
    inv = [[square(a,b) for b in shifts] for a in shifts]
    scale = max(1., *masses, *(abs(x) for row in inv for x in row))
    def signature(perm):
        return ([round(masses[i]/scale,6) for i in perm], [round(inv[i][j]/scale,6) for i in perm for j in perm])
    perm = min(itertools.permutations(range(4)), key=signature)
    name = json.dumps([[x or 0. for x in row] for row in signature(perm)], separators=(",",":"))
    return name, [[(masses[i]+masses[j]-inv[i][j])/2 for j in perm] for i in perm]


def routed_box():
    point = next(p for p in read(BENCH/"two-loop-complete-mixed-gg.json")["points"] if p["point"] == "archived")
    native = by_id(read(FIXTURES/"native-one.json.gz")["routes"])
    matches = {}
    for graph in select():
        if graph["top_lines"] == 4:
            family = canonical_box(native[graph["id"]]["edges"], point["momenta_GeV"], point["mt_GeV"])
            if family is not None:
                matches[graph["id"]] = family
    require(len(matches) == 3 and len({v[0] for v in matches.values()}) == 1, "Expected three light structures sharing this box")
    name, matrix = next(iter(matches.values()))
    require(all(max(abs(x-y) for a,b in zip(matrix, other) for x,y in zip(a,b)) < 1e-7 for _,other in matches.values()),
            "Three native routings differ in their physical masses or invariants")
    return {"point":"archived", "mt_GeV":point["mt_GeV"], "family":name, "A_GeV2":matrix, "native_ids":sorted(matches)}


def measure(direct, reduced):
    require(set(direct) == set(reduced) == set(map(str, range(5))), "Wrong box Taylor orders")
    maxima = {}
    for k in range(5):
        xs, ys = complex_rows(direct[str(k)]), complex_rows(reduced[str(k)])
        require(len(xs) == len(ys) == 20 and all(abs(z) > 0 and math.isfinite(abs(z)) for z in xs+ys),
                "Missing or nonfinite complex box moment")
        maxima[str(k)] = max(abs(x-y)/abs(y) for x,y in zip(xs,ys))
    return maxima


def verify(record):
    require(record["schema"] == "gg-top-current-finite-box-moments-v1" and record["monomials"] == MONOMIALS and
            record["N_box"] == 44 and record["N_face"] == 64 and record["lambda"] == 8, "Wrong box control convention")
    routed = routed_box()
    require(all(record[key] == routed[key] for key in ("point","mt_GeV","family","native_ids")), "Wrong native box or event")
    check_physical_family(record["family"],record,record["mt_GeV"])
    require(max(abs(x-y) for a,b in zip(record["A_GeV2"],routed["A_GeV2"]) for x,y in zip(a,b)) < 1e-7,
            "Physical quadratic differs from the native propagators")
    maxima = measure(record["direct"],record["ibp"])
    require(max(maxima.values()) < 1e-9, "Direct and IBP-reduced Q^-2 moments disagree")
    return maxima


def integrate():
    from generate import encode_series
    from sectors import FamilyKernels
    data = {**routed_box(), "schema":"gg-top-current-finite-box-moments-v1", "monomials":MONOMIALS,
            "N_box":44, "N_face":64, "lambda":8}
    family = FamilyKernels(data["A_GeV2"],3,4,N=44,lam=8,Nface=64)
    data["direct"] = encode_series(family.direct(-2))
    data["ibp"] = encode_series(family.get(-2))
    require(family.meta["faces"] == ["numeric"]*4, "The independently selected box has a soft face")
    return data


def corruptions(record):
    changes = []
    wrong = deepcopy(record)
    wrong["A_GeV2"][1][0] += 1.
    wrong["A_GeV2"][0][1] += 1.
    changes.append(("wrong physical threshold",wrong))
    wrong = deepcopy(record)
    del wrong["direct"]["0"][-1]
    changes.append(("missing simplex moment",wrong))
    wrong = deepcopy(record)
    terms = wrong["ibp"]["0"]
    terms[0],terms[-1] = terms[-1],terms[0]
    changes.append(("exchanged moments preserving their sum",wrong))
    wrong = deepcopy(record)
    for terms in wrong["direct"].values():
        for z in terms:
            z[1] = -z[1]
    changes.append(("conjugated Feynman boundary",wrong))
    for description, changed in changes:
        try:
            verify(changed)
        except ValueError:
            continue
        raise ValueError("Accepted corruption: "+description)
    return [description for description,_ in changes]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate",type=Path,help="Reintegrate both routes from the native propagators into a fresh output file")
    parser.add_argument("--controls",action="store_true",help="Reject four independent physical corruptions")
    args = parser.parse_args()
    require(hashlib.sha256(FIXTURE.read_bytes()).hexdigest() == "fec8ae107a2927aaff9a28bb0eabc185b75ebe1fbb29b8de06245c814bafb9b5",
            "The committed complex-moment fixture has changed")
    if args.regenerate:
        require(not args.regenerate.exists(), "Use a fresh integration output path")
        recomputed = integrate()
        verify(recomputed)
        saved = read(FIXTURE)
        for route in ("direct","ibp"):
            require(max(measure(recomputed[route],saved[route]).values()) < 2e-10, "Fresh integrals differ from the control fixture")
        write(args.regenerate,recomputed)
        record = recomputed
    else:
        record = read(FIXTURE)
    report = {"native_ids":record["native_ids"],"maximum_relative_per_order":verify(record)}
    if args.controls:
        report["rejected_corruptions"] = corruptions(record)
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
