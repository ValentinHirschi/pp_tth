"""Replay the independent review's rational traces, 80-digit Cartesian projections and two held-out native probes."""
import argparse
import itertools
import json
import os
import subprocess
import sys
import tarfile
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from boundary import BENCH, FIX, HERE, ROOT, read
from sources import ARCHIVE, read_archive, require


def trace(vectors):
    """Normalized even Dirac trace for integer vectors in the mostly-minus metric."""
    if not vectors:
        return 1
    head, *others = vectors
    result = 0
    for i, vector in enumerate(others):
        dot = head[0] * vector[0] - sum(a * b for a, b in zip(head[1:], vector[1:], strict=True))
        if dot:
            result += (-1)**i * dot * trace(others[:i] + others[i+1:])
    return result


def closed_box_example():
    physical = ((3,1,-2,1,2,0), (2,-1,1,2,-1,1), (1,2,1,-1,0,2), (4,0,-1,1,1,-1),
                (0,1,2,-1,0,0), (0,-2,1,1,0,0), (2,1,0,-2,1,0), (3,-1,1,0,1,0), (5,2,-1,1,0,0))
    mass = Fraction(7, 3)
    result = {}
    for dimension in range(6, 11):
        q9, q10, q11, q12, e1, e2, q6, q5, external = (v + (0,)*(dimension-6) for v in physical)
        basis = [tuple(int(i == j) for j in range(dimension)) for i in range(dimension)]
        total = Fraction(0)
        for rho, r in enumerate(basis):
            for sigma, s in enumerate(basis):
                closed = trace([r, q9, e1, q10, s, q11, e2, q12])
                if closed:
                    opened = mass**3 * trace([r,s]) + mass * (trace([r,q6,q5,s]) +
                             trace([r,q6,s,external]) + trace([r,q5,s,external]))
                    total += (1 if (rho == 0) == (sigma == 0) else -1) * closed * opened
        result[str(dimension)] = str(total)
    return result


def cubic_routes(graph):
    vertices = {}
    for edge in graph["edges"]:
        for end in (edge["source"], edge["target"]):
            if end is not None:
                vertices.setdefault(end, []).append(edge)
    choices, ports = [], []
    for incident in vertices.values():
        types = sorted(abs(e["pdg"]) for e in incident)
        if types == [21, 21, 21]:
            choices.append(tuple(itertools.combinations(sorted(e["edge"] for e in incident), 2)))
        elif types == [6, 6, 21]:
            ports.append(next(e["edge"] for e in incident if e["pdg"] == 21))
        else:
            require(types == [6, 6, 25], "Unexpected non-scalar vertex on the open top line")
    require(len(choices) == 4 and sorted(ports) == [7,8], "Unexpected D0496 cubic topology")
    histogram = Counter()
    for links in itertools.product(*choices):
        parent = {}
        def connected_group(edge):
            while edge in parent:
                edge = parent[edge]
            return edge
        loops = 0
        for a,b in links:
            i, j = connected_group(a), connected_group(b)
            if i == j:
                loops += 1
            else:
                parent[i] = j
        gamma = int(connected_group(ports[0]) == connected_group(ports[1]))
        histogram[f"loops={loops},gamma={gamma}"] += 1
    return dict(histogram)


def raw_rows(member):
    with tarfile.open(ARCHIVE, "r|xz") as archive:
        for item in archive:
            if item.name == member:
                for line in archive.extractfile(item):
                    yield json.loads(line)
                return
    raise ValueError("Missing Cartesian file " + member)


def decimal_projections(witnesses):
    with localcontext() as ctx:
        ctx.prec = 80
        def dec(value):
            q = Fraction(value)
            return Decimal(q.numerator) / Decimal(q.denominator)
        born = read(FIX / "two-loop-gg-light-box-born.json")["helicities"][11]["ordered"]
        pre = dec(-24 * sum(Fraction(z["re"]) for z in born))
        pim = dec(24 * sum(Fraction(z["im"]) for z in born))
        coords = [list(map(dec, w["cartesian_and_mu"])) for w in witnesses]
        sums = [[Decimal(0), Decimal(0)] for _ in coords]
        count = 0
        for row in raw_rows("D0937-H11-source.jsonl"):
            count += 1
            c2 = row["epsilon_coefficients"][2][11][2]
            real, imag = dec(c2["re"]), dec(c2["im"])
            for position, value in zip(coords, sums, strict=True):
                monomial = Decimal(1)
                for x, exponent in zip(position, row["powers"], strict=True):
                    if exponent:
                        monomial *= x**exponent
                value[0] += monomial * real
                value[1] += monomial * imag
        require(count == 3616, "Missing D0937 monomial in 80-digit calculation")
        return [([f"{r:.20e}", f"{i:.20e}"], [float(2*(pre*r-pim*i)), float(2*(pre*i+pim*r))]) for r,i in sums]


def verify_algebra(review):
    metadata = {}
    read_archive(metadata=metadata)
    graph = json.loads(metadata["D0496-all-graph.jsonl"])["native_graph"]
    routes = cubic_routes(graph)
    expected_routes = review["exact_D0496_cubic_routing_proof"]["breakdown_loops_and_gamma_connected"]
    require(routes == expected_routes == {"loops=0,gamma=0":74, "loops=0,gamma=1":6, "loops=1,gamma=0":1},
            "Independent enumeration of four cubic gluon vertices differs")
    exact = closed_box_example()
    reference = review["exact_8gamma_trace_degree_proof"]
    require(exact == reference["exact_Q_values_Ds_6_to_10"], "Exact normalized rational Clifford contraction differs")
    slopes = {Fraction(exact[str(d+1)]) - Fraction(exact[str(d)]) for d in range(6,10)}
    require(slopes == {Fraction(reference["first_difference_slope"])} and 0 not in slopes,
            "Exact light-box contraction is not affine in the spin dimension")
    witnesses = read(BENCH / "two-loop-D0937-uncut-scalar-numerator.json.gz")["witnesses"]
    exact_probes = decimal_projections(witnesses)
    for (raw, projected), expected in zip(exact_probes, review["high_precision_H11_unconstrained_probes"]["probes"], strict=True):
        require(raw == expected["raw_c2_80dps"] and projected == expected["twice_P11_c2_80dps"],
                "Independent 80-digit H11 projection differs in sign or magnitude")
    return {"D0496_cubic_routings":routes, "rational_trace_Ds_6_to_10":exact, "H11_complex_80_digit_probes":len(exact_probes)}


def holdout_witnesses(graph, positions):
    source = "D0496-independent-fit.jsonl" if graph == "D0496" else graph + "-all.jsonl"
    coefficients = [[[0.0,0.0] for _ in range(3)] for _ in positions]
    for row in raw_rows(source):
        for xyz, sums in zip(positions, coefficients, strict=True):
            monomial = 1.0
            for x, k in zip(xyz, row["powers"], strict=True):
                if k:
                    monomial *= x**k
            for target, values in zip(sums, row["epsilon_coefficients"], strict=True):
                value = values[11][2]
                target[0] += monomial * value["re"]
                target[1] += monomial * value["im"]
    return [{"scalar_coordinates":[0.0]*11, "cartesian_and_mu":pos, "epsilon_coefficients":values}
            for pos,values in zip(positions,coefficients,strict=True)]


def verify_native(review, binary, output):
    output.mkdir(parents=True, exist_ok=False)
    inputs = output / "inputs"
    read_archive(inputs)
    result = {}
    env = {**os.environ, "RAYON_NUM_THREADS":"1", "PP_TTH_POINT_INDEX":"0", "SYMBOLICA_HIDE_BANNER":"1"}
    for graph, saved in review["fresh_unseen_direct_Ds_6_7_8_9"].items():
        anchor = read(BENCH / f"two-loop-{graph}-uncut-scalar-numerator.json.gz")
        coords = [w["cartesian_and_mu"] for w in saved]
        require(all(v not in [w["cartesian_and_mu"] for w in anchor["witnesses"]] for v in coords) and len(coords) == 2,
                "Independent DOT control reused an archived scalar anchor or lost a point")
        witnesses = holdout_witnesses(graph, coords)
        errors, direct = [], []
        for d in range(6,10):
            inp = output / f"{graph}-D{d}.json"
            data = {k:anchor[k] for k in ("native_id","point","helicity_index","ordered_colour_index")}
            inp.write_text(json.dumps({**data,"spin_dimension":d,"witnesses":witnesses}) + "\n")
            run = subprocess.run([BENCH/"with-symbolica",binary,"two-loop-scalar-native-check",inputs/(graph+".dot"),inp],
                                 cwd=ROOT, env=env, check=True, capture_output=True)
            value = json.loads(run.stdout)
            require((value["native_id"],value["helicity_index"],value["ordered_colour_index"],value["spin_dimension"]) ==
                    (anchor["native_id"],11,2,d), "Direct DOT evaluation has the wrong graph, colour, helicity or dimension")
            direct.append([complex(q["direct_HEPKit"]["re"],q["direct_HEPKit"]["im"]) for q in value["points"]])
            errors.append([q["scaled_error"] for q in value["points"]])
        residuals = []
        for i, values in enumerate(zip(*direct, strict=True)):
            a,b,c,d = values
            affine = abs(d-(3*c-a)/2)/(1+abs(d))
            quadratic = abs(d-(3*c-3*b+a))/(1+abs(d))
            require(affine < 1e-12 and max(z[i] for z in errors) < 1e-12, "Independent unseen Cartesian or DOT extrapolation exceeds tolerance")
            max_change = max(abs(z-complex(*old))/(1+abs(z)) for z,old in zip(values,saved[i]["direct_Ds_6_7_8_9"],strict=True))
            require(max_change < 1e-12, "Direct complex H11 numerator at an independent loop point changed")
            residuals.append({"affine_D9":affine,"quadratic_D9":quadratic,"Cartesian_vs_direct_D9":errors[3][i],
                              "direct_complex_change_vs_reviewer":max_change})
        result[graph] = residuals
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--native-work", type=Path, help="Fresh directory for native checks at both independent loop momenta")
    args = parser.parse_args()
    if (args.binary is None) != (args.native_work is None):
        parser.error("Use --binary and --native-work together")
    review = read(HERE / "independent-review.json")
    result = verify_algebra(review)
    if args.binary:
        result["two_independent_native_H11_points"] = verify_native(review,args.binary.resolve(),args.native_work.resolve())
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
