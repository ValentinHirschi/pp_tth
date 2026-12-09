"""Replay independent algebra, fresh-plan and direct two-loop IBP controls for rank <= 2."""

import argparse
import random
import time
from fractions import Fraction as Q
from pathlib import Path
from unittest.mock import patch

import algebra
import evalobj
import probe
from shared import CORNERS, DATA, MASKS, ROWS, object_path, read_json, write_json

# isort: split
import sector94_158_checks as direct
import sector94_158_map as native
import sector126_ibp as ibp
import sector126_map as outer
from sector126_family import Mod

FRESH_Q = (
    ("negative_h", "-19/37", ("43/11", "-29/7", "17/13", "-31/19", "53/23"), "-23/97"),
    ("massless_h", "0", ("-71/17", "13/5", "-11/3", "29/11", "-37/13"), "17/83"),
    ("rational_h", "1009/2017", ("113/29", "-83/19", "-41/17", "-59/23", "-67/31"), "41/131"),
)


def fresh_charts(obj, fixed):
    result = []
    for name, h, x, eps in FRESH_Q:
        sol, _ = probe.exact(fixed, obj.mask, [h, *x], eps, obj.words)
        evaluated = obj.at_Q(eps, x, h)
        if {k: v for k, v in evaluated.items() if v} != {
            (w, r): v for w, s in sol.items() for r, v in s.items() if v
        }:
            raise ValueError(f"fresh exact chart differs for {name}")
        result.append({"chart": name, "h": h, "x": list(x), "eps": eps, "exact_entries": len(evaluated)})
    return result


def third_weight(a):
    idx = (a[0], a[1], a[2], a[4])
    dots = sum(v - 1 for v in idx if v > 0)
    numer = sum(-v for v in idx if v < 0)
    return (
        sum(v > 0 for v in idx),
        tuple(not b for b in ibp.sector(a)),
        dots + numer + abs(a[3]),
        abs(a[3]),
        a[3],
        dots,
        tuple(reversed(a)),
    )


def compare_field(obj, sol, res, words, chart, eps, prime):
    if any(any(v) for v in res.values()):
        raise ValueError("nonzero pairing residual")
    selected = set(words)
    got = {k: v for k, v in obj.at_mod(eps, chart[1:], prime, chart[0]).items() if k[0] in selected}
    if {k: v for k, v in got.items() if v} != {
        (w, r): v.v for w, s in sol.items() for r, v in s.items() if v
    }:
        raise ValueError("independent field solve differs")
    return len(got)


def fresh_plans(obj, fixed, rng):
    p61, p31 = 2305843009213693921, 2147483269
    m = obj.mask
    if {p61, p31} & set(obj.metadata["primes_fit"] + obj.metadata["primes_holdout"]):
        raise ValueError("a control prime was used in the lift")
    table, allwords, alt_plan = probe.setup(fixed, m, True)
    others = sorted(obj.words - set(CORNERS[m]))
    subset = [*CORNERS[m], *[others[i * (len(others) // 14)] for i in range(14)]]
    chart = [Q(rng.randrange(-500, 500), rng.randrange(7, 97)) for _ in range(6)]
    eps = Q(rng.randrange(1, 200), rng.randrange(201, 499))
    with (
        patch.object(ibp, "weight", third_weight),
        patch.object(outer, "weight", third_weight),
        patch.object(native, "weight", third_weight),
        patch.object(Mod, "p", p61),
    ):
        items, fams = native.integrands(m, table, {w: allwords[w] for w in subset}, chart, Mod(eps), Mod)
        reduced, pivots = {}, {}
        for fam in "XY":
            targets = {i for poly in items[fam].values() for i in native.to_index(poly)}
            info, lap = outer.discover(fams[fam], targets)
            reduced[fam] = native.reduce_items(lap, items[fam], set(info["masters"]))
            pivots[fam] = len(info["plan"])
        sol, residuals, _, _ = native.solve_span(m, reduced, Mod)
        count61 = compare_field(obj, sol, residuals, subset, chart, eps, p61)
    n31 = 0
    with patch.object(ibp, "ALTERNATE", True), patch.object(Mod, "p", p31):
        for _ in range(5):
            chart = [rng.randrange(2, p31 - 1) for _ in range(6)]
            e = rng.randrange(2, p31 - 1)
            sol, res, _, _ = native.evaluate_map(
                m, table, {w: allwords[w] for w in sorted(obj.words)}, alt_plan, chart, Mod(e), Mod
            )
            n31 += compare_field(obj, sol, res, obj.words, chart, e, p31)
    return {
        "third_ordering": {"prime": p61, "words": len(subset), "compared": count61, "kept_pivots": pivots},
        "scalar_alternate": {"prime": p31, "points": 5, "compared": n31},
    }


def subtract(row, pivot, factor, p):
    for key, v in pivot.items():
        value = (row.get(key, 0) - factor * v) % p
        if value:
            row[key] = value
        else:
            row.pop(key, None)


def direct_ibp(obj):
    # Generate momentum-space IBPs. Eliminate every outside word (including
    # pinches) before testing a relation on the published block.
    chart = list(map(Q, ("17/29", "31/7", "-13/5", "-11/3", "-19/11", "-23/13")))
    eps = Q(13, 59)
    p = 2**61 - 1
    D = 4 - 2 * eps
    family = direct.TwoLoop(chart)
    vals = obj.at_mod(eps, chart[1:], p, chart[0])
    pivots, relations = {}, []
    candidates = 0
    for word in sorted(obj.words):
        for loop in ("k", "l"):
            for leg in direct.VEC:
                eq = family.act(word, loop, family.unit(leg), leg == loop)
                eq = {w: c + d * D for w, (c, d) in eq.items() if c + d * D}
                if not eq or sum(w not in obj.words for w in eq) > 12:
                    continue
                candidates += 1
                data = {w: (v.numerator * pow(v.denominator, -1, p)) % p for w, v in eq.items()}
                outside = {w: c for w, c in data.items() if w not in obj.words and c}
                inside = {w: c for w, c in data.items() if w in obj.words and c}
                # Carry the in-block coefficients under the same row operations.
                while outside:
                    k = min(outside)
                    if k not in pivots:
                        scale = pow(outside[k], -1, p)
                        pivots[k] = (
                            {w: (c * scale) % p for w, c in outside.items()},
                            {w: (c * scale) % p for w, c in inside.items()},
                        )
                        break
                    pivot_o, pivot_i = pivots[k]
                    scale = outside[k]
                    subtract(outside, pivot_o, scale, p)
                    subtract(inside, pivot_i, scale, p)
                else:
                    if inside:
                        relations.append(inside)
    caught = 0
    for rel in relations:

        def residual(row, data, rel=rel):
            return sum(c * data.get((w, row), 0) for w, c in rel.items()) % p

        if any(residual(r, vals) for r in ROWS[obj.mask]):
            raise ValueError("direct two-loop IBP failed")
        word = next(iter(rel))
        row = next(r for r in ROWS[obj.mask] if vals.get((word, r)))
        broken = vals.copy()
        broken[word, row] += 1
        if residual(row, broken) == 0:
            raise ValueError("direct IBP missed +1 change to an in-block coefficient")
        caught += 1
    return {
        "prime": p,
        "chart": list(map(str, chart)),
        "epsilon": str(eps),
        "candidate_equations": candidates,
        "in_block_relations": len(relations),
        "mutations_caught": caught,
        "min_max_words": [min(map(len, relations)), max(map(len, relations))],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--fixed", required=True, type=Path)
    args = ap.parse_args()
    expected = read_json(DATA / "independent-reference.json")
    report = {}
    rng = random.Random(2026120999)
    start = time.perf_counter()
    for m in MASKS:
        obj = evalobj.load(object_path(m))
        key = str(m)
        result = {
            "Q": fresh_charts(obj, args.fixed),
            "plans": fresh_plans(obj, args.fixed, rng),
            "direct_IBP": direct_ibp(obj),
            "literal_T1": algebra.literal_rows(m),
            "literal_corner_rows": algebra.corner_coefficients(obj),
            "denominators": algebra.pole_witnesses(obj),
            "seven_variable_line": algebra.seven_variable_line(m, args.fixed),
        }
        report[key] = result
        if len(result["Q"]) * len(obj.keys) != expected[key]["fresh_Q_equalities"]:
            raise ValueError("exact rational coverage differs from the independent review")
        metrics = {
            "third": result["plans"]["third_ordering"]["compared"],
            "alternate": result["plans"]["scalar_alternate"]["compared"],
            "direct": result["direct_IBP"]["in_block_relations"],
            "caught": result["direct_IBP"]["mutations_caught"],
            "cleared": result["seven_variable_line"]["cleared"],
            "degree_excess": result["seven_variable_line"]["exceeds_fixed_h_degree"],
        }
        if (
            metrics != expected[key]["controls"]
            or result["literal_T1"]["rows_kinematic_and_epsilon_symbols"] != expected[key]["literal_rows"]
        ):
            raise ValueError("independent control differs from reference")
    write_json(args.output, {"masks": report, "seconds": time.perf_counter() - start})
    print(
        "passed 6,093 rational values, 239 third-ordering and 10,155 alternate-ordering values, 53 IBPs and mutations"
    )


if __name__ == "__main__":
    main()
