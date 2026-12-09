"""Check the third pole of the 309 and earlier 187 factorised kernels with exact UV and IR residues."""

import itertools
import json
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import factorised as tensor
import sector151
import verify as box
from replay import read_pinned


@cache
def squared_legs(lines, gram):
    values = {}
    for i, j in itertools.combinations(range(len(lines)), 2):
        diff = tuple(a - b for a, b in zip(lines[i][0], lines[j][0], strict=True))
        values[i, j] = values[j, i] = tensor.gdot(diff, diff, gram)
    return values


@cache
def triangle_double_pole(lines, gram):
    invariants = squared_legs(lines, gram)
    masses = [m2 for _, m2 in lines]
    if len(lines) < 3:
        return None
    if any(masses):
        # Massive three- and four-line geometries in this calculation have neither a collinear pair
        # nor a massless line adjoining two on-shell legs. Their scalar parameter integrals are IR finite.
        for i, mass in enumerate(masses):
            if not mass:
                others = set(range(len(lines))) - {i}
                box.require(
                    all(masses[j] or invariants[i, j] for j in others), "Collinear massive factor"
                )
                box.require(sum(invariants[i, j] == masses[j] for j in others) < 2, "Soft massive factor")
        return None
    nonzero = [(i, j, s) for (i, j), s in invariants.items() if i < j and s]
    box.require(
        len(lines) == 3 and len(nonzero) == 1 and nonzero[0][2] > 0, "Unsupported massless factor"
    )
    return nonzero[0]


@cache
def simplex_integral(alpha):
    return Q(math.prod(math.factorial(k) for k in alpha), math.factorial(sum(alpha) + len(alpha) - 1))


@cache
def uv_residue(lines, indices, j, gram):
    """Residue of the UV Gamma factor times a polynomial simplex integral in four dimensions."""
    n = len(lines)
    power = 2 + j - n
    if power < 0:
        return Q(0)
    alpha = tuple(indices.count(i) for i in range(n))
    polynomial = {alpha: Q(1)}
    legs = squared_legs(lines, gram)
    for _ in range(power):
        product = defaultdict(Q)
        for a, coefficient in polynomial.items():
            for i, (_, mi) in enumerate(lines):
                for k, (_, mk) in enumerate(lines):
                    delta = (mi + mk - legs.get((i, k), 0)) / 2
                    if delta:
                        exponent = list(a)
                        exponent[i] += 1
                        exponent[k] += 1
                        product[tuple(exponent)] += coefficient * delta
        polynomial = product
    integral = sum((c * simplex_integral(a) for a, c in polynomial.items()), Q(0))
    return Q(math.factorial(j + 1), math.factorial(power)) * integral


def pole(loops, terms, gram):
    triangles = [(i, cut) for i, lines in enumerate(loops) if (cut := triangle_double_pole(lines, gram))]
    if not triangles:
        return Q(0)
    ((side, (a, b, s)),) = triangles
    other = 1 - side
    total = Q(0)
    for (x0, x1, j0, j1, m0, m1), coefficient in terms.items():
        indices, ranks = (x0, x1), (j0, j1)
        if ranks[side] or a in indices[side] or b in indices[side]:
            continue
        angular = math.prod(4 + 2 * i for m in (m0, m1) for i in range(m))
        total += (
            coefficient * uv_residue(loops[other], indices[other], ranks[other], gram) / (s * angular)
        )
    return total


def check_block(rows, gram, props, functions, expected_nonzero, threshold):
    weighted = dict.fromkeys(box.LIGHT, box.ZERO)
    nonzero = Counter()
    peak = 0.0
    max_relative_nonzero = 0.0
    for row in rows:
        box.require(row["target"] == "D0934/id" and max(row["word"]) == 1, "Wrong native routing or word")
        loops, terms = tensor.word_tensor_terms(props, functions, row["word"], gram)
        value = pole(tuple(tuple(l) for l in loops), terms, gram)
        kernel = box.read_series(row["kernel"])
        recorded = kernel.get(-3, box.ZERO)
        box.require(
            (recorded != box.ZERO) == bool(value) and kernel.get(-4, box.ZERO) == box.ZERO,
            f"Pole support differs at {row['word']}",
        )
        diff = math.hypot(value - recorded[0], recorded[1])
        peak = max(peak, diff / max(math.hypot(*z) for z in kernel.values()))
        if value:
            nonzero[row["mask"]] += 1
            max_relative_nonzero = max(max_relative_nonzero, diff / float(abs(value)))
        for graph, weights in row["born_weights"].items():
            if graph in box.LIGHT:
                # No fourth pole in this block can feed the third pole from the epsilon-linear weight.
                weighted[graph] = box.plus(
                    weighted[graph], box.times(box.pair(weights[0]), (value, Q(0)))
                )
    box.require(sum(nonzero.values()) == expected_nonzero and peak < threshold, "Third-pole check failed")
    return weighted, {
        "keys": len(rows),
        "exact_nonzero_kernels": sum(nonzero.values()),
        "nonzero_by_mask": dict(nonzero),
        "max_difference_scaled_to_largest_retained_coefficient_of_word": peak,
        "max_difference_relative_to_nonzero_third_pole": max_relative_nonzero,
    }


def physical_pole(z, mt):
    return box.physical({**box.empty(), -3: z}, mt)["raw_GeV_minus2"][-3]


def run():
    old = box.checked_input("weights")
    new = read_pinned("fixture.json.gz")
    box.require(old["kinematic_chart"] == new["kinematic_chart"], "Different event in the two selections")
    mt = old["top_mass_GeV"]
    gram = tuple(map(tuple, tensor.gram_from_chart(old["kinematic_chart"])))
    props, functions = tensor.load_d0934_chart(gram)
    old_rows = [r for r in old["requests"] if r["set"] == box.NEW]
    before, old_checks = check_block(old_rows, gram, props, functions, 144, 1e-32)
    extra, new_checks = check_block(new["requests"], gram, props, functions, 149, 1e-13)
    box.require(len(old_rows) == 187 and len(new["requests"]) == 309, "Incomplete factorised selection")
    base = old["expected"]["per_set_per_graph"][box.BASE]
    # Check both boundaries of the 63-key selection directly, including its epsilon-linear Born weights.
    packet = sector151.load_pinned(HERE.parent / "sector151.json.gz", sector151.EXTENSION_SHA)
    box.require(packet["chart"] == old["kinematic_chart"], "Wrong sector-151 event")
    s151, _, _ = sector151.contract(
        {tuple(r["word"]): r for r in packet["rows"]}, packet["scalar_orders"], mt
    )
    box.require(
        all(block[g][-3] == box.ZERO for block in s151.values() for g in block), "Sector-151 third pole"
    )
    per_graph = {}
    for g in box.LIGHT:
        residue = box.plus(before[g], extra[g])
        total = box.plus(residue, box.read_series(base[g])[-3])
        per_graph[g] = {
            "exact_187_plus_309_prephase_complex": list(map(str, residue)),
            "massive_309_raw_GeV_minus2": physical_pole(extra[g], mt),
            "earlier_187_raw_GeV_minus2": physical_pole(before[g], mt),
            "rational_residue_187_plus_309_raw_GeV_minus2": physical_pole(residue, mt),
            "including_pinned_remaining_1490_raw_GeV_minus2": physical_pole(total, mt),
        }
    exact_factorised = tuple(
        sum((w[g][i] for w in (before, extra) for g in box.LIGHT), Q(0)) for i in (0, 1)
    )
    pinned_1490 = box.sum_series(box.read_series(base[g]) for g in box.LIGHT)[-3]
    return {
        "event": "P at 500 GeV",
        "earlier_factorised": old_checks,
        "massive_factorised": new_checks,
        "per_light_graph": per_graph,
        "exact_496_prephase_complex": list(map(str, exact_factorised)),
        "rational_496_raw_GeV_minus2": physical_pole(exact_factorised, mt),
        "pinned_other_1490_raw_GeV_minus2": physical_pole(pinned_1490, mt),
        "sector151_projected_third_pole_s4_and_s0": 0,
        "including_pinned_other_1490_raw_GeV_minus2": physical_pole(
            box.plus(exact_factorised, pinned_1490), mt
        ),
        "reported_numerical_kernel_subtotal_raw_GeV_minus2": read_pinned("combined-1677-plus-309.json")[
            "n_l1"
        ]["raw"]["-3"],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
