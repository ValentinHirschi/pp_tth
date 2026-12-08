"""Exact finite-regulator checks of the bubble map, one-loop IBP and tables.

1. Every two-loop k-identity of every sector-87 support word must map to zero
   under the closed-form tensor bubble, term by term in J (no one-loop IBP).
2. Every two-loop l-identity of every support word must map to a combination
   of J integrals that a fresh Laporta solve reduces to zero.
3. The reconstructed rational tables must equal fresh exact eliminations at
   holdout regulator values that were never sampled.
4. Negative control: perturbing one tensor-bubble coefficient breaks check 1.
"""

import argparse
import gzip
import json
import time
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

from sector87_family import BubbleMap, Kinematics, bubble_factor, mask, scaleless
from sector87_laporta import Laporta, generate, seeds, weight
from sector213_rational import peval
from sector87_tables import MASTERS, decode
from sector87_twoloop_ibp import EXT, TwoLoop

K_VECTORS = {
    "k": (1, 0, (0, 0, 0, 0)),
    "k-l": (1, -1, (0, 0, 0, 0)),
    "l": (0, 1, (0, 0, 0, 0)),
    **{f"p{i}": (0, 0, EXT[i]) for i in range(4)},
}
L_VECTORS = {
    "l": (0, 1, (0, 0, 0, 0)),
    "k": (1, 0, (0, 0, 0, 0)),
    **{f"p{i}": (0, 0, EXT[i]) for i in range(4)},
}


def map_identity(bm, identity, eps, cache):
    total = defaultdict(Q)
    for w, c in identity.items():
        if w[4] <= 0 or w[2] <= 0:
            continue  # scaleless massless bubble
        if w not in cache:
            cache[w] = bm.expand(w, eps)
        for j, v in cache[w].items():
            if not scaleless(j):
                total[j] += c * v
    return {j: v for j, v in total.items() if v}


def run(chart, words, tables, eps_values, holdout):
    kin = Kinematics(chart)
    bm = BubbleMap(kin)
    two = TwoLoop(kin)
    report = {"regulators": [str(e) for e in eps_values], "words": len(words)}
    for eps in eps_values:
        t0 = time.perf_counter()
        cache = {}
        k_count = k_terms = 0
        for w in words:
            for name, vec in K_VECTORS.items():
                ident = two.identity(w, "k", vec, eps)
                mapped = map_identity(bm, ident, eps, cache)
                if mapped:
                    raise ValueError(f"k-identity {name} on {w} fails at eps={eps}")
                k_count += 1
                k_terms += len(ident)
        t1 = time.perf_counter()
        # l-identities: collect the J support, then one Laporta solve.
        l_maps = []
        support = set()
        for w in words:
            for name, vec in L_VECTORS.items():
                m = map_identity(bm, two.identity(w, "l", vec, eps), eps, cache)
                l_maps.append(m)
                support.update(m)
        lap = Laporta(kin, eps)
        lap.run(generate(seeds(support)))
        nonzero_before = sum(bool(m) for m in l_maps)
        for m in l_maps:
            acc = defaultdict(Q)
            for j, c in m.items():
                for master, v in lap.solve(j).items():
                    acc[master] += c * v
            if any(acc.values()):
                raise ValueError(f"an l-identity does not reduce to zero at eps={eps}")
        t2 = time.perf_counter()
        report[str(eps)] = {
            "k_identities_vanishing_term_by_term": k_count,
            "k_identity_two_loop_terms": k_terms,
            "l_identities_reducing_to_zero": len(l_maps),
            "l_identities_nonzero_before_reduction": nonzero_before,
            "l_identity_J_support": len(support),
            "k_seconds": t1 - t0,
            "l_seconds": t2 - t1,
        }
    # Negative control on the bubble formula.
    eps = eps_values[0]
    original = bubble_factor

    def perturbed(a1, a2, j, m, e):
        v = original(a1, a2, j, m, e)
        return v * Q(1000001, 1000000) if (j, m) == (1, 0) else v

    import sector87_family as fam

    fam.bubble_factor = perturbed
    try:
        detected = 0
        cache = {}
        for w in words:
            for vec in K_VECTORS.values():
                if map_identity(bm, two.identity(w, "k", vec, eps), eps, cache):
                    detected += 1
        report["negative_control_failing_k_identities"] = detected
        if not detected:
            raise ValueError("perturbed tensor bubble was not detected")
    finally:
        fam.bubble_factor = original
    # Holdout comparison of the reconstructed tables.
    if tables is not None:
        targets = sorted(tables, key=weight)
        hold = {}
        for eps in holdout:
            t0 = time.perf_counter()
            lap = Laporta(kin, eps)
            lap.run(generate(seeds(targets)))
            cells = 0
            for j in targets:
                fresh = lap.solve(j)
                row = tables[j]
                if set(fresh) - set(row) or not set(fresh) <= set(MASTERS):
                    raise ValueError(f"holdout master support differs for {j}")
                for m, (num, den) in row.items():
                    if peval(num, eps) != fresh.get(m, 0) * peval(den, eps):
                        raise ValueError(f"holdout mismatch for {j} on {m} at eps={eps}")
                    cells += 1
            hold[str(eps)] = {"cells": cells, "seconds": time.perf_counter() - t0}
        report["table_holdouts"] = hold
        # Negative control: one reconstructed coefficient off by 1e-6 must fail a holdout.
        j = next(j for j in targets if len(tables[j]) > 1)
        m = sorted(tables[j])[0]
        num, den = tables[j][m]
        bad = [c * Q(1000001, 1000000) for c in num]
        eps = holdout[0]
        lap = Laporta(kin, eps)
        lap.run(generate(seeds(targets)))
        if peval(bad, eps) == lap.solve(j).get(m, 0) * peval(den, eps):
            raise ValueError("perturbed table coefficient was not detected")
        report["negative_control_perturbed_table_cell_detected"] = [list(j), list(m)]
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tables", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    from sector87_weights import support

    sup = support()
    doc = {"chart": sup["chart"]}
    tab = json.loads(gzip.decompress(args.tables.read_bytes()))
    if tab["chart"] != [str(Q(x)) for x in doc["chart"]] or tab["support_sha256"] != sup["sha256"]:
        raise ValueError("tables belong to another event or support")
    words = sup["daughters"] + sup["direct_only"]
    t0 = time.perf_counter()
    rep = run(doc["chart"], words, decode(tab["table"]), [Q(5, 17), Q(-2, 13)], [Q(7, 23), Q(-3, 19), Q(11, 7)])
    rep["total_seconds"] = time.perf_counter() - t0
    args.output.write_text(json.dumps(rep, indent=2) + "\n")
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()
