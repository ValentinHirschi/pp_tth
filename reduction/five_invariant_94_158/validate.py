"""Check source-independent point evaluations, alternate pivots and exact chart restrictions."""

import argparse
import random
import time
from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

import evalobj
import probe
import vfield
from physical import PH, check_radicand, fixed_map
from shared import CHARTS, read_json, structure_path, write_json
from structure import check_object


def check_scalar(obj, fixed, chart, eps):
    solution, _ = probe.exact(fixed, obj.mask, chart, eps, obj.words)
    reference = {(w, r): v for w, row in solution.items() for r, v in row.items() if v}
    got = obj.at_Q(eps, chart[1:], chart[0])
    if {k: v for k, v in got.items() if v} != reference:
        raise ValueError("scalar Laporta solution differs from rational object evaluation")
    check_radicand(obj.mask, chart)
    return got, {"h": str(chart[0]), "x": list(map(str, chart[1:])), "eps": str(eps), "entries": len(got)}


def alternate(obj, fixed, prime, points, seed):
    rng = np.random.default_rng(seed)
    x = rng.integers(2, prime - 1, size=(points, 5))
    e = rng.integers(2, prime - 1, size=points)
    h = rng.integers(2, prime - 1, size=points)
    rows, words, vals, good, _, _ = vfield.batch(
        obj.mask, x, e, prime, fixed=fixed, alternate=True, words=obj.words, Hs=h
    )
    if not good.all():
        raise ValueError("non-generic alternate-plan point")
    first = None
    for i in range(points):
        got = obj.at_mod(int(e[i]), x[i].tolist(), prime, int(h[i]))
        ref = {
            (w, r): int(vals[wi, ri, i])
            for wi, w in enumerate(words)
            for ri, r in enumerate(rows)
            if vals[wi, ri, i]
        }
        if ref != {k: v for k, v in got.items() if v}:
            raise ValueError("alternate Laporta solution differs from finite-field object evaluation")
        if first is None:
            first = (ref, int(e[i]), x[i].tolist(), int(h[i]))
    return first


def mutations(obj, qref, chart, eps, mref, prime):
    """Test the altered entry itself using independent Q and alternate-plan reference values."""
    e = next(
        e
        for e in obj.entries
        if any(k.startswith("eps:") for k in e.factors)
        and any(not k.startswith("eps:") for k in e.factors)
        and qref[e.key]
        and mref[0].get(e.key)
    )
    coeff = e.coefficients.copy()
    coeff[0] += 1
    out = {}
    changes = [("numerator_integer_plus_one", replace(e, coefficients=coeff))]
    for kind, names, delta in (
        ("kinematic_exponent_plus_one", False, 1),
        ("epsilon_exponent_minus_one", True, -1),
    ):
        f = dict(e.factors)
        name = next(k for k in f if k.startswith("eps:") == names)
        f[name] += delta
        changes.append((kind, replace(e, factors=f)))
    for kind, changed in changes:
        candidate = evalobj.Object(obj.metadata, [changed])
        a = candidate.at_Q(eps, chart[1:], chart[0])[e.key]
        ref, mev, mx, mh = mref
        b = candidate.at_mod(mev, mx, prime, mh)[e.key]
        if a == qref[e.key] or b == ref[e.key]:
            raise ValueError(f"mutation escaped one of the two independent controls: {kind}")
        out[kind] = {"word": e.key[0], "row": e.key[1], "rejected_Q": True, "rejected_alternate": True}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("obj", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--fixed", required=True, type=Path)
    ap.add_argument("--rank", required=True, type=int, choices=(1, 2))
    ap.add_argument("--seed", default=424242, type=int)
    a = ap.parse_args()
    prime = 2147483423
    t0 = time.perf_counter()
    obj = evalobj.load(a.obj, rank=a.rank)
    t_load = time.perf_counter() - t0
    if prime in obj.metadata["primes_fit"] + obj.metadata["primes_holdout"]:
        raise ValueError("alternate-plan prime was used in reconstruction")
    support = check_object(obj, read_json(structure_path(obj.mask)), a.rank)

    rng = random.Random(a.seed + obj.mask)
    x = [Q(rng.randrange(-900, 900), rng.randrange(1, 97)) for _ in range(5)]
    eps = Q(rng.randrange(1, 500), rng.randrange(501, 1000))
    h = Q(rng.randrange(1, 400), rng.randrange(100, 997))
    chart = [h, *x]
    t = time.perf_counter()
    qref, random_test = check_scalar(obj, a.fixed, chart, eps)
    folded = {k: (v.numerator * pow(v.denominator, -1, prime)) % prime for k, v in qref.items()}
    if obj.at_mod(eps, x, prime, h) != folded:
        raise ValueError("rational point reduced into the field differs")
    paper1 = list(map(Q, CHARTS["fixed_mass_paper1"]))
    paper_tests = [check_scalar(obj, a.fixed, paper1, e)[1] for e in (Q(7, 39), Q(-11, 53))]
    orig = list(map(Q, CHARTS["500_GeV"]))
    binary, original_test = check_scalar(obj, a.fixed, orig, Q(5, 37))
    exact, exact_test = check_scalar(obj, a.fixed, [paper1[0], *orig[1:]], Q(5, 37))
    changed = sum(binary[k] != exact[k] for k in binary)
    if not changed:
        raise ValueError("changing only the archived binary64 mass did not affect any entry")
    scalar_seconds = time.perf_counter() - t
    _, den, reference, _, _ = PH.read_map(a.fixed / f"map-{obj.mask}-500.json.gz", obj.mask)
    t = time.perf_counter()
    restricted = obj.restrict(orig[1:], orig[0])
    restrict_seconds = time.perf_counter() - t
    if fixed_map(restricted, den) != {w: reference[w] for w in obj.words}:
        raise ValueError("500 GeV rational functions in epsilon differ")
    points = 24 if a.rank == 1 else 12
    t = time.perf_counter()
    mref = alternate(obj, a.fixed, prime, points, a.seed)
    alternate_seconds = time.perf_counter() - t
    muts = mutations(obj, qref, chart, eps, mref, prime)

    # Timed fresh rational point; Python imports are excluded from load_seconds.
    xn = [Q(rng.randrange(-900, 900), rng.randrange(1, 97)) for _ in range(5)]
    en = Q(rng.randrange(1, 500), rng.randrange(501, 1000))
    hn = Q(rng.randrange(1, 400), rng.randrange(100, 997))
    t = time.perf_counter()
    obj.at_Q(en, xn, hn)
    exact_seconds = time.perf_counter() - t
    t = time.perf_counter()
    obj.at_mod(en, xn, prime, hn)
    field_seconds = time.perf_counter() - t
    report = {
        "mask": obj.mask,
        "numerator_rank_max": a.rank,
        "support": support,
        "random_Q": random_test,
        "paper1_Q": paper_tests,
        "archived_500_Q": original_test,
        "exact_mass_at_500_coordinates_Q": exact_test,
        "entries_changed_by_only_mass_at_eps_5_over_37": changed,
        "500_GeV_identities_in_epsilon": len(restricted),
        "alternate": {"prime": prime, "points": points, "compared": len(obj.keys) * points, "non_generic": 0},
        "mutations": muts,
        "warm_point": {"h": str(hn), "x": list(map(str, xn)), "eps": str(en)},
        "seconds": {
            "load": t_load,
            "warm_exact": exact_seconds,
            "warm_mod_p": field_seconds,
            "load_plus_one_exact": t_load + exact_seconds,
            "500_restriction": restrict_seconds,
            "scalar_checks": scalar_seconds,
            "alternate_checks": alternate_seconds,
            "total": time.perf_counter() - t0,
        },
    }
    write_json(a.out, report)
    print(
        f"passed {len(obj.keys)} rational functions, {points} alternate-plan field points and both mass conventions"
    )


if __name__ == "__main__":
    main()
