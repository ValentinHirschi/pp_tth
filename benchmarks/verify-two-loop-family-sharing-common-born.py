"""Portable replay of the cross-graph (family-sharing) Born-projected common-subset sum.

    python -B benchmarks/verify-two-loop-family-sharing-common-born.py [FIXTURE] [--repeats N]

Standard library only. The fixture holds, for every common canonical request (3-/4-line D0937-chart
words needed by both the planar D0934/D0938 and the nonplanar D0937/D0939 n_l^1 families, plus the
six five-line T1 words they share), its exact scalar kernel Laurent series and the exact Born-projected
weights sum_{h,c} conj(B_h)G_c N_{h,c} of each graph (eps^0, eps^1). The script

  * contracts every graph separately and the Born-collected merged weights once per flavour block,
  * checks merged == sum of separate EXACTLY and both == the stored expectation,
  * repeats the comparison in binary64 and reports the rounding difference,
  * runs fixture-level label controls (flavour relabel, dropped graph),
  * times the separate and merged routes.

Exit status 0 only if every exact check holds.
"""

import argparse
import gzip
import json
import math
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

DEFAULT = Path(__file__).resolve().parent / "two-loop-family-sharing-common-born-fixture.json.gz"
EULER_GAMMA = 0.57721566490153286060651209


def rq(t):
    return Q(t)


def load(path):
    d = json.loads(gzip.decompress(Path(path).read_bytes()))
    if d["schema"] != "ttH-family-sharing-common-born-fixture-v1":
        raise SystemExit("unexpected fixture schema")
    orders = d["orders"]
    expected_groups = {"n_l^0": {"D0496"}, "n_l^1": {"D0934", "D0938", "D0937", "D0939"}}
    if orders != [-4, -3, -2, -1, 0] or set(d["expected"]) != set(expected_groups):
        raise ValueError("Incomplete Laurent series or flavour blocks")
    for flavour, graphs in expected_groups.items():
        record = d["expected"][flavour]
        if len(graphs) != len(record["graphs"]) or set(record["graphs"]) != graphs:
            raise ValueError(f"Wrong graph assignment for {flavour}")
    graphs = set.union(*expected_groups.values())
    counts = Counter()
    words = set()
    kern, born = {}, {}
    for i, r in enumerate(d["requests"]):
        word = tuple(r["word"])
        lines = sum(a > 0 for a in word[:8])
        if len(word) != 11 or word in words or r["target"] != "D0937/id" or lines != r["lines"]:
            raise ValueError(f"Invalid canonical request {word}")
        if set(r["born_weights"]) != graphs or any(len(orders_) != 2 for orders_ in r["born_weights"].values()):
            raise ValueError(f"Missing graph or numerator order for {word}")
        words.add(word)
        counts[lines] += 1
        kern[i] = {int(o): (rq(a), rq(b)) for o, (a, b) in r["kernel"].items()}
        for g, w in r["born_weights"].items():
            born.setdefault(g, {})[i] = [(rq(a), rq(b)) for a, b in w]
    if counts != {3: 68, 4: 851, 5: 6}:
        raise ValueError(f"Incomplete common subset: {counts}")
    return d, orders, kern, born


def contract(weights, kern, orders):
    out = {o: (Q(0), Q(0)) for o in orders}
    for i, n in weights.items():
        k = kern[i]
        for o in orders:
            re, im = out[o]
            for e in (0, 1):
                kv = k.get(o - e)
                if kv is None:
                    continue
                a, b = n[e]
                re += a * kv[0] - b * kv[1]
                im += a * kv[1] + b * kv[0]
            out[o] = (re, im)
    return out


def contract_float(weights, kern, orders):
    out = {o: 0j for o in orders}
    for i, n in weights.items():
        k = kern[i]
        for o in orders:
            for e in (0, 1):
                kv = k.get(o - e)
                if kv is not None:
                    out[o] += n[e] * kv
    return out


def merged(born, graphs):
    acc = {}
    for g in graphs:
        for i, w in born[g].items():
            if i in acc:
                acc[i] = [(acc[i][e][0] + w[e][0], acc[i][e][1] + w[e][1]) for e in (0, 1)]
            else:
                acc[i] = list(w)
    return acc


def add(a, b):
    return {o: (a[o][0] + b[o][0], a[o][1] + b[o][1]) for o in a}


def physical(series, mt):
    f = 2.0 / ((16 * math.pi ** 2) ** 2 * mt)  # 2 Re[-i z/((16 pi^2)^2 mt)] = 2 Im z/((16 pi^2)^2 mt)
    raw = {o: f * float(z[1]) for o, z in series.items()}
    g = 2 * EULER_GAMMA
    fin = sum(v * g ** (-o) / math.factorial(-o) for o, v in raw.items() if o <= 0)
    return raw, fin


def best_time(fn, repeats):
    best, out = None, None
    for _ in range(repeats):
        t = perf_counter()
        out = fn()
        dt = perf_counter() - t
        best = dt if best is None or dt < best else best
    return best, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fixture", nargs="?", default=str(DEFAULT))
    ap.add_argument("--repeats", type=int, default=3)
    a = ap.parse_args()
    if a.repeats < 1:
        ap.error("--repeats must be positive")
    t0 = perf_counter()
    d, orders, kern, born = load(a.fixture)
    load_s = perf_counter() - t0
    mt = d["event"]["top_mass_GeV"]
    ok = True
    out = {"requests": len(kern), "load_seconds": load_s, "flavours": {}}
    for fl, exp in d["expected"].items():
        graphs = exp["graphs"]
        want = {int(o): (rq(a_), rq(b_)) for o, (a_, b_) in exp["raw_series"].items()}
        ts, sep = best_time(lambda: {g: contract(born[g], kern, orders) for g in graphs}, a.repeats)
        tm, mer = best_time(lambda: contract(merged(born, graphs), kern, orders), a.repeats)
        tot = {o: (Q(0), Q(0)) for o in orders}
        for g in graphs:
            tot = add(tot, sep[g])
        exact = mer == tot == want
        ok &= exact
        kf = {i: {o: complex(float(z[0]), float(z[1])) for o, z in k.items()} for i, k in kern.items()}
        mf = contract_float({i: [complex(float(x), float(y)) for x, y in w] for i, w in merged(born, graphs).items()}, kf, orders)
        sf = {o: 0j for o in orders}
        for g in graphs:
            part = contract_float({i: [complex(float(x), float(y)) for x, y in w] for i, w in born[g].items()}, kf, orders)
            for o in orders:
                sf[o] += part[o]
        raw, fin = physical(mer, mt)
        out["flavours"][fl] = {
            "graphs": graphs,
            "merged_equals_separate_equals_expected_exactly": exact,
            "twice_real_GeV_minus2_by_order": {str(o): raw[o] for o in sorted(raw)},
            "finite_with_exp_2gammaE_epsilon_GeV_minus2": fin,
            "per_graph_finite_raw_GeV_minus2": {g: physical(sep[g], mt)[0][0] for g in graphs},
            "binary64_merged_minus_separate_max_abs_raw": max(abs(mf[o] - sf[o]) for o in orders),
            "seconds_exact_separate": ts, "seconds_exact_merged": tm,
            "request_kernel_products": {"separate": sum(len(born[g]) for g in graphs),
                                        "merged": len(merged(born, graphs))}}
    # fixture-level controls
    if "n_l^1" in d["expected"] and "n_l^0" in d["expected"]:
        g1, g0 = d["expected"]["n_l^1"]["graphs"], d["expected"]["n_l^0"]["graphs"]
        ref1 = contract(merged(born, g1), kern, orders)
        ref0 = contract(merged(born, g0), kern, orders)
        flip = contract(merged(born, g1 + g0), kern, orders)
        shift_exact = add(ref1, ref0) == flip
        drop = {g: max(abs(complex(float(x[0]), float(x[1])) - complex(float(y[0]), float(y[1])))
                       for x, y in zip(contract(merged(born, [h for h in g1 if h != g]), kern, orders).values(), ref1.values()))
                for g in g1}
        ok &= shift_exact and all(v > 0 for v in drop.values())
        out["controls"] = {"flavour_relabel_shift_equals_other_block_exactly": shift_exact,
                           "dropping_any_n_l^1_graph_changes_the_sum_max_abs_raw": drop}
    out["all_exact_checks_pass"] = ok
    print(json.dumps(out, indent=1))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
