"""Sector-126 physical assembly: signed H11 singlet contributions of every mask-222 word.

Release port of checks/native-campaign/s126-outer-next-xy/{physical,summarize}.py that
reads the portable rational maps (sector126_map) instead of pickles and the pinned
roots.m extract instead of the ancillary file.  Numerics, iteration order and output
format are unchanged, so physical.json, scalars.json.gz, rows.json and summary.json
are byte-identical to the campaign outputs.

For each graph and word w:   I_w = sum_r b_{w,r}(eps) T1[r](eps) / root_r,
contribution = W_w(eps) I_w(eps), W_w the complete signed H11 singlet weight
(direct native weight plus the mask-223 induced weight; mask-254 feeddown is NOT
included).  T1 rows are known through canonical weight four, so I_w is known
through order 4+min_r val(b_wr).  The 90 open-group words per graph need weight 5
individually; their exact weight-5 coefficient sums are required to vanish.

Usage: python -B sector126_physical.py MAP_500.json.gz MAP_P1.json.gz OUTDIR
writes OUTDIR/{physical.json, scalars.json.gz, rows.json, summary.json}.
Measure: d^Dk/(i pi^(D/2)) per loop, D=4-2eps, mt^2=mu^2=1 (invariants in units of
mt^2), raw Gamma normalisation, no exp(eps gamma_E).
"""

import gzip
import hashlib
import json
import sys
import time
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from pathlib import Path

import sector126_pinned
from sector126_map import laurent_map, read_map
from sector126_rows import root_radicands

getcontext().prec = 70
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BANKS = {"500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
         "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"}
UNIT = (0, 1, 1, 1, 1, 0, 1, 1, 0, 0, 0)
ZW = UNIT[:-1] + (-1,)


def dq(q):
    return D(q.numerator) / D(q.denominator)


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def cabs(a):
    return (a[0] * a[0] + a[1] * a[1]).sqrt()


def principal_root(q):
    v = dq(abs(q)).sqrt()
    return (v, D(0)) if q >= 0 else (D(0), v)


def cinv(a):
    n = a[0] * a[0] + a[1] * a[1]
    return (a[0] / n, -a[1] / n)


def bank(name, chart):
    t = json.loads(BANKS[name].read_bytes())
    if [Q(x) for x in t["native_event"]["coordinates"]] != list(chart):
        raise ValueError(f"{name}: chart differs from the map")
    if [s["source"] for s in t["sources"]] != ["s4", "s0"] or not all(
            s["all_physical_destination_sheets_checked"] for s in t["sources"]):
        raise ValueError("expected checked s4 and s0 transports")
    g = {}
    for row in t["canonical"]:
        cs = row["coefficients"]
        if [c["weight"] for c in cs] != list(range(5)):
            raise ValueError("missing canonical weights")
        g[row["published_row"]] = {
            "s4": [(D(c["re"]), D(c["im"])) for c in cs],
            "s0": [(D(c["alternate_re"]), D(c["alternate_im"])) for c in cs],
            "err": [D(c["absolute_error"]) for c in cs],
            "alt_err": [D(c["alternate_error"]) for c in cs]}
    return t, g


def scalar_series(entry, g, roots, low=-4):
    """Laurent coefficients of I_w for both sources, known orders and propagated bounds.

    Order known+1 is added as a partial coefficient that omits the canonical
    weight-5 terms; their exact coefficients b_wr^(order-5) are returned separately.
    """
    known = 4 + min(v["valuation"] for v in entry.values() if v["valuation"] is not None)
    out = {}
    skipped = {}
    for order in range(low, known + 2):
        vals = {"s4": (D(0), D(0)), "s0": (D(0), D(0))}
        bound = D(0)
        for r, v in entry.items():
            if v["valuation"] is None:
                continue
            inv = cinv(roots[r])
            for a, c in v["laurent"].items():
                k = order - a
                if c == 0 or k < 0:
                    continue
                if k > 4:
                    if order <= known:
                        raise AssertionError("needs canonical weight > 4")
                    skipped[r] = skipped.get(r, Q(0)) + c
                    continue
                cc = (dq(c), D(0))
                for src in ("s4", "s0"):
                    vals[src] = cadd(vals[src], cmul(cmul(cc, inv), g[r][src][k]))
                bound += abs(dq(c)) * cabs(inv) * g[r]["err"][k]
        out[order] = {"s4": vals["s4"], "s0": vals["s0"], "bound": bound}
    return out, known, skipped


def weights(graph):
    fx = ROOT / "reduction/fixtures"
    with gzip.open(fx / f"two-loop-gg-{graph}-mask223-physical.json.gz", "rt") as f:
        seven = json.load(f)
    with gzip.open(fx / f"two-loop-gg-{graph}-complete-native-physical.json.gz", "rt") as f:
        upper = json.load(f)
    if seven["chart"] != upper["chart"] or (seven["helicity"], seven["colour"]) != (11, 2):
        raise ValueError("inconsistent graph sources")
    led = seven["physical_regulator_weights"]
    if led["columns"][2] != "after_adding_preexisting_full_source_weight":
        raise ValueError("unexpected ledger columns")
    direct = upper["exact_uncut"]["uncut_physical_laurent"]
    out, origin = {}, {}
    lo = direct["min_laurent_order"]
    for w, c in direct["top_and_proper_laurent_weights_binary64"]:
        if sum(1 << i for i, v in enumerate(w[:8]) if v > 0) == 222:
            out[tuple(w)] = {lo + i: (D(a), D(b)) for i, (a, b) in enumerate(c)}
            origin[tuple(w)] = "direct"
    first = led["first_stored_laurent_order"]
    for w, induced, combined in led["weights"]:
        w = tuple(w)
        if sum(1 << i for i, v in enumerate(w[:8]) if v > 0) != 222:
            continue
        comb = {first + i: (D(a), D(b)) for i, (a, b) in enumerate(combined)}
        if w in out:
            # The combined column already contains the direct weight.
            ind = {first + i: (D(a), D(b)) for i, (a, b) in enumerate(induced)}
            for p in comb:
                d0 = out[w].get(p, (D(0), D(0)))
                s = (d0[0] + ind[p][0] - comb[p][0], d0[1] + ind[p][1] - comb[p][1])
                if cabs(s) > D("1e-13") * max(D(1), cabs(comb[p])):
                    raise ValueError("direct + induced differs from the combined ledger")
            origin[w] = "direct+induced"
        else:
            origin[w] = "induced"
        out[w] = comb
    return seven["graph"], out, origin, hashlib.sha256(
        (fx / f"two-loop-gg-{graph}-mask223-physical.json.gz").read_bytes()).hexdigest()


def lowest(series):
    return min((p for p, c in series.items() if c[0] or c[1]), default=None)


def fmt(c):
    return [str(+c[0]), str(+c[1])]


def physical_main(argv):
    start = time.perf_counter()
    m500, mp1 = (load_map(p) for p in argv[0:2])
    roots_text = sector126_pinned.load()
    endpoints, scalars = {}, {}
    for name, m in (("500_GeV", m500), ("fixed_mass_paper1", mp1)):
        table, g = bank(name, m["chart"])
        rad = root_radicands(roots_text, m["chart"])
        roots = {r: ((D(1), D(0)) if lab is None else principal_root(rad[lab])) for r, lab in m["roots"].items()}
        series, worst = {}, (D(0), None)
        for w, entry in m["map"].items():
            s, known, skipped = scalar_series(entry, g, roots)
            series[w] = (s, known, skipped)
            for o, v in s.items():
                if o > known:
                    continue
                diff = cabs((v["s4"][0] - v["s0"][0], v["s4"][1] - v["s0"][1]))
                if diff > v["bound"] + D("1e-40"):
                    raise ValueError(f"{name} {w} order {o}: boundary difference exceeds bound")
                ratio = diff / (v["bound"] + D("1e-60"))
                if ratio > worst[0]:
                    worst = (ratio, [list(w), o])
        scalars[name] = series
        endpoints[name] = {"chart": [str(c) for c in m["chart"]],
                           "roots": {lab: fmt(roots[r]) for r, lab in m["roots"].items() if lab},
                           "max_boundary_difference_over_bound": [str(worst[0]), worst[1]],
                           "unit_word_scalar": {str(o): {"s4": fmt(v["s4"]), "s0": fmt(v["s0"]), "bound": str(v["bound"])}
                                                for o, v in series[UNIT][0].items()},
                           "Z_word_scalar": {str(o): {"s4": fmt(v["s4"]), "s0": fmt(v["s0"]), "bound": str(v["bound"])}
                                             for o, v in series[ZW][0].items()}}
    # Cross-check against the integrated two-word fixture.
    old = json.loads((ROOT / "reduction/fixtures/two-loop-gg-s126-two-word-physical.json").read_bytes())
    two_word_check = []
    for ep, name in zip(old["scalar_endpoints"], ("500_GeV", "fixed_mass_paper1")):
        for label, w in (("unit_raw_laurent", UNIT), ("Z_raw_laurent", ZW)):
            for row in ep[label]:
                mine = scalars[name][w][0][row["power"]]
                for src, key in (("s4", "value"), ("s0", "alternate")):
                    ref = tuple(D(x) for x in row[key])
                    two_word_check.append(cabs((mine[src][0] - ref[0], mine[src][1] - ref[1])))
    two_word_max = max(two_word_check)
    if two_word_max > D("1e-30"):
        raise ValueError(f"two-word fixture disagrees: {two_word_max}")
    graphs = {}
    series = scalars["500_GeV"]
    for graph in ("d0937", "d0496"):
        gid, W, origin, sha = weights(graph)
        rows, totals = {}, {}
        open_rows = []
        missing = {}
        group_skip = {}
        for w, wt in sorted(W.items()):
            s, known, skipped = series[w]
            lw = lowest(wt)
            if lw is None:
                continue
            reach = known + lw  # highest order computable word by word
            finite = reach >= 0
            if not finite and (reach != -1 or lw != -1):
                raise ValueError("unexpected depth for an open word")
            contrib = {}
            for order in range(-4 + lw, 1):
                acc = {"s4": (D(0), D(0)), "s0": (D(0), D(0))}
                bound = D(0)
                for p, c in wt.items():
                    k = order - p
                    if k < -4 or not (c[0] or c[1]):
                        continue
                    for src in acc:
                        acc[src] = cadd(acc[src], cmul(c, s[k][src]))
                    bound += cabs(c) * s[k]["bound"]
                contrib[order] = {"value": fmt(acc["s4"]), "alternate": fmt(acc["s0"]), "bound": str(bound),
                                  "_v": acc, "_b": bound}
            if not finite:
                # The order-0 entry uses I^(1) without its canonical weight-5 terms; their exact
                # coefficients, weighted by W^(-1), must cancel over the whole open group.
                contrib[0]["omits_canonical_weight_5"] = True
                c = wt[-1]
                exact_w = (Q(float(c[0])), Q(float(c[1])))
                if (D(float(c[0])), D(float(c[1]))) != c:
                    raise ValueError("weight is not an exact binary64 value")
                for r, b in skipped.items():
                    acc = group_skip.setdefault(r, [Q(0), Q(0)])
                    acc[0] += exact_w[0] * b
                    acc[1] += exact_w[1] * b
            rec = {"word": list(w), "weight_origin": origin[w], "lowest_weight_order": lw,
                   "scalar_known_through_order": known, "finite_part_available_individually": finite,
                   "contribution": {str(o): {k: v for k, v in c.items() if not k.startswith("_")}
                                    for o, c in contrib.items()}}
            if not finite:
                need = {}
                for r, v in m500["map"][w].items():
                    if v["valuation"] is not None and -lw - v["valuation"] > 4:
                        need[r] = -lw - v["valuation"]
                rec["individually_missing_canonical_weight_by_row"] = need
                for r, k in need.items():
                    missing[r] = max(missing.get(r, 0), k)
                open_rows.append(list(w))
            rows[str(list(w))] = rec
            cls = "two_word" if w in (UNIT, ZW) else ("new_class" if finite else "open_group")
            for o, c in contrib.items():
                for name in (cls, "complete_sector"):
                    t = totals.setdefault(name, {}).setdefault(o, {"s4": (D(0), D(0)), "s0": (D(0), D(0)), "b": D(0)})
                    t["s4"] = cadd(t["s4"], c["_v"]["s4"])
                    t["s0"] = cadd(t["s0"], c["_v"]["s0"])
                    t["b"] += c["_b"]
        group_check = {str(r): [str(v[0]), str(v[1])] for r, v in sorted(group_skip.items())}
        if any(v[0] or v[1] for v in group_skip.values()):
            raise ValueError(f"{graph}: weight-5 coefficients of the open group do not cancel: {group_check}")
        new_class = [r["word"] for r in rows.values()
                     if r["finite_part_available_individually"] and tuple(r["word"]) not in (UNIT, ZW)]
        graphs[graph] = {
            "stable_id": gid, "weights_sha256": sha, "words_with_weight": len(rows),
            "integrated_new_words": len(new_class), "open_group_words": len(open_rows),
            "already_integrated_words": [list(UNIT), list(ZW)],
            "individually_missing_canonical_weight_by_row": {str(k): v for k, v in sorted(missing.items())},
            "open_group_exact_weight5_coefficient_sums": group_check,
            "totals": {cls: {str(o): {"value": fmt(v["s4"]), "alternate": fmt(v["s0"]),
                                       "boundary_difference": str(cabs((v["s4"][0] - v["s0"][0], v["s4"][1] - v["s0"][1]))),
                                       "conditional_scalar_bound": str(v["b"])}
                                 for o, v in sorted(t.items())} for cls, t in totals.items()},
            "new_class_words": new_class, "open_group_word_list": open_rows, "rows": rows}
    out = {"schema": "ttH-S126-xy-physical-v1",
           "measure": "d^Dk/(i pi^(D/2)) per loop, D=4-2eps, mt^2=mu^2=1, raw Gamma normalization",
           "colour": "H11, ordered colour component 2 (singlet)",
           "two_word_fixture_max_difference": str(two_word_max),
           "endpoints": endpoints, "graphs": graphs}
    Path(argv[2]).write_text(json.dumps(out, indent=1))
    if len(argv) > 3:
        # Every integrated scalar word at both charts and both boundary transports.
        dump = {"schema": "ttH-S126-xy-scalar-words-v1", "measure": out["measure"],
                "convention": "orders -4..known; 'known+1' entries omit canonical weight-5 terms and are not listed",
                "charts": {name: {str(list(w)): {str(o): {"s4": fmt(v["s4"]), "s0": fmt(v["s0"]), "bound": str(v["bound"])}
                                                 for o, v in ser[0].items() if o <= ser[1]}
                                  for w, ser in sorted(scalars[name].items())}
                           for name in scalars}}
        Path(argv[3]).write_bytes(gzip.compress(json.dumps(dump, separators=(",", ":")).encode(), mtime=0))
    print(json.dumps({g: {k: v for k, v in d.items() if k in ("integrated_new_words", "open_group_words",
                                                               "open_group_exact_weight5_coefficient_sums", "totals")}
                      for g, d in graphs.items()}, indent=1))
    print("seconds", time.perf_counter() - start, "two-word max diff", two_word_max, "endpoints", {k: v["max_boundary_difference_over_bound"] for k, v in endpoints.items()})


def load_map(path):
    """Portable rational map -> {chart, roots, map} with exact Laurent coefficients."""
    doc, entries = read_map(path)
    return {"chart": [Q(c) for c in doc["chart_h_s_t13_t14_t23_t24"]],
            "roots": {int(r): lab for r, lab in doc["rows_and_roots"].items()},
            "map": laurent_map(entries)}


def summary_main(argv):
    phys = json.loads(Path(argv[0]).read_bytes())
    m = load_map(argv[1])
    rows_out, summary = {}, {"schema": "ttH-S126-xy-summary-v1", "graphs": {}}
    _, bank500 = bank("500_GeV", m["chart"])
    rad = root_radicands(sector126_pinned.load(), m["chart"])
    roots = {r: ((D(1), D(0)) if lab is None else principal_root(rad[lab])) for r, lab in m["roots"].items()}
    series = {w: scalar_series(e, bank500, roots) for w, e in m["map"].items()}
    recomb = {}
    for graph in ("d0937", "d0496"):
        fx = ROOT / "reduction/fixtures"
        with gzip.open(fx / f"two-loop-gg-{graph}-mask223-physical.json.gz", "rt") as f:
            led = json.load(f)["physical_regulator_weights"]
        with gzip.open(fx / f"two-loop-gg-{graph}-complete-native-physical.json.gz", "rt") as f:
            direct = json.load(f)["exact_uncut"]["uncut_physical_laurent"]
        dmap = {tuple(w): dict(enumerate(c, direct["min_laurent_order"]))
                for w, c in direct["top_and_proper_laurent_weights_binary64"]}
        first = led["first_stored_laurent_order"]
        recomb[graph] = {}
        for w, ind, comb in led["weights"]:
            w = tuple(w)
            if w not in dmap:
                continue
            out = {}
            for i, (a, b) in enumerate(zip(ind, comb)):
                p = first + i
                d0 = dmap[w].get(p, (0.0, 0.0))
                out[p] = tuple(D(x) + D(y) - D(z) for x, y, z in zip(d0, a, b))
            recomb[graph][w] = out
    for graph, g in phys["graphs"].items():
        gid, W, origin, sha = weights(graph)
        words = [tuple(json.loads(k)) for k in g["rows"]]
        done = [tuple(w) for w in g["already_integrated_words"]]
        new = [tuple(w) for w in g["new_class_words"]]
        opn = [tuple(w) for w in g["open_group_word_list"]]
        sets = [set(done), set(new), set(opn)]
        if sum(map(len, sets)) != len(words) or set().union(*sets) != set(words) or len(set(words)) != len(words):
            raise ValueError("word classes are not a disjoint cover")
        rows_out[graph] = {"stable_id": gid, "all_sector_words": len(words),
                           "already_integrated_two_words": [list(w) for w in done],
                           "new_individually_integrated": [list(w) for w in new],
                           "open_group_integrated_only_as_a_sum": [list(w) for w in opn]}
        # Recombination sensitivity: (direct + induced - combined) binary64 weights at 70 digits,
        # convolved with the integrated words, for the 35 labels present in both sources.
        shift = (D(0), D(0))
        for w in words:
            if origin[w] != "direct+induced":
                continue
            for p, delta in recomb[graph][w].items():
                if (delta[0] or delta[1]) and -p in series[w][0]:
                    shift = cadd(shift, cmul(delta, series[w][0][-p]["s4"]))
        summary["graphs"][graph] = {
            "stable_id": gid, "counts": {"already_integrated": len(done), "new_individual": len(new),
                                         "open_group": len(opn)},
            "complete_sector_laurent": g["totals"]["complete_sector"],
            "new_individual_laurent": g["totals"]["new_class"],
            "open_group_laurent": g["totals"]["open_group"],
            "two_word_laurent": g["totals"]["two_word"],
            "open_group_exact_weight5_coefficient_sums": g["open_group_exact_weight5_coefficient_sums"],
            "individually_missing_canonical_weight_by_row": g["individually_missing_canonical_weight_by_row"],
            "finite_shift_from_readding_direct_and_induced_binary64_weights": [str(shift[0]), str(shift[1])],
            "finite_shift_magnitude": str(cabs(shift)),
        }
    summary["endpoints"] = {k: {kk: v[kk] for kk in ("chart", "max_boundary_difference_over_bound")}
                            for k, v in phys["endpoints"].items()}
    summary["two_word_fixture_max_difference"] = phys["two_word_fixture_max_difference"]
    Path(argv[2]).write_text(json.dumps(rows_out, indent=1) + "\n")
    Path(argv[3]).write_text(json.dumps(summary, indent=1) + "\n")


def main():
    m500, mp1, out = sys.argv[1:4]
    out = Path(out)
    t0 = time.perf_counter()
    physical_main([m500, mp1, str(out / "physical.json"), str(out / "scalars.json.gz")])
    t1 = time.perf_counter()
    getcontext().prec = 40
    summary_main([str(out / "physical.json"), m500, str(out / "rows.json"), str(out / "summary.json")])
    getcontext().prec = 70
    print("assembly seconds", t1 - t0, "summary seconds", time.perf_counter() - t1)


if __name__ == "__main__":
    main()
