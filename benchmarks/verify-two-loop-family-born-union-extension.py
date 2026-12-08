"""Portable replay of the union-membership extension of the 925-request Born-projected sharing.

    python -B -I benchmarks/verify-two-loop-family-born-union-extension.py [--fixture F] [--base B]

Standard library only.  Reads the extension fixture and the untouched b02333de 925-request fixture and
  1. checks that the extension's base925 requests, weights and kernels equal the b02333de fixture exactly,
  2. checks that all request sets are disjoint and that each request's graph label is exactly the set of
     graphs with a nonzero Born weight on it (union membership per actual graph),
  3. recontracts every (set, graph) in exact rationals and compares with the stored series,
  4. prints the physical increments per set, graph and flavour, the per-flavour 925 + increments totals,
     and the signed sensitivities (D0496 full c(eps+1)(eps+2) spin-fit variation, planar colour-fit residual,
     five-line s0 - s4),
  5. runs sign / label negative controls: each corrupted copy must be rejected by the same checks.
"""
import argparse
import gzip
import hashlib
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "benchmarks/two-loop-family-born-union-extension-fixture.json.gz"
CENSUS = ROOT / "benchmarks/two-loop-family-born-union-extension-census.json.gz"
RECEIPT = ROOT / "benchmarks/two-loop-family-born-union-extension.json"
BASE = ROOT / "benchmarks/two-loop-family-sharing-common-born-fixture.json.gz"
GRAPHS = ("D0934", "D0938", "D0937", "D0939", "D0496")
PLANAR = ("D0934", "D0938")
EULER = 0.57721566490153286061


def q(s):
    return Fraction(s)


def cq(pair):
    return (q(pair[0]), q(pair[1]))


def contract(weights, kernels, orders):
    out = {o: (Fraction(0), Fraction(0)) for o in orders}
    for key, n in weights.items():
        k = kernels[key]
        for o in orders:
            re, im = out[o]
            for e, (a, b) in enumerate(n):
                kv = k.get(o - e)
                if kv is not None and (a or b):
                    re += a * kv[0] - b * kv[1]
                    im += a * kv[1] + b * kv[0]
            out[o] = (re, im)
    return out


def add(x, y, c=1):
    return {o: (x[o][0] + c * y[o][0], x[o][1] + c * y[o][1]) for o in x}


def twice_real(series, mt):
    f = 2 / ((16 * math.pi ** 2) ** 2 * mt)
    return {o: f * float(z[1]) for o, z in series.items()}


def finite(raw):
    return math.fsum(v * (2 * EULER) ** (-o) / math.factorial(-o) for o, v in raw.items() if o <= 0)


class Data:
    def __init__(self, fx):
        self.fx = fx
        self.orders = fx["orders"]
        self.mt = fx["top_mass_GeV"]
        self.flavours = fx["flavour_blocks"]
        self.sets = fx["sets"]
        self.req = {}
        for r in fx["requests"]:
            key = (r["target"], tuple(r["word"]))
            if key in self.req:
                raise ValueError(f"request {key} appears twice")
            self.req[key] = r
        self.K = {k: {int(o): cq(v) for o, v in r["kernel"].items()} for k, r in self.req.items()}
        self.K0 = {k: {int(o): cq(v) for o, v in r["kernel_s0"].items()} for k, r in self.req.items() if "kernel_s0" in r}
        self.W = {n: {k: [cq(z) for z in r["born_weights"][n]] for k, r in self.req.items() if n in r["born_weights"]}
                  for n in GRAPHS}

    def subset(self, s, w):
        return {k: v for k, v in w.items() if self.req[k]["set"] == s}


def check_structure(d, base):
    """Disjointness, set labels, union-membership graph labels, and equality with the b02333de 925."""
    errors = []
    for k, r in d.req.items():
        if r["set"] not in d.sets:
            errors.append(f"{k}: unknown set {r['set']}")
        nz = [n for n in GRAPHS if n in r["born_weights"] and any(q(x) for z in r["born_weights"][n] for x in z)]
        if "+".join(nz) != r["graphs"]:
            errors.append(f"{k}: graph label {r['graphs']} != nonzero-weight graphs {'+'.join(nz)}")
    bset = {(r["target"], tuple(r["word"])): r for r in base["requests"]}
    mine = {k for k, r in d.req.items() if r["set"] == "base925"}
    if mine != set(bset):
        errors.append(f"base925 set differs from b02333de ({len(mine)} vs {len(bset)})")
    for k, r in d.req.items():
        if r["set"] != "base925" and k in bset:
            errors.append(f"{k}: increment request already in the b02333de 925 (double count)")
    for k in mine & set(bset):
        b = bset[k]
        if {int(o): cq(v) for o, v in b["kernel"].items()} != d.K[k]:
            errors.append(f"{k}: kernel differs from b02333de")
        bw = {n: [cq(z) for z in v] for n, v in b["born_weights"].items()}
        if bw != {n: d.W[n][k] for n in GRAPHS if k in d.W[n]}:
            errors.append(f"{k}: weights differ from b02333de")
    return errors


def recontract(d):
    out = {}
    for s in d.sets:
        out[s] = {n: contract(d.subset(s, d.W[n]), d.K, d.orders) for n in GRAPHS}
    return out


def check_values(d, base, got):
    errors = []
    exp = d.fx["expected"]
    for s in d.sets:
        for n in GRAPHS:
            e = {int(o): cq(v) for o, v in exp[s][n].items()}
            if got[s][n] != e:
                errors.append(f"{s}/{n}: recontracted series differs from stored")
    for fl, names in d.flavours.items():
        b = {o: (Fraction(0), Fraction(0)) for o in d.orders}
        for n in names:
            b = add(b, got["base925"][n])
        e = {int(o): cq(v) for o, v in base["expected"][fl]["raw_series"].items()}
        if b != e:
            errors.append(f"base925 {fl} differs from the b02333de expected series")
    return errors


def check_census(data, census_path):
    payload = gzip.decompress(census_path.read_bytes())
    reference = json.loads(RECEIPT.read_bytes())["census"]
    if hashlib.sha256(payload).hexdigest() != reference["logical_sha256"]:
        raise ValueError("The full request census differs from the recorded calculation")
    census = json.loads(payload)
    if census["columns"] != ["chart", "word", "lines", "mask", "graphs", "set"]:
        raise ValueError("Unexpected census columns")
    indexed = {}
    evaluated = set()
    for chart, word, lines, mask, graphs, group in census["rows"]:
        key = (chart, tuple(word))
        computed_mask = sum(1 << i for i, power in enumerate(word[:8]) if power > 0)
        if key in indexed or mask != computed_mask or lines != mask.bit_count():
            raise ValueError(f"Invalid request or line count at {key}")
        indexed[key] = graphs
        if group not in data.sets:
            if group != "scaleless" and not group.startswith("no_kernel:"):
                raise ValueError(f"Unknown request class {group}")
            continue
        row = data.req.get(key)
        if row is None or (row["set"], row["graphs"], row["mask"]) != (group, graphs, mask):
            raise ValueError(f"Full census and physical input differ at {key}")
        evaluated.add(key)
    if len(indexed) != reference["union_requests"] or evaluated != set(data.req):
        raise ValueError("The full census omits requests")
    return len(indexed)


def check_five_line_sources(data):
    sources = json.loads(RECEIPT.read_text())["checks"]["five_line_tables"]
    checks = 0
    for mask in (87, 213):
        name = f"S{mask}"
        entry = sources[name]
        path = ROOT / entry["file"]
        manifest = json.loads((ROOT / entry["pinned_by"]).read_text())
        pinned = (manifest["intermediate_sha256"]["scalars-500.json.gz"] if mask == 213
                  else manifest["fixture_sha256"][path.name])
        packed = path.read_bytes()
        if hashlib.sha256(packed).hexdigest() != pinned or entry["sha256"] != pinned:
            raise ValueError(f"Source digest differs for {name}")
        table = json.loads(gzip.decompress(packed))
        rows = {tuple(row["word"]): row for row in table["words"]}
        keys = [key for key, req in data.req.items() if req["set"] == f"E5_sector{mask}_induced_table"]
        if len(rows) != len(table["words"]) or len(rows) != entry["words"] or len(keys) != 63:
            raise ValueError(f"Incomplete scalar table or projection in {name}")
        for key in keys:
            if data.req[key]["kernel_source"] != name:
                raise ValueError(f"Different scalar source for {key}")
            for boundary, kernels in (("s4", data.K), ("s0", data.K0)):
                expected = dict(zip(table["scalar_orders"], map(cq, rows[key[1]][boundary]["laurent"]), strict=True))
                if kernels[key] != expected:
                    raise ValueError(f"{boundary} Laurent coefficients differ for {key}")
                checks += len(expected)
    return checks


def benchmark_contraction(data, repeats):
    """Time both complete routes from decoded graph weights and kernels, checking exact equality."""
    times = {"separate": [], "collection_and_contraction": []}
    for _ in range(repeats):
        start = time.perf_counter()
        separate = {}
        for flavour, graphs in data.flavours.items():
            result = {order: (0, 0) for order in data.orders}
            for graph in graphs:
                result = add(result, contract(data.W[graph], data.K, data.orders))
            separate[flavour] = result
        times["separate"].append(time.perf_counter() - start)

        start = time.perf_counter()
        combined = {}
        for flavour, graphs in data.flavours.items():
            weights = {}
            for graph in graphs:
                for key, terms in data.W[graph].items():
                    if key not in weights:
                        weights[key] = terms
                    else:
                        weights[key] = [(a + c, b + d) for (a, b), (c, d) in zip(weights[key], terms, strict=True)]
            combined[flavour] = contract(weights, data.K, data.orders)
        times["collection_and_contraction"].append(time.perf_counter() - start)
        if combined != separate:
            raise ValueError("Collected and separate amplitudes differ in the timing run")
    return times


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fixture", type=Path, default=FIXTURE)
    ap.add_argument("--base", type=Path, default=BASE)
    ap.add_argument("--census", type=Path, default=CENSUS)
    ap.add_argument("--benchmark", action="store_true", help="Time three complete in-memory contractions per route")
    a = ap.parse_args()
    raw = gzip.decompress(a.fixture.read_bytes())
    fx = json.loads(raw)
    base_bytes = a.base.read_bytes()
    base = json.loads(gzip.decompress(base_bytes))
    if hashlib.sha256(base_bytes).hexdigest() != fx["base"]["fixture_sha256"]:
        raise SystemExit("b02333de fixture on disk differs from the one the extension was built on")
    d = Data(fx)
    census_size = check_census(d, a.census)
    source_checks = check_five_line_sources(d)
    errs = check_structure(d, base)
    got = recontract(d)
    errs += check_values(d, base, got)
    if errs:
        raise SystemExit("FAILED:\n" + "\n".join(errs[:20]))
    O = d.orders
    zero = {o: (Fraction(0), Fraction(0)) for o in O}

    def phys(series):
        tr = twice_real(series, d.mt)
        return {"raw_by_order": {str(o): tr[o] for o in O}, "finite_e2gammaE": finite(tr)}

    report = {"full_census_requests": census_size, "fixture_logical_sha256": hashlib.sha256(raw).hexdigest(), "requests": len(d.req),
              "five_line_complex_source_coefficients": source_checks,
              "by_set": {}, "per_flavour": {}, "sensitivities": {}, "negative_controls": {}}
    if a.benchmark:
        report["in_memory_contraction_seconds"] = benchmark_contraction(d, 3)
    for s in d.sets:
        e = {"requests": sum(1 for r in d.req.values() if r["set"] == s), "by_graph": {}, "by_flavour": {}}
        for n in GRAPHS:
            e["by_graph"][n] = phys(got[s][n])["finite_e2gammaE"]
        for fl, names in d.flavours.items():
            v = zero
            for n in names:
                v = add(v, got[s][n])
            e["by_flavour"][fl] = phys(v)
        report["by_set"][s] = e
    for fl, names in d.flavours.items():
        b, inc = zero, zero
        for n in names:
            b = add(b, got["base925"][n])
            for s in d.sets[1:]:
                inc = add(inc, got[s][n])
        new, known = zero, zero
        for n in names:
            for s in d.sets[1:]:
                if d.fx["overlap_ledger"][s][n] is None:
                    new = add(new, got[s][n])
                else:
                    known = add(known, got[s][n])
        report["per_flavour"][fl] = {
            "base925": phys(b), "increments": phys(inc), "total": phys(add(b, inc)),
            "increments_not_in_any_earlier_record": phys(new),
            "increments_already_in_earlier_records": phys(known),
            "new_cells": [[s, n] for s in d.sets[1:] for n in names if d.fx["overlap_ledger"][s][n] is None
                          and any(r["set"] == s and n in r["born_weights"] for r in d.req.values())]}
        if add(new, known) != inc:
            raise SystemExit("ledger split is not exhaustive")

    # signed sensitivities, recomputed from the stored variation weights
    for s in d.sets:
        sub = {k: r for k, r in d.req.items() if r["set"] == s}
        var = {k: [cq(z) for z in r["D0496_spin_fit_variation"]] for k, r in sub.items() if "D0496_spin_fit_variation" in r}
        sens = {"D0496_full_spin_fit_variation_finite_e2g": finite(twice_real(contract(var, d.K, O), d.mt))}
        for n in PLANAR:
            alt = {k: [cq(z) for z in r["planar_colour_alt_weights"][n]] for k, r in sub.items()
                   if n in r.get("planar_colour_alt_weights", {})}
            dv = add(contract(alt, d.K, O), contract({k: d.W[n][k] for k in sub if k in d.W[n]}, d.K, O), -1)
            sens[f"{n}_colour_fit_residual_finite_e2g"] = finite(twice_real(dv, d.mt))
        if any(k in d.K0 for k in sub):
            for fl, names in d.flavours.items():
                w = {}
                for n in names:
                    for k in sub:
                        if k in d.W[n] and k in d.K0:
                            x = w.get(k, [(Fraction(0), Fraction(0))] * 2)
                            w[k] = [(x[i][0] + d.W[n][k][i][0], x[i][1] + d.W[n][k][i][1]) for i in range(2)]
                dv = add(contract(w, d.K0, O), contract(w, d.K, O), -1)
                sens[f"{fl}_s0_minus_s4_finite_e2g"] = finite(twice_real(dv, d.mt))
        report["sensitivities"][s] = sens

    # negative controls: corrupted copies must be rejected
    nc = report["negative_controls"]
    inc_key = next(k for k, r in d.req.items() if r["set"] != "base925" and "D0934" in r["born_weights"])
    # (1) sign flip of one planar weight
    bad = json.loads(raw)
    for r in bad["requests"]:
        if (r["target"], tuple(r["word"])) == inc_key:
            r["born_weights"]["D0934"] = [[str(-q(x)) for x in z] for z in r["born_weights"]["D0934"]]
    db = Data(bad)
    nc["sign_flip_of_one_D0934_weight_rejected"] = bool(check_values(db, base, recontract(db)))
    # (2) graph label without D0496 on a request D0496 needs (the audit's mislabelled classes)
    k96 = next(k for k, r in d.req.items() if "D0496" in r["graphs"] and "D0934" in r["graphs"] and r["set"] != "base925")
    bad = json.loads(raw)
    for r in bad["requests"]:
        if (r["target"], tuple(r["word"])) == k96:
            r["graphs"] = "+".join(g for g in r["graphs"].split("+") if g != "D0496")
    nc["D0496_dropped_from_union_label_rejected"] = bool(check_structure(Data(bad), base))
    # (3) a b02333de request relabelled as an increment (double counting)
    bad = json.loads(raw)
    next(r for r in bad["requests"] if r["set"] == "base925")["set"] = "E4_direct_four_line"
    nc["base_request_moved_into_increment_rejected"] = bool(check_structure(Data(bad), base))
    # (4) flavour relabel: D0496 counted as n_l^1 shifts n_l^1 by exactly its block (so a mislabel is visible)
    tot1 = zero
    for n in d.flavours["n_l^1"]:
        for s in d.sets:
            tot1 = add(tot1, got[s][n])
    t96 = zero
    for s in d.sets:
        t96 = add(t96, got[s]["D0496"])
    shifted = add(tot1, t96)
    nc["D0496_as_n_l^1_shift_equals_block_exactly"] = add(shifted, tot1, -1) == t96
    nc["D0496_as_n_l^1_relative_change_finite"] = abs(finite(twice_real(t96, d.mt)) / finite(twice_real(tot1, d.mt)))
    # (5) two increment kernels swapped
    ks = [k for k, r in d.req.items() if r["set"] == "E4_direct_four_line"][:2]
    bad = json.loads(raw)
    rows = [r for r in bad["requests"] if (r["target"], tuple(r["word"])) in ks]
    rows[0]["kernel"], rows[1]["kernel"] = rows[1]["kernel"], rows[0]["kernel"]
    db = Data(bad)
    nc["two_four_line_kernels_swapped_rejected"] = bool(check_values(db, base, recontract(db)))
    if not all(nc[k] for k in nc if k.endswith("rejected") or k.endswith("exactly")):
        raise SystemExit(f"negative control not detected: {nc}")
    report["all_checks_pass"] = True
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    sys.exit(main())
