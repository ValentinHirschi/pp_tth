"""Sector-213 words against the independent five-line black box (mask 213).

For both endpoints (500_GeV, fixed_mass_paper1) and both T1 boundaries (s4, s0):
  1. the reduction tables of that chart (sector213_tables.py, the one raw
     reduction route) give each of the 10 reference words through the deepest
     reference order (eps^2 for the weight-two double dot) where the canonical
     depth allows it;
  2. the 571-word scalar files of the release (sector213_scalars.py, eps^-4..1)
     must equal these deeper series on every shared order;
  3. producer files in the checker layout, compared with --rel 0 (reference
     tolerance only) by sector213_blackbox_reference.py (the black box's
     check_blackbox.py logic on the pinned mask-213 reference):
     s4 values against 'value'; s0 values against 's0_value' with the same
     per-entry tolerance; every mask-213 reference entry must be checked
     (2 endpoints x 2 boundaries x 50 entries = 200 strict comparisons);
  4. orders: per word, producer orders, reference orders, overlap, and producer
     orders outside the reference (must be zero to the reference tolerance);
  5. negative checks: mutated producer files that must fail at --rel 0.
"""

import argparse
import gzip
import hashlib
import json
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

from sector213_evaluate import load_bank, row_roots, scalar_series
from sector213_family import ROOT
from sector213_rational import Laurent
from sector213_scalars import BANKS
from sector213_evaluate import Reduction
from sector213_pinned import load as load_pinned, pinned_sha256
import sector213_blackbox_reference

POINTS = ("500_GeV", "fixed_mass_paper1")
TAG = {"500_GeV": "500", "fixed_mass_paper1": "paper1"}


def load_checker():
    return sector213_blackbox_reference


def text(z):
    return [mp.nstr(z.real, 40), mp.nstr(z.imag, 40)]


def producer(point, words, series, b, mutate=None):
    out = []
    for w in words:
        lo, vals = series[w][b]
        orders = list(range(lo, lo + len(vals)))
        vals = list(vals)
        if mutate:
            orders, vals = mutate(w, orders, vals)
        out.append({"word": list(w), "orders": orders, "laurent": [text(z) for z in vals]})
    return {"point": point, "words": out}


def compare_s0(chk, doc):
    """Same entry test as check_blackbox.compare, against the reference s0 values."""
    ref = chk.load_reference(doc["point"])
    prod = chk.producer_entries(doc)
    checked, failed, worst = 0, 0, 0.0
    for w in ref["words"]:
        if w["mask"] != 213:
            continue
        scale = max(abs(complex(*map(float, e["s0_value"]))) for e in w["entries"])
        for e in w["entries"]:
            k = (tuple(w["word"]), e["order"])
            if k not in prod:
                continue
            d = chk.absdiff(prod[k], (Q(e["s0_value"][0]), Q(e["s0_value"][1])))
            allowed = float(e["tolerance"]) + 0.0 * scale
            checked += 1
            worst = max(worst, d / allowed)
            failed += d > allowed
    return {"entries_checked": checked, "entries_failed": failed, "max_difference_over_allowed": worst}


def mutations(point, other_series):
    def conj(w, o, v):
        return o, [z.conjugate() for z in v]

    def exp_gamma(w, o, v):
        # multiply by exp(2 gamma_E eps) = sum (2 gamma_E)^k eps^k / k!
        c = [(2 * mp.euler) ** k / mp.factorial(k) for k in range(len(v))]
        return o, [mp.fsum(c[k] * v[i - k] for k in range(i + 1)) for i in range(len(v))]

    swap = {(1, 0, 2, 0, 1, 0, 1, 1, 0, -1, 0): (1, 0, 1, 0, 2, 0, 1, 1, 0, -1, 0)}
    swap |= {b: a for a, b in swap.items()}

    def dot_moved(w, o, v):
        if w in swap:
            lo, vals = other_series["self"][swap[w]]
            return list(range(lo, lo + len(vals))), list(vals)
        return o, v

    def other_point(w, o, v):
        lo, vals = other_series["other"][w]
        return list(range(lo, lo + len(vals))), list(vals)

    def rel_1e15(w, o, v):
        if w == (1, 0, 1, 0, 1, 0, 1, 1, 0, 0, -1):
            return o, [z * (1 + mp.mpf("1e-15")) for z in v]
        return o, v

    def order_shift(w, o, v):
        return [n + 1 for n in o], v

    def isp_sign(w, o, v):
        return (o, [-z for z in v]) if sum(-x for x in w[8:] if x < 0) % 2 else (o, v)

    return {
        "threshold_conjugate": conj,
        "exp_2gammaE_eps_measure": exp_gamma,
        "dot_moved_slot2_slot4_with_ISP": dot_moved,
        "other_endpoint_values": other_point,
        "one_word_relative_1e-15": rel_1e15,
        "orders_shifted_by_one": order_shift,
        "odd_ISP_power_sign_flipped": isp_sign,
    }


def run_point(point, tables_path, scalars_path, chk):
    ref = chk.load_reference(point)
    rwords = [w for w in ref["words"] if w["mask"] == 213]
    words = [tuple(w["word"]) for w in rwords]
    need = {tuple(w["word"]): max(e["order"] for e in w["entries"]) for w in rwords}
    traw = tables_path.read_bytes()
    sdoc = json.loads(gzip.decompress(scalars_path.read_bytes()))
    doc = json.loads(gzip.decompress(traw))
    chart = [Q(x) for x in sdoc["chart"]]
    if [str(x) for x in chart] != [str(Q(x)) for x in ref["chart_h_s_t13_t14_t23_t24"]]:
        raise ValueError(f"{point}: reference and scalar files use different charts")
    if doc.get("point") != point or sdoc["point"] != point or sdoc["reduction_tables_sha256"] != hashlib.sha256(traw).hexdigest():
        raise ValueError(f"{point}: tables and scalars are not of this point or not from the same tables")
    if not set(words) <= {tuple(x["word"]) for x in sdoc["words"]}:
        raise ValueError(f"{point}: a mask-213 reference word is outside the 571-word support")
    t1 = time.perf_counter()
    red = Reduction(chart, doc)
    bank, _ = load_bank(BANKS[point], chart)
    rv, _ = row_roots(chart)
    series, known_to = {}, {}
    for w in words:
        S = red.word_series(w)
        ser, known = scalar_series(S, bank, rv, need[w])
        known_to[w] = known
        series[w] = {b: (lo, vals) for b, (lo, vals, _) in ser.items()}
    t2 = time.perf_counter()
    # The release's scalar files equal the deeper series on all shared orders.
    stored = {tuple(x["word"]): x for x in sdoc["words"]}
    reuse_gap, reuse_n = mp.mpf(0), 0
    for w in words:
        for b in ("s4", "s0"):
            lo, vals = series[w][b]
            for i, z in enumerate(stored[w][b]["laurent"]):
                n = i - 4
                if lo <= n < lo + len(vals):
                    a = mp.mpc(*z)
                    reuse_gap = max(reuse_gap, abs(a - vals[n - lo]) / max(1, abs(vals[n - lo])))
                    reuse_n += 1
    if reuse_gap > mp.mpf("1e-38"):
        raise ValueError(f"{point}: scalar file differs from the deeper series: {reuse_gap}")
    return words, rwords, series, known_to, {
        "series_seconds": t2 - t1,
        "reduction_tables_sha256": hashlib.sha256(traw).hexdigest(),
        "tables_stats": doc["stats"],
        "scalar_file_entries_compared": reuse_n,
        "scalar_file_max_scaled_difference": mp.nstr(reuse_gap, 6),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("workdir", type=Path, help="holds tables-{500,paper1}.json.gz and scalars-{500,paper1}.json.gz")
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--timing", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    chk = load_checker()
    args.outdir.mkdir(parents=True, exist_ok=True)
    report, clock = {}, {}
    data = {}
    t0 = time.perf_counter()
    for point in POINTS:
        data[point] = run_point(point, args.workdir / f"tables-{TAG[point]}.json.gz",
                                args.workdir / f"scalars-{TAG[point]}.json.gz", chk)
    for point, (words, rwords, series, known_to, info) in data.items():
        other = "fixed_mass_paper1" if point == "500_GeV" else "500_GeV"
        clock[point] = {k: info.pop(k) for k in ("series_seconds",)}
        rep = {"tables_and_scalar_file": info, "boundaries": {}, "orders": [], "negative_checks": {}}
        n213 = sum(len(w["entries"]) for w in rwords)
        for b in ("s4", "s0"):
            doc = producer(point, words, series, b)
            path = args.outdir / f"sector213-blackbox-producer-{point}-{b}.json"
            path.write_text(json.dumps(doc, indent=1) + "\n")
            if b == "s4":
                code, r = chk.compare(doc, rel=0.0, quiet=True)
                r = {k: r[k] for k in ("entries_checked", "entries_failed", "max_difference_over_allowed")} | {"exit": code}
            else:
                code, r = chk.compare(doc, rel=0.0, quiet=True)
                r = {"against_s4_reference_value": {k: r[k] for k in ("entries_checked", "entries_failed", "max_difference_over_allowed")} | {"exit": code},
                     "against_s0_reference_value": compare_s0(chk, doc)}
                code = 0 if (code == 0 and r["against_s0_reference_value"]["entries_failed"] == 0) else 1
                r["against_s0_reference_value"]["entries_expected"] = n213
            rep["boundaries"][b] = r | {"producer_file": path.name, "mask213_reference_entries": n213}
            checked = r["entries_checked"] if b == "s4" else r["against_s0_reference_value"]["entries_checked"]
            if code != 0 or checked != n213:
                raise ValueError(f"{point} {b}: black-box comparison failed or incomplete: {r}")
        # Orders: overlap and producer-only orders.
        for w in rwords:
            key = tuple(w["word"])
            ref_orders = [e["order"] for e in w["entries"]]
            tol = {e["order"]: float(e["tolerance"]) for e in w["entries"]}
            lo, vals = series[key]["s4"]
            mine = list(range(lo, lo + len(vals)))
            extra = [n for n in mine if n not in ref_orders]
            extra_max = max((abs(vals[n - lo]) for n in extra), default=mp.mpf(0))
            rep["orders"].append({
                "word": list(key), "label": w["label"], "producer_orders": mine, "reference_orders": ref_orders,
                "overlap": [n for n in mine if n in ref_orders],
                "reference_orders_not_produced": [n for n in ref_orders if n not in mine],
                "producer_only_orders": extra, "producer_only_max_abs": mp.nstr(extra_max, 6),
                "canonical_depth_reaches": known_to[key],
            })
            if [n for n in ref_orders if n not in mine]:
                raise ValueError(f"{point}: reference order not produced for {key}")
            if extra and extra_max > min(tol.values()):
                raise ValueError(f"{point}: nonzero producer-only order for {key}")
        # Negative checks.
        others = {"self": {w: series[w]["s4"] for w in words},
                  "other": {w: data[other][2][w]["s4"] for w in words}}
        for name, f in mutations(point, others).items():
            doc = producer(point, words, series, "s4", mutate=f)
            code, r = chk.compare(doc, rel=0.0, quiet=True)
            rep["negative_checks"][name] = {"exit": code, "entries_checked": r["entries_checked"], "entries_failed": r["entries_failed"],
                                            "max_difference_over_allowed": r["max_difference_over_allowed"]}
            if code == 0:
                raise ValueError(f"{point}: mutation {name} was not rejected")
        report[point] = rep
    pinned = load_pinned()["blackbox"]
    total = sum(r["boundaries"][b]["mask213_reference_entries"] for r in report.values() for b in ("s4", "s0"))
    weight_two = sum(1 for p in POINTS for w in data[p][1] for e in w["entries"] if e["order"] == 2)
    if total != 200 or weight_two != 2:
        raise ValueError(f"expected 200 strict entries incl. the eps^2 double-dot entries, got {total}, {weight_two}")
    if any(len(r["negative_checks"]) != 7 for r in report.values()):
        raise ValueError("expected 7 rejected mutations per endpoint")
    report = {
        "reference": {"pinned_inputs_sha256": pinned_sha256(), "original_sha256": pinned["source_sha256"]},
        "strict_entries_total": total,
        "weight_two_double_dot_entries_eps2": {p: [
            {"word": w["word"], "label": w["label"], "order": e["order"]} for w in data[p][1] for e in w["entries"] if e["order"] == 2
        ] for p in POINTS},
        "points": report,
    }
    clock["total_seconds"] = time.perf_counter() - t0
    (args.outdir / "sector213-blackbox-checks.json").write_text(json.dumps(report, indent=1) + "\n")
    if args.timing:
        args.timing.write_text(json.dumps(clock, indent=1) + "\n")
    print(json.dumps({p: {b: r["boundaries"][b] for b in r["boundaries"]} | {"negative": {k: v["entries_failed"] for k, v in r["negative_checks"].items()}} for p, r in report["points"].items()}, indent=1))
    print(json.dumps(clock))


if __name__ == "__main__":
    main()
