"""Compare the sector-151 T1 route with independent archived lower-sector scalars.

Native subsectors of 151 that have independent evaluations (no T1 basis used):
  * sector 149 {A,C} (+ bubble): 394 dotted tensor words, Euler/Appell
    evaluations, orders eps^-4..eps^1, at 500 GeV and paper1
    (reduction/fixtures/two-loop-gg-sector149-scalar-points.json.gz).  In the
    sector-151 family these reduce onto T1 rows 7, 8, 17.
  * low-sector kernels of the direct D0937/D0496 words (light_box_direct):
    mask 23 {A,N} (massless fractional triangle, T1 row 20), mask 149 {A,C}
    (row 17), mask 150 {N,C} (reduces onto the bubble rows 7, 8; 36 words
    each) and the three-line bubble mask 148 {C} (rows 7, 8; 9 words), orders
    eps^-2..eps^0 at 500 GeV.
Negative controls: a wrong sqrtG4 sheet, wrong row-20/17 insertions and a
wrong row-8 sign must each be caught by the corresponding comparison.
"""

import argparse
import gzip
import json
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

import sector151_family  # noqa: F401  (aliases sector87_family)
import sector151_evaluate as ev
import sector151_weights  # noqa: F401
from sector151_family import ROOT, mask
from sector151_masters import BOX_ROW, KNOWN, ORDER
from sector213_rational import Laurent
from sector151_scalars import BANKS, tables_doc

FIXTURE149 = ROOT / "reduction/fixtures/two-loop-gg-sector149-scalar-points.json.gz"
FOUR_MASKS = {23: 4, 149: 4, 150: 4, 148: 3}  # mask -> number of lines
T1_PHYSICAL = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"


def series_for(chart, words, bank, doc, row_patch=None, root_sign=1):
    original = ev.row_terms
    if row_patch:
        def patched(c):
            rows = original(c)
            return row_patch(rows)
        ev.row_terms = patched
    try:
        red = ev.Reduction(chart, doc)
    finally:
        ev.row_terms = original
    rv, _ = ev.row_roots(chart)
    rv = dict(rv)
    rv[BOX_ROW] = rv[BOX_ROW] * root_sign
    out = {}
    for w in words:
        ser, known = ev.scalar_series(red.word_series(w), bank, rv, 1)
        if known < 1:
            raise ValueError("scalar depth below eps^1")
        out[w] = {b: ([mp.mpc(0)] * (lo + 4) + vals, [mp.mpf(0)] * (lo + 4) + errs) for b, (lo, vals, errs) in ser.items()}
    return out


def compare149(mine, refs):
    stats = {}
    ok = True
    for b in ("s4", "s0"):
        worst, ratio, n = mp.mpf(0), mp.mpf(0), 0
        for w, ref in refs.items():
            vals, errs = mine[w][b]
            for a, z, e in zip(vals, ref, errs, strict=True):
                gap = abs(a - z)
                allow = e + mp.mpf("1e-36") * max(1, abs(z))
                ok &= gap <= allow
                worst = max(worst, gap / max(1, abs(z)))
                ratio = max(ratio, gap / allow)
                n += 1
        stats[b] = {"comparisons": n, "max_scaled_difference": mp.nstr(worst, 6), "max_fraction_of_allowance": mp.nstr(ratio, 6)}
    return ok, stats


def compare_four(mine, kern, tol):
    """Orders -4,-3 must vanish; -2..0 must agree with the kernel within tol (relative to the word scale)."""
    worst = mp.mpf(0)
    lead = mp.mpf(0)
    for w, ref in kern.items():
        vals, _ = mine[w]["s4"]
        scale = max(1, max(abs(z) for z in ref))
        lead = max(lead, max(abs(vals[0]), abs(vals[1])) / scale)
        for a, z in zip(vals[2:5], ref, strict=True):
            worst = max(worst, abs(a - mp.mpc(z)) / scale)
    return worst <= tol and lead <= tol, {"max_scaled_difference_orders_-2..0": mp.nstr(worst, 6), "max_scaled_orders_-4_-3": mp.nstr(lead, 6)}


def known_gap(mine, chart):
    pub = json.loads(T1_PHYSICAL.read_bytes())["points"]["500_GeV"]
    if pub["native_chart"] != chart:
        raise ValueError("published kernels use another event")
    gap = mp.mpf(0)
    for r in pub["two_boundary_scalar_integrals"]:
        w = tuple(r["word"])
        if w not in KNOWN:
            continue
        vals, _ = mine[w]["s4"]
        for k, z in zip(range(r["first_order"], r["last_order"] + 1), r["s4"]):
            gap = max(gap, abs(vals[k + 4] - mp.mpc(*z)) / max(1, abs(mp.mpc(*z))))
    return gap


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    report = {}
    fx = json.loads(gzip.decompress(FIXTURE149.read_bytes()))
    four_words = {}
    for point in ("500_GeV", "fixed_mass_paper1"):
        t0 = time.perf_counter()
        doc149 = fx[point]
        chart = doc149["chart"]
        if json.loads(BANKS[point].read_bytes())["native_event"]["coordinates"] != chart or doc149["scalar_orders"] != list(range(-4, 2)):
            raise ValueError(f"fixture and T1 bank differ at {point}")
        refs = {tuple(r["word"]): [mp.mpc(*z) for z in r["laurent"]] for r in doc149["words"]}
        if any(mask(w) != 149 for w in refs) or doc149["sector"] != 149:
            raise ValueError("unexpected sector in the sector-149 fixture")
        kern = {}
        if point == "500_GeV":
            from light_box_direct import low_sector_kernels

            _, K = low_sector_kernels(chart)
            kern = {m: {w: v for w, v in K[n].items() if mask(w) == m} for m, n in FOUR_MASKS.items()}
            four_words = {m: len(v) for m, v in kern.items()}
        words = sorted(set(refs) | set().union(*(set(v) for v in kern.values())) | set(KNOWN))
        doc = tables_doc(chart, words, args.workers)
        bank, _ = ev.load_bank(BANKS[point], chart)
        t1 = time.perf_counter()
        mine = series_for(chart, words, bank, doc)
        ok, stats149 = compare149(mine, refs)
        if not ok:
            raise ValueError(f"sector-149 fixture disagrees at {point}: {stats149}")
        entry = {"sector149_words": len(refs), "sector149": stats149, "tables_seconds": t1 - t0}
        if kern:
            tol = mp.mpf("1e-12")
            entry["four_line_kernels"] = {}
            for m, k in kern.items():
                ok, st = compare_four(mine, k, tol)
                if not ok:
                    raise ValueError(f"four-line mask {m} disagrees: {st}")
                entry["four_line_kernels"][str(m)] = {"words": len(k), **st, "tolerance": "1e-12"}
            kg = known_gap(mine, chart)
            entry["known_corners_vs_published_scaled"] = mp.nstr(kg, 6)
            # Negative controls: each wrong ingredient must be caught.
            controls = {}

            def bump(row, factor_poly):
                def patch(rows):
                    rows = dict(rows)
                    root, terms = rows[row]
                    rows[row] = (root, [(factor_poly(p), w) for p, w in terms])
                    return rows

                return patch

            wrong = {
                "sqrtG4_on_negative_sheet": dict(root_sign=-1),
                "row20_(1-3ep)_replaced_by_(1-ep)": dict(row_patch=bump(20, lambda p: [Q(0), Q(0), Q(1), Q(-3), Q(2)])),
                "row17_kinematic_factor_times_(1+1e-6)": dict(row_patch=bump(17, lambda p: [x * Q(1000001, 1000000) for x in p])),
                "row8_second_term_sign_flipped": dict(
                    row_patch=lambda rows: {**rows, 8: (rows[8][0], [rows[8][1][0], ([-x for x in rows[8][1][1][0]], rows[8][1][1][1])])}
                ),
            }
            for name, kw in wrong.items():
                bad = series_for(chart, words, bank, doc, **kw)
                caught = []
                if not compare149(bad, refs)[0]:
                    caught.append("sector149_fixture")
                for m, k in kern.items():
                    if not compare_four(bad, k, tol)[0]:
                        caught.append(f"four_line_mask_{m}")
                if known_gap(bad, chart) > mp.mpf("1e-30"):
                    caught.append("published_T1_corner_kernels")
                if not caught:
                    raise ValueError(f"negative control {name} was not detected")
                controls[name] = caught
            entry["negative_controls_caught_by"] = controls
        entry["seconds"] = time.perf_counter() - t0
        report[point] = entry
        print(json.dumps({point: entry}, indent=1), flush=True)
    report["four_line_word_counts"] = {str(k): v for k, v in four_words.items()}
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
