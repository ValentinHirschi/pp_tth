"""500 GeV fixed-chart controls of the rank-3 maps: signed Born projections with both T1 boundaries.

For each mask the whole 171-word block is restricted to the archived 500 GeV chart and must equal the
archived fixed-chart map identically in eps.  Exact Born-first kernels K_r = sum_w W_w b_{w,r} are
built from the symbolic objects and from the archived map (they must agree) for both all-spin flavour
projections, n_l^1 = D0937+D0939 per light flavour and n_l^0 = D0496, and folded with the transported
T1 rows from both stored boundaries (s4, s0) on the physical principal sheet.

All numbers are OVERLAPS with the existing fixed-chart result of the mask, never increments.

Per word, 24 dotted words in each mask have eps^-5 kernel terms.  Their isolated finite parts would
need T1 at canonical weight five, which the banks do not contain, so those single-word values are
reported as incomplete together with the exact missing eps^-5 kernel coefficients.  The block kernel
has no such term: the exact sum of these coefficients over the block vanishes, removing any one of the
24 words breaks that, and the truncated per-word finite parts add up to the block value.

usage: python -B physical3.py OUT.json --fixed DIR [--mask 158|94] [--reference data/physical3-reference.json]
"""

import argparse
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

from shared3 import MASKS, PARENT, ROOT_ROW, ROWS, read_json, write_json

sys.path.insert(0, str(PARENT))
from physical import check_radicand, equal_kernels, fixed_map, within_bounds  # noqa: E402  (rank <= 2)

import sector94_158_physical as PH  # noqa: E402
from project_undotted_daughters import interference  # noqa: E402
from sector94_158_weights import load as load_weights  # noqa: E402
from sector213_fast import Prepared  # noqa: E402
from sector213_rational import Laurent  # noqa: E402
from sector213_release_weights import COLUMNS, FLAVOURS  # noqa: E402

import evalobj3  # noqa: E402

BORN = {flavour: fields["Born"] for flavour, fields in FLAVOURS.items()}


def finite(kr, ki, bank, rows, root_values, mt):
    ser = PH.signed(kr, ki, bank, rows, root_values)
    gap = within_bounds(ser)
    values = {b: [PH.text(z) for z in v] for b, (v, _) in ser.items()}
    inter = {b: interference(v, mt) for b, v in values.items()}
    return ser, gap, {
        b: {
            "raw": v["twice_real_raw_measure_GeV_minus2"][-1],
            "exp_2gammaE_eps": v["finite_with_exp_2gammaE_epsilon_GeV_minus2"],
        }
        for b, v in inter.items()
    }


def controls(kr, ki, bank, rows, root_values, labels, mt, base):
    """Conjugated masters and a flipped root, separately for the complex projection and the real Born."""
    z = PH.signed(kr, ki, {"s4": bank["s4"]}, rows, root_values)["s4"][0]
    conj = {"s4": {r: ([c.conjugate() for c in v], e) for r, (v, e) in bank["s4"].items()}}
    flipped = {r: -v if labels[r] else v for r, v in root_values.items()}
    out = {}
    for tag, bk, rv in (("conjugated_masters", conj, root_values), ("flipped_root_sign", {"s4": bank["s4"]}, flipped)):
        variant = PH.signed(kr, ki, bk, rows, rv)["s4"][0]
        sv = interference([PH.text(v) for v in variant], mt)
        out[tag] = {
            "complex_projected_finite_relative_change": mp.nstr(abs(variant[-1] / z[-1] - 1), 9),
            "real_raw_Born_relative_change": mp.nstr(
                abs(mp.mpf(sv["twice_real_raw_measure_GeV_minus2"][-1]) / mp.mpf(base["raw"]) - 1), 9
            ),
            "real_exp_Born_relative_change": mp.nstr(
                abs(mp.mpf(sv["finite_with_exp_2gammaE_epsilon_GeV_minus2"]) / mp.mpf(base["exp_2gammaE_eps"]) - 1), 9
            ),
        }
    # Real and imaginary kernel norms explain why conjugation barely moves the real Born interference.
    nre = sum(abs(s.coeff(k)) for s in kr for k in range(-4, 1))
    nim = sum(abs(s.coeff(k)) for s in ki for k in range(-4, 1))
    out["kernel_L1_norm_re_over_im"] = mp.nstr(mp.mpf(nre.numerator) / nre.denominator / (mp.mpf(nim.numerator) / nim.denominator), 6) if nim else "im kernel zero"
    return out


def run_mask(mask, fixed, weights, reference):
    rows = ROWS[mask]
    chart = list(map(Q, weights["chart"]))
    sec = {}
    t = time.perf_counter()
    block = evalobj3.Block(mask)
    sec["map_load_171_words"] = time.perf_counter() - t
    t = time.perf_counter()
    _, den, archived, labels, map_sha = PH.read_map(fixed / f"map-{mask}-500.json.gz", mask)
    sec["archived_map_read"] = time.perf_counter() - t
    if labels != {r: ROOT_ROW[mask][1] if r == ROOT_ROW[mask][0] else None for r in rows}:
        raise ValueError("archived row/root routing differs")
    t = time.perf_counter()
    restricted = block.restrict(chart[1:], chart[0])
    sec["map_specialisation_500GeV_171_words"] = time.perf_counter() - t
    converted = fixed_map(restricted, den)
    if converted != {w: archived[w] for w in block.words}:
        raise ValueError("500 GeV block differs from the archived map as rational functions of eps")
    bank, bank_sha = PH.load_bank(chart, rows)
    rad = check_radicand(mask, chart)
    roots, root_report = PH.physical_roots(chart, labels.values())
    root_values = {r: roots[label] if label else mp.mpc(1) for r, label in labels.items()}
    selected = [r for r in weights["rows"] if tuple(r[0]) in block.words]
    if len(selected) != len(block.words):
        raise ValueError("Born weights omit a rank-3 word")
    cols = sorted(BORN.values())
    t = time.perf_counter()
    preps = {}
    kernels = {}
    for label, entries in (("object", converted), ("archived_map", {w: archived[w] for w in block.words})):
        preps[label] = Prepared(PH.word_series(entries, den, rows), weights["factors"], len(rows))
        kernels[label], deep = PH.contract(preps[label], selected, block.words, cols)
        if deep:
            raise ValueError("the block kernel needs canonical weight five")
    if not equal_kernels(kernels["object"], kernels["archived_map"]):
        raise ValueError("block Born kernels differ from the archived map")
    sec["exact_block_kernels_object_and_archived"] = time.perf_counter() - t
    t = time.perf_counter()
    block_out = {}
    for flavour, col in BORN.items():
        kr, ki = kernels["object"][col]
        mt = weights["mt_GeV"] if flavour.startswith("n_l^1") else weights["mt_GeV_D0496"]
        ser, gap, fin = finite(kr, ki, bank, rows, root_values, mt)
        block_out[flavour] = {
            "column": COLUMNS[col],
            "finite_Born_GeV^-2": fin,
            "complex_orders_-4_to_0": {b: [PH.text(z) for z in v] for b, (v, _) in ser.items()},
            "s4_s0_max_abs_gap_all_orders": mp.nstr(gap, 8),
            "combined_L1_bound_each_order": [mp.nstr(a + b, 8) for a, b in zip(ser["s4"][1], ser["s0"][1])],
            "controls": controls(kr, ki, bank, rows, root_values, labels, mt, fin["s4"]),
            "top_mass_GeV_binary64_exact": str(Q(mt)),
            "relative_change_of_Born_measure_if_mt_were_1733/10": str(Q(mt) / Q(1733, 10) - 1),
        }
    sec["fold_block_both_boundaries_and_controls"] = time.perf_counter() - t

    # Single words: truncated finite parts and the exact eps^-5 kernel coefficients they omit.
    t = time.perf_counter()
    prep = preps["object"]
    per_word, deep_sum, deep_by_word = {}, {}, {}
    sums = {f: {"s4": mp.mpf(0), "s0": mp.mpf(0)} for f in BORN}
    for w in sorted(block.words):
        ker, deep = PH.contract(prep, selected, {w}, cols)
        rec = {"finite_Born_GeV^-2": {}, "complete": not deep}
        for flavour, col in BORN.items():
            kr, ki = ker[col]
            mt = weights["mt_GeV"] if flavour.startswith("n_l^1") else weights["mt_GeV_D0496"]
            _, _, fin = finite(kr, ki, bank, rows, root_values, mt)
            rec["finite_Born_GeV^-2"][flavour] = {b: v["raw"] for b, v in fin.items()}
            for b in ("s4", "s0"):
                sums[flavour][b] += mp.mpf(fin[b]["raw"])
        if deep:
            missing = []
            for (c, part, ri), coeffs in sorted(deep.items()):
                for k, v in coeffs.items():
                    key = (c, part, rows[ri], k)
                    deep_sum[key] = deep_sum.get(key, Q(0)) + v
                    deep_by_word.setdefault(w, {})[key] = v
                    if v:
                        missing.append(
                            {"column": COLUMNS[c], "part": part, "row": rows[ri], "eps_power": k, "kernel_coefficient": str(v)}
                        )
            rec["missing_input"] = "the weight-five (eps^5) coefficient of the canonical T1 rows, absent from both banks"
            rec["omitted_kernel_terms"] = missing
        per_word[str(list(w))] = rec
    sec["single_word_kernels_and_folds"] = time.perf_counter() - t
    deep_words = sorted(deep_by_word)
    residual = {k: v for k, v in deep_sum.items() if v}
    drop_one = {}
    for w in deep_words:
        left = {k: deep_sum[k] - deep_by_word[w].get(k, 0) for k in deep_sum}
        drop_one[str(list(w))] = sum(1 for v in left.values() if v)
    sum_gap = {
        f: {b: mp.nstr(abs(sums[f][b] - mp.mpf(block_out[f]["finite_Born_GeV^-2"][b]["raw"])), 6) for b in ("s4", "s0")}
        for f in BORN
    }
    cancellation = {
        "words_with_eps^-5_kernel_terms": len(deep_words),
        "words": [list(w) for w in deep_words],
        "rows_carrying_eps^-5_terms": sorted({k[2] for d in deep_by_word.values() for k in d}),
        "exact_sum_over_block_nonzero_coefficients": len(residual),
        "nonzero_coefficients_after_dropping_each_single_word": drop_one,
        "sum_of_truncated_single_word_finite_parts_minus_block_value": sum_gap,
    }
    if residual or not deep_words or not all(drop_one.values()):
        raise ValueError("eps^-5 kernel terms do not cancel in the block as expected")
    out = {
        "words": len(block.words),
        "entries": len(block.keys),
        "archived_map_sha256": map_sha,
        "T1_bank_sha256": bank_sha,
        "roots": root_report,
        "root_row": ROOT_ROW[mask],
        "radicand_at_500GeV": str(rad),
        "chart_h_s_t13_t14_t23_t24": list(map(str, chart)),
        "block_identical_to_archived_map_in_eps": True,
        "block_kernels_identical_to_archived_map": True,
        "block": block_out,
        "weight5_cancellation": cancellation,
        "single_words": per_word,
        "seconds": sec,
        "note": "overlap with the existing fixed-chart result of this mask; not an increment",
    }
    if reference:
        ref = reference[str(mask)]
        for f in BORN:
            for b in ("s4", "s0"):
                for form in ("raw", "exp_2gammaE_eps"):
                    a, r = mp.mpf(block_out[f]["finite_Born_GeV^-2"][b][form]), mp.mpf(ref[f][b][form])
                    if abs(a - r) > mp.mpf("1e-33") * max(1, abs(r)):
                        raise ValueError(f"block finite part differs from the reference: {mask} {f} {b} {form}")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("--fixed", required=True, type=Path)
    ap.add_argument("--mask", type=int, choices=MASKS, action="append")
    ap.add_argument("--reference", type=Path)
    a = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    reference = read_json(a.reference) if a.reference else None
    t0 = time.perf_counter()
    weights = load_weights(a.fixed / "weights.json.gz")
    report = {
        "schema": "ttH-rank3-physical-500GeV-v1",
        "convention": "2 Re[-i S/((16 pi^2)^2 m_t)] in GeV^-2; exp form multiplies the Laurent series by exp(2 gamma_E eps)",
        "weights_load_seconds": time.perf_counter() - t0,
        "masks": {},
    }
    for mask in a.mask or MASKS:
        report["masks"][str(mask)] = run_mask(mask, a.fixed, weights, reference)
        write_json(a.out, report)
        print(f"mask {mask}: block equal to archived map, kernels equal, both boundaries within bounds", flush=True)
    report["passed"] = True
    report["seconds"] = time.perf_counter() - t0
    write_json(a.out, report)


if __name__ == "__main__":
    main()
