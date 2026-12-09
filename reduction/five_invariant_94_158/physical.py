"""Fold the symbolic block with two existing T1 endpoint banks and 500 GeV Born weights."""

import argparse
import time
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
from unittest.mock import patch

import mpmath as mp

import evalobj
from shared import CHARTS, CORNERS, DATA, ROOT, ROOT_ROW, ROWS, read_json, write_json

# isort: split
import sector94_158_physical as PH
from project_undotted_daughters import interference
from sector94_158_weights import _nonzero
from sector94_158_weights import load as load_weights
from sector126_pinned import load as pinned_basis
from sector126_rows import root_radicands
from sector149_appell import pdivmod
from sector213_fast import Prepared
from sector213_rational import Laurent, pmul, rational_laurent
from sector213_release_weights import COLUMNS, FLAVOURS


def fixed_map(res, common_den):
    """Express every restricted entry in the archived primitive form over the common epsilon denominator."""
    out = {}
    for (w, r), (num, den, kd) in res.items():
        q, rem = pdivmod(list(map(Q, common_den)), list(map(Q, den)))
        if any(rem):
            raise ValueError("a regulator denominator does not divide the archived LCM")
        coeffs = [c / kd for c in pmul(num, q)]
        d = lcm(*(c.denominator for c in coeffs))
        ints = [int(c * d) for c in coeffs]
        g = gcd(d, *ints)
        out.setdefault(w, {})[r] = ([v // g for v in ints], d // g)
    return out


def equal_kernels(first, second):
    for col in first:
        for parts in zip(first[col], second[col], strict=True):
            for a, b in zip(*parts, strict=True):
                if (a.v, a.prec, a.c) != (b.v, b.prec, b.c):
                    return False
    return True


def within_bounds(series):
    """Check every Laurent order and return the largest observed absolute difference."""
    largest = mp.mpf(0)
    for a, ea, b, eb in zip(*series["s4"], *series["s0"], strict=True):
        diff = abs(a - b)
        if diff > ea + eb + mp.mpf("1e-45"):
            raise ValueError("s4/s0 endpoint values exceed their combined propagated error")
        largest = max(largest, diff)
    return largest


def close(a, b, tolerance):
    if abs(a - b) > tolerance * max(1, abs(b)):
        raise ValueError(f"endpoint scalar differs from reference: {a} vs {b}")


def check_radicand(mask, chart):
    label = ROOT_ROW[mask][1]
    _, s, t13, t14, t23, t24 = chart
    a, b = (t14, t24) if mask == 94 else (t13, t23)
    lam = (a + b - 2) ** 2 - 4 * s
    rad = root_radicands(pinned_basis(), chart)[label]
    if rad != lam:
        raise ValueError(f"{label} differs from the pole polynomial at {chart}")
    return rad


def finite_born(obj, fixed, weights, expected):
    m = obj.mask
    rows = ROWS[m]
    chart = list(map(Q, weights["chart"]))
    t = time.perf_counter()
    _, den, archived, labels, map_sha = PH.read_map(fixed / f"map-{m}-500.json.gz", m)
    if labels != {r: ROOT_ROW[m][1] if r == ROOT_ROW[m][0] else None for r in rows}:
        raise ValueError("archived row/root routing differs")
    reference = {w: archived[w] for w in obj.words}
    original_read = time.perf_counter() - t
    t = time.perf_counter()
    converted = fixed_map(obj.restrict(chart[1:], chart[0]), den)
    if converted != reference:
        raise ValueError("500 GeV block differs as rational functions of epsilon")
    restrict_seconds = time.perf_counter() - t

    bank, bank_sha = PH.load_bank(chart, rows)
    check_radicand(m, chart)
    roots, root_report = PH.physical_roots(chart, labels.values())
    root_values = {r: roots[label] if label else mp.mpc(1) for r, label in labels.items()}
    selected = [r for r in weights["rows"] if tuple(r[0]) in obj.words]
    if len(selected) != len(obj.words):
        raise ValueError("Born weights omit a selected word")
    born = {flavour: fields["Born"] for flavour, fields in FLAVOURS.items()}
    if not all(_nonzero(r[2 + c]) for r in selected for c in born.values()):
        raise ValueError("selected word has zero Born weight")
    t = time.perf_counter()
    kernels = []
    for entries in (converted, reference):
        word_series = PH.word_series(entries, den, rows)
        prep = Prepared(word_series, weights["factors"], len(rows))
        ker, deep = PH.contract(prep, selected, obj.words, sorted(born.values()))
        if deep:
            raise ValueError("a projected kernel needs canonical weight above four")
        kernels.append(ker)
    if not equal_kernels(*kernels):
        raise ValueError("exact projected Born kernels differ")
    kernel_seconds = time.perf_counter() - t
    t = time.perf_counter()
    out = {}
    for flavour, col in born.items():
        kr, ki = kernels[0][col]
        ser = PH.signed(kr, ki, bank, rows, root_values)
        largest_gap = within_bounds(ser)
        values = {b: [PH.text(z) for z in val] for b, (val, _) in ser.items()}
        mt = weights["mt_GeV"] if flavour.startswith("n_l^1") else weights["mt_GeV_D0496"]
        inter = {b: interference(v, mt) for b, v in values.items()}
        finite = {
            b: {
                "raw": v["twice_real_raw_measure_GeV_minus2"][-1],
                "exp_2gammaE_eps": v["finite_with_exp_2gammaE_epsilon_GeV_minus2"],
            }
            for b, v in inter.items()
        }
        for b, forms in finite.items():
            for form, value in forms.items():
                close(mp.mpf(value), mp.mpf(expected[flavour][b][form]), mp.mpf("2e-34"))
        z = ser["s4"][0][-1]
        conj = {"s4": {r: ([z.conjugate() for z in v], e) for r, (v, e) in bank["s4"].items()}}
        flipped = {r: -v if labels[r] else v for r, v in root_values.items()}
        changes = {}
        for tag, bk, rv in (("conjugate", conj, root_values), ("flipped_root", {"s4": bank["s4"]}, flipped)):
            variant = PH.signed(kr, ki, bk, rows, rv)["s4"][0]
            signed_variant = interference([PH.text(v) for v in variant], mt)
            changed_raw = mp.mpf(signed_variant["twice_real_raw_measure_GeV_minus2"][-1])
            changed_exp = mp.mpf(signed_variant["finite_with_exp_2gammaE_epsilon_GeV_minus2"])
            base = finite["s4"]
            changes[tag] = {
                "complex_finite_relative": mp.nstr(abs(variant[-1] / z - 1), 9),
                "raw_Born_relative": mp.nstr(abs(changed_raw / mp.mpf(base["raw"]) - 1), 9),
                "exp_Born_relative": mp.nstr(abs(changed_exp / mp.mpf(base["exp_2gammaE_eps"]) - 1), 9),
            }
        if min(mp.mpf(v["complex_finite_relative"]) for v in changes.values()) < mp.mpf("0.05"):
            raise ValueError("complex kernel failed to distinguish conjugation/root sign")
        if mp.mpf(changes["conjugate"]["raw_Born_relative"]) > mp.mpf("1e-8") or mp.mpf(
            changes["flipped_root"]["raw_Born_relative"]
        ) < mp.mpf("0.05"):
            raise ValueError("real Born sheet or root control differs")
        out[flavour] = {
            "column": COLUMNS[col],
            "finite_Born_GeV^-2": finite,
            "complex_orders_-4_to_0": values,
            "s4_s0_max_abs_gap": mp.nstr(largest_gap, 8),
            "s4_s0_finite_gap": mp.nstr(abs(z - ser["s0"][0][-1]), 8),
            "combined_L1_finite": mp.nstr(ser["s4"][1][-1] + ser["s0"][1][-1], 8),
            "combined_L1_each_order": [mp.nstr(a + b, 8) for a, b in zip(ser["s4"][1], ser["s0"][1])],
            "control_relative_changes": changes,
            "top_mass_GeV_binary64_exact": str(Q(mt)),
            "relative_measure_change_with_mt_1733_over_10": str(Q(mt) / Q(1733, 10) - 1),
        }

    return {
        "map_sha256": map_sha,
        "T1_bank_sha256": bank_sha,
        "roots": root_report,
        "projections": out,
        "regulator_identities": len(obj.keys),
        "weight5_kernel_entries": 0,
        "seconds": {
            "archived_map_read": original_read,
            "restrict_and_convert": restrict_seconds,
            "both_exact_kernel_builds": kernel_seconds,
            "fold_both_boundaries_and_controls": time.perf_counter() - t,
        },
    }


def paper1_words(obj, expected):
    m = obj.mask
    rows = ROWS[m]
    chart = list(map(Q, CHARTS["fixed_mass_paper1"]))
    bank_file = ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json"
    t = time.perf_counter()
    with patch.object(PH, "BANK", bank_file):
        bank, bank_sha = PH.load_bank(chart, rows)
    root_row, label = ROOT_ROW[m]
    rad = check_radicand(m, chart)
    physical_root = mp.sqrt(mp.mpf(rad.numerator) / rad.denominator)
    root = {r: physical_root if r == root_row else mp.mpc(1) for r in rows}
    res = obj.restrict(chart[1:], chart[0])
    setup_seconds = time.perf_counter() - t
    t = time.perf_counter()
    zero = Laurent(0, [], 2)
    words = {}
    for (w, r), (num, den, kd) in res.items():
        series = rational_laurent(num, [kd * c for c in den], 2)
        if series.c and series.v < -4:
            raise ValueError("word needs canonical weight above four through finite order")
        words.setdefault(w, {})[r] = series
    pub = read_json(ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json")
    corners = {
        tuple(d["word"]): d
        for d in pub["points"]["fixed_mass_paper1"]["two_boundary_scalar_integrals"]
        if tuple(d["word"]) in CORNERS[m]
    }
    if set(corners) != set(CORNERS[m]) or not set(corners) <= set(words):
        raise ValueError("both previously published corner words must be present")
    max_corner = mp.mpf(0)
    integrals = []
    lookup = {tuple(w): values for w, values in expected}
    for w, entries in sorted(words.items()):
        kr = [entries.get(r, zero) for r in rows]
        ki = [zero] * len(rows)
        ser = PH.signed(kr, ki, bank, rows, root)
        gap = within_bounds(ser)
        for z, ref in zip(ser["s4"][0], lookup[w], strict=True):
            close(z, mp.mpc(*ref), mp.mpf("2e-36"))
        integrals.append(
            {
                "word": w,
                "series": {b: [PH.text(z) for z in v] for b, (v, _) in ser.items()},
                "max_s4_s0_gap": mp.nstr(gap, 8),
            }
        )
        if w in corners:
            d = corners[w]
            orders = list(range(d["first_order"], d["last_order"] + 1))
            if any(s.c and orders[-1] - s.v > 4 for s in kr):
                raise ValueError("archived corner comparison exceeds master depth")
            with patch.object(PH, "ORDERS", orders):
                extended = PH.signed(kr, ki, bank, rows, root)
            for b in bank:
                for z, ref in zip(extended[b][0], d[b], strict=True):
                    ref = mp.mpc(*ref)
                    max_corner = max(max_corner, abs(z - ref) / max(1, abs(ref)))
    if max_corner > mp.mpf("1e-35"):
        raise ValueError("published paper1 corner normalization differs")
    return {
        "chart": list(map(str, chart)),
        "T1_bank_sha256": bank_sha,
        "root": label,
        "radicand": str(rad),
        "principal_root": PH.text(physical_root),
        "raw_words": integrals,
        "corners": len(corners),
        "max_scaled_corner_gap": mp.nstr(max_corner, 8),
        "seconds": {"bank_and_restriction": setup_seconds, "laurent_and_fold": time.perf_counter() - t},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("obj94", type=Path)
    ap.add_argument("obj158", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--fixed", required=True, type=Path)
    ap.add_argument("--rank", required=True, type=int, choices=(1, 2))
    a = ap.parse_args()
    mp.mp.dps = 60
    Laurent.CAP = 10
    ref = read_json(DATA / "physical-reference.json.gz")
    t = time.perf_counter()
    weights = load_weights(a.fixed / "weights.json.gz")
    report = {"rank": a.rank, "masks": {}, "weight_read_seconds": time.perf_counter() - t}
    for m, path in ((94, a.obj94), (158, a.obj158)):
        load_time = time.perf_counter()
        obj = evalobj.load(path, rank=a.rank)
        report["masks"][m] = {
            "words": len(obj.words),
            "load_seconds": time.perf_counter() - load_time,
            "500_GeV": finite_born(obj, a.fixed, weights, ref["500_GeV"][str(a.rank)][str(m)]),
            "paper1_raw": paper1_words(obj, ref["paper1_raw_s4"][str(m)]),
        }
    if a.rank == 2:
        reviewed = read_json(DATA / "physical-controls.json")
        for m, mask_data in report["masks"].items():
            for flavour, value in mask_data["500_GeV"]["projections"].items():
                for tag, quantities in value["control_relative_changes"].items():
                    for quantity, val in quantities.items():
                        target = mp.mpf(reviewed[str(m)][flavour][tag][quantity])
                        if abs(mp.mpf(val) / target - 1) > mp.mpf("6e-6"):
                            raise ValueError("real/complex sheet control differs from the independent review")
    report["total_seconds"] = time.perf_counter() - t
    write_json(a.out, report)
    print(f"passed both endpoint banks and both 500 GeV Born columns for rank <= {a.rank}")


if __name__ == "__main__":
    main()
