"""Per-entry finite-field observations for 580 words per sector and exact object checks."""

from collections import Counter
from fractions import Fraction
from math import comb

import numpy as np

import factors as FA
from shared import VARS, features


def check_fitted_factors(mask, fit):
    # Each square-free multiplicity group on the s lines is reconstructed up
    # to a scalar. Compare its lifted sparse polynomial to the candidates in KIN.
    names = {94: {4: ["U4=(1-t24)(2-t14-t24)-s(2-t24)"], 7: ["s+t14-1", "s+t24-1"]}, 158: {4: ["1-t23-s"]}}[
        mask
    ]
    if set(map(int, fit["unknown"])) != set(names):
        raise ValueError("unexpected multiplicity groups")
    axes = [VARS.index(v) for v in FA.RATIONAL_VARS[mask]]
    for k, group in names.items():
        native = {(0, 0, 0): 1}
        for name in group:
            combined = Counter()
            for a, c in native.items():
                for b, d in FA.KIN[mask][name][0].items():
                    combined[tuple(a[j] + b[i] for j, i in enumerate(axes))] += c * d
            native = {mon: c for mon, c in combined.items() if c}
        fitted = {tuple(mon): Fraction(c) for mon, c in fit["unknown"][str(k)]["terms_u_v_w"]}
        zero = (0, 0, 0)
        if {m: Fraction(c, native[zero]) for m, c in native.items()} != {
            m: c / fitted[zero] for m, c in fitted.items()
        }:
            raise ValueError(f"lifted denominator group {k} differs from factored representation")


def assemble(cert, hline, fit, axes):
    mask = cert["mask"]
    entries = cert["entries"]
    check_fitted_factors(mask, fit)
    if (
        hline["mask"] != mask
        or fit["mask"] != mask
        or not cert["all_entries_cleared_on_all_lines"]
        or not cert["joint_line_exponents_agree"]
        or hline["lcm_den_degree_in_h"] != 0
        or hline["entries_polynomial_in_h"] != len(entries)
        or any(not item.get("rational") for item in fit["unknown"].values())
    ):
        raise ValueError("incomplete factor or line evidence")
    hdegrees = {(tuple(w), r): k for w, r, k in hline["entries_h_degree"]}
    kin = {f: list(FA.KIN[mask][f][0]) for f in FA.KIN[mask]}
    den_axes = {f: [v for j, v in enumerate(VARS) if any(mon[j] for mon in mons)] for f, mons in kin.items()}
    eps_lcm = {f"eps:{a}+{b}e": k for (a, b), k in cert["eps_lcm"]}
    per_row, classes, seen_factors, seen_max = {}, Counter(), {}, Counter()
    support = []
    budgets = Counter()
    for w, r, exponents, degrees in entries:
        degree = dict(degrees, h=hdegrees[(tuple(w), r)])
        used_factors = {f: k for f, k in exponents.items() if k}
        num_vars = {v for v in ("eps", "h", *VARS) if degree[v]}
        den_vars = set()
        for f, k in used_factors.items():
            seen_factors.setdefault(f, set()).add(r)
            seen_max[f] = max(seen_max[f], k)
            den_vars.update(["eps"] if f in eps_lcm else den_axes[f])
        deps = [v for v in ("eps", "h", *VARS) if v in num_vars | den_vars]
        classes[tuple(deps)] += 1
        per_row.setdefault(r, Counter()).update(deps)
        # Upper bound conditioned on the observed degrees. h is independent of the
        # totals measured at fixed h. Each simplex ignores coordinate-wise maxima.
        bound = (
            (degree["eps"] + 1) * (degree["h"] + 1) * comb(degree["poly"] + 2, 2) * comb(degree["rat"] + 3, 3)
        )
        rank = features(w, mask)[2]
        for label, limit in (("all", 1000), ("rank1", 1), ("rank2", 2)):
            if rank <= limit:
                budgets[label] += bound
        support.append([w, r, used_factors, degree])
    if seen_max != {**cert["kin_lcm"], **eps_lcm}:
        raise ValueError("a measured LCM exponent was never attained")
    if len(support) != len(hdegrees) or len({tuple(w) for w, *_ in support}) != 580:
        raise ValueError("inconsistent word/row support")
    report = {k: v for k, v in cert.items() if k not in ("entries", "probe_seconds")}
    report.update(
        {
            "scope": "Finite-field line observations at fixed h, plus a separate h line at fixed eps and x.",
            "kinematic_factors": {
                f: [[list(m), c] for m, c in poly.items()] for f, (poly, _) in FA.KIN[mask].items()
            },
            "coordinate_factorizations": {
                k: v for k, v in axes.items() if k not in ("probe_seconds", "total_seconds")
            },
            "factor_discovery_fit": {k: v for k, v in fit.items() if k != "probe_seconds"},
            "h_line": {k: v for k, v in hline.items() if k not in ("entries_h_degree", "probe_seconds")},
            "observed_numerator_or_denominator_variables": [[list(k), n] for k, n in sorted(classes.items())],
            "observed_variable_counts_per_row": {str(r): dict(c) for r, c in sorted(per_row.items())},
            "observed_rows_per_factor": {f: sorted(seen_factors[f]) for f in cert["factor_names"]},
            "conditional_simplex_term_bound": dict(budgets),
            "entries": support,
        }
    )
    return report


def check_object(obj, structure, rank):
    """Compare every shipped integer term, factor and exponent against the observed per-entry bounds."""
    expected = {
        (tuple(w), r): (factors, d)
        for w, r, factors, d in structure["entries"]
        if features(w, obj.mask)[2] <= rank
    }
    if set(expected) != set(obj.keys) or obj.kin != structure["kinematic_factors"]:
        raise ValueError("word/row support or kinematic factor polynomials differ")
    axis = {v: i for i, v in enumerate(("eps", "h", *VARS))}
    pvars = [axis[v] for v in structure["poly_vars"]]
    rvars = [axis[v] for v in structure["rational_vars"]]
    for e in obj.entries:
        factors, degrees = expected[e.key]
        if e.factors != factors or not e.coefficients.all() or e.scale <= 0:
            raise ValueError(f"factor, numerator or scale differs for {e.key}")
        if np.gcd.reduce(np.abs(e.coefficients), initial=e.scale) != 1:
            raise ValueError(f"non-primitive rational numerator/scale for {e.key}")
        if len(e.powers) > 1:
            previous, current = e.powers[:-1], e.powers[1:]
            first_change = np.argmax(current != previous, axis=1)
            rows = np.arange(len(first_change))
            if np.any(current[rows, first_change] <= previous[rows, first_change]):
                raise ValueError(f"unordered or repeated numerator monomial for {e.key}")
        maxdeg = e.powers.max(axis=0)
        poly = e.powers[:, pvars].sum(axis=1)
        rat = e.powers[:, rvars].sum(axis=1)
        kin = poly + rat
        attained = {v: int(maxdeg[i]) for v, i in axis.items()}
        attained.update(
            poly=int(poly.max()),
            rat=int(rat.max()),
            kin=int(kin.max()),
            joint1=int((kin + e.powers[:, 0]).max()),
            joint2=int((kin + e.powers[:, 0]).max()),
        )
        if attained != degrees:
            raise ValueError(f"numerator degrees differ for {e.key}")
    return {
        "words": len(obj.words),
        "entries": len(obj.entries),
        "terms": sum(len(e.coefficients) for e in obj.entries),
        "dotted_words": sum(bool(features(w, obj.mask)[0]) for w in obj.words),
        "words_with_other_top_numerator": sum(bool(features(w, obj.mask)[1]) for w in obj.words),
        "words_with_dots_and_other_top_numerator": sum(all(features(w, obj.mask)[:2]) for w in obj.words),
    }
