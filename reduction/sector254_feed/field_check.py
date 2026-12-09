"""Independent reconstruction of the fixed-basis Laurent coefficients over a prime field."""

import random
from fractions import Fraction

import canonical
from ordinary import (
    CLASSES,
    FLAVOURS,
    MASTERS,
    ROWS,
    mod,
    native_inputs,
    pivots,
    reduce_columns,
    require,
)

PRIME = (1 << 61) - 1
NF = (("0", 1), ("1/4", 1), ("1/2", 2), ("3/4", 1), ("1", 2), ("3/2", 1))
BMAP = (
    ("-2", 1),
    ("-1", 1),
    ("-2/3", 1),
    ("-1/2", 1),
    ("-1/3", 1),
    ("-1/4", 1),
    ("0", 4),
    ("1/3", 1),
    ("1/2", 2),
    ("2/3", 1),
    ("1", 3),
    ("4/3", 1),
    ("3/2", 1),
    ("5/3", 1),
    ("2", 1),
    ("5/2", 1),
    ("3", 1),
)


def regulator_points():
    rng = random.Random(25422220261209)
    return rng.sample(range(1000, PRIME - 1), 35)


def denominators(roots, p):
    poly = [1]
    for r, m in roots:
        x = mod(Fraction(r), p)
        for _ in range(m):
            poly = [
                ((poly[k - 1] if k else 0) - x * (poly[k] if k < len(poly) else 0)) % p
                for k in range(len(poly) + 1)
            ]
    return poly


def peval(poly, x, p):
    result = 0
    for a in reversed(poly):
        result = (result * x + a) % p
    return result


def interpolation_weights(points, nfit, den, p, high):
    """Linear maps from sampled rational values to Laurent coefficients and four residuals."""
    lagranges = []
    low = -next(j for j, v in enumerate(den) if v)
    for i, x in enumerate(points[:nfit]):
        poly = [1]
        scale = 1
        for j, y in enumerate(points[:nfit]):
            if j != i:
                poly = [
                    ((poly[k - 1] if k else 0) - y * (poly[k] if k < len(poly) else 0)) % p
                    for k in range(len(poly) + 1)
                ]
                scale = scale * (x - y) % p
        scale = peval(den, x, p) * pow(scale, -1, p) % p
        numerator = [a * scale % p for a in poly]
        regular = den[-low:]
        laurent = []
        for k in range(high - low + 1):
            value = (numerator[k] if k < len(numerator) else 0) - sum(
                a * laurent[k - j] for j, a in enumerate(regular[1 : k + 1], 1)
            )
            laurent.append(value * pow(regular[0], -1, p) % p)
        checks = [peval(numerator, z, p) * pow(peval(den, z, p), -1, p) % p for z in points[nfit:]]
        lagranges.append((laurent, checks))
    return low, list(zip(*(a for a, _ in lagranges))), list(zip(*(b for _, b in lagranges)))


def sample(words, native, upper, plan, eps, p=PRIME):
    targets = [tuple(plan["words"][i]) for i in plan["targets"]]
    inputs = native_inputs(native, upper, targets, p, eps)
    result = reduce_columns(plan, pivots(plan, p, eps), inputs, p)
    daughters = list(map(tuple, words["words"]))
    matrix, roots = canonical.modular(daughters, words["chart"], p, eps)
    require({str(r): v for r, v in roots.items()} == words["roots"], "wrong canonical root assignment")
    return {
        "eps": eps,
        "parents": [[g.get(w, 0) for w in MASTERS] for g in result],
        "canonical": [
            [sum(g.get(w, 0) * v for w, v in zip(daughters, row)) % p for row in matrix] for g in result
        ],
    }


def apply_weights(weights, values, p):
    return [sum(a * b for a, b in zip(row, values, strict=True)) % p for row in weights]


def check(samples, words, projected):
    p = PRIME
    points = regulator_points()
    require([item["eps"] for item in samples] == points, "field sample points")
    # The measured normal-form numerator degree was <= 9. The daughter map had numerator degree <= 21.
    # Their product gives at most 30, prior to any cancellations in the Born sum.
    configs = [("parents", NF, 10, 4, MASTERS), ("canonical", NF + BMAP, 31, 0, ROWS)]
    for name, roots, nfit, high, indices in configs:
        low, weights, holdouts = interpolation_weights(points, nfit, denominators(roots, p), p, high)
        for col, (flavour, cl, h) in enumerate((f, c, i) for f in FLAVOURS for c in CLASSES for i in (0, 1)):
            if name == "parents":
                coefficients = {
                    tuple(v["word"]): v["coefficients"][cl]
                    for v in words["parent_master_coefficients"][flavour]
                }
            else:
                coefficients = {int(r): ser for r, ser in projected[flavour][cl].items()}
            for j, key in enumerate(indices):
                ys = [s[name][col][j] for s in samples]

                require(
                    apply_weights(holdouts, ys[:nfit], p) == ys[nfit:], f"{name} regulator holdouts at {key}"
                )
                observed = apply_weights(weights, ys[:nfit], p)
                expected = [mod(Fraction(cell[h]), p) for cell in coefficients[key]]
                require(
                    observed == expected and len(expected) == high - low + 1,
                    f"{name} Laurent residues at {key}, {flavour}/{cl}",
                )
    return {
        "prime": p,
        "parent_fit_points": 10,
        "parent_checks": 25,
        "daughter_fit_points": 31,
        "daughter_checks": 4,
        "exact_Laurent_entries_compared_mod_p": 8 * (4 + 28) * 6,
    }


def check_word_coefficients(words, native, upper, plan, grouped, quadratic):
    """Independently recover every exposed grouped daughter weight from the native spin packets."""
    p = PRIME
    points = regulator_points()[:14]
    targets = [tuple(plan["words"][i]) for i in plan["targets"]]
    import fit_sensitivity

    quad_source = fit_sensitivity.source(upper, targets)
    daughter = list(map(tuple, words["words"]))
    table = []
    for e in points:
        src = native_inputs(native, upper, targets, p, e)
        src.extend(native_inputs({"n_l^0": quad_source, "n_l^1": {}}, upper, targets, p, e)[4:6])
        output = reduce_columns(plan, pivots(plan, p, e), src, p)
        table.append([[g.get(w, 0) for w in daughter] for g in output])
    low, fit, hold = interpolation_weights(points, 10, denominators(NF, p), p, 4)
    require(low == -1, "normal-form valuation")
    headers = [(f, k, h) for f in FLAVOURS for k in CLASSES for h in (0, 1)] + [
        ("n_l^0", "quadratic", h) for h in (0, 1)
    ]
    for c, (flavour, cl, h) in enumerate(headers):
        coeff = []
        for pair in quadratic if cl == "quadratic" else grouped[flavour][cl]:
            den, terms = pair[h]
            inv = pow(den, -1, p)
            coeff.append([terms.get(i, 0) * inv % p for i in range(len(daughter))])
        for j, w in enumerate(daughter):
            ys = [row[c][j] for row in table]

            require(
                apply_weights(hold, ys[:10], p) == ys[10:]
                and apply_weights(fit, ys[:10], p) == [v[j] for v in coeff],
                f"native word Laurent reconstruction differs at {flavour}/{cl}/{h}/{w}",
            )
    return {
        "prime": p,
        "fit_points": 10,
        "holdout_points": 4,
        "nominal_Laurent_entries_compared_mod_p": 8 * len(daughter) * 6,
        "quadratic_Laurent_entries_compared_mod_p": 2 * len(daughter) * 6,
    }
