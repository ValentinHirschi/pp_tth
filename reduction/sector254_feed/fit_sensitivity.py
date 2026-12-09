"""D0496 quadratic numerator response, with the native conversion stored in its all-spin packet."""

from fractions import Fraction as Q

from field_check import NF
from ordinary import ROOT, gz, native_inputs, pivots, reduce_columns, require


def source(upper, targets):
    packet = gz(ROOT / "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz")
    keep = {w for w, _ in upper} | set(targets)
    result = {}
    for w, cells in packet["words"]:
        w = tuple(w)
        if w in keep:
            b, x, y, _, _ = cells[90:95]
            result[w] = (Q(x, 2 << b), Q(y, 2 << b), Q(0), Q(0))
    return result


def word_values(words, plan, native, upper, eps, p):
    targets = [tuple(plan["words"][i]) for i in plan["targets"]]
    # The input is already projected in Cartesian spin/colour space. Both scalar components are retained.
    inputs = native_inputs({"n_l^0": native, "n_l^1": {}}, upper, targets, p, eps)[4:6]
    out = reduce_columns(plan, pivots(plan, p, eps), inputs, p)
    return [[g.get(w, 0) for w in words] for g in out]


def polynomial(roots):
    poly = [Q(1)]
    for x in roots:
        poly = [
            (poly[k - 1] if k else 0) - x * (poly[k] if k < len(poly) else 0) for k in range(len(poly) + 1)
        ]
    return poly


def value(coeff, x):
    out = Q(0)
    for a in reversed(coeff):
        out = out * x + a
    return out


def recover(words, plan, native, upper, progress=lambda *_: None):
    """Reconstruct the projected c' normal form over Q, with twelve fit and four held-out points."""
    xs = [Q(19 + 2 * i, 113 + 7 * i) for i in range(16)]
    ys = []
    for i, x in enumerate(xs):
        ys.append(word_values(words, plan, native, upper, x, None))
        progress(i + 1, x)
    fit = xs[:12]
    denominator = polynomial([Q(r) for r, m in NF for _ in range(m)])
    require(denominator[0] == 0 and denominator[1] != 0, "expected at most a simple pole")
    series_weights = []
    check_weights = []
    for i, x in enumerate(fit):
        others = fit[:i] + fit[i + 1 :]
        coeff = polynomial(others)
        k = value(denominator, x) / value(coeff, x)
        coeff = [a * k for a in coeff]
        regular = denominator[1:]
        series = []
        for j in range(6):
            series.append(
                (coeff[j] - sum(a * series[j - k] for k, a in enumerate(regular[1 : j + 1], 1))) / regular[0]
            )
        series_weights.append(series)
        check_weights.append([value(coeff, z) / value(denominator, z) for z in xs[12:]])
    series_weights = list(zip(*series_weights))
    check_weights = list(zip(*check_weights))
    out = [[[Q(0) for _ in words] for _ in range(2)] for _ in range(6)]
    for h in (0, 1):
        for j, w in enumerate(words):
            vals = [row[h][j] for row in ys]

            require(
                [sum(a * b for a, b in zip(row, vals[:12], strict=True)) for row in check_weights]
                == vals[12:],
                f"D0496 quadratic rational holdouts: {w}",
            )
            for n, a in enumerate(series_weights):
                out[n][h][j] = sum(x * y for x, y in zip(a, vals[:12], strict=True))
    return out
