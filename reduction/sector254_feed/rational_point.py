"""One exact fixed-chart rational regulator holdout across both parent orders and both X/Y families."""

from fractions import Fraction

import canonical
from ordinary import (
    ALTERNATIVE,
    MASTERS,
    ROWS,
    mask,
    mod,
    native_inputs,
    pivots,
    reduce_columns,
    reduced,
    require,
)

EPS = Fraction(-11, 47)


def evaluate(plans, words, native, upper, prime=None):
    eps = mod(EPS, prime)
    daughters = list(map(tuple, words["words"]))
    if prime:
        matrix, roots = canonical.modular(daughters, words["chart"], prime, eps)
    else:
        matrix, roots = canonical.evaluate(daughters, list(map(Fraction, words["chart"])), eps, Fraction)
    require({str(k): v for k, v in roots.items()} == words["roots"], "rational X/Y root assignments")

    def retained(row):
        return {w: v for w, v in row.items() if mask(w) in (222, 254)}

    values = {}
    for name in ("default", "alternative"):
        plan = plans[name]
        targets = [tuple(plan["words"][i]) for i in plan["targets"]]
        src = native_inputs(native, upper, targets, prime, eps)
        if name == "default":
            src.extend([[int(t == w) for t in targets] for w in ALTERNATIVE])
        piv = pivots(plan, prime, eps)
        values[name] = [retained(row) for row in reduce_columns(plan, piv, src, prime)]
        del piv
    default = values["default"][:8]
    basis = dict(zip(ALTERNATIVE, values["default"][8:], strict=True))
    mapped = []
    for column in values["alternative"]:
        g = {}
        for w, v in column.items():
            for t, b in basis.get(w, {w: 1}).items():
                g[t] = reduced(g.get(t, 0) + v * b, prime)
        mapped.append(g)

    def project(g):
        return [reduced(sum(g.get(w, 0) * v for w, v in zip(daughters, row)), prime) for row in matrix]

    def pack(row):
        return row if prime else [[format(x.numerator, "x"), format(x.denominator, "x")] for x in row]

    result = {"eps": str(EPS), "parent": [], "default": [], "alternative": []}
    for g, h in zip(default, mapped, strict=True):
        a, b = project(g), project(h)
        require(
            [g.get(w, 0) for w in MASTERS] == [h.get(w, 0) for w in MASTERS],
            "exact rational parent basis conversion",
        )
        require(
            [r for r, x, y in zip(ROWS, a, b) if x != y] == list(ROWS[:-2]),
            "exact rational canonical ordering change",
        )
        result["parent"].append(pack([g.get(w, 0) for w in MASTERS]))
        result["default"].append(pack(a))
        result["alternative"].append(pack(b))
    return result
