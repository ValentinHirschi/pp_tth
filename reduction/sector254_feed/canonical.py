"""Native-222 tensor integrands and their expansion in the 28 published T1 rows."""

import sys
from fractions import Fraction
from functools import lru_cache

from ordinary import HERE, ROOT, ROWS, require

sys.path.insert(0, str(ROOT / "reduction/cluster"))
import reduce_s126_tensor_triangle as tensor
import sector126_family as xy
import sector126_map as outer
import sector126_pinned


@lru_cache(maxsize=1)
def maps(words):
    def inner(w):
        return (w[2], w[3], w[4], -w[5], -w[8], -w[9])

    keys = sorted({inner(w) for w in words})
    values = [tensor.reduction(*key) for key in keys]
    kernels = sorted({kernel for row in values for kernel, _, _ in row})
    index = {kernel: i for i, kernel in enumerate(kernels)}
    table = {
        "kernel_order_a_b_c_metric_pairs_alphaA_alphaC": kernels,
        "entries_kernel_dot_factors_integer": [[[index[k], d, v] for k, d, v in row] for row in values],
    }
    key_rows = {key: i for i, key in enumerate(keys)}
    return table, {w: key_rows[inner(w)] for w in words}, outer.load_plan(HERE / "xy-plan.json.gz")


def evaluate(words, chart, eps, field):
    """Replay the X/Y ordinary IBPs; powers on all three outer denominators may be dotted."""
    table, word_rows, plans = maps(tuple(words))
    kin = outer.Kinematics(chart, field)
    canonical, _ = outer.published_rows(sector126_pinned.load(), chart, eps, field)
    reduced = {}
    for family in "XY":
        system = outer.Family(kin, family, eps)
        o = system.o
        dots, cache, items = o.dot_factors(), {}, {}
        for w, i in word_rows.items():
            require(min(w[1], w[6], w[7]) >= 1, "nonpositive outer denominator")
            unit = (w[0], 1, *w[2:6], 1, 1, *w[8:])
            base = xy.word_integrand(unit, i, table, eps, o, cache, dots)
            extra = (1 - w[1], 1 - w[6], 1 - w[7], 0, 0)
            items["w", w] = xy.pmul(base, xy.mono(extra, field(1)))
        for r, data in canonical.items():
            for root, poly in outer.row_integrand(data["expr"], o, eps).items():
                items["r", r, root] = poly
        plan, masters = plans[family]
        reduced[family] = outer.reduce_items(outer.replay(system, plan), items, set(masters))
    sol, res, roots, _ = outer.solve_span(reduced, field)
    require(
        not any(any(v) for v in res.values()) and sorted(roots) == list(ROWS),
        "canonical rows or X/Y pairing residuals",
    )
    return [[sol[w][r] for w in words] for r in ROWS], dict(roots)


def modular(words, chart, prime, eps):
    xy.Mod.p = prime
    matrix, roots = evaluate(words, list(map(Fraction, chart)), xy.Mod(eps), xy.Mod)
    return [[v.v for v in row] for row in matrix], roots


def check_previous_map(words):
    """Re-evaluate all 159 structural intersections through both separately recorded X/Y plans."""
    old_table, old_rows = outer.load_inner()
    shared = sorted(set(old_rows) & set(map(tuple, words["map_word_support"])))
    require(len(shared) == 159, "shared structural X/Y words")
    xy.Mod.p = 1201000061
    eps = xy.Mod(Fraction(-17, 53))
    chart = list(map(Fraction, words["chart"]))
    old, res, old_roots, _ = outer.evaluate_map(
        old_table,
        {w: old_rows[w] for w in shared},
        sector126_pinned.load(),
        outer.load_plan(),
        chart,
        eps,
        xy.Mod,
    )
    new, new_roots = evaluate(shared, chart, eps, xy.Mod)
    require(
        not any(any(v) for v in res.values()) and old_roots == new_roots, "old X/Y pairing or sheet alias"
    )
    require(
        all(new[i][j] == old[w][r] for i, r in enumerate(ROWS) for j, w in enumerate(shared)),
        "old/new canonical transfer on the 159 shared words",
    )
    return {"prime": xy.Mod.p, "epsilon": "-17/53", "shared_word_row_transfers": len(shared) * len(ROWS)}
