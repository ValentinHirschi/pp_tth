"""Multiply exact weighted Laurent kernels and evaluate the transported row series."""

from fractions import Fraction as Q

import mpmath as mp
from basis import ROOTS, crossed
from common import CORNERS, ROOT
from h11 import parts

ORDERS = tuple(range(-4, 1))


def laurent(num, den, upto):
    """(low, [coefficients low..upto]) of num/den, ascending Fraction lists."""
    if not any(num):
        return 0, []
    a = next(i for i, x in enumerate(num) if x)
    b = next(i for i, x in enumerate(den) if x)
    n, d = num[a:], den[b:]
    low = a - b
    out = []
    for i in range(max(0, upto - low + 1)):
        v = (n[i] if i < len(n) else 0) - sum(
            d[j] * out[i - j] for j in range(1, min(len(d), i + 1))
        )
        out.append(Q(v) / d[0])
    return low, out


def series_mul(x, y, upto):
    (lx, cx), (ly, cy) = x, y
    if not cx or not cy:
        return 0, []
    low = lx + ly
    out = [Q(0)] * max(0, upto - low + 1)
    for i, a in enumerate(cx):
        if not a:
            continue
        for j, b in enumerate(cy):
            k = i + j
            if k >= len(out):
                break
            out[k] += a * b
    return low, out


def series_add(acc, x):
    lx, cx = x
    for i, v in enumerate(cx):
        if v:
            acc[lx + i] = acc.get(lx + i, 0) + v


def load_table(table, manifest):
    rows = [b["row"] for b in manifest["basis"]]
    if table["T1_rows"] != rows:
        raise ValueError("table and manifest bases differ")
    norm = {}
    for b in manifest["basis"]:
        n = b["normalization"]
        norm[b["row"]] = (
            n["epsilon_power"],
            [Q(x) for x in n["denominator"]],
            b["root"],
        )
    kernels = {}
    for t in table["targets"]:
        w = tuple(t["word"])
        entry = {}
        for term in t["terms"]:
            f = term["function"]
            power, den, _ = norm[term["T1_row"]]
            num = [Q(x) for x in f["numerator"]]
            # K = R * den_i * eps^(-a_i)

            prod = [Q(0)] * (len(num) + len(den) - 1)
            for i, x in enumerate(num):
                for j, y in enumerate(den):
                    prod[i + j] += x * y
            dd = [Q(0)] * power + [Q(x) for x in f["denominator"]]
            entry[term["T1_row"]] = (prod, dd)
        kernels[w] = entry
    return kernels, norm


def check_corners(kernels, chart):
    """The two literal corners must reduce to their own rows with the published normalizations."""
    kin = crossed([Q(x) for x in chart])
    expected = {
        CORNERS[0]: (47, kin["qsq"] + kin["v12"] + kin["v15"] - kin["v34"], 4),
        CORNERS[1]: (48, (kin["qsq"] + kin["v12"]) * kin["v15"], 3),
    }
    for w, (row, c, power) in expected.items():
        k = kernels[w]
        if list(k) != [row]:
            raise ValueError(f"corner {w} is not a single literal row")
        num, den = k[row]
        low, s = laurent(num, den, 4)
        if (low, s[: 4 - low + 1]) != (-power, [1 / c] + [Q(0)] * (4 + power)):
            raise ValueError(f"corner {w} has the wrong normalization")
    return 2


def kernels_for_graphs(weights, kernels, columns, upto=0):
    """Exact complex Laurent kernels A[graph][row] = {order: (Re, Im)} for a word subset."""
    factors = weights["epsilon_factors_constant_then_linear"]
    out = {}
    for sel_name, select in (
        ("new", lambda w: w not in CORNERS),
        ("corners", lambda w: w in CORNERS),
    ):
        acc = {g: {} for g in columns}
        for row in weights["rows"]:
            w = tuple(row[0])
            if not select(w):
                continue
            comps = parts(row, factors)
            ks = kernels[w]
            kser = {}
            for r, (num, den) in ks.items():
                kser[r] = laurent(
                    num, den, upto + 2
                )  # weights have at most a simple pole
            for gi, g in enumerate(columns):
                for part in (0, 1):
                    num, den = comps[2 * gi + part]
                    if not any(num):
                        continue
                    cs = None
                    for r, (kl, kc) in kser.items():
                        if not kc:
                            continue
                        need = upto - kl
                        if cs is None or cs[0] + len(cs[1]) - 1 < need:
                            cs = laurent(num, den, need)
                        prod = series_mul(cs, (kl, kc), upto)
                        dest = acc[g].setdefault(r, ({}, {}))[part]
                        series_add(dest, prod)
        out[sel_name] = acc
    return out


def roots_at(chart):
    kin = crossed([Q(x) for x in chart])
    vals = {}
    env = {k: v for k, v in kin.items()}
    for name, rad in ROOTS.items():
        x = eval(rad.replace("^", "**"), {"__builtins__": {}}, env)
        vals[name] = (
            x,
            mp.sqrt(mp.mpf(x.numerator) / x.denominator)
            if x >= 0
            else mp.mpc(0, mp.sqrt(mp.mpf(-x.numerator) / x.denominator)),
        )
    return vals


def masters(transport, rows):
    canon = {c["published_row"]: c["coefficients"] for c in transport["canonical"]}
    out = {}
    for r in rows:
        data = canon[r]
        if [x["weight"] for x in data] != list(range(5)):
            raise ValueError("missing canonical weight")
        out[r] = {
            "s4": (
                [mp.mpc(x["re"], x["im"]) for x in data],
                [mp.mpf(x["primary_error"]) for x in data],
            ),
            "s0": (
                [mp.mpc(x["alternate_re"], x["alternate_im"]) for x in data],
                [mp.mpf(x["alternate_error"]) for x in data],
            ),
        }
    return out


def number(x):
    return mp.mpf(x.numerator) / x.denominator


def contract(A, norm, roots, master):
    """Contract exact kernels with weights 0..4; list every term that needs a higher weight."""
    result = {}
    for g, rows in A.items():
        rec = {}
        missing = {}
        for r, (re, im) in rows.items():
            for k_order in {
                n for n in set(re) | set(im) if re.get(n, 0) or im.get(n, 0)
            }:
                for N in ORDERS:
                    k = N - k_order
                    if k > 4:
                        missing.setdefault(N, []).append(
                            {
                                "T1_row": r,
                                "canonical_weight": k,
                                "coefficient_of_g_over_root": [
                                    str(Q(re.get(k_order, 0))),
                                    str(Q(im.get(k_order, 0))),
                                ],
                            }
                        )
        for src in ("s4", "s0"):
            tot = [mp.mpc(0) for _ in ORDERS]
            err = [mp.mpf(0) for _ in ORDERS]
            for r, (re, im) in rows.items():
                root = norm[r][2]
                rv = roots[root][1] if root else mp.mpf(1)
                z, s = master[r][src]
                for j, n in enumerate(ORDERS):
                    for k in range(5):
                        a = mp.mpc(
                            number(Q(re.get(n - k, 0))), number(Q(im.get(n - k, 0)))
                        )
                        if a:
                            tot[j] += a * z[k] / rv
                            err[j] += abs(a) * s[k] / abs(rv)
            rec[src] = (tot, err)
        rec["missing"] = missing
        rec["cancelled_orders_below_minus4"] = sorted(
            {
                (r, n)
                for r, (re, im) in rows.items()
                for n in set(re) | set(im)
                if n < -4 and not re.get(n, 0) and not im.get(n, 0)
            }
        )
        result[g] = rec
    return result


def exact_kernels(A):
    return {
        sel: {
            g: {
                str(r): {
                    str(n): [str(Q(re.get(n, 0))), str(Q(im.get(n, 0)))]
                    for n in sorted(set(re) | set(im))
                    if re.get(n, 0) or im.get(n, 0)
                }
                for r, (re, im) in rows.items()
            }
            for g, rows in per.items()
        }
        for sel, per in A.items()
    }


def earlier_corner_route(transport):
    """The two sector-220 rows of NONPLANAR_FIVE_LINE_T1.md through the earlier direct mapping code."""
    import evaluate_shared_five_masters as old
    from shared_triangle_chain import read_gzip

    archive, _ = read_gzip(
        ROOT
        / "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz"
    )
    _, rows = old.kernels(transport)
    rows = [r for r in rows if r[0] in CORNERS]
    if len(rows) != 2:
        raise ValueError("expected the two sector-220 corners")
    direct = old.base_weights(archive, set(CORNERS))
    return old.signed(archive, rows, direct)


def pair(z):
    return [mp.nstr(z.real, 55), mp.nstr(z.imag, 55)]


def contour(
    weights,
    kernels,
    norm,
    roots,
    master,
    src,
    select,
    columns,
    contour_columns,
    radius="0.0003",
    nodes=32,
):
    """Independent route: evaluate the unexpanded rational functions on a regulator circle."""
    factors = weights["epsilon_factors_constant_then_linear"]
    radius = mp.mpf(radius)
    phases = [mp.expj(2 * mp.pi * (j + mp.mpf("0.29")) / nodes) for j in range(nodes)]
    vals = {g: [mp.mpc(0)] * nodes for g in contour_columns}
    chosen = [(columns.index(g), g) for g in contour_columns]

    def ev(p, e):
        r = mp.mpc(0)
        for c in reversed(p):
            r = r * e + c
        return r

    for row in weights["rows"]:
        w = tuple(row[0])
        if not select(w):
            continue
        comps = [
            ([number(Q(c)) for c in n], [number(Q(c)) for c in d])
            for n, d in parts(row, factors)
        ]
        ks = []
        for r, (num, den) in kernels[w].items():
            root = norm[r][2]
            ks.append(
                (
                    [number(Q(c)) for c in num],
                    [number(Q(c)) for c in den],
                    roots[root][1] if root else 1,
                    master[r][src][0],
                )
            )
        for j, ph in enumerate(phases):
            e = radius * ph
            iw = mp.mpc(0)
            for num, den, rv, z in ks:
                iw += ev(num, e) / ev(den, e) * sum(z[k] * e**k for k in range(5)) / rv
            for gi, g in chosen:
                c = mp.mpc(
                    *(
                        ev(n, e) / ev(d, e) if any(n) else 0
                        for n, d in comps[2 * gi : 2 * gi + 2]
                    )
                )
                vals[g][j] += c * iw
    out = {}
    for g in contour_columns:
        out[g] = [
            sum(v * p ** (-n) for v, p in zip(vals[g], phases)) / nodes / radius**n
            for n in ORDERS
        ]
    return out
