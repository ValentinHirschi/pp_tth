"""Contract exact weighted rows on both T1 boundaries and restore the signed Born normalization."""

from fractions import Fraction as Q

import mpmath as mp
from common import HERE, ROWS, TRANSPORTS, read, require
from physics import (
    ORDERS,
    contract,
    earlier_corner_route,
    masters,
    number,
    pair,
    roots_at,
)
from weights import AUX, COLUMNS

BOUNDARIES = ("s4", "s0")
BORN = {"light": "D0937_Born", "zero": "D0496_Born"}
MASS_DECIMAL = Q(1733, 10)
MASS_BINARY = Q(float(MASS_DECIMAL))


def unpack(fixture):
    return {
        sel: {
            col: {
                int(r): (
                    {int(e): Q(v[0]) for e, v in coefficients.items()},
                    {int(e): Q(v[1]) for e, v in coefficients.items()},
                )
                for r, coefficients in rows.items()
            }
            for col, rows in columns.items()
        }
        for sel, columns in fixture.items()
    }


def combine(summands):
    """Sum Gaussian-rational scalar multiples and epsilon shifts of proper row coefficients."""
    result = {}
    for col, (a, b), shift in summands:
        for row, (re, im) in col.items():
            out = result.setdefault(row, ({}, {}))
            for n in set(re) | set(im):
                k = n + shift
                if k > 0:
                    continue
                x, y = re.get(n, 0), im.get(n, 0)
                for dest, value in zip(
                    out, (a * x - b * y, b * x + a * y), strict=True
                ):
                    dest[k] = dest.get(k, 0) + value
    return result


def terms(col):
    return {
        (r, n): (re.get(n, 0), im.get(n, 0))
        for r, (re, im) in col.items()
        for n in re.keys() | im.keys()
        if re.get(n, 0) or im.get(n, 0)
    }


def add(*cols):
    return combine((col, (1, 0), 0) for col in cols)


def minus(a, b):
    return combine([(a, (1, 0), 0), (b, (-1, 0), 0)])


def spin_check(per, projectors):
    for name, labels, born in (
        ("n_l^1_D0937+D0939", COLUMNS[:16], COLUMNS[16]),
        ("n_l^0_D0496", COLUMNS[17:33], COLUMNS[33]),
    ):
        factors = [tuple(map(Q, pair)) for pair in projectors[name]]
        sum16 = combine((per[h], f, 0) for h, f in zip(labels, factors, strict=True))
        require(
            terms(sum16) == terms(per[born]),
            f"exact signed 16-helicity reconstruction failed for {born}",
        )
    require(
        terms(per[COLUMNS[28]]) == terms(per[COLUMNS[34]]), "H11 D0496 column anchor"
    )


def numbers(xs):
    return [mp.nstr(x, 55) for x in xs]


def exponential(coeffs):
    return [
        mp.fsum(
            x * (2 * mp.euler) ** (k - j) / mp.factorial(k - j)
            for j, x in enumerate(coeffs[: k + 1])
        )
        for k in range(len(coeffs))
    ]


def physical(z, errors, mass):
    """Raw 2 Re[-i S]/[(16 pi²)^2 m_t], and each coefficient after exp(2 gamma_E epsilon)."""
    scale = 2 / ((16 * mp.pi**2) ** 2 * number(mass))
    raw = [scale * x.imag for x in z]
    bounds = [scale * x for x in errors]
    return {
        "raw": numbers(raw),
        "exp": numbers(exponential(raw)),
        "raw_L1": numbers(bounds),
        "exp_L1": numbers(exponential(bounds)),
    }


def summarize(record, born=False):
    if record["missing"]:
        raise ValueError("unavailable canonical weight required")
    out = {}
    for source in BOUNDARIES:
        vals, err = record[source]
        out[source] = {"S": [pair(z) for z in vals], "S_L1": numbers(err)}
        if born:
            for name, mass in (
                ("binary64_mass", MASS_BINARY),
                ("decimal_mass", MASS_DECIMAL),
            ):
                out[source][name] = physical(vals, err, mass)
    (z4, b4), (z0, b0) = (record[k] for k in BOUNDARIES)
    deltas = [abs(u - v) for u, v in zip(z4, z0, strict=True)]
    require(
        all(
            d <= e + f + mp.mpf("1e-75") * max(1, abs(z))
            for d, e, f, z in zip(deltas, b4, b0, z4, strict=True)
        ),
        "independent boundary difference exceeds propagated T1 bounds",
    )
    out["abs_S_s4_minus_s0"] = numbers(deltas)
    return out


def physical_context(manifest):
    src = read(TRANSPORTS["500_GeV"])
    require(
        src["native_event"]["coordinates"] == manifest["chart"],
        "chart differs from transport",
    )
    norm = {
        b["row"]: (
            b["normalization"]["epsilon_power"],
            list(map(Q, b["normalization"]["denominator"])),
            b["root"],
        )
        for b in manifest["basis"]
    }
    roots = roots_at(manifest["chart"])
    return norm, roots, masters(src, list(ROWS))


def select(m, sel):
    if sel != "including_corners":
        return m[sel]
    return {c: add(m["new"][c], m["corners"][c]) for c in m["new"]}


def calculate():
    mp.mp.dps = 100
    manifest = read(HERE / "manifest-500.json.gz")
    weights = read(HERE / "weights36.json.gz")
    require(
        Q(weights["mt_GeV"]) == Q(weights["mt_GeV_D0496"]) == MASS_BINARY,
        "normalization mass",
    )
    ctx = physical_context(manifest)
    base = unpack(read(HERE / "kernels36.json.gz")["kernels"])
    classes = read(HERE / "kernels-controls.json.gz")
    direct = unpack(classes["direct36"])
    aux = unpack(classes["aux"])
    h11 = unpack(read(HERE / "kernels-h11.json.gz")["kernels"])
    detailed, borns, fits, separated = {}, {}, {}, {}
    for sel in ("new", "corners", "including_corners"):
        per = select(base, sel)
        direct_weights = select(direct, sel)
        controls = select(aux, sel)
        spin_check(per, weights["born"])
        spin_check(direct_weights, weights["born"])
        totals = contract(per, *ctx)
        borns[sel] = {}
        for nl, g in BORN.items():
            sourced = {
                "direct": direct_weights[g],
                "induced": minus(per[g], direct_weights[g]),
            }
            require(
                terms(add(sourced["direct"], sourced["induced"])) == terms(per[g]),
                "direct and induced weight conservation",
            )
            borns[sel][nl] = {
                k: summarize(v, True) for k, v in contract(sourced, *ctx).items()
            }
            borns[sel][nl]["total"] = summarize(totals[g], True)
        if sel != "including_corners":
            detailed[sel] = {c: summarize(n) for c, n in totals.items()}
        curvature = controls[AUX[4]]
        variations = {
            "D0939_minus_D0937": controls[AUX[0]],
            "D0496_cartesian_minus_projected16": minus(
                controls[AUX[1]], per[BORN["zero"]]
            ),
            "D0496_vanishing_colour": controls[AUX[2]],
            "packed_affine": controls[AUX[3]],
            "cprime_epsilon2": combine([(curvature, (1, 0), 2)]),
            "P_minus_L68": combine(
                [(controls[AUX[3]], (1, 0), 0), (curvature, (1, 0), 2)]
            ),
            "L67_minus_L68": combine(
                [(curvature, (Q(1, 2), 0), 0), (curvature, (Q(1, 2), 0), 1)]
            ),
            "L78_minus_L68": combine(
                [(curvature, (-1, 0), 0), (curvature, (Q(-1, 2), 0), 1)]
            ),
        }
        fits[sel] = {
            c: summarize(v, True) for c, v in contract(variations, *ctx).items()
        }
        separate = select(h11, sel)
        separated[sel] = {c: summarize(v) for c, v in contract(separate, *ctx).items()}
    corner_control = earlier_corner_route(read(TRANSPORTS["500_GeV"]))
    maxgap = mp.mpf(0)
    for nl, col in (("n_l^0", COLUMNS[34]), ("n_l^1", COLUMNS[35])):
        for source in BOUNDARIES:
            v = [mp.mpc(*a) for a in detailed["corners"][col][source]["S"]]
            w = [mp.mpc(*a) for a in corner_control[nl][source]["recombined"]]
            maxgap = max(
                maxgap,
                *(abs(a - b) / max(1, abs(b)) for a, b in zip(v, w, strict=True)),
            )
    require(maxgap < mp.mpf("1e-30"), "signed paid-corner convention")
    return {
        "schema": "sector220-physical-v1",
        "orders": list(ORDERS),
        "columns": list(COLUMNS),
        "born": borns,
        "fit_controls": fits,
        "signed_columns": detailed,
        "three_graph_H11_chain_labels": separated,
        "paid_corner_H11_max_scaled_vs_previous_route": mp.nstr(maxgap, 5),
    }


def compact_physical(record):
    """Public short-form finite comparison; full order arrays are in results.json.gz."""
    result = {}
    for b in BOUNDARIES:
        v = record[b]["binary64_mass"]
        result[b] = {k: xs[-1] for k, xs in v.items()}
        for k in ("raw", "exp"):
            result[b][k + "_decimal_mass_minus_binary64"] = mp.nstr(
                mp.mpf(record[b]["decimal_mass"][k][-1]) - mp.mpf(v[k][-1]), 18
            )
    for k in ("raw", "exp"):
        result[k + "_signed_s4_minus_s0"] = mp.nstr(
            mp.mpf(result["s4"][k]) - mp.mpf(result["s0"][k]), 18
        )
    return result


def headline(d):
    return {
        "schema": "sector220-finite-born-v1",
        "units": "GeV^-2",
        "central_mass_GeV_exact": str(MASS_BINARY),
        "alternate_mass_GeV_exact": str(MASS_DECIMAL),
        "born": {
            sel: {
                nl: {cl: compact_physical(v) for cl, v in classes.items()}
                for nl, classes in cols.items()
            }
            for sel, cols in d["born"].items()
        },
        "fit_controls_new_518": {
            k: compact_physical(v) for k, v in d["fit_controls"]["new"].items()
        },
    }
