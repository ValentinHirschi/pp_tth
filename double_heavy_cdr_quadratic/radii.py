"""Conditional absolute radii. Absolute sums permit arbitrary input correlations."""

import itertools
import math

from series import add, mul, ordered_sum, scale
from vacuum import C_HEAVY

POWERS = tuple(range(-4, 1))
TERMS = ("interference_2M0M2", "square_M1", "sum")
EPS = math.ulp(1.0)
LOOP = 1 / (16 * math.pi**2)


def z(v):
    out = complex(v["re"], v["im"])
    if not (math.isfinite(out.real) and math.isfinite(out.imag)):
        raise ValueError("nonfinite native scalar or current")
    return out


def positive(x):
    return {p: abs(v) for p, v in x.items()}


def product(a, b):
    return mul(a, b, -4, 2)


def product_radius(a, b, da, db):
    return add(product(positive(a), db), product(da, positive(b)), product(da, db))


def zero_budget():
    return {
        s: {t: {p: 0.0 for p in POWERS} for t in TERMS} for s in ("bare", "uv", "hard")
    }


def complete(interference, square):
    return {
        k: {p: float(v.get(p, 0).real) for p in POWERS}
        for k, v in zip(
            TERMS, (interference, square, add(interference, square)), strict=True
        )
    }


def qq_sources(ev, control, gram, x):
    """Push all master-cell radii through both CDR bilinears before cancellations."""
    d = [{p: 0.0 for p in range(-2, 3)} for _ in range(4)]
    cells = control["qq_scalar_errors"]
    expected = {
        (p - 2, i) for p, row in enumerate(cells) for i, v in enumerate(row) if v
    }
    used = set()
    for r in control["qq_massive_scalar_responses"]:
        key = r["power"], r["master"]
        if (
            key in used
            or r["input_error"] != cells[key[0] + 2][key[1]]
            or r["input_error"] <= 0
        ):
            raise ValueError("quark master-cell response identity")
        used.add(key)
        for p in range(-2, 3):
            for i, v in enumerate(r["delta_weights"][p + 2]):
                d[i][p] += abs(z(v))
            d[3][p] += abs(z(r["delta_P_K"][p + 2]))
    if used != expected:
        raise ValueError("incomplete quark scalar response")
    m = ev["top_mass_GeV"]
    names = ("B", "Sg", "Sp")
    rad = [d[0], scale(m, d[1]), scale(1 / m, d[2])]
    out = {
        k: zero_budget()
        for k in (
            "native_CDR_scalar_cells",
            "native_HV_plus_evanescent",
            "binary64_before_cancellation",
        )
    }
    c = C_HEAVY
    e = ev["mixed_qqbar_e"]
    dA1 = 0.5 * ordered_sum(abs(e[f"e{i}"]) * d[i][0] for i in range(3))
    for s, href in (
        ("bare", "bare"),
        ("uv", "uv_renormalized"),
        ("hard", "uv_renormalized"),
    ):
        ren = x["z"] if s != "bare" else {}
        vac = add(x["ps"], ren)
        dress = add(vac, x["pk"], ren)
        d_dress = add(d[0], d[3])
        one = [vac, x["fm"], x["fp"]]
        dr2 = [product_radius(vac, vac, d[0], d[0])]
        dr2.extend(product_radius(dress, one[j], d_dress, rad[j]) for j in (1, 2))
        # Absolute-term envelope for binary operations, including cancellation of P+z.
        a1 = [
            add(positive(x["ps"]), positive(ren)),
            positive(x["fm"]),
            positive(x["fp"]),
        ]
        a_dress = add(a1[0], positive(x["pk"]), positive(ren))
        a2 = [product(a1[0], a1[0]), product(a_dress, a1[1]), product(a_dress, a1[2])]
        ib, sq, iabs, sabs = {}, {}, {}, {}
        for j, n in enumerate(names):
            bg = positive(gram["B", n])
            ib = add(ib, scale(2, product(bg, dr2[j])))
            iabs = add(iabs, scale(2, product(bg, a2[j])))
            for k, o in enumerate(names):
                g = positive(gram[n, o])
                sq = add(sq, product(g, product_radius(one[j], one[k], rad[j], rad[k])))
                sabs = add(sabs, product(g, product(a1[j], a1[k])))
        out["native_CDR_scalar_cells"][s] = complete(ib, sq)
        out["binary64_before_cancellation"][s] = complete(
            scale(128 * EPS, iabs), scale(128 * EPS, sabs)
        )
        h = ev["hv_dhh_errors"]["qqbar"]["scalar_quadrature"][href]
        bornterm = dA1 if s == "bare" else 0.0
        out["native_HV_plus_evanescent"][s] = complete(
            {0: h["interference"] + 4 * c * bornterm},
            {0: h["square"] + 2 * c * bornterm},
        )
    return out


def gg_shift_sources(ev, control, terms):
    f = control["gg_commutator_finite_scalars"]
    src = control["gg_commutator"]
    if (
        f["epsilon_powers"] != [-2, -1, 0, 1]
        or f["graphs"] != 20
        or f["highest_master_power"] != 0
    ):
        raise ValueError("incorrect massive commutator coverage")
    c = C_HEAVY
    u = c * src["cdr_minus_hv_one_loop_epsilon_one_unit_gs_numerator_sensitivity"]
    h = f["numerator_accuracy"]
    if h["held_out_sites"] <= 0 or not h["meets_requested_tolerance"]:
        raise ValueError("raw commutator numerator holdout unavailable")
    # c Delta V1 = T_mixed,CDR,UV[0] - T_mixed,HV,UV[0] at the native scale.
    # These two native scalar-envelopes include the commutator scalar uncertainty.
    native = control["gg_native_uv_and_bare_cdr"]
    hv = control["gg_native_uv_and_bare_hv"]
    return {
        "CDR_UV_native_scalar": control["gg_cdr_source_radii"][
            "uv_renormalized_finite"
        ],
        "HV_UV_native_scalar": control["gg_hv_source_radii"]["uv_renormalized_finite"],
        "commutator_projection_roundoff": c
        * LOOP
        * f["projection_roundoff_estimate"][-1],
        "commutator_numerator_one_ulp": u,
        "commutator_numerator_holdout_model": u
        * max(h["worst_target_residual"], h["worst_cartesian_residual"])
        / EPS,
        "binary64_before_cancellation": 32
        * EPS
        * (
            abs(z(native["uv_renormalized_finite"]))
            + abs(z(hv["uv_renormalized_finite"]))
            + c * ordered_sum(abs(v) for v in terms.values())
        ),
    }


def gg_pole_sources(control):
    gram = ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4), (4, 4, 24))
    out = dict.fromkeys(
        ("bank_scalar", "projection_roundoff", "numerator_one_ulp", "holdout_model"),
        0.0,
    )
    parents = control["gg_pole_sources"]
    names = {v["class"] for v in parents}
    if len(parents) != 6 or names != {
        "Box",
        "Compton(R1)",
        "Compton(R2)",
        "Triangle(R1)",
        "Triangle(R2)",
        "Triangle(S)",
    }:
        raise ValueError(f"missing heavy-current classes: {names}")
    states = control["heavy_states"]["gg"]
    if [tuple(row["helicity"]) for row in states] != list(
        itertools.product((-1, 1), repeat=4)
    ):
        raise ValueError("gluon pole radii require the signed native spin order")
    for h, row in enumerate(states):
        b = [complex(*v) for v in row["born_ordered"]] + [0j]
        for k in range(3):
            born = 2 * abs(ordered_sum(b[j].conjugate() * gram[j][k] for j in range(3)))
            for par in parents:
                holdout = par["holdout"]
                if (
                    holdout["unchecked_graphs"]
                    or not holdout["meets_requested_tolerance"]
                ):
                    raise ValueError("uncontrolled heavy graph at the single pole")
                for source in out:
                    if source == "holdout_model":
                        r = (
                            par["numerator_one_ulp"][h][k]
                            * max(
                                holdout["worst_target_residual"],
                                holdout["worst_cartesian_residual"],
                            )
                            / EPS
                        )
                    else:
                        r = par[source][h][k]
                    if r < 0 or not math.isfinite(r):
                        raise ValueError("invalid native gluon error radius")
                    out[source] += C_HEAVY * born * r
    return out


def open_pole_radius(event, control):
    """Above-threshold closed form for W_h[0], including the physical absorptive part."""
    beams = event["momenta_GeV"][:2]
    total = [a + b for a, b in zip(*beams, strict=True)]
    s = (total[0] ** 2 - math.fsum(t * t for t in total[1:])) / event[
        "top_mass_GeV"
    ] ** 2
    if s <= 4 or len(control["gg_open_current"]) != 16:
        raise ValueError("open gluon closed-form domain or helicity count")
    beta = math.sqrt(1 - 4 / s)
    logx = complex(math.log((1 - beta) / (1 + beta)), math.pi)
    bubble = 2 + beta * logx
    triangle = logx * logx / (2 * s)
    exact = 0.5 * LOOP * (-2 / 3 - 8 * bubble / s - 4 * triangle)
    radius = abs(exact - z(control["gg_open_W0"])) + 64 * EPS * 0.5 * LOOP * (
        2 / 3 + 8 * (2 + beta * abs(logx)) / s + 2 * abs(logx) ** 2 / s
    )
    # (T^aT^b-T^bT^a) contracts into either ordered Born tensor with coefficient ±6.
    projection = math.fsum(
        12
        * abs(
            (
                complex(*r["born_ordered"][0]) - complex(*r["born_ordered"][1])
            ).conjugate()
            * complex(*j)
        )
        for r, j in zip(
            control["heavy_states"]["gg"], control["gg_open_current"], strict=True
        )
    )
    return C_HEAVY * projection * radius
