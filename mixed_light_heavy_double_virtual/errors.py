"""Absolute responses for 2<L|H>, coefficient by coefficient.

Radii from each named source are propagated to the oriented complex result.
Absolute addition allows arbitrary correlations; none of these radii is a
sampling variance. Numerator sensitivities and module differences are models
and observations, respectively.
"""

from arithmetic import ordered_sum

import math


def copy_roundoff(z):
    """One binary64 ulp per nonzero component for the stored complex central value."""
    return math.hypot(math.ulp(z.real) if z.real else 0.0, math.ulp(z.imag) if z.imag else 0.0)


def coeffs(records):
    return {r["power"]: complex(r["re"], r["im"]) for r in records}


def empty(powers):
    return dict.fromkeys(powers, 0.0)


def quark_scalar(fixed, light, kinds, powers):
    q = fixed["qqbar"]
    rows = {tuple(h["helicity"]): h for h in q["helicities"]}
    exported = {tuple(h["helicities"]): h for h in light["helicities"]}
    lpower = light["light"]["epsilon_powers"]
    bare = kinds == "bare"
    lfield = "light_bare" if bare else "light_renormalized"
    # δw from a given master/order is shared by all currents and helicities.
    # First form its full complex projection, then take the absolute value.
    out = empty(powers)
    cells = {(r["power"], r["master"]) for r in q["scalar_responses"]}
    wanted = {(i - 2, j) for i, a in enumerate(q["heavy_scalar_abs_errors"]) for j, v in enumerate(a) if v}
    if cells != wanted or len(cells) != len(q["scalar_responses"]):
        raise ValueError("incomplete quark heavy scalar responses")
    radii = {h: {} for h in rows}
    for r in q["scalar_responses"]:
        if r["input_error"] != q["heavy_scalar_abs_errors"][r["power"] + 2][r["master"]]:
            raise ValueError("inconsistent scalar variation")
        delta = dict.fromkeys(powers, 0j)
        for h, row in rows.items():
            currents = [complex(*v) for v in row["currents_born_metric_momentum"]]
            lvec = {i: complex(*a[0]) for i, a in zip(lpower, exported[h][lfield], strict=True)}
            for j, weights in enumerate(r["delta_weights"], -2):
                dh = ordered_sum(
                    a * complex(w["re"], w["im"]) for a, w in zip(currents, weights, strict=True)
                )
                radii[h][j] = radii[h].get(j, 0.0) + abs(dh)
                for n in powers:
                    delta[n] += 4 * lvec.get(n - j, 0j).conjugate() * dh
        for n in powers:
            out[n] += abs(delta[n])
    return out, radii


def gluon_radii(fixed):
    rows = fixed["gg"]["helicities"]
    parents = fixed["gg"]["sewing_inputs"]["parents"]
    names = ("bank_scalar", "projection_roundoff", "numerator_one_ulp", "holdout_model")
    radii = {}
    for idx, row in enumerate(rows):
        h = tuple(row["helicity"])
        radii[h] = {src: {(j, k): 0.0 for j in (0, 1) for k in range(3)} for src in names}
        for parent in parents:
            hold = parent["holdout"]
            if not (
                hold["meets_requested_tolerance"]
                and hold["held_out_sites"] > 0
                and hold["unchecked_graphs"] == 0
            ):
                raise ValueError("incomplete gluon parent holdout")
            for src in names:
                scale = 1.0
                r = parent.get(src)
                if src == "holdout_model":
                    r = parent["numerator_one_ulp"]
                    scale = max(hold["worst_target_residual"], hold["worst_cartesian_residual"]) / math.ulp(
                        1.0
                    )
                for key in radii[h][src]:
                    j, k = key
                    radii[h][src][key] += scale * r[j][idx][k]
    return names, radii


def cross_budget(fixed, light, left, right, channel, scheme, gram, powers):
    """Radii of the real and imaginary parts are each at most the complex radius."""
    ch = light["channels"][channel]
    lv, hv = dict(left), dict(right)
    rows = {tuple(h["helicities"]): h for h in ch["helicities"]}
    relight = dict(zip(ch["light"]["epsilon_powers"], ch["light"]["reported_abs_error"], strict=True))
    budget = {
        k: empty(powers) for k in ("light_scalar", "light_heavy_product", "binary64_contraction_model")
    }
    if channel == "qqbar":
        budget["heavy_scalar"], qradii = quark_scalar(fixed, ch, scheme, powers)
        direct = {}
    else:
        names, gradii = gluon_radii(fixed)
        budget.update({src: empty(powers) for src in (*names, "heavy_module_difference")})
        direct = {
            tuple(h["helicity"]): [coeffs(a) for a in h["M1_ordered"]] for h in fixed["gg"]["helicities"]
        }
    for h in rows:
        scale = abs(complex(*rows[h]["light_error_scale"]))
        ncol = len(gram)
        # L = P B (one octet) or W J (opposite ordered colours). Its scalar
        # variation is correlated between colours. The light directions below
        # are conservative component radii; null at gg -2 is a structural zero.
        dl = {
            i: [float(v or 0.0) * scale * int(k < (1 if channel == "qqbar" else 2)) for k in range(ncol)]
            for i, v in relight.items()
        }
        if channel == "qqbar":
            dh = {(j, k): (v if k == 0 else 0.0) for j, v in qradii[h].items() for k in range(ncol)}
        else:
            native = gradii[h]
            diffs = {(j, k): abs(hv[h][k].get(j, 0j) - direct[h][k][j]) for j in (0, 1) for k in range(3)}
            dh = {key: ordered_sum(r[key] for r in native.values()) + diffs[key] for key in diffs}
        for n in powers:
            for i in dl:
                j = n - i
                for k in range(ncol):
                    lc = ordered_sum(lv[h][a].get(i, 0j).conjugate() * gram[a][k] for a in range(ncol))
                    dlc = ordered_sum(dl[i][a] * abs(gram[a][k]) for a in range(ncol))
                    hmag = abs(hv[h][k].get(j, 0j))
                    budget["light_scalar"][n] += 2 * dlc * hmag
                    budget["light_heavy_product"][n] += 2 * dlc * dh.get((j, k), 0.0)
                    # Worst-scale finite arithmetic model for the contraction
                    # of already supplied binary64 colour components.
                    absl = ordered_sum(abs(lv[h][a].get(i, 0j) * gram[a][k]) for a in range(ncol))
                    budget["binary64_contraction_model"][n] += 256 * math.ulp(1.0) * absl * hmag
                    if channel == "gg" and j in (0, 1):
                        for src in names:
                            budget[src][n] += 2 * abs(lc) * native[src][j, k]
                        budget["heavy_module_difference"][n] += 2 * abs(lc) * diffs[j, k]
    return {
        "complex_absolute_by_source": budget,
        "conditional_absolute_sum": {n: ordered_sum(b[n] for b in budget.values()) for n in powers},
    }


def quark_cdr_extra(q, source, pl, overlaps, powers):
    """Error on epsilon conj(P_l) [e0 w0+e1 w1] for the bare cross."""
    ew = {}
    for j, w in enumerate(q["one_loop_weights_born_metric_momentum"]):
        for k, x in coeffs(w).items():
            ew[k] = ew.get(k, 0j) + overlaps[j] * x
    dpl = dict(zip(source["epsilon_powers"], source["reported_abs_error"], strict=True))
    radii = empty(powers)
    dw = {}
    for row in q["scalar_responses"]:
        delta = {}
        for k, weights in enumerate(row["delta_weights"], -2):
            delta[k] = ordered_sum(
                e * complex(x["re"], x["im"]) for e, x in zip(overlaps, weights, strict=True)
            )
            dw[k] = dw.get(k, 0.0) + abs(delta[k])
        for n in powers:
            radii[n] += abs(ordered_sum(pl.get(n - 1 - k, 0j).conjugate() * v for k, v in delta.items()))
    for n in powers:
        radii[n] += ordered_sum(
            float(e or 0.0) * (abs(ew.get(n - 1 - k, 0j)) + dw.get(n - 1 - k, 0.0)) for k, e in dpl.items()
        )
    return radii
