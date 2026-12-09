"""Independent contraction of the CDR interference and square at fixed flavour counts."""

import itertools
import math

import gluon_spin as gg
from vacuum import C_HEAVY

P = tuple(range(-4, 1))
METRIC = {
    "qqbar": ((2, 0), (0, 9)),
    "gg": ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4), (4, 4, 24)),
}
SCHEMES = {
    "bare": ("one_loop_light_bare", "two_loop_bare"),
    "uv": ("one_loop_light_renormalized", "two_loop_renormalized"),
    "hard": ("hard_one_loop", "hard_two_loop"),
}


def zsum(items):
    out = list(items)
    return complex(math.fsum(v.real for v in out), math.fsum(v.imag for v in out))


def z(v):
    return complex(v["re"], v["im"])


def record(rows, powers):
    if [r["power"] for r in rows] != list(powers):
        raise ValueError("incomplete independent spectral row")
    return {r["power"]: z(r) for r in rows}


def value(a, b, p, conjugate=False):
    return zsum(
        (x.conjugate() if conjugate else x) * b.get(p - i, 0j) for i, x in a.items()
    )


def scaleadd(a, b, l, h):
    return {k: l * a.get(k, 0j) + h * b.get(k, 0j) for k in sorted(a.keys() | b.keys())}


def tensor(cols, minp):
    return [
        {minp + i: z(v) for i, v in enumerate(cols[k])} for k in ("born", "commutator")
    ]


def linearsquared(t, metric, p, evanescent=False):
    # Hermitian in the Born and commutator basis.
    return zsum(
        g * value(t[a], t[b], p - i, True)
        for key, a, b in (("BB", 0, 0), ("BJ", 0, 1), ("BJ", 1, 0), ("JJ", 1, 1))
        for i, v in metric[key].items()
        if i or not evanescent
        for g in (v.conjugate() if a > b else v,)
    ).real


def physical_rows(event, control, ch, scheme):
    lm = control["light_states"][ch]
    powers = lm["powers"]
    if powers != [-2, -1, 0, 1, 2]:
        raise ValueError("light helicity series depth")
    left = {tuple(r["helicities"]): r for r in lm["states"]}
    right = {tuple(r["helicity"]): r for r in control["heavy_states"][ch]}
    expected = set(itertools.product((-1, 1), repeat=4))
    if (
        len(lm["states"]) != 16
        or len(control["heavy_states"][ch]) != 16
        or set(left) != expected
        or set(right) != expected
    ):
        raise ValueError("spin coverage in direct square")
    rows = []
    for spin in sorted(expected):
        r, s = left[spin], right[spin]
        b = [complex(*v) for v in r["born"]]
        light = [
            [complex(*v) for v in order]
            for order in r["light_bare" if scheme == "bare" else "light_renormalized"]
        ]
        if len(light) != len(powers) or any(len(o) != len(b) for o in light):
            raise ValueError("light colour coverage")
        ls = [
            {p: o[k] for p, o in zip(powers, light, strict=True)} for k in range(len(b))
        ]
        kind = "bare" if scheme == "bare" else "uv"
        if ch == "qqbar":
            bh = [complex(*s["born_amplitude"]), 0j]
            h = [record(s["M1_" + kind], (-1, 0, 1, 2)), {}]
            h2 = [record(s["M2_" + kind], (-2, -1, 0)), {}]
        else:
            bh = [complex(*v) for v in s["born_ordered"]] + [0j]
            h = [record(v, (0, 1)) for v in s["M1_ordered"]]
            h2 = [record(v, (-2, -1, 0)) for v in s["M2_" + kind + "_ordered"]]
        if len(b) != len(METRIC[ch]) or len(h) != len(b) or len(h2) != len(b):
            raise ValueError("heavy colour coverage")
        if any(
            abs(a - y) > 2e-14 * max(abs(y), 1e-12) for a, y in zip(b, bh, strict=True)
        ):
            raise ValueError("heavy and light Born bases disagree")
        if scheme == "hard":
            pole = control["light_tensor"][ch]["ir_z1_nl_over_eps"]
            for colour, j in zip(ls, b, strict=True):
                colour[-1] -= pole * j
        rows.append((b, ls, h, h2))
    return rows


def qq_reference(event, scheme):
    slopes = [event["mixed_qqbar_e"]["e" + str(i)] * 0.5 for i in range(3)]
    weights = [
        {int(k): complex(*v) for k, v in w.items()}
        for w in event["qqbar_native_weights_born_metric_momentum"]
    ]
    ell = math.log(event["mu_squared_GeV2"] / event["top_mass_GeV"] ** 2)
    if scheme != "bare":
        weights[0][-1] += C_HEAVY
        weights[0][0] += C_HEAVY * ell
    return slopes, weights, ell


def norm(rows, ch, l, h, p):
    gram = METRIC[ch]
    terms = []
    for _, lv, hv, _ in rows:
        total = [scaleadd(a, b, l, h) for a, b in zip(lv, hv, strict=True)]
        for i, a in enumerate(total):
            for j, b in enumerate(total):
                if gram[i][j]:
                    terms.append(gram[i][j] * value(a, b, p, True))
    result = zsum(terms)
    if abs(result.imag) > max(3e-25, 3e-14 * math.fsum(abs(t) for t in terms)):
        raise ValueError("imaginary self-contraction")
    return result.real


def direct_summands(event, ch, scheme, geom, extra):
    c = event["controls"]
    rows = physical_rows(event, c, ch, scheme)
    light = c["light_tensor"][ch]
    one, two = SCHEMES[scheme]
    w = tensor(light[one], -1)
    w2 = tensor(light[two], -4)
    if ch == "qqbar":
        slopes, hweight, ell = qq_reference(event, scheme)
        geom = {"BB": {0: event["hv_born"][ch], 1: slopes[0]}, "BJ": {}, "JJ": {}}
    else:
        ell = math.log(event["mu_squared_GeV2"] / c["gg_native_scale_squared"])

    def cdrnorm(l, h, p):
        hv = norm(rows, ch, l, h, p)
        if ch == "gg":
            ev = l * l * linearsquared(w, geom, p, evanescent=True)
            if scheme == "uv" and p == 0:
                ev += l * h * C_HEAVY * extra.real
        else:
            b = scaleadd(w[0], hweight[0], l, h)
            ev = slopes[0] * value(b, b, p - 1, True).real
            ev += (
                2
                * zsum(
                    h * slopes[j] * value(b, hweight[j], p - 1, True) for j in (1, 2)
                ).real
            )
        return hv + ev

    def ihh(p):
        g = METRIC[ch]
        phys = 2 * zsum(
            a.conjugate() * g[i][j] * two[j].get(p, 0j)
            for b, _, _, two in rows
            for i, a in enumerate(b)
            for j in range(len(b))
        )
        if scheme != "bare":
            return phys
        if ch == "gg":
            return phys - (C_HEAVY * extra if p == 0 else 0)
        # Invert the per-state finite UV map through the relevant Laurent powers.
        c0 = C_HEAVY
        if p == -1:
            phys += 2 * c0**2 * slopes[0]
        if p == 0:
            ba1 = (
                zsum(slopes[i] * hweight[i][0] for i in range(3)) + c0 * ell * slopes[0]
            )
            phys += -4 * c0 * ba1 + 4 * c0 * c0 * ell * slopes[0]
        return phys

    def ilh(p):
        if ch == "qqbar":
            return z(
                c["qq_mixed_cdr_two_loop"]["bare" if scheme == "bare" else "uv"][p + 4]
            )
        s = {"bare": "bare", "uv": "uv_renormalized", "hard": "hard"}[scheme]
        native = c["gg_native_uv_and_bare_cdr"]
        if p < -1 or (p == -1 and scheme == "hard"):
            return 0j
        if p == -1:
            return z(native[s + "_single"])
        v = z(native[s + "_finite"])
        if scheme == "bare":
            v += 2 * ell * z(native[s + "_single"])
        if scheme == "hard":
            v -= ell * C_HEAVY * z(native["heavy_one_loop_finite"])
        return v

    out = {}
    for p in P:
        il = 2 * zsum(
            geom[k][i] * co.get(p - i, 0j)
            for k, co in zip(("BB", "BJ"), w2, strict=True)
            for i in geom[k]
        )
        ih = ihh(p)
        im = ilh(p)
        sl = linearsquared(w, geom, p)
        sh = cdrnorm(0, 1, p)
        sm = 0.5 * (cdrnorm(1, 1, p) - cdrnorm(1, -1, p))
        out[p] = {
            "I": {
                "nl2": il.real,
                "nlnh": im.real,
                "nh2": ih.real,
                "total": math.fsum((25 * il.real, 5 * im.real, ih.real)),
            },
            "S": {"nl2": sl, "nlnh": sm, "nh2": sh, "total": cdrnorm(5, 1, p)},
            "complex_hh_I": ih,
            "complex_lh_I": im,
            "crosscheck_ll_in_full_square": cdrnorm(1, 0, p),
        }
    return out


def verify(doc, dhh, table):
    grid = {(r["event"], r["channel"], r["scheme"]): r for r in table}
    result = {}
    for name, event in doc["events"].items():
        ctl = event["controls"]
        geom = gg.contract(event["momenta_GeV"], event["top_mass_GeV"])
        comm = ctl["gg_commutator_finite_scalars"]
        # Independent finite scalar bank at the producer's documented scale; the same 20 numerator projections and reductions enter.
        commutator = z(comm["signed"][-1]) / (16 * math.pi**2)
        components = gg.extra_currents(
            event["momenta_GeV"],
            event["top_mass_GeV"],
            event["mu_squared_GeV2"],
            geom,
            commutator,
        )
        alternative = gg.extra_currents(
            event["momenta_GeV"],
            event["top_mass_GeV"],
            event["mu_squared_GeV2"],
            geom,
            commutator,
            n_open=384,
            n_symmetric=96,
        )
        extra = zsum(components.values())
        errors = {
            k: abs(dhh[name]["gg"]["dV1_components"][k] - v)
            for k, v in components.items()
        }
        al = ctl["gg_historical_projections"]
        oc, oh = map(z, al["open_cdr_hv"])
        sc, sh = map(z, al["symmetric_cdr_hv"])
        errors.update(
            open_historical=abs(
                -(oc - oh) / C_HEAVY
                - z(ctl["gg_terms"]["light"])
                - components["open_H"]
            ),
            symmetric_historical=abs(
                (sc - sh / al["symmetric_hv_divisor"]) / C_HEAVY
                - components["symmetric_closed_H"]
            ),
        )
        if (
            max(errors.values()) > 2e-16
            or abs(geom["BB"][0] - event["hv_born"]["gg"]) > 2e-17
        ):
            raise ValueError(
                f"{name} independently oriented gluon currents or Born {errors}"
            )
        result[name] = {
            "gg_extra_components": {k: [v.real, v.imag] for k, v in components.items()},
            "component_absolute_differences": errors,
            "independent_gg_open_symmetric_refinement": {
                k: abs(components[k] - alternative[k])
                for k in ("open_H", "symmetric_closed_H")
            },
            "commutator_independent_bank_lower_power_max_unit_gs": max(
                abs(z(r)) / (16 * math.pi**2) for r in comm["signed"][:-1]
            ),
            "commutator_mu_mt_minus_mu_one_abs": abs(
                z(ctl["gg_commutator"]["difference_between_mu_mt_and_mu_one_unit_gs"])
            ),
            "rows": {},
        }
        for ch, scheme in itertools.product(("qqbar", "gg"), SCHEMES):
            held = direct_summands(event, ch, scheme, geom, extra)
            row = grid[name, ch, scheme]
            worst = {}
            for p, got in held.items():
                for code, key in (("I", "interference_2M0M2"), ("S", "square_M1")):
                    for unit, v in got[code].items():
                        target = (
                            row["weighted_25_5_1"][key][p]
                            if unit == "total"
                            else row["per_unit"][key][unit][p]
                        )
                        delta = abs(v - target)
                        label = f"{code}_{unit}"
                        worst[label] = max(worst.get(label, 0), delta)
                        if not delta <= 1e-18 + abs(target) * 1e-11:
                            raise ValueError(
                                f"{name}/{ch}/{scheme}/eps^{p} {label}: {v} vs {target}"
                            )
                for unit in ("nl2", "nlnh", "nh2", "total"):
                    target = (
                        row["weighted_25_5_1"]["sum"][p]
                        if unit == "total"
                        else row["per_unit"]["sum"][unit][p]
                    )
                    delta = abs(got["I"][unit] + got["S"][unit] - target)
                    worst["sum_" + unit] = max(worst.get("sum_" + unit, 0), delta)
                    if not delta <= 1e-18 + abs(target) * 1e-11:
                        raise ValueError(
                            f"{name}/{ch}/{scheme}/eps^{p} signed sum {unit}"
                        )
                # Test the imaginary part of the oriented Born projection as well.
                t = dhh[name][ch]["cdr"][scheme]["interference_2M0M2"][p]
                if abs(got["complex_hh_I"] - t) > 1e-18 + 1e-11 * abs(t):
                    raise ValueError(
                        f"{name}/{ch}/{scheme}/eps^{p} complex double-heavy projection"
                    )
                mix = {"bare": "bare", "uv": "renormalized", "hard": "hard"}[scheme]
                t = complex(
                    *event["mixed_dlh_cdr"][ch][mix]["two_loop_2B_M2lh"][str(p)]
                )
                if abs(got["complex_lh_I"] - t) > 1e-18 + 1e-11 * abs(t):
                    raise ValueError(
                        f"{name}/{ch}/{scheme}/eps^{p} complex mixed projection"
                    )
                if abs(got["S"]["nl2"] - got["crosscheck_ll_in_full_square"]) > 1e-18:
                    raise ValueError(
                        "direct light tensor square disagrees with helicity amplitude square"
                    )
            result[name]["rows"][ch + "/" + scheme] = worst
    return result


def blind_comparison(result, reference):
    """Compare all signed components of the release with the independent frozen record."""
    powers = reference["epsilon_powers"]
    if powers != list(P):
        raise ValueError("blind reference Laurent powers")
    weighted = {
        (v["event"], v["channel"], v["scheme"]): v
        for v in result["quadratic_cdr_nl5_nh1"]
    }
    terms = {"I": "interference_2M0M2", "S": "square_M1", "sum": "sum"}
    units = {"D_ll": "nl2", "D_lh": "nlnh", "D_hh": "nh2", "Q_5_1": "weighted"}
    counts = {"complex_D_hh": 0, "real_components": 0}
    peaks = {"complex_D_hh": 0.0, "weighted_25_5_1": 0.0, "per_flavour_real": 0.0}
    if set(reference["values"]) != {"archived", "authors"} or len(weighted) != 12:
        raise ValueError("blind comparison event or row count")
    for (name, ch, scheme), w in weighted.items():
        raw = reference["values"][name][ch][scheme]
        heavy = result["dhh_cdr"][name][ch]["cdr"][scheme]
        for t in terms.values():
            for p, v in zip(powers, raw["complex_D_hh"][t], strict=True):
                delta = abs(complex(*v) - complex(*heavy[t][str(p)]))
                peaks["complex_D_hh"] = max(peaks["complex_D_hh"], delta)
                counts["complex_D_hh"] += 1
        for source, unit in units.items():
            for code, t in terms.items():
                targets = (
                    w["weighted_25_5_1"][t]
                    if unit == "weighted"
                    else w["per_unit"][t][unit]
                )
                field = "weighted_25_5_1" if unit == "weighted" else "per_flavour_real"
                for here, there in zip(
                    targets, raw["real_flavour_polynomial"][source][code], strict=True
                ):
                    peaks[field] = max(peaks[field], abs(here - there))
                    counts["real_components"] += 1
    if counts != {"complex_D_hh": 180, "real_components": 720} or not all(
        v <= 1e-18 for v in peaks.values()
    ):
        raise ValueError(f"independent signed comparison {counts}, {peaks}")
    return {
        "counts": counts,
        "max_absolute_GeV_minus2": peaks,
        "acceptance_absolute_GeV_minus2": 1e-18,
    }
