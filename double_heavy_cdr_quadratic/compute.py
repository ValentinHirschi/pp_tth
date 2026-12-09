"""CDR n_h^2 double virtual and the homogeneous 25 D_ll + 5 D_lh + D_hh coefficient.

Quark channel: direct D-dimensional calculation (new spin sums, new vacuum
polarizations, external Hg*g* form factors) and a separate reversed-UV-map
route from the HV release plus evanescent Born/heavy terms.
Gluon channel: per-state UV/IR finiteness of the renormalized n_h^2 monomial
and of the one-loop heavy amplitude; bare CDR = HV bare - c Delta V_1 at eps^0.
"""

import gzip
import hashlib
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import quark as qk
import radii
from series import add, conj, exp_series, mul, ordered_sum, scale
from vacuum import C_HEAVY, analytic_J1, log_moments, polarization, z_heavy

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "fixtures/inputs.json"
POWERS = (-4, -3, -2, -1, 0)
TERMS = ("interference_2M0M2", "square_M1", "sum")
SCHEMES = ("bare", "uv", "hard")
WEIGHTS = {"nl2": 25, "nlnh": 5, "nh2": 1}
ULP = 2.0**-52
SECOND_SCALE = {"archived": None, "authors": 1.0}  # None -> mu = m_t


def load_inputs(path=INPUTS):
    lock = json.loads((HERE / "fixtures/sources.json").read_bytes())
    data = {}
    for name, digest in lock["portable_sha256"].items():
        f = path if name == "fixtures/inputs.json" else HERE / name
        raw = f.read_bytes()
        if f.suffix == ".gz":
            raw = gzip.decompress(raw)
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"portable input digest mismatch: {name}")
        if ".json" in f.name:
            data[name] = json.loads(raw)
    doc = data["fixtures/inputs.json"]
    if doc["provenance"] != lock["upstream"]:
        raise ValueError("upstream source-manifest mismatch")
    control = data["fixtures/control-inputs.json.gz"]
    for name, ev in doc["events"].items():
        ev["controls"] = control["events"][name]
    doc["agarwal_primary"] = control["agarwal_primary"]
    return doc, lock["portable_sha256"]["fixtures/inputs.json"]


def cser(d):
    values = {int(k): complex(*v) for k, v in d.items()}
    if any(
        not (math.isfinite(v.real) and math.isfinite(v.imag)) for v in values.values()
    ):
        raise ValueError("nonfinite spectral coefficient")
    return values


def padp(x, powers=POWERS):
    return {p: x.get(p, 0j) for p in powers}


def pair(z):
    return [z.real, z.imag]


def out_series(x):
    return {str(p): pair(x.get(p, 0j)) for p in POWERS}


# ----------------------------------------------------------------- quark ----


def quark_inputs(mom, m, mu2, level=7, n_ff=220):
    _, inv = qk.structures(mom, m, 4)
    fm, fp = qk.form_factors(inv, mu2, m, n=n_ff)
    ps = polarization(inv["s"], m * m, mu2, level)
    pk = polarization(inv["K2"], m * m, mu2, level)
    return {
        "inv": inv,
        "fm": fm,
        "fp": fp,
        "ps": ps,
        "pk": pk,
        "z": z_heavy(m * m, mu2),
    }


def direct(G, x):
    bare = qk.assemble(G, x["ps"], x["pk"], x["fm"], x["fp"])
    uv = qk.assemble(G, add(x["ps"], x["z"]), add(x["pk"], x["z"]), x["fm"], x["fp"])
    return {"bare": bare, "uv": uv, "hard": uv}


def reversed_route(hv_bare, hv_uv, ev):
    """bare_CDR = bare_HV + evanescent part of the inverted UV map.

    A1 = M1 + z B and A2 = M2 + 2 z M1 + z^2 B are finite for every D-dimensional
    state, so <B|A2>, <A1|A1> agree with HV at eps^0. Inverting the map,
    2<B|M2> = 2<B|A2> - 4 z <B|A1> + 2 z^2 <B|B> and
    <M1|M1> = <A1|A1> - z(<B|A1> + <A1|B>) + z^2 <B|B>.
    Only eps * delta1 (Born-heavy) and eps * gB (Born polynomial) enter.
    """
    # Use the pinned extra-direction trace and the independently integrated native
    # one-loop Born/metric/momentum coefficient bank. No new Clifford matrix or
    # contour form factor from the direct route enters the reverse calculation.
    z = z_heavy(ev["top_mass_GeV"] ** 2, ev["mu_squared_GeV2"])
    weights = [cser(w) for w in ev["qqbar_native_weights_born_metric_momentum"]]
    slopes = [ev["mixed_qqbar_e"]["e" + str(i)] / 2 for i in range(3)]
    gB = slopes[0]
    delta1 = gB * z[0] + ordered_sum(
        g * w[0] for g, w in zip(slopes, weights, strict=True)
    )
    dBA1 = {1: delta1}
    dBB = {1: gB}
    z2 = mul(z, z, -2, 2)
    d_int = add(scale(-4, mul(z, dBA1, -1, 0)), scale(2, mul(z2, dBB, -1, 0)))
    d_sq = add(scale(-1, mul(z, add(dBA1, conj(dBA1)), -1, 0)), mul(z2, dBB, -1, 0))
    out = {}
    for sch, src in (("bare", hv_bare), ("uv", hv_uv)):
        i = cser(src["interference_2M0M2"])
        s = cser(src["square_M1"])
        if sch == "bare":
            i, s = add(i, d_int), add(s, d_sq)
        i, s = padp(i), padp(s)
        out[sch] = {"interference_2M0M2": i, "square_M1": s, "sum": padp(add(i, s))}
    out["hard"] = out["uv"]
    return out, {"delta1_born_heavy_eps1": delta1, "born_polynomial_eps1": gB}


def max_diff(a, b, schemes=SCHEMES, powers=POWERS):
    return max(
        abs(a[s][t].get(p, 0j) - b[s][t].get(p, 0j))
        for s in schemes
        for t in TERMS
        for p in powers
    )


def rescale(res, ell):
    """Bare two-loop products at mu'^2 = mu^2 e^ell: multiply by exp(2 eps ell)."""
    f = exp_series(2 * ell, 6)
    return {t: padp(mul(f, v, -4, 0)) for t, v in res.items()}


def quark_event(name, ev, hv, G, poly_diag):
    mom, m, mu2 = ev["momenta_GeV"], ev["top_mass_GeV"], ev["mu_squared_GeV2"]
    x = quark_inputs(mom, m, mu2)
    cdr = direct(G, x)
    hvd = direct(qk.hv_poly(G), x)
    rev, ev_terms = reversed_route(hv["bare"], hv["uv_renormalized"], ev)
    hv_ref = {
        "bare": {t: padp(cser(v)) for t, v in hv["bare"].items()},
        "uv": {t: padp(cser(v)) for t, v in hv["uv_renormalized"].items()},
    }
    hv_ref["hard"] = hv_ref["uv"]
    checks = {}
    checks["D=4 direct vs HV release, max abs complex"] = max_diff(hvd, hv_ref)
    checks["direct CDR vs reversed UV-map route, max abs complex"] = max_diff(cdr, rev)
    checks["CDR UV poles, max abs"] = max(
        abs(cdr["uv"][t][p]) for t in TERMS for p in (-4, -3, -2, -1)
    )
    checks["CDR minus HV UV finite, max abs"] = max(
        abs(cdr["uv"][t][0] - hv_ref["uv"][t][0]) for t in TERMS
    )
    # Exact Laurent poles of the bare CDR interference from the inverted map.
    c = C_HEAVY
    B = G["B", "B"]
    ell = math.log(mu2 / m**2)
    ba1 = (
        B[0] * (x["ps"][0] + x["z"][0])
        + G["B", "Sg"][0] * x["fm"][0]
        + G["B", "Sp"][0] * x["fp"][0]
    )
    pole2 = 2 * c * c * B[0]
    pole1 = -4 * c * ba1.real + 4 * c * c * ell * B[0] + 2 * c * c * B[1]
    checks["bare CDR eps^-2 = 2 c^2 <B|B>_4, abs"] = abs(
        cdr["bare"]["interference_2M0M2"][-2] - pole2
    )
    checks["bare CDR Re eps^-1 analytic, abs"] = abs(
        cdr["bare"]["interference_2M0M2"][-1].real - pole1
    )
    checks["square eps^-2 = c^2 <B|B>_4, abs"] = abs(
        cdr["bare"]["square_M1"][-2] - c * c * B[0]
    )
    # Inputs: new P vs native, form-factor normalization vs native weights, e0/e1.
    natP = ev["qqbar_native_polarizations"]
    checks["new P_s vs native, max abs (eps^-1..2)"] = max(
        abs(x["ps"][k] - complex(*natP["P_h_s"][str(k)])) for k in range(-1, 3)
    )
    checks["new P_K vs native, max abs (eps^-1..2)"] = max(
        abs(x["pk"][k] - complex(*natP["P_h_u"][str(k)])) for k in range(-1, 3)
    )
    w = ev["qqbar_native_weights_born_metric_momentum"]
    checks["P_s vs native Born weight, max abs"] = max(
        abs(x["ps"][k] - complex(*w[0][str(k)])) for k in range(-1, 3)
    )
    checks["F_g/m_t vs native metric weight, max abs"] = max(
        abs(x["fm"][k] / m - complex(*w[1][str(k)])) for k in range(3)
    )
    checks["F_p m_t vs native momentum weight, max abs"] = max(
        abs(x["fp"][k] * m - complex(*w[2][str(k)])) for k in range(3)
    )
    e = ev["mixed_qqbar_e"]
    checks["2 G'(B,B) vs mixed e0, rel"] = abs(2 * B[1] - e["e0"]) / abs(e["e0"])
    checks["2 m_t G'(B,Sg) vs mixed e1, rel"] = abs(
        2 * m * G["B", "Sg"][1] - e["e1"]
    ) / abs(e["e1"])
    checks["G'(B,Sp), G'(Sg,Sp), G'(Sp,Sp) abs"] = max(
        abs(G[k][1]) for k in (("B", "Sp"), ("Sg", "Sp"), ("Sp", "Sp"), ("Sp", "B"))
    )
    lib = ev["qqbar_library_one_loop_bare_interference"]
    v_new = add(
        mul(qk.poly_series(qk.hv_poly(G)["B", "B"]), x["ps"], -2, 2),
        mul(qk.poly_series(qk.hv_poly(G)["B", "Sg"]), x["fm"], -2, 2),
        mul(qk.poly_series(qk.hv_poly(G)["B", "Sp"]), x["fp"], -2, 2),
    )
    checks["HV 2<B|M1> vs release library (eps^-2..2) max abs"] = max(
        abs(2 * v_new.get(k - 2, 0j) - complex(*lib[k])) for k in range(5)
    )
    checks["P(0) + z_h, max abs"] = max(
        abs(polarization(0.0, m * m, mu2)[k] + x["z"][k]) for k in range(-1, 3)
    )
    native = ev["controls"]["qq_direct_native_Born_heavy"]
    wnative = native["2<B|.>_hv"]
    if (
        native["first_power"] != -2
        or len(wnative) != 5
        or len(native["abs_error"]) != 5
    ):
        raise ValueError("native one-loop Born-heavy projection depth")
    checks["direct 2<B|M1h> vs distinct native heavy projection over its radius"] = max(
        abs(2 * v_new.get(k - 2, 0j) - complex(*wnative[k]))
        / max(native["abs_error"][k] + 64 * ULP * abs(complex(*wnative[k])), 1e-25)
        for k in range(5)
    )
    slopes_native = ev["mixed_qqbar_e"]
    checks["quark mixed bare inverse fit vs direct extra-direction trace, max abs"] = (
        max(
            abs(
                slopes_native["bare_two_loop_fit_crosscheck"][i]
                - slopes_native["e" + str(i)]
            )
            for i in range(2)
        )
    )
    checks["quark Born polynomial vs native light squared, abs"] = abs(
        2 * B[1] - slopes_native["e0_from_light_squared"]
    )
    r = x["inv"]["s"] / m**2
    checks["J1(s) analytic vs quadrature, abs"] = abs(
        log_moments(r, 7, 1)[1] - analytic_J1(r)
    )
    checks["spin-sum linearity in D (D=8 holdout), rel"] = poly_diag[
        "linearity_D8_relative"
    ]
    checks["spin-sum hermiticity, abs"] = poly_diag["hermiticity_abs"]
    # Second scale: fresh inputs at mu', compared with exact Laurent rescaling.
    mu2b = SECOND_SCALE[name] or m * m
    xb = quark_inputs(mom, m, mu2b)
    cdr_b = direct(G, xb)
    ellb = math.log(mu2b / mu2)
    checks["second-scale bare vs exp(2 eps ell) rescaling, max abs"] = max(
        abs(rescale(cdr["bare"], ellb)[t][p] - cdr_b["bare"][t][p])
        for t in TERMS
        for p in POWERS
    )
    checks["second-scale UV finite invariance, max abs"] = max(
        abs(cdr["uv"][t][0] - cdr_b["uv"][t][0]) for t in TERMS
    )

    def v_shift(xx):
        """CDR - HV of V = 2<B|M1,h> (bare), complex, at eps^0 and eps^1."""
        return {
            k: 2
            * (
                G["B", "B"][1] * xx["ps"][k - 1]
                + G["B", "Sg"][1] * xx["fm"][k - 1]
                + G["B", "Sp"][1] * xx["fp"][k - 1]
            )
            for k in (0, 1)
        }

    born_heavy = {
        "event_scale": {"mu_squared_GeV2": mu2, "dV_bare": v_shift(x)},
        "second_scale": {"mu_squared_GeV2": mu2b, "dV_bare": v_shift(xb)},
        "born_polynomial_<B|B>": {"eps0": G["B", "B"][0], "eps1": G["B", "B"][1]},
    }
    # Native weights at the event scale and their exact massive one-loop scale
    # transport furnish a separate check of both complex evanescent overlaps.
    e0, e1, e2 = (slopes_native["e" + str(i)] for i in range(3))
    slopes = (e0, e1, e2)
    native_delta = {
        p: ordered_sum(slopes[i] * complex(*w[i][str(p - 1)]) for i in range(3))
        for p in (0, 1)
    }
    checks["quark two-scale direct vs pinned Born-heavy CDR-minus-HV overlap, abs"] = (
        max(
            abs(
                born_heavy[which]["dV_bare"][p]
                - native_delta[p]
                - (ellb * native_delta[0] if which == "second_scale" and p == 1 else 0)
            )
            for which in ("event_scale", "second_scale")
            for p in (0, 1)
        )
    )
    born_heavy["native_event_scale"] = {"mu_squared_GeV2": mu2, "dV_bare": native_delta}
    if (ml := ev["controls"]["qq_madloop_at_mu_one"]) is not None:
        for power, tag in ((-1, "m1"), (0, "0")):
            target = complex(
                float(ml["heavy_bare_re_eps_" + tag]),
                float(ml["heavy_bare_im_eps_" + tag]),
            )
            if abs(2 * v_new[power] - target) > 3e-17:
                raise ValueError(
                    "500 GeV independent MadLoop signed heavy interference"
                )
    # Alternate quadratures for the error model (same structures).
    xa = quark_inputs(mom, m, mu2, level=8, n_ff=300)
    cdr_a = direct(G, xa)
    sens = {
        s: {t: {p: abs(cdr_a[s][t][p] - cdr[s][t][p]) for p in POWERS} for t in TERMS}
        for s in SCHEMES
    }
    # The HV release difference measures input-model differences (P, form factors,
    # spin conventions); it is added in full since CDR uses the same inputs.
    hvdiff = {
        s: {t: {p: abs(hvd[s][t][p] - hv_ref[s][t][p]) for p in POWERS} for t in TERMS}
        for s in SCHEMES
    }
    routediff = {
        s: {t: {p: abs(cdr[s][t][p] - rev[s][t][p]) for p in POWERS} for t in TERMS}
        for s in SCHEMES
    }
    sources = radii.qq_sources(ev, ev["controls"], G, x)
    err = {
        s: {
            t: {
                p: max(
                    sources["native_CDR_scalar_cells"][s][t][p],
                    sources["native_HV_plus_evanescent"][s][t][p],
                )
                + sources["binary64_before_cancellation"][s][t][p]
                for p in POWERS
            }
            for t in TERMS
        }
        for s in SCHEMES
    }
    return {
        "cdr": cdr,
        "hv_ref": hv_ref,
        "hv_direct": hvd,
        "reversed": rev,
        "evanescent": ev_terms,
        "born_heavy_shifts": born_heavy,
        "second_scale": {
            "mu_squared_GeV2": mu2b,
            "bare": cdr_b["bare"],
            "uv": cdr_b["uv"],
        },
        "error": err,
        "error_components": {
            **sources,
            "alternate_quadrature_diagnostic": sens,
            "d4_vs_hv_release": hvdiff,
            "direct_vs_reversed_route": routediff,
        },
        "inputs": x,
        "checks": checks,
    }


# ------------------------------------------------------------------ gluon ----


def gluon_event(name, ev):
    hv = ev["hv_dhh"]["gg"]
    hvb = {t: padp(cser(v)) for t, v in hv["bare"].items()}
    hvu = {t: padp(cser(v)) for t, v in hv["uv_renormalized"].items()}
    ctl = ev["controls"]
    comps = {
        "open_H": radii.z(ctl["gg_terms"]["open_higgs_heavy"]),
        "symmetric_closed_H": radii.z(ctl["gg_terms"]["symmetric_closed_higgs_heavy"]),
        "commutator_closed_H": radii.z(
            ctl["gg_commutator"]["cdr_minus_hv_one_loop_epsilon_one_unit_gs"]
        ),
    }
    dv1 = ordered_sum(comps.values())
    c = C_HEAVY
    # bare M2 = A2 - z M1; V = 2<B|M1> gains eps dV1 in CDR; z = c/eps + ...
    shift = -c * dv1
    bare_i = dict(hvb["interference_2M0M2"])
    bare_i[0] += shift
    bare = {
        "interference_2M0M2": bare_i,
        "square_M1": dict(hvb["square_M1"]),
        "sum": padp(add(bare_i, hvb["square_M1"])),
    }
    uv = {t: dict(v) for t, v in hvu.items()}
    cdr = {"bare": bare, "uv": uv, "hard": uv}
    mixed_hv = ev["mixed_dlh_hv"]["gg"]["renormalized"]
    mixed_cdr = ev["mixed_dlh_cdr"]["gg"]["renormalized"]
    cV0 = complex(*mixed_hv["one_loop_cross_2L_H"]["-1"])
    checks = {
        "HV bare eps^-1 of 2<B|M2> = -c V0 (complex), abs": abs(
            hvb["interference_2M0M2"][-1] + cV0
        ),
        "HV UV poles vanish, max abs": max(
            abs(hvu[t][p]) for t in TERMS for p in (-4, -3, -2, -1)
        ),
        "HV bare square poles vanish (finite M1h), max abs": max(
            abs(hvb["square_M1"][p]) for p in (-4, -3, -2, -1)
        ),
        "HV bare eps^-2 vanishes, abs": abs(hvb["interference_2M0M2"][-2]),
        "dV1 equals sum of open-H, symmetric and commutator components, abs": abs(
            dv1 - complex(*ev["mixed_gg_extra_spin"]["full_extra_dV1"])
        ),
        "mixed CDR-HV UV cross finite = c dV1 (complex), abs": abs(
            complex(*mixed_cdr["one_loop_cross_2L_H"]["0"])
            - complex(*mixed_hv["one_loop_cross_2L_H"]["0"])
            - c * dv1
        ),
        "mixed CDR-HV bare cross finite vanishes, abs": abs(
            complex(*ev["mixed_dlh_cdr"]["gg"]["bare"]["one_loop_cross_2L_H"]["0"])
            - complex(*ev["mixed_dlh_hv"]["gg"]["bare"]["one_loop_cross_2L_H"]["0"])
        ),
    }
    V = {int(k): complex(*v) for k, v in ev["mixed_gg_hv_V_2B_M1h_bare"].items()}
    ell = math.log(ev["mu_squared_GeV2"] / ev["top_mass_GeV"] ** 2)
    checks[
        "HV bare - UV finite of 2<B|M2> = -c(V[1] + ell V[0]) (complex, mixed V), abs"
    ] = abs(
        hvb["interference_2M0M2"][0]
        - hvu["interference_2M0M2"][0]
        + c * (V[1] + ell * V[0])
    )
    checks["HV V[0] vs -eps^-1 pole / c (complex), abs"] = abs(
        c * V[0] + hvb["interference_2M0M2"][-1]
    )
    checks["CDR bare - UV finite of 2<B|M2> = -c(V[1] + dV1 + ell V[0]), abs"] = abs(
        cdr["bare"]["interference_2M0M2"][0]
        - cdr["uv"]["interference_2M0M2"][0]
        + c * (V[1] + dv1 + ell * V[0])
    )
    # Per-helicity, per-colour finiteness of renormalized M2 and of M1 (physical states).
    worst = 0.0
    for ch in ("qqbar", "gg"):
        rows = ev["per_helicity_uv"][ch]
        if len(rows) != 16 or {tuple(h["helicity"]) for h in rows} != set(
            itertools.product((-1, 1), repeat=4)
        ):
            raise ValueError("UV finiteness requires every helicity")
        for h in rows:
            fields = (
                ([h["M2_uv"]], [h["M1_uv"]])
                if ch == "qqbar"
                else (h["M2_uv_ordered"], h["M1_ordered"])
            )
            count = 1 if ch == "qqbar" else 3
            if any(len(cols) != count for cols in fields):
                raise ValueError("UV finiteness colour coverage")
            for ix, cols in enumerate(fields):
                powers = (
                    (-2, -1, 0)
                    if ix == 0
                    else ((-1, 0, 1, 2) if ch == "qqbar" else (0, 1))
                )
                for col in cols:
                    if tuple(r["power"] for r in col) != powers:
                        raise ValueError("UV amplitude depth")
                    d = {r["power"]: radii.z(r) for r in col}
                    worst = max(
                        worst,
                        max((abs(d[p]) for p in powers if p < 0), default=0)
                        / max(abs(d[0]), 1e-300),
                    )
    checks["per-helicity per-colour UV M2 poles / |finite|, max"] = worst
    e = ev["hv_dhh_errors"]["gg"]
    shift_sources = radii.gg_shift_sources(ev, ctl, comps)
    dv_err = ordered_sum(shift_sources.values())
    pole = radii.gg_pole_sources(ctl)
    sources = {
        k: radii.zero_budget()
        for k in (
            *pole,
            "open_H_pole_closed_form",
            "extra_spin_shift",
            "binary64_before_cancellation",
        )
    }
    for sch, src in (
        ("bare", "bare"),
        ("uv", "uv_renormalized"),
        ("hard", "uv_renormalized"),
    ):
        for key, delta in pole.items():
            model = e[key]
            sources[key][sch] = radii.complete(
                {-1: delta if sch == "bare" else 0, 0: model[src]["interference"]},
                {0: model[src]["square"]},
            )
        if sch == "bare":
            sources["extra_spin_shift"][sch] = radii.complete({0: dv_err}, {})
            sources["open_H_pole_closed_form"][sch] = radii.complete(
                {-1: radii.open_pole_radius(ev, ctl)}, {}
            )
        ii = {
            p: 32
            * ULP
            * (
                abs(
                    hvb["interference_2M0M2"][p]
                    if sch == "bare"
                    else hvu["interference_2M0M2"][p]
                )
                + (
                    c * ordered_sum(abs(v) for v in comps.values())
                    if p == 0 and sch == "bare"
                    else 0
                )
            )
            for p in POWERS
        }
        ss = {p: 32 * ULP * abs(cdr[sch]["square_M1"][p]) for p in POWERS}
        sources["binary64_before_cancellation"][sch] = radii.complete(ii, ss)
    err = {
        s: {
            t: {p: ordered_sum(v[s][t][p] for v in sources.values()) for p in POWERS}
            for t in TERMS
        }
        for s in SCHEMES
    }
    return {
        "cdr": cdr,
        "hv": {"bare": hvb, "uv": hvu, "hard": hvu},
        "hv_ref": {"bare": hvb, "uv": hvu, "hard": hvu},
        "c_dV1": c * dv1,
        "dV1": dv1,
        "dV1_components": comps,
        "error": err,
        "error_c_dV1": dv_err,
        "sources_c_dV1": shift_sources,
        "error_components": sources,
        "checks": checks,
    }


# --------------------------------------------------------------- Agarwal ----


def paper_points(csv_text):
    rows = [line.split(",") for line in csv_text.strip().splitlines()]
    head = rows[0]
    out = []
    for r in rows[1:]:
        d = dict(zip(head, r))
        f = {k: float(Fraction(d[k])) for k in ("x12", "x23", "x35", "x45", "x14")}
        s = f["x12"]
        root = math.sqrt(s)
        k2 = 12 / 23
        e3 = (s - f["x45"]) / (2 * root)
        e4 = (s - f["x35"]) / (2 * root)
        z3 = -f["x23"] / root - e3
        z4 = e4 + f["x14"] / root
        x3 = math.sqrt(e3 * e3 - 1 - z3 * z3)
        tt = (k2 - s - 2 + 2 * root * (e3 + e4)) / 2
        x4 = (e3 * e4 - z3 * z4 - tt) / x3
        y4 = math.sqrt(e4 * e4 - 1 - z4 * z4 - x4 * x4)
        mom = [
            [root / 2, 0, 0, root / 2],
            [root / 2, 0, 0, -root / 2],
            [e3, x3, 0, z3],
            [e4, x4, y4, z4],
            [root - e3 - e4, -x3 - x4, -y4, -z3 - z4],
        ]
        out.append((d["point"], mom, s / 4))
    return out


def agarwal(doc):
    table = {}
    for line in doc["agarwal_table_csv"].strip().splitlines()[1:]:
        p, ch, sch, st, pw, val, err, printed = line.split(",")
        if ch == "qqbar" and st == "hh" and int(pw) >= -2:
            table[p, sch, int(pw)] = (float(val), float(err), printed)
    primary = doc["agarwal_primary"]
    printed_rows = {
        (r["point"], r["scheme"], r["power"]): r
        for r in primary["all_transcribed_centres_and_original_quoted_errors_matched"]
    }
    if set(table) != set(printed_rows) or len(printed_rows) != 12:
        raise ValueError("Agarwal primary table coverage")
    for key, (val, err, printed) in table.items():
        primary_row = printed_rows[key]
        qerr = primary_row["published_uncertainty"]
        if (
            printed != primary_row["printed"]
            or float(printed.split("(")[0]) != val
            or (qerr is None) != ("(" not in printed)
            or (qerr is not None and abs(float(qerr) - err) > 1e-20)
        ):
            raise ValueError(
                f"Agarwal signed printed result or published uncertainty changed: {key}"
            )
    hv_calc = {
        (r["point"], r["scheme"], r["power"]): r["calculated"]
        for r in doc["hv_agarwal_rows"]
    }
    rows = []
    for name, mom, mu2 in paper_points(doc["paper_points_csv"]):
        G, diag = qk.cdr_polynomials(mom, 1.0)
        x = quark_inputs(mom, 1.0, mu2)
        res = {"cdr": direct(G, x), "hv": direct(qk.hv_poly(G), x)}
        l = math.log(4 * math.pi) - 0.5772156649015329 - math.log(mu2)
        conv = exp_series(2 * l, 6)
        norm = (8 * math.pi**2) ** 2
        for (pt, sch, pw), (val, err, printed) in sorted(table.items()):
            if pt != name:
                continue
            out = {}
            for ext in ("cdr", "hv"):
                if sch == "bare":
                    ser = mul(conv, res[ext]["bare"]["interference_2M0M2"], -4, 0)
                else:
                    ser = res[ext]["uv"]["interference_2M0M2"]
                out[ext] = norm * ser[pw].real
            quoted = "(" in printed
            rows.append(
                {
                    "point": pt,
                    "scheme": sch,
                    "power": pw,
                    "new_cdr": out["cdr"],
                    "new_hv_external_states": out["hv"],
                    "published": val,
                    "printed": printed,
                    "paper_table": printed_rows[pt, sch, pw]["table"],
                    "csv_tolerance": err,
                    "quoted_uncertainty": err if quoted else None,
                    "difference": out["cdr"] - val,
                    "pull": (out["cdr"] - val) / err if quoted else None,
                    "hv_package_reconstruction": hv_calc.get((pt, sch, pw)),
                    "new_minus_hv_package": out["cdr"] - hv_calc[(pt, sch, pw)],
                    "linearity_D8": diag["linearity_D8_relative"],
                }
            )
    return rows


# ------------------------------------------------------------- quadratic ----


def quadratic(doc, dhh, ext="cdr"):
    """Same code path for ext='cdr' (new) and ext='hv' (holdout against the mixed HV table)."""
    rows = []
    for name, ev in doc["events"].items():
        for ch in ("qqbar", "gg"):
            for s in SCHEMES:
                lsch = {"bare": "bare", "uv": "renormalized", "hard": "hard"}[s]
                L = ev["light_dll"][ch][lsch]
                lp = L["epsilon_powers"]
                M = ev["mixed_dlh_cdr"][ch][lsch] if ext == "cdr" else None
                Mh = ev["mixed_dlh_hv"][ch][lsch]
                H = dhh[name][ch]
                per = {}
                errs = {}
                for t, lk, mk in (
                    ("interference_2M0M2", "born_two_loop", "two_loop_2B_M2lh"),
                    ("square_M1", "one_loop_squared", "one_loop_cross_2L_H"),
                    ("sum", "double_virtual", "total"),
                ):
                    key = {
                        "two_loop_2B_M2lh": "two_loop",
                        "one_loop_cross_2L_H": "cross",
                        "total": "sum",
                    }[mk]
                    if ext == "cdr":
                        me = M["conditional_abs_error"][key]
                        mv = M[mk]
                    else:
                        me = {
                            "two_loop": {str(p): 0.0 for p in POWERS},
                            "cross": Mh["cross_error"],
                            "sum": Mh["total_conditional_abs_error"],
                        }[key]
                        mv = Mh[mk]
                    hh = H["cdr"] if ext == "cdr" else H["hv_ref"]
                    per[t] = {
                        "nl2": {p: L[f"{lk}_{ext}"][lp.index(p)] for p in POWERS},
                        "nlnh": {p: mv[str(p)][0] for p in POWERS},
                        "nh2": {p: hh[s][t][p].real for p in POWERS},
                    }
                    errs[t] = {
                        "nl2": {
                            p: L[f"{lk}_{ext}_abs_error"][lp.index(p)] for p in POWERS
                        },
                        "nlnh": {p: me[str(p)] for p in POWERS},
                        "nh2": {p: H["error"][s][t][p] for p in POWERS},
                    }
                mixed_increment = {t: 0.0 for t in TERMS}
                if ch == "gg" and ext == "cdr" and s in ("bare", "uv"):
                    # The original native CDR two-loop scalar row contains its commutator
                    # scalar radius. The mixed UV cross additionally already includes the
                    # two scalar bounds and the explicit one-ulp numerator response.
                    shift = H["sources_c_dV1"]
                    extra = (
                        shift["commutator_projection_roundoff"]
                        + shift["commutator_numerator_holdout_model"]
                        + shift["binary64_before_cancellation"]
                    )
                    mixed_increment["interference_2M0M2"] = (
                        extra + shift["commutator_numerator_one_ulp"]
                    )
                    mixed_increment["square_M1"] = extra if s == "uv" else 0.0
                    mixed_increment["sum"] = (
                        mixed_increment["interference_2M0M2"]
                        + mixed_increment["square_M1"]
                    )
                    for t, delta in mixed_increment.items():
                        errs[t]["nlnh"][0] += delta
                weighted = {
                    t: {
                        p: ordered_sum(WEIGHTS[k] * per[t][k][p] for k in WEIGHTS)
                        for p in POWERS
                    }
                    for t in per
                }
                werr = {
                    t: {
                        p: ordered_sum(WEIGHTS[k] * errs[t][k][p] for k in WEIGHTS)
                        + 4
                        * ULP
                        * ordered_sum(WEIGHTS[k] * abs(per[t][k][p]) for k in WEIGHTS)
                        for p in POWERS
                    }
                    for t in per
                }
                closure = max(
                    abs(
                        weighted["sum"][p]
                        - weighted["interference_2M0M2"][p]
                        - weighted["square_M1"][p]
                    )
                    for p in POWERS
                )
                rows.append(
                    {
                        "event": name,
                        "channel": ch,
                        "scheme": s,
                        "per_unit": per,
                        "per_unit_conditional_abs_error": errs,
                        "mixed_additional_finite_error": mixed_increment,
                        "weighted_25_5_1": weighted,
                        "weighted_conditional_abs_error": werr,
                        "summand_closure_abs": closure,
                    }
                )
    return rows


def hv_quadratic_holdout(doc, dhh, weights=None):
    """The CDR assembly code run on HV inputs must rebuild the released HV 25/5/1 table."""
    rows = quadratic(doc, dhh, "hv")
    if weights:
        for r in rows:
            for t in r["per_unit"]:
                r["weighted_25_5_1"][t] = {
                    p: ordered_sum(weights[k] * r["per_unit"][t][k][p] for k in weights)
                    for p in POWERS
                }
    got = {
        (r["event"], r["channel"], r["scheme"]): r["weighted_25_5_1"]["sum"]
        for r in rows
    }
    smap = {"bare": "bare", "renormalized": "uv", "hard": "hard"}
    worst_abs = worst_rel = 0.0
    for r in doc["hv_monomial_rows"]:
        g = got[r["event"], r["channel"], smap[r["scheme"]]]
        for i, p in enumerate(r["powers"]):
            ref = r["closed_flavour_quadratic_part_nl5_nh1"][i]
            worst_abs = max(worst_abs, abs(g[p] - ref))
            if abs(ref) > 1e-15:
                worst_rel = max(worst_rel, abs(g[p] - ref) / abs(ref))
    return worst_abs, worst_rel
