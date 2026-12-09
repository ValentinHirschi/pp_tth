#!/usr/bin/env python3
"""Coefficient of n_l n_h in the NNLO double virtual for qqbar, gg -> t tbar H.

    D[lh] = 2 Re<M0|M2>[lh] + 2 Re<M1_l|M1_h>

The two-loop interference 2Re<B|M2_lh> is read from the released native
benchmarks (no two-loop integral is recomputed here).  The one-loop cross term
2Re<M1_l|M1_h> is formed here from released per-helicity colour vectors:

  * M1_l  = coefficient of n_l in the one-loop amplitude
            (one_loop_squared exporter, LightQuarkCalculator, n_light=1),
  * M1_h  = coefficient of n_h in the one-loop amplitude, n_h=1
            (double_heavy_double_virtual native fixed events).

The coherent sum is over the 16 physical HV helicities and the full SU(3)
colour metric, with conjugation of the light vector coefficientwise at real
epsilon on the +i0 sheet.  Only the Python standard library is used.

Run:  python -B mixed_light_heavy_double_virtual/mixed.py [--out DIR]
"""

from __future__ import annotations

from arithmetic import ordered_sum

import argparse
import gzip
import hashlib
import json
import itertools
import math
import errors
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

INPUTS = {
    "light_500": "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json",
    "light_1tev": "one_loop_squared/fixtures/squared_amplitudes_1tev.json",
    "heavy_fixed": "double_heavy_double_virtual/fixtures/fixed_events.json.gz",
    "heavy_totals": "double_heavy_double_virtual/fixtures/results.json",
    "gg_symmetric_class": "benchmarks/two-loop-closed-higgs-compton.json",
    "gg_cdr_commutator": "benchmarks/renormalization/closed-higgs-commutator-cdr.json",
    # gg M1_h: released native ordered heavy one-loop amplitudes (eps^0, eps^1 at mu = m_t)
    "gg_heavy_released": "benchmarks/two-loop-complete-mixed-gg-helicities.json.gz",
    "two_loop_qq": "benchmarks/two-loop-mixed-fermions.json",
    "two_loop_gg": "benchmarks/two-loop-complete-mixed-gg.json",
    "light_squared": "light_squared_double_virtual/fixtures/native_double_virtual.json.gz",
    "light_squared_summary": "light_squared_double_virtual/fixtures/summary.json",
}

LOOP = 1.0 / (16.0 * math.pi**2)
T_F = 0.5
C_LIGHT = 4.0 / 3.0 * T_F * LOOP  # c = (4/3) T_F /(16 pi^2): MS-bar light counterterm residue
POWERS = (-4, -3, -2, -1, 0)  # reported Laurent orders of D[lh]

# SU(3) colour metrics <i|j> summed over all colours (unaveraged).
# qqbar basis (T^a_ji T^a_kl, delta_ji delta_kl); gg basis (T^aT^b, T^bT^a, delta^ab 1).
GRAM = {
    "qqbar": [[2.0, 0.0], [0.0, 9.0]],
    "gg": [[16.0 / 3.0, -2.0 / 3.0, 4.0], [-2.0 / 3.0, 16.0 / 3.0, 4.0], [4.0, 4.0, 24.0]],
}

EVENTS = {
    "archived": {"light": "light_500", "label": "archived 500 GeV event, mu^2 = 1 GeV^2, m_t = 173.3 GeV"},
    "authors": {
        "light": "light_1tev",
        "label": "authors' 1 TeV event (Buccioni et al.), mu = m_t = 175 GeV",
    },
}


def path(key):
    return os.path.join(ROOT, INPUTS[key])


def load(key):
    p = path(key)
    with gzip.open(p, "rt") if p.endswith(".gz") else open(p) as f:
        return json.load(f)


def sha256(key):
    h = hashlib.sha256()
    with open(path(key), "rb") as f:
        h.update(f.read())
    return h.hexdigest()


# ---------------------------------------------------------------- series ----
# A Laurent series is a dict {power: complex}.  Colour vectors are lists of
# such series (one per basis element).


def series_from_pairs(pairs, powers):
    return {p: complex(re, im) for p, (re, im) in zip(powers, pairs, strict=True)}


def series_from_records(records):
    series = {r["power"]: complex(r["re"], r["im"]) for r in records}
    if len(series) != len(records) or sorted(series) != list(range(min(series), max(series) + 1)):
        raise ValueError("missing or duplicate Laurent powers")
    return series


def add(a, b, scale=1.0):
    out = dict(a)
    for p, v in b.items():
        out[p] = out.get(p, 0j) + scale * v
    return out


def conj_convolve(a, b, top):
    """sum_{i+j=n} conj(a_i) b_j for n <= top (only orders fully covered)."""
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= top:
                out[i + j] = out.get(i + j, 0j) + x.conjugate() * y
    return out


ZERO_TOL = 1e-100  # leading coefficients below this are round-off of structural zeros


def trim(series):
    """Drop leading orders that are round-off of an exact (structural) zero."""
    out = dict(series)
    for p in sorted(series):
        if abs(series[p]) > ZERO_TOL:
            break
        del out[p]
    return out


def coverage(a, b):
    """Highest total order n for which every term conj(a_i) b_{n-i} exists."""
    amin, amax, bmin, bmax = min(a), max(a), min(b), max(b)
    return min(amin + bmax, bmin + amax)


def colour_cross(left, right, gram, top):
    """sum_{ij} conj(left_i) G_ij right_j as a Laurent series through `top`."""
    out = {}
    for i, li in enumerate(left):
        for j, rj in enumerate(right):
            g = gram[i][j]
            if g == 0.0:
                continue
            for p, v in conj_convolve(li, rj, top).items():
                out[p] = out.get(p, 0j) + g * v
    return out


# ------------------------------------------------------------- amplitudes ----


def helicities(rows, field):
    """Join independent releases by the four physical helicities."""
    by_spin = {tuple(row[field]): row for row in rows}
    expected = set(itertools.product((-1, 1), repeat=4))
    if len(rows) != 16 or set(by_spin) != expected:
        raise ValueError(f"missing, duplicated or invalid {field} rows")
    return [by_spin[key] for key in sorted(expected)]


def fixed_event(docs, name):
    events = [e for e in docs["heavy_fixed"]["events"] if e["event"] == name]
    if len(events) != 1:
        raise ValueError(f"expected one double-heavy event {name!r}")
    return events[0]


def light_vectors(light_doc, channel, kind):
    ch = light_doc["channels"][channel]
    powers = ch["light"]["epsilon_powers"]
    rows = []
    for h in helicities(ch["helicities"], "helicities"):
        cols = len(ch["colour_basis"])
        vec = [trim(series_from_pairs([order[c] for order in h[kind]], powers)) for c in range(cols)]
        rows.append((tuple(h["helicities"]), vec))
    return rows


def born_vectors(light_doc, channel):
    ch = light_doc["channels"][channel]
    out = []
    for h in helicities(ch["helicities"], "helicities"):
        out.append((tuple(h["helicities"]), [{0: complex(*c)} for c in h["born"]]))
    return out


def heavy_vectors(heavy_event, channel, kind):
    """kind: 'bare' or 'uv'.  gg M1_h is UV finite and equal in both schemes."""
    rows = []
    for h in helicities(heavy_event[channel]["helicities"], "helicity"):
        if channel == "gg":
            vec = [trim(series_from_records(col)) for col in h["M1_ordered"]]
        else:
            octet = trim(series_from_records(h["M1_bare" if kind == "bare" else "M1_uv"]))
            vec = [octet, {}]
        rows.append((tuple(h["helicity"]), vec))
    return rows


def spin_colour_cross(left_rows, right_rows, gram, top):
    total = {}
    per_hel = []
    for (hl, lv), (hr, rv) in zip(left_rows, right_rows, strict=True):
        if hl != hr:
            raise ValueError(f"helicity order mismatch {hl} vs {hr}")
        x = colour_cross(lv, rv, gram, top)
        per_hel.append((hl, x))
        for p, v in x.items():
            total[p] = total.get(p, 0j) + v
    return total, per_hel


def double_inner(series):
    """Twice the oriented complex inner product. Its real part is physical."""
    return {p: (None if v is None else 2.0 * v) for p, v in series.items()}


def pair(v):
    return None if v is None else [v.real, v.imag]


def subtract_ir(light_rows, born_rows, z1):
    """Amplitude-level minimal IR subtraction of the n_l coefficient: L - (z1/eps) M0."""
    out = []
    for (h, lv), (hb, bv) in zip(light_rows, born_rows, strict=True):
        assert h == hb
        vec = []
        for l, b in zip(lv, bv):
            v = add(l, {-1: -z1 * b.get(0, 0j)})
            if z1 and -1 in v:
                # The n_l pole of the renormalized one-loop amplitude is exactly z1 M0:
                # the residual is binary64 cancellation and is checked, then removed.
                if abs(v[-1]) > 64 * 2.0**-52 * max(abs(z1 * b.get(0, 0j)), abs(l.get(-1, 0j))):
                    raise ValueError(f"IR pole of the light amplitude not cancelled: {abs(v[-1])}")
                IR_RESIDUAL[0] = max(IR_RESIDUAL[0], abs(v[-1]))
                del v[-1]
            vec.append(trim(v))
        out.append((h, vec))
    return out


IR_RESIDUAL = [0.0]


def released_gg_heavy(doc, point, mu2_event, mu2_release):
    """Released ordered gg M1_h per helicity, rescaled exactly from mu_release to mu_event.

    The heavy gg amplitude is UV finite, so bare = renormalized and
    M1_h(mu) = (mu^2/mu_rel^2)^eps M1_h(mu_rel) holds coefficientwise:
    eps^0 unchanged, eps^1 -> eps^1 + ln(mu^2/mu_rel^2) eps^0.
    """
    ell = math.log(mu2_event / mu2_release)
    rows = [p for p in doc if p["point"] == point]
    assert len(rows) == 1
    hel = []
    for h in helicities(rows[0]["helicities"], "helicities"):
        o0 = [complex(x["re"], x["im"]) for x in h["heavy_one_loop_finite"]["ordered"]]
        o1 = [complex(x["re"], x["im"]) for x in h["heavy_one_loop_epsilon_one"]["ordered"]]
        cols = []
        for a, b in zip(o0, o1):
            b = b + ell * a
            cols.append(
                [{"power": 0, "re": a.real, "im": a.imag}, {"power": 1, "re": b.real, "im": b.imag}]
            )
        hel.append({"helicity": h["helicities"], "M1_ordered": cols})
    return hel


def released_gg_heavy_born(gg_doc, point, mu2_event):
    """Released 2<M0|M1_h> spin sum (eps^0, eps^1) rescaled to mu_event."""
    p = {q["point"]: q for q in gg_doc["points"]}[point]
    ell = math.log(mu2_event / p["mu_squared_GeV2"])
    f0 = complex(
        p["per_light"]["heavy_one_loop_finite"]["re"], p["per_light"]["heavy_one_loop_finite"]["im"]
    )
    f1 = complex(
        p["per_light"]["heavy_one_loop_epsilon_one"]["re"],
        p["per_light"]["heavy_one_loop_epsilon_one"]["im"],
    )
    return {0: f0, 1: f1 + ell * f0}


def heavy_event(docs, ev):
    """Match quark and gluon sources at a common event and scale."""
    snap = fixed_event(docs, ev)
    gpts = {q["point"]: q for q in docs["two_loop_gg"]["points"]}
    mu2_rel = gpts[ev]["mu_squared_GeV2"]
    gg_h = released_gg_heavy(docs["gg_heavy_released"], ev, snap["mu_squared_GeV2"], mu2_rel)
    born = released_gg_heavy_born(docs["two_loop_gg"], ev, snap["mu_squared_GeV2"])
    gg = {
        "helicities": gg_h,
        "spin_colour_sum": {
            "one_loop_heavy_interference": [
                {"power": k, "re": v.real, "im": v.imag} for k, v in born.items()
            ]
        },
    }
    return {
        "event": ev,
        "momenta_GeV": snap["momenta_GeV"],
        "mu_squared_GeV2": snap["mu_squared_GeV2"],
        "top_mass_GeV": snap["top_mass_GeV"],
        "qqbar": snap["qqbar"],
        "gg": gg,
        "gg_release_mu_squared_GeV2": mu2_rel,
    }


# ---------------------------------------------------------- two-loop input ----


def two_loop_inputs(qq_doc, gg_doc):
    """2<M0|M2_lh> per (n_l n_h) unit, complex, orders -4..0, HV (+ CDR where present)."""
    out = {}
    pts = {p["point"]: p for p in qq_doc["points"]}
    arch = pts["archived"]
    assert arch["mu_squared"] == 1.0 and arch["top_mass"] == 173.3
    pw = qq_doc["epsilon_powers"]

    def ser(lst):
        return {p: complex(v["re"], v["im"]) for p, v in zip(pw, lst) if p <= 0}

    out[("archived", "qqbar")] = {
        "bare": ser(arch["qq_bare_per_pair"]),
        "renormalized": ser(arch["qq_uv_ren_per_pair"]),
        "cdr_bare": ser(arch["qq_cdr_bare_per_pair"]),
        "cdr_renormalized": ser(arch["qq_cdr_uv_ren_per_pair"]),
        "source": INPUTS["two_loop_qq"] + " points[archived] *_per_pair",
        "errors": {
            "bare": dict(zip(pw, arch["scalar_abs_bounds"]["qq_hv_bare"])),
            "renormalized": dict(zip(pw, arch["scalar_abs_bounds"]["qq_hv_ren"])),
            "cdr_bare": dict(zip(pw, arch["scalar_abs_bounds"]["qq_cdr_bare"])),
            "cdr_renormalized": dict(zip(pw, arch["scalar_abs_bounds"]["qq_cdr_ren"])),
            "hard": dict(zip(pw, arch["scalar_abs_bounds"]["qq_hv_ren"])),
            "kind": "released scalar_abs_bounds (propagated complex scalar errors)",
        },
    }
    bank = qq_doc["independent_published_scalar_bank"]
    assert abs(bank["mu_squared_GeV2"] - 30625.0) < 1e-6 and abs(bank["energy_GeV"] - 1000.0) < 1e-9
    out[("authors", "qqbar")] = {
        "bare": ser(bank["qq_bare"]),
        "renormalized": ser(bank["qq_ren"]),
        "cdr_bare": ser(bank["qq_bare_cdr"]),
        "cdr_renormalized": ser(bank["qq_ren_cdr"]),
        "source": INPUTS["two_loop_qq"] + " independent_published_scalar_bank (Buccioni 1 TeV, per pair)",
        "errors": {
            "bare": dict(zip(pw, bank["source_scalar_abs_error"]["qq_hv_bare"])),
            "renormalized": dict(zip(pw, bank["source_scalar_abs_error"]["qq_hv_ren"])),
            "cdr_bare": dict(zip(pw, bank["source_scalar_abs_error"]["qq_cdr_bare"])),
            "cdr_renormalized": dict(zip(pw, bank["source_scalar_abs_error"]["qq_cdr_ren"])),
            "hard": dict(zip(pw, bank["source_scalar_abs_error"]["qq_hv_ren"])),
            "kind": "released source_scalar_abs_error of the published AMFlow scalar bank",
        },
    }
    gpts = {p["point"]: p for p in gg_doc["points"]}

    def gg_series(d, scale, prefix):
        s = {p: 0j for p in (-4, -3, -2)}  # structural zeros stated by the release
        s[-1] = scale * complex(d[prefix + "_single"]["re"], d[prefix + "_single"]["im"])
        s[0] = scale * complex(d[prefix + "_finite"]["re"], d[prefix + "_finite"]["im"])
        return s

    def gg_err(b, ell=0.0):
        return {
            "bare": {-1: b["bare_single"], 0: b["bare_finite"] + 2 * abs(ell) * b["bare_single"]},
            "renormalized": {-1: b["uv_renormalized_single"], 0: b["uv_renormalized_finite"]},
            "hard": {-1: 0.0, 0: b["hard_finite"] + abs(ell) * b["uv_renormalized_single"]},
        }

    alt = gpts["archived"]["alternate_renormalization_scale"]
    assert alt["mu_squared_GeV2"] == 1.0 and alt["n_light"] == 5
    f = alt["five_flavour_spin_sum"]
    out[("archived", "gg")] = {
        "bare": gg_series(f, 0.2, "bare"),
        "renormalized": gg_series(f, 0.2, "uv_renormalized"),
        "hard": {
            -4: 0j,
            -3: 0j,
            -2: 0j,
            -1: 0j,
            0: 0.2 * complex(f["hard_finite"]["re"], f["hard_finite"]["im"]),
        },
        "source": INPUTS["two_loop_gg"]
        + " points[archived].alternate_renormalization_scale (mu^2=1, n_l=5) / 5",
        "errors": dict(
            gg_err(
                gpts["archived"]["per_light_scalar_bounds"],
                math.log(alt["mu_squared_GeV2"] / gpts["archived"]["mu_squared_GeV2"]),
            ),
            kind="native scalar radii propagated from mu=m_t: bare finite + 2|ell| bare single, UV finite unchanged, hard finite + |ell| UV single",
        ),
    }
    au = gpts["authors"]
    assert abs(au["mu_squared_GeV2"] - 30625.0) < 1e-6
    pl = au["per_light"]
    out[("authors", "gg")] = {
        "bare": gg_series(pl, 1.0, "bare"),
        "renormalized": gg_series(pl, 1.0, "uv_renormalized"),
        "hard": {
            -4: 0j,
            -3: 0j,
            -2: 0j,
            -1: 0j,
            0: complex(pl["hard_finite"]["re"], pl["hard_finite"]["im"]),
        },
        "source": INPUTS["two_loop_gg"] + " points[authors].per_light (mu = m_t)",
        "errors": dict(gg_err(au["per_light_scalar_bounds"]), kind="released per_light_scalar_bounds"),
    }
    # Same-event gg at mu = m_t for the archived kinematics (scale control only).
    pa = gpts["archived"]["per_light"]
    out[("archived_mu_mt", "gg")] = {
        "bare": gg_series(pa, 1.0, "bare"),
        "renormalized": gg_series(pa, 1.0, "uv_renormalized"),
        "hard": {
            -4: 0j,
            -3: 0j,
            -2: 0j,
            -1: 0j,
            0: complex(pa["hard_finite"]["re"], pa["hard_finite"]["im"]),
        },
        "source": INPUTS["two_loop_gg"] + " points[archived].per_light (mu = m_t = 173.3 GeV)",
    }
    # qq minimal IR subtraction leaves the n_l n_h coefficient unchanged.
    for ev in ("archived", "authors"):
        out[(ev, "qqbar")]["hard"] = dict(out[(ev, "qqbar")]["renormalized"])
    return out


# ------------------------------------------------------------ assembly ----


def compute_cross(light_doc, heavy_event, channel):
    """Return the complex series <M1_l|M1_h> (colour+spin summed) per scheme."""
    gram = GRAM[channel]
    born = born_vectors(light_doc, channel)
    lb = light_vectors(light_doc, channel, "light_bare")
    lr = light_vectors(light_doc, channel, "light_renormalized")
    hb = heavy_vectors(heavy_event, channel, "bare")
    hr = heavy_vectors(heavy_event, channel, "uv")
    z1 = C_LIGHT if channel == "gg" else 0.0  # n_l part of the one-loop IR Z (colour diagonal)
    lh = subtract_ir(lr, born, z1)
    res = {}
    for name, L, H in (("bare", lb, hb), ("renormalized", lr, hr), ("hard", lh, hr)):
        top = min(
            coverage(l, h)
            for (_, lv), (_, hv) in zip(L, H, strict=True)
            for i, l in enumerate(lv)
            for j, h in enumerate(hv)
            if gram[i][j] and l and h
        )
        top = min(top, 0)
        total, per_hel = spin_colour_cross(L, H, gram, top)
        res[name] = {
            "series": {p: (total.get(p, 0j) if p <= top else None) for p in POWERS},
            "complete_through": top,
            "per_helicity": per_hel,
            "left": L,
            "right": H,
        }
    return res


def heavy_born_interference(light_doc, heavy_event, channel, kind):
    gram = GRAM[channel]
    total, _ = spin_colour_cross(
        born_vectors(light_doc, channel), heavy_vectors(heavy_event, channel, kind), gram, 2
    )
    return total


GG_MODULE_SPREAD = {}  # filled in main(): released mixed-module vs double-heavy-module M1_h (relative)


def module_spread(docs, ev, he):
    """Max relative difference between released gg M1_h and the independent double-heavy module."""
    snap = helicities(fixed_event(docs, ev)["gg"]["helicities"], "helicity")
    worst = 0.0
    for a, b in zip(he["gg"]["helicities"], snap):
        assert tuple(a["helicity"]) == tuple(b["helicity"])
        for p in (0, 1):
            x = [series_from_records(c).get(p, 0j) for c in a["M1_ordered"]]
            y = [series_from_records(c).get(p, 0j) for c in b["M1_ordered"]]
            scale = ordered_sum(abs(v) for v in y) + 1e-300
            worst = max(worst, max(abs(u - v) for u, v in zip(x, y)) / scale)
    return worst


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument(
        "--out", default=os.path.join(HERE, "fixtures"), help="output directory (default: fixtures/)"
    )
    args = ap.parse_args(argv)
    t0 = time.perf_counter()
    docs = {k: load(k) for k in INPUTS}
    t_load = time.perf_counter() - t0
    heavy_events = {ev: heavy_event(docs, ev) for ev in EVENTS}
    for ev in EVENTS:
        GG_MODULE_SPREAD[ev] = module_spread(docs, ev, heavy_events[ev])
    two = two_loop_inputs(docs["two_loop_qq"], docs["two_loop_gg"])
    results = {}
    timings = {"load_and_parse_inputs_s": t_load}
    for ev, meta in EVENTS.items():
        light_doc = docs[meta["light"]]
        he = heavy_events[ev]
        km = light_doc["kinematics"]
        assert km["mu_squared"] == he["mu_squared_GeV2"] and km["top_mass"] == he["top_mass_GeV"]
        assert km["momenta"] == he["momenta_GeV"]
        for ch in ("qqbar", "gg"):
            t1 = time.perf_counter()
            cross = compute_cross(light_doc, he, ch)
            timings[f"{ev}/{ch}/cross_all_schemes_s"] = time.perf_counter() - t1
            tl = two[(ev, ch)]
            row = {"two_loop_source": tl["source"], "schemes": {}}
            for scheme in ("bare", "renormalized", "hard"):
                c = cross[scheme]
                xi = double_inner(c["series"])  # complex 2<L|H>; physical = real part
                t = tl[scheme]
                tot = {p: (None if xi[p] is None else t.get(p, 0j) + xi[p]) for p in POWERS}
                cross_error = errors.cross_budget(
                    fixed_event(docs, ev), light_doc, c["left"], c["right"], ch, scheme, GRAM[ch], POWERS
                )
                source_error = {p: tl["errors"][scheme].get(p, 0.0) for p in POWERS}
                input_roundoff = {p: errors.copy_roundoff(t.get(p, 0j)) for p in POWERS}
                sum_roundoff = {
                    p: errors.copy_roundoff(tot[p]) if tot[p] is not None else 0.0 for p in POWERS
                }
                row["schemes"][scheme] = {
                    "two_loop_2B_M2lh": {str(p): [t.get(p, 0j).real, t.get(p, 0j).imag] for p in POWERS},
                    "one_loop_cross_2L_H": {str(p): pair(xi[p]) for p in POWERS},
                    "total": {str(p): pair(tot[p]) for p in POWERS},
                    "cross_complete_through_power": c["complete_through"],
                    "cross_error": cross_error,
                    "two_loop_scalar_abs_error": source_error,
                    "two_loop_binary64_ulp": input_roundoff,
                    "sum_binary64_ulp": sum_roundoff,
                    "two_loop_abs_error": {p: source_error[p] + input_roundoff[p] for p in POWERS},
                    "total_conditional_abs_error": {
                        p: source_error[p]
                        + input_roundoff[p]
                        + sum_roundoff[p]
                        + cross_error["conditional_absolute_sum"][p]
                        for p in POWERS
                    },
                    "two_loop_error_kind": tl["errors"]["kind"],
                    "cross_per_helicity_complex_2LH": [
                        [
                            list(h),
                            {str(p): pair(2 * x.get(p, 0j)) for p in POWERS if p <= c["complete_through"]},
                        ]
                        for h, x in c["per_helicity"]
                    ],
                }
            hb = heavy_born_interference(light_doc, he, ch, "bare")
            row["heavy_born_interference_2B_M1h_bare"] = {
                str(p): [2 * v.real, 2 * v.imag] for p, v in sorted(hb.items())
            }
            row["born_spin_colour_sum"] = light_doc["channels"][ch]["born_spin_colour_sum"]
            results[f"{ev}/{ch}"] = row
    out = {
        "schema": "pp_tth.mixed_light_heavy_double_virtual/2",
        "component": "per-unit n_l n_h NNLO double virtual; physical value = Re(2<B|M2_lh> + 2<L|H>), native GeV^-2",
        "summands": {
            "two_loop_2B_M2lh": "released native complex 2<M0|M2>[n_l n_h]",
            "one_loop_cross_2L_H": "2<M1[n_l]|M1[n_h]>, coherent over 16 HV helicities and SU(3) colour",
        },
        "conventions": {
            "couplings": "g_s = 1, y_t/sqrt2 = 1 (unit Htt)",
            "measure": "1/(16 pi^2) and S_eps=(4pi)^eps exp(-eps gamma_E) per loop, mu^(2eps) per loop; native GeV^-2; multiply by (16pi^2)^2 for (alpha_s/4pi)^2",
            "multiplier": "per unit n_l n_h; physical multiplier n_l n_h = 5 x 1 = 5",
            "external_states": "HV (four-dimensional helicities), unaveraged spin and colour sums",
            "conjugation": "coefficientwise at real eps on the +i0 sheet; tabulated [real, imaginary] are oriented complex products; only real parts enter the observable, including the real flavour polynomial",
            "uv": "alpha_s^(5)(mu) MS-bar with the top decoupled; on-shell top mass, Yukawa and residues",
            "hard": "minimal MS-bar IR subtraction at amplitude level: Z1[n_l] = c/eps (gg), 0 (qqbar); Z has no n_h dependence; Z2[n_l n_h] = 0",
        },
        "c_light": C_LIGHT,
        "epsilon_powers": list(POWERS),
        "input_order_support": {
            "reported_common_highest_power": 0,
            "qqbar": {
                "two_loop": 1,
                "bare_cross": 1,
                "uv_hard_cross_after_exact_pole_cancellation": 2,
                "complete_mixed_sum": 1,
            },
            "gg": {
                "two_loop": 0,
                "hv_bare_hard_cross": 2,
                "hv_uv_cross": 1,
                "reported_hv_cross": 1,
                "positive_hv_cross_fixture": "fixtures/gg-positive-cross.json",
                "cdr_bare_hard_cross": 0,
                "cdr_uv_cross": 0,
                "complete_mixed_sum": 0,
            },
        },
        "events": {ev: m["label"] for ev, m in EVENTS.items()},
        "results": results,
        "inputs_sha256": {INPUTS[k]: sha256(k) for k in INPUTS},
        "heavy_provenance": {
            "gg": INPUTS["gg_heavy_released"]
            + " (released; mu = m_t, exact (mu^2)^eps rescaling to mu^2 = 1 GeV^2 at the archived event)",
            "qqbar": INPUTS["heavy_fixed"]
            + " (M1_bare/M1_uv, matched by event and helicity); check.py also recovers the Born projection from the mixed two-loop UV map",
            "gg_module_spread_relative": GG_MODULE_SPREAD,
        },
    }
    timings["total_s"] = time.perf_counter() - t0
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "results.json"), "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
        f.write("\n")
    with open(os.path.join(args.out, "timings.json"), "w") as f:
        json.dump(timings, f, indent=1, sort_keys=True)
        f.write("\n")
    print_table(out)
    return out


def fmt(x):
    if x is None:
        return "incomplete"
    return "0" if x == 0 else f"{x:+.10e}"


def print_table(out):
    for key, row in out["results"].items():
        for scheme, s in row["schemes"].items():
            for piece in ("two_loop_2B_M2lh", "one_loop_cross_2L_H", "total"):
                vals = [None if s[piece][str(p)] is None else s[piece][str(p)][0] for p in POWERS]
                print(f"{key:16s} {scheme:12s} {piece:22s} " + " ".join(f"{fmt(v):>18s}" for v in vals))


if __name__ == "__main__":
    main()
