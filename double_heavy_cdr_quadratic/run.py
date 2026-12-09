"""Produce the CDR n_h^2 and 25/5/1 CDR quadratic results with checks and timings.

python -B double_heavy_cdr_quadratic/run.py --out DIR      # full replay into DIR
python -B double_heavy_cdr_quadratic/run.py --check        # replay and compare with fixtures/results.json
"""

import argparse
import json
import sys
import time
from pathlib import Path

import compute as cp
import quark as qk
import verify_components
from vacuum import C_HEAVY, polarization

HERE = Path(__file__).resolve().parent
FIXED = HERE / "fixtures/results.json"

# (absolute or relative bound, kind)
LIMITS = {
    "q:direct 2<B|M1h> vs distinct native heavy projection over its radius": 1.0,
    "q:quark mixed bare inverse fit vs direct extra-direction trace, max abs": 3e-16,
    "q:quark Born polynomial vs native light squared, abs": 1e-16,
    "q:quark two-scale direct vs pinned Born-heavy CDR-minus-HV overlap, abs": 1e-16,
    "q:D=4 direct vs HV release, max abs complex": 3e-19,
    "q:direct CDR vs reversed UV-map route, max abs complex": 3e-19,
    "q:CDR UV poles, max abs": 3e-21,
    "q:CDR minus HV UV finite, max abs": 1e-19,
    "q:bare CDR eps^-2 = 2 c^2 <B|B>_4, abs": 1e-21,
    "q:bare CDR Re eps^-1 analytic, abs": 3e-21,
    "q:square eps^-2 = c^2 <B|B>_4, abs": 1e-21,
    "q:new P_s vs native, max abs (eps^-1..2)": 1e-14,
    "q:new P_K vs native, max abs (eps^-1..2)": 1e-14,
    "q:P_s vs native Born weight, max abs": 1e-14,
    "q:F_g/m_t vs native metric weight, max abs": 1e-11,
    "q:F_p m_t vs native momentum weight, max abs": 1e-11,
    "q:2 G'(B,B) vs mixed e0, rel": 1e-14,
    "q:2 m_t G'(B,Sg) vs mixed e1, rel": 1e-14,
    "q:G'(B,Sp), G'(Sg,Sp), G'(Sp,Sp) abs": 1e-30,
    "q:HV 2<B|M1> vs release library (eps^-2..2) max abs": 1e-15,
    "q:P(0) + z_h, max abs": 1e-15,
    "q:J1(s) analytic vs quadrature, abs": 1e-14,
    "q:spin-sum linearity in D (D=8 holdout), rel": 1e-13,
    "q:spin-sum hermiticity, abs": 1e-16,
    "q:second-scale bare vs exp(2 eps ell) rescaling, max abs": 1e-19,
    "q:second-scale UV finite invariance, max abs": 1e-19,
    "g:HV bare eps^-1 of 2<B|M2> = -c V0 (complex), abs": 1e-18,
    "g:HV UV poles vanish, max abs": 1e-18,
    "g:HV bare square poles vanish (finite M1h), max abs": 0.0,
    "g:HV bare eps^-2 vanishes, abs": 0.0,
    "g:dV1 equals sum of open-H, symmetric and commutator components, abs": 1e-18,
    "g:mixed CDR-HV UV cross finite = c dV1 (complex), abs": 1e-20,
    "g:mixed CDR-HV bare cross finite vanishes, abs": 0.0,
    "g:HV bare - UV finite of 2<B|M2> = -c(V[1] + ell V[0]) (complex, mixed V), abs": 1e-16,
    "g:HV V[0] vs -eps^-1 pole / c (complex), abs": 1e-18,
    "g:CDR bare - UV finite of 2<B|M2> = -c(V[1] + dV1 + ell V[0]), abs": 1e-16,
    "g:per-helicity per-colour UV M2 poles / |finite|, max": 1e-8,
}

ORIGINS = {
    "qqbar": {
        "-4": "structural zero (two massive one-loop cycles give at most eps^-2)",
        "-3": "structural zero",
        "-2": "bare: 2c^2<B|B>_4 (I), c^2<B|B>_4 (S) from P[-1]^2; UV: zero (P+z finite)",
        "-1": "bare: direct D-dim assembly; equals analytic inverted-map pole incl. eps-linear CDR Born polynomial; UV: zero",
        "0": "direct D-dim assembly: new spin sums (D=4,6,8 Clifford), new P(s), P(K^2), external F_g,F_p; cross-checked by reversed UV map from HV release + evanescent Born/Born-heavy terms",
    },
    "gg": {
        "-4": "structural zero",
        "-3": "structural zero",
        "-2": "structural zero (M1h finite, single z pole)",
        "-1": "bare I: -c V0, V0 = 2<B|M1h>[0], common to the CDR and HV spin sums at this order (HV release); S and UV: zero",
        "0": "UV/hard I,S: HV release value (per-state finite renormalized monomial and finite M1h: extra-spin contributions O(eps)); bare I: HV bare - c dV1 (mixed release extra-spin Born-heavy overlap); bare S: HV",
    },
}

MASKED = {
    "eps^1": {
        "qqbar": {
            "status": "not_released",
            "value": None,
            "reason": "The quark coefficient is reported at the common finite depth.",
        },
        "gg": {
            "status": "missing_inputs",
            "value": None,
            "reason": "The two-loop heavy spectrum ends at epsilon^0. Bare CDR epsilon^1 also requires Delta V_2 and the extra-polarization finite heavy square. A complete CDR mixed coefficient at epsilon^1 requires additional two-loop/evanescent data.",
        },
    },
}


def run():
    timings = {}
    t_all = time.perf_counter()
    cpu_all = time.process_time()
    event_costs = {}
    t = time.perf_counter()
    doc, digest = cp.load_inputs()
    timings["load_and_verify_inputs"] = time.perf_counter() - t
    dhh = {}
    checks = {}
    spin = {}
    t_spin = t_q = t_g = 0.0
    for name, ev in doc["events"].items():
        t = time.perf_counter()
        G, diag = qk.cdr_polynomials(ev["momenta_GeV"], ev["top_mass_GeV"])
        st = time.perf_counter() - t
        t_spin += st
        event_costs[name] = {"quark_clifford": st}
        t = time.perf_counter()
        q = cp.quark_event(name, ev, ev["hv_dhh"]["qqbar"], G, diag)
        qt = time.perf_counter() - t
        t_q += qt
        event_costs[name]["quark_new_contours_both_scales_and_CDR"] = qt
        t = time.perf_counter()
        g = cp.gluon_event(name, ev)
        gt = time.perf_counter() - t
        t_g += gt
        event_costs[name]["gluon_HV_reversal_and_radii"] = gt
        dhh[name] = {"qqbar": q, "gg": g}
        spin[name] = {
            f"{x}|{y}": [cp.pair(v[0]), cp.pair(v[1])] for (x, y), v in G.items()
        }
        for k, v in q["checks"].items():
            checks[f"{name}/q:{k}"] = v
        for k, v in g["checks"].items():
            checks[f"{name}/g:{k}"] = v
    timings["clifford_spin_sums_D4_6_8_both_events"] = t_spin
    timings["quark_inputs_assembly_routes_scale_and_alternate_both_events"] = t_q
    timings["gluon_assembly_both_events"] = t_g
    t = time.perf_counter()
    m = doc["events"]["archived"]["top_mass_GeV"]
    for _ in range(3):
        polarization(30032.89 * 8.3, m * m, 1.0)
    timings["one_vacuum_polarization_eps^-1..2"] = (time.perf_counter() - t) / 3
    t = time.perf_counter()
    ag = cp.agarwal(doc)
    timings["agarwal_three_points_complete"] = time.perf_counter() - t
    t = time.perf_counter()
    quad = cp.quadratic(doc, dhh)
    hold_abs, hold_rel = cp.hv_quadratic_holdout(doc, dhh)
    timings["quadratic_assembly_and_hv_holdout"] = time.perf_counter() - t
    checks["HV 25/5/1 holdout vs mixed release, max abs"] = hold_abs
    checks["HV 25/5/1 holdout vs mixed release, max rel (|ref|>1e-15)"] = hold_rel
    hv_hard = {
        (r["event"], r["channel"]): r["closed_flavour_quadratic_part_nl5_nh1"][-1]
        for r in doc["hv_monomial_rows"]
        if r["scheme"] == "hard"
    }
    checks["hard 25/5/1 finite |CDR - HV| / CDR conditional error, max"] = max(
        abs(r["weighted_25_5_1"]["sum"][0] - hv_hard[r["event"], r["channel"]])
        / r["weighted_conditional_abs_error"]["sum"][0]
        for r in quad
        if r["scheme"] == "hard"
    )
    checks["Agarwal new CDR vs HV-package reconstruction, max abs"] = max(
        abs(r["new_minus_hv_package"]) for r in ag
    )
    checks["Agarwal max |pull| (quoted errors)"] = max(
        abs(r["pull"]) for r in ag if r["pull"] is not None
    )
    checks["summand closure I+S=sum (weighted), max abs"] = max(
        r["summand_closure_abs"] for r in quad
    )
    limits = dict(
        {f"{e}/{k}": v for e in doc["events"] for k, v in LIMITS.items()},
        **{
            "HV 25/5/1 holdout vs mixed release, max abs": 1e-19,
            "HV 25/5/1 holdout vs mixed release, max rel (|ref|>1e-15)": 1e-14,
            "hard 25/5/1 finite |CDR - HV| / CDR conditional error, max": 1.0,
            "Agarwal new CDR vs HV-package reconstruction, max abs": 1e-11,
            "Agarwal max |pull| (quoted errors)": 1.5,
            "summand closure I+S=sum (weighted), max abs": 1e-18,
        },
    )
    failed = {k: (v, limits[k]) for k, v in checks.items() if not v <= limits[k]}
    t = time.perf_counter()
    independent = verify_components.verify(doc, dhh, quad)
    timings["direct_flavour_polynomial_with_gg_integer_spin_and_contours"] = (
        time.perf_counter() - t
    )
    timings["fixed_event_stages"] = event_costs
    timings["in_process_cpu"] = time.process_time() - cpu_all
    timings["full_replay_wall"] = time.perf_counter() - t_all
    result = {
        "schema": "pp_tth.double_heavy_cdr_quadratic.results/2",
        "inputs_sha256": digest,
        "provenance": doc["provenance"],
        "conventions": {
            "units": "GeV^-2; unit g_s and y_t/sqrt2; one 1/(16 pi^2) per loop; summed (not averaged) spins and colours; CDR: D-dimensional external spin sums (quark Dirac traces with Tr 1=4; gluon D-2 polarizations)",
            "measure": "d^D k/(i pi^{D/2}) exp[eps(gamma_E + ln(mu^2/m_t^2))] per loop; +i0 sheet; conjugation coefficientwise at real eps",
            "terms": "interference_2M0M2 = 2<B|M2,hh>, square_M1 = <M1,h|M1,h>, sum; physical value = real part",
            "schemes": "bare; uv = alpha_s^(5) MS-bar with top decoupled at zero momentum, on-shell m_t, y_t, residues; hard = minimal Becher-Neubert hard function (n_h^2 IR subtraction vanishes, hard=uv for D_hh)",
            "quadratic": "n_l^2 D_ll + n_l n_h D_lh + n_h^2 D_hh at (5,1): weights 25,5,1; homogeneous degree-two part only; never add to a full one-loop square (|M1|^2 terms would be double counted)",
            "c_heavy": C_HEAVY,
            "events": {
                k: {
                    "mu_squared_GeV2": v["mu_squared_GeV2"],
                    "top_mass_GeV": v["top_mass_GeV"],
                }
                for k, v in doc["events"].items()
            },
        },
        "masked": MASKED,
        "origins_by_power": ORIGINS,
        "coverage": {
            "events": 2,
            "channels": 2,
            "schemes": 3,
            "powers": [-4, -3, -2, -1, 0],
            "direct_contractions": {
                "event_channel_scheme_power_cells": 60,
                "component_comparisons": 720,
                "columns": ["nl^2", "nl*nh", "nh^2", "weighted"],
                "observables": ["2 Re Born*two_loop", "one_loop_square", "signed_sum"],
            },
            "directed_double_heavy_graphs": {"qqbar": 6, "gg": 44},
            "physical_helicities_per_channel_event": 16,
        },
        "independent_component_contractions": independent,
        "dhh_cdr": {},
        "quadratic_cdr_nl5_nh1": [],
        "agarwal_qqbar_hh_cdr": ag,
        "checks": {
            k: {"value": v, "limit": limits[k], "pass": v <= limits[k]}
            for k, v in checks.items()
        },
        "spin_sum_polynomials_G0_G1": spin,
        "external_vs_new": {
            "new_here": [
                "explicit D=4,6,8 Clifford spin sums for all quark structure bilinears and their eps-linear CDR polynomials",
                "tanh-sinh massive vacuum polarizations P(s), P(K^2) through eps^2 with analytic J1 control",
                "direct bare/UV quark assembly in CDR and the independent reversed-UV-map route",
                "per-state-finiteness reversal for gg bare and the 25/5/1 CDR summand assembly with errors",
                "Agarwal-point CDR interference from the new spin sums and polarizations",
                "Independent integer-spin gg tensor contractions, one-loop |5 L+H| squared, signed Laurent coefficients of all three monomials and the two-loop polynomial",
            ],
            "external_reused": [
                "Hg*g* metric/momentum form factors: benchmarks/renormalization/gg-heavy-mass-insertion/independent_currents.py (pinned blob)",
                "gg HV n_h^2 spectra and error models (release 2182f8bb)",
                "Three oriented gg heavy external-spin sources; D=4,5,6 open/symmetric check and shared 20-parent commutator numerator with alternate finite master bank",
                "D_lh CDR summands and envelopes (mixed release 1c8c95e); D_ll CDR summands and envelopes (light_squared native export at 1c8c95e)",
            ],
        },
        "timings_seconds": timings,
        "failed_checks": {k: list(v) for k, v in failed.items()},
    }
    for name, chans in dhh.items():
        out = {}
        for ch, x in chans.items():
            d = {
                s: {t: cp.out_series(x["cdr"][s][t]) for t in cp.TERMS}
                for s in cp.SCHEMES
            }
            out[ch] = {
                "cdr": d,
                "conditional_abs_error": {
                    s: {
                        t: {str(p): x["error"][s][t][p] for p in cp.POWERS}
                        for t in cp.TERMS
                    }
                    for s in cp.SCHEMES
                },
                "cdr_minus_hv_real": {
                    s: {
                        t: {
                            str(p): (
                                x["cdr"][s][t][p]
                                - (x["hv_direct"] if ch == "qqbar" else x["hv"])[s][
                                    t
                                ].get(p, 0j)
                            ).real
                            for p in cp.POWERS
                        }
                        for t in cp.TERMS
                    }
                    for s in cp.SCHEMES
                },
            }
            if ch == "qqbar":
                out[ch]["evanescent_terms"] = {
                    k: cp.pair(v) for k, v in x["evanescent"].items()
                }
                bh = x["born_heavy_shifts"]
                out[ch]["born_heavy_cdr_minus_hv_V_bare"] = {
                    sc: {
                        "mu_squared_GeV2": bh[sc]["mu_squared_GeV2"],
                        **{f"eps{k}": cp.pair(v) for k, v in bh[sc]["dV_bare"].items()},
                    }
                    for sc in ("event_scale", "second_scale", "native_event_scale")
                }
                out[ch]["born_polynomial_<B|B>"] = {
                    k: cp.pair(v) for k, v in bh["born_polynomial_<B|B>"].items()
                }
                out[ch]["error_components"] = {
                    k: {
                        s: {
                            t: {str(p): v[s][t][p] for p in cp.POWERS} for t in cp.TERMS
                        }
                        for s in cp.SCHEMES
                    }
                    for k, v in x["error_components"].items()
                }
                out[ch]["second_scale"] = {
                    "mu_squared_GeV2": x["second_scale"]["mu_squared_GeV2"],
                    **{
                        s: {t: cp.out_series(x["second_scale"][s][t]) for t in cp.TERMS}
                        for s in ("bare", "uv")
                    },
                }
                out[ch]["inputs_used"] = {
                    k: {str(p): cp.pair(v) for p, v in x["inputs"][k].items()}
                    for k in ("ps", "pk", "fm", "fp", "z")
                }
            else:
                out[ch]["dV1"] = cp.pair(x["dV1"])
                out[ch]["dV1_components"] = {
                    k: cp.pair(v) for k, v in x["dV1_components"].items()
                }
                out[ch]["bare_finite_shift_minus_c_dV1"] = cp.pair(-x["c_dV1"])
                out[ch]["error_c_dV1"] = x["error_c_dV1"]
                out[ch]["error_c_dV1_by_source"] = x["sources_c_dV1"]
                out[ch]["error_components"] = x["error_components"]
                # Independent finer-grid rerun of the heavy HV input, exposure as a diagnostic.
                ctl = doc["events"][name]["controls"]
                hv = doc["events"][name]["hv_dhh"][ch]
                out[ch]["grid_minus_central_HV"] = {
                    sc: {
                        k: {
                            str(z["power"]): cp.pair(
                                complex(z["re"], z["im"])
                                - complex(*hv[sc][k][str(z["power"])])
                            )
                            for z in rows
                        }
                        for k, rows in vals.items()
                    }
                    for sc in ("bare", "uv_renormalized")
                    for vals in [ctl["gg_grid_variation"][sc]]
                }

        result["dhh_cdr"][name] = out
    for r in quad:
        result["quadratic_cdr_nl5_nh1"].append(
            {
                "event": r["event"],
                "channel": r["channel"],
                "scheme": r["scheme"],
                "powers": list(cp.POWERS),
                "weighted_25_5_1": {
                    t: [r["weighted_25_5_1"][t][p] for p in cp.POWERS] for t in cp.TERMS
                },
                "weighted_conditional_abs_error": {
                    t: [r["weighted_conditional_abs_error"][t][p] for p in cp.POWERS]
                    for t in cp.TERMS
                },
                "per_unit": {
                    t: {
                        k: [r["per_unit"][t][k][p] for p in cp.POWERS]
                        for k in cp.WEIGHTS
                    }
                    for t in cp.TERMS
                },
                "per_unit_conditional_abs_error": {
                    t: {
                        k: [
                            r["per_unit_conditional_abs_error"][t][k][p]
                            for p in cp.POWERS
                        ]
                        for k in cp.WEIGHTS
                    }
                    for t in cp.TERMS
                },
                "mixed_additional_finite_error": r["mixed_additional_finite_error"],
                "summand_closure_abs": r["summand_closure_abs"],
            }
        )
    t = time.perf_counter()
    blind = json.loads((HERE / "fixtures/independent.json").read_bytes())
    result["independent_blind_comparison"] = verify_components.blind_comparison(
        result, blind
    )
    timings["blind_reference_file_and_check"] = time.perf_counter() - t
    timings["full_replay_wall"] = time.perf_counter() - t_all
    timings["in_process_cpu"] = time.process_time() - cpu_all
    return result


def signed_bytes(result):
    """Canonical JSON for the complete signed result, omitting the top-level clock only."""
    data = {k: v for k, v in result.items() if k != "timings_seconds"}
    return (json.dumps(data, indent=1, sort_keys=True, allow_nan=False) + "\n").encode()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--write-fixture", action="store_true")
    a = ap.parse_args()
    if a.out and a.out.exists() and any(a.out.iterdir()):
        ap.error("replay output must be a new or empty directory")
    res = run()
    text = json.dumps(res, indent=1, sort_keys=True, allow_nan=False) + "\n"
    if res["failed_checks"]:
        print(json.dumps(res["failed_checks"], indent=1))
        sys.exit("checks failed")
    if a.out:
        a.out.mkdir(parents=True, exist_ok=True)
        (a.out / "results.json").write_text(text)
        (a.out / "timings.json").write_text(
            json.dumps(res["timings_seconds"], indent=1) + "\n"
        )
    if a.write_fixture:
        FIXED.write_bytes(signed_bytes(res))
    if a.check:
        if signed_bytes(res) != FIXED.read_bytes():
            sys.exit("replay differs from the exact signed scientific fixture bytes")
        print("replay identical to fixtures/results.json (timings excluded)")
    print(
        f"{len(res['checks'])} checks passed; full replay {res['timings_seconds']['full_replay_wall']:.2f} s"
    )


if __name__ == "__main__":
    main()
