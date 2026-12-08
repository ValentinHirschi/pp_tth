"""Current entry point for the one-loop square |M^(1)|^2 of q qbar, g g -> t tbar H.

COMPONENT "one_loop_squared": sum over colours and the 16 helicities of <M^(1)|M^(1)>, no average.
It is NOT the Born-two-loop interference 2 Re<M^(0)|M^(2)>. The double virtual is
(alpha_s/4pi)^2 [2 Re<M0|M2> + |M1|^2]; add each term exactly once.

Release "500gev-positive" (this file) completes the archived 500 GeV point: M1 through eps^2 from
OneLOop + exact elementary + native transport, so |M1|^2 is complete through eps^0 for every n_l
power. The authors' 1 TeV point and the historical 500 GeV fixtures (complete only through
eps^-2) are replayed unchanged by replay_squared.py and keep their digests.

  python -B one_loop_squared/release_squared.py              summary (finite tables, both points)
  python -B one_loop_squared/release_squared.py --out F.json full report (controls, demand proof)
  python -B one_loop_squared/release_squared.py --check      compare with both pinned expectations
Maintainer only: --write-expected, --write-manifest (after archive_positive.py).

Needs Python 3 and NumPy only; reads tracked files below the repository root.
"""
import csv
import gzip
import hashlib
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import replay_squared as rs  # noqa: E402  (same algebra and error model as the historical release)

FIXTURES = HERE / "fixtures"
RELEASE = "500gev-positive"
AMPS = "squared_amplitudes_500gev_positive.json"
CONTROLS = "squared_controls_500gev_positive.json.gz"
TRANSPORT = "squared_transport_500gev.json.gz"
DEMAND = "squared_demand_500gev.json"
EXPECTED = "squared_expected_500gev_positive.json"
MANIFEST = "squared_release_manifest.json"
RELEASE_FILES = (AMPS, CONTROLS, TRANSPORT, DEMAND, EXPECTED)
# Files of the earlier releases whose bytes other components pin by digest; never rewritten.
HISTORICAL = ("squared_manifest.json", "squared_expected.json", "squared_amplitudes_500gev.json",
              "squared_amplitudes_1tev.json", "squared_masters_qqbar_1tev.json.gz",
              "squared_masters_gg_1tev.json.gz")
LIGHT_DV = ROOT / "light_squared_double_virtual/fixtures"
D061 = "benchmarks/native-gg-first-pentagon-refinement.json"
VALUATIONS = "benchmarks/one-loop-graph-projections.json"
GG_1TEV_DEMAND = "benchmarks/full-virtual-buccioni.json"
PROBES = "benchmarks/one-loop-probes.json"
FINITE_ORDER = 2          # M1 must be complete through eps^2 for the finite |M1|^2

ERROR_SCOPE_500 = {
    "modelled_abs_error": rs.ERROR_SCOPE["modelled_abs_error"],
    "scalar_sources_here": "OneLOop binary128 errors (eps^-2..0, all masters), exact Feynman-parameter "
                           "tadpole/bubble eps^1..3 (<= 1e-43 max(1,|z|)), and the transported eps^1, eps^2 "
                           "errors of the 3-5-line masters. The transported errors are the boundary-fit "
                           "uncertainty of the eight-regulator Buccioni AMF refit (input roundoff + twice the "
                           "largest leave-one-out change) propagated by the native kernel plus truncation and "
                           "rounding; they are CONDITIONAL on that fit model",
    "roundoff": "projection_roundoff and numerator_roundoff are the exporter's binary64 estimates and are "
                "included (error_breakdown); the light loop carries its reported error plus 16 ulp",
    "model": "identical to replay_squared ERROR_MODELS['all']: colour scalar + projection + numerator roundoff, "
             "light source + 16 ulp, the eps^-4 term from the colour errors of M_-2 only (no second V_-2 term). "
             "It supersedes the campaign script's model (scalar + projection roundoff only, no light error, V_-2 "
             "counted twice), which gave zero n_l^2 errors, n_l^1 finite errors 5.4x (q qbar renormalized) and "
             "11.9x (gg bare) too small, and violated the nl1 eps^-3 identity by 12.9x in the transport-only "
             "variant (controls.uncertainty_model_regression)",
    "comparisons": "every scalar comparison is stated against the COMBINED error of both sides (reference error + "
                   "transport error), never against the transport error alone",
    "not_in_budget": {
        "chart_offset": "OneLOop ran on the exact-decimal chart, the IBP weights and transport on the binary64 "
                        "chart (<= 3.6e-16 relative per coordinate); the measured hybrid-minus-transport "
                        "difference of every |M1|^2 coefficient is reported as a diagnostic instead",
        "correlations": "linear worst-case sum, no covariance",
        "boundary_systematics": "errors of the published AMF measurements beyond their printed digits",
        "eps3_multi_line": "the eps^3 coefficients of 3-5-line masters are not available (refused at 2 digits); "
                           "they first enter |M1|^2 at eps^1, which is reported as incomplete",
    },
}


# --------------------------------------------------------------------------- integrity
def sha256(b):
    return hashlib.sha256(b).hexdigest()


def fsha(p):
    return sha256(Path(p).read_bytes())


def load_json(name, fixtures=FIXTURES):
    data = (fixtures / name).read_bytes()
    return json.loads(gzip.decompress(data) if name.endswith(".gz") else data)


def verify_release(fixtures=FIXTURES):
    """Release files must match the release manifest; historical files must keep their pinned bytes."""
    m = json.loads((fixtures / MANIFEST).read_text())
    bad = [n for n, e in m["files"].items() if fsha(fixtures / n) != e["sha256"]]
    bad += [f"historical:{n}" for n, want in m["historical_pins"].items() if fsha(fixtures / n) != want]
    if bad:
        raise SystemExit(f"release fixture hash mismatch (edited or corrupted): {sorted(bad)}")
    rs.verify_manifest(fixtures)
    return m


# --------------------------------------------------------------------------- demand proof
def head_or_file(rel):
    return json.loads((ROOT / rel).read_text())


def demand_proof(fixtures=FIXTURES):
    """Re-derive which master cells the finite |M1|^2 needs and check that every one is supplied.

    required_through_j = 2 - v_j (VirtualProjection::required_master_orders at last = 2).
    3-5 lines: v_j from the Rust demand stored in the historical 500 GeV fixture (every such column is
    listed there with required_through). Tadpoles/bubbles: v_j from the weight valuations stored at the
    archived point; all columns not listed with v = -1 start at eps^0."""
    dem = load_json(DEMAND, fixtures)
    old = json.loads((fixtures / "squared_amplitudes_500gev.json").read_text())
    tr = load_json(TRANSPORT, fixtures)
    val = head_or_file(VALUATIONS)
    neg = {"qqbar": val["qq_master_weight_valuations"]["points"][0],
           "gg": val["initial_binary64_gg_master_matrix"]}
    gg1 = head_or_file(GG_1TEV_DEMAND)["required_master_orders"]
    elem = elementary_table()
    oneloop = {k: tuple(v) for k, v in oneloop_table()[0].items()}
    out = {"rule": dem["rule"], "channels": {}}
    for ch in rs.CHANNELS:
        sol = tr["channels"][ch]["solution"]
        lines = [len(m["masses"]) for m in sol["masters"]]
        req = old["channels"][ch]["requirements_for_epsilon_2"]
        negcols = {c[0] for c in neg[ch]["negative_weight_power_columns"]}
        if ch == "qqbar" and neg[ch].get("other_columns_start_at") != 0:
            raise SystemExit("qqbar valuation table lost its 'other columns start at eps^0' statement")
        derived = []
        for j, n in enumerate(lines):
            if n >= 3:
                m = req["missing_columns"][str(j)]
                if m["lines"] != n or m["missing_orders"] != [1, 2]:
                    raise SystemExit(f"{ch} column {j}: Rust demand record inconsistent with the masters")
                through = m["required_through"]
            else:
                through = 3 if j in negcols else 2
            derived.append(through)
        stored = [c["required_through"] for c in dem["channels"][ch]["columns"]]
        counts = {}
        for n in lines:
            counts[n] = counts.get(n, 0) + 1
        used = {int(k.split("_")[0]): v["used_columns"] for k, v in req["by_propagator_count"].items()}
        profile_eps3 = sorted(k for k in rs_profile(fixtures, ch) if k.endswith("eps3"))
        e3 = [j for j, t in enumerate(derived) if t == 3]
        c = {
            "elementary_needing_eps3": e3,
            "elementary_needing_only_eps2": [j for j, t in enumerate(derived) if t == 2 and lines[j] <= 2],
            "multi_line_needing_eps2": [j for j, t in enumerate(derived) if lines[j] >= 3],
            "multi_line_needing_eps3": [j for j, t in enumerate(derived) if lines[j] >= 3 and t > 2],
            "columns_by_lines": counts,
            "checks": {
                "derived_equals_stored_demand": derived == stored,
                "every_column_used": used == counts,
                "highest_needed_equals_rust": max(derived) == req["highest_master_power_needed"] == 3,
                "eps3_columns_are_elementary": all(lines[j] <= 2 for j in e3),
                "exporter_profile_eps3_only_for_1_2_lines": profile_eps3 == ["1lines_eps3", "2lines_eps3"],
                "exact_eps3_cell_exists_for_every_eps3_column": all((ch, j) in elem and 3 in elem[(ch, j)] for j in e3),
                "same_columns_as_1tev_rust_demand": (ch != "gg") or ([3 if t == 3 else 2 for t in derived] == gg1),
                "exact_q_eps_bound_allows_demand": all(
                    v is not None and t <= 2 - v for t, v in
                    zip(derived, dem["channels"][ch]["exact_q_eps_valuations"]["min_target_eps_power"])),
                "exact_q_eps_negative_columns_equal_eps3_columns":
                    dem["channels"][ch]["exact_q_eps_valuations"]["negative_power_columns"] == e3,
            },
        }
        cells = supplied_cells(ch, lines, oneloop, elem, (1, 2))
        c["m1_complete_through_from_supplied_cells"] = m1_complete_through(derived, cells)
        c["checks"]["supplied_cells_reach_eps2"] = c["m1_complete_through_from_supplied_cells"] >= FINITE_ORDER
        c["ok"] = all(c["checks"].values()) and not c["multi_line_needing_eps3"]
        out["channels"][ch] = c
    return out


def rs_profile(fixtures, ch):
    return load_json(AMPS, fixtures)["channels"][ch]["scalar_source"]["transport_max_relative_error_by_lines_and_power"]


def supplied_cells(ch, lines, oneloop, elem, transport_powers):
    """(column, power) cells the hybrid source supplies."""
    cells = set()
    for j, n in enumerate(lines):
        cells |= {(j, k) for k in oneloop.get((ch, j), ())}
        if n <= 2:
            cells |= {(j, k) for k in elem.get((ch, j), ())}
        else:
            cells |= {(j, k) for k in transport_powers if k >= 1}
    return cells


def m1_complete_through(required, cells):
    """Highest order n of M1 = sum_j sum_p w_{j,p} I_{j,n-p} computable from `cells`, given that column j
    needs I_j through required[j] for n = 2 (v_j = 2 - required[j]): order n needs I_j through
    n - v_j. Columns are needed from eps^-2."""
    best = 10
    for j, r in enumerate(required):
        v = 2 - r
        k = -2
        while (j, k) in cells:
            k += 1
        best = min(best, (k - 1) + v)
    return best


# --------------------------------------------------------------------------- scalar tables
def oneloop_table():
    vals, errs = {}, {}
    with open(ROOT / "benchmarks/oracle/ordered_scalar_bank.csv") as f:
        for r in csv.DictReader(f):
            if r["point"] == "archived":
                vals[(r["channel"], int(r["column"]))] = {
                    k: complex(float(r[f"raw_{t}_re"]), float(r[f"raw_{t}_im"])) for k, t in ((-2, "m2"), (-1, "m1"), (0, "0"))}
    with open(ROOT / "benchmarks/oracle/ordered_scalar_errors.csv") as f:
        for r in csv.DictReader(f):
            if r["point"] == "archived":
                errs[(r["channel"], int(r["column"]))] = {k: float(r[f"err_{t}"]) for k, t in ((-2, "m2"), (-1, "m1"), (0, "0"))}
    return vals, errs


def elementary_table():
    out = {}
    with open(ROOT / "benchmarks/oracle/ordered_elementary_positive.csv") as f:
        for r in csv.DictReader(f):
            if r["point"] == "archived":
                out[(r["channel"], int(r["column"]))] = {
                    k: (complex(float(r[f"raw_p{k}_re"]), float(r[f"raw_p{k}_im"])), float(r[f"err_p{k}"])) for k in (1, 2, 3)}
    return out


def transported(sol):
    """{power: [(z, total_error)] per column} from the archived solution (decimal strings)."""
    out = {}
    for k, power in enumerate(range(sol["first_power"], sol["last_power"] + 1)):
        out[power] = [(complex(float(v[0]), float(v[1])), float(v[2])) for v in sol["values"][k]]
    return out


def scalar_controls(tr):
    """Transport vs OneLOop (eps^-2..0, all columns) and vs the exact elementary table (eps^1, eps^2).

    Both sides are stored as ~31-digit decimals; the difference is formed in 60-digit decimal arithmetic
    before any rounding to binary64 (`decimal`), and, as a diagnostic of the earlier procedure, also after
    rounding both sides to binary64 (`binary64_subtraction`). The ratio is taken against the COMBINED
    error (OneLOop or exact-table error + transport error), not the transport error alone."""
    getcontext().prec = 60
    rows = {}
    for name in ("ordered_scalar_bank.csv", "ordered_scalar_errors.csv", "ordered_elementary_positive.csv"):
        with open(ROOT / "benchmarks/oracle" / name) as f:
            rows[name] = {(r["channel"], int(r["column"])): r for r in csv.DictReader(f) if r["point"] == "archived"}
    out = {}
    for ch in rs.CHANNELS:
        sol = tr["channels"][ch]["solution"]
        lines = [len(m["masses"]) for m in sol["masters"]]
        o = {"oneloop": {}, "elementary": {}}
        for j in range(len(lines)):
            cells = []
            for k, t in ((-2, "m2"), (-1, "m1"), (0, "0")):
                r, e = rows["ordered_scalar_bank.csv"][(ch, j)], rows["ordered_scalar_errors.csv"][(ch, j)]
                cells.append(("oneloop", k, r[f"raw_{t}_re"], r[f"raw_{t}_im"], float(e[f"err_{t}"])))
            if lines[j] <= 2:
                r = rows["ordered_elementary_positive.csv"][(ch, j)]
                for k in (1, 2):
                    cells.append(("elementary", k, r[f"raw_p{k}_re"], r[f"raw_p{k}_im"], float(r[f"err_p{k}"])))
            for kind, k, rre, rim, rerr in cells:
                v = sol["values"][k - sol["first_power"]][j]
                dr, di = Decimal(v[0]) - Decimal(rre), Decimal(v[1]) - Decimal(rim)
                d = float((dr * dr + di * di).sqrt())
                d64 = abs(complex(float(v[0]), float(v[1])) - complex(float(rre), float(rim)))
                mag = max(1.0, abs(complex(float(rre), float(rim))))
                comb = float(v[2]) + rerr
                w = o[kind].setdefault(str(k), {"max_scaled": 0.0, "max_over_combined": 0.0,
                                                "binary64_subtraction_max_over_combined": 0.0, "worst_column": None})
                if comb and d / comb > w["max_over_combined"]:
                    w["worst_column"] = j
                w["max_scaled"] = max(w["max_scaled"], d / mag)
                w["max_over_combined"] = max(w["max_over_combined"], d / comb if comb else 0.0)
                w["binary64_subtraction_max_over_combined"] = max(w["binary64_subtraction_max_over_combined"],
                                                                  d64 / comb if comb else 0.0)
        out[ch] = o
    out["interpretation"] = (
        "OneLOop ran on the exact-decimal chart, the transport on the binary64 chart; the coordinates differ by "
        "<= 3.6e-16 relative. Neither error budget contains that offset, so differences of a few 1e-15 scaled "
        "(up to ~4.5x the combined error at eps^-1, eps^0) are expected. The elementary eps^1, eps^2 cells do not "
        "depend on the chart offset at this level and stay inside the combined error.")
    return out


def positive_anchors(tr, values_override=None):
    """Independent Feynman-parameter anchors (anchor_squared.py) for the transported eps^0..eps^2 of every
    Euclidean triangle and of the timelike (0, 0, s; m_t, m_t, m_t) triangle (gg column 31).
    Pass if |transport - anchor| <= transport error + 2 x quadrature error + 1e-14 max(1, |anchor|)."""
    import anchor_squared as an
    out = {}
    for ch in rs.CHANNELS:
        sol = tr["channels"][ch]["solution"] if values_override is None else values_override[ch]
        T = transported(sol)
        rows = []
        for j, kind, coarse, fine in an.anchors_for(sol):
            for k in an.ORDERS:
                z, e = T[k][j]
                q = abs(coarse[k] - fine[k])
                d = abs(z - fine[k])
                allow = e + 2 * q + 1e-14 * max(1.0, abs(fine[k]))
                rows.append({"column": j, "kind": kind, "power": k, "anchor": [fine[k].real, fine[k].imag],
                             "abs_diff": d, "transport_error": e, "quadrature_error": q,
                             "diff_over_allowance": d / allow,
                             "imag_sign_agrees": (abs(fine[k].imag) < 1e-12) or (fine[k].imag * z.imag > 0)})
        out[ch] = {"rows": rows, "ok": all(r["diff_over_allowance"] <= 1 and r["imag_sign_agrees"] for r in rows)}
    out["limit"] = ("triangles only: 4 q qbar / 5 gg columns of the 9 / 23 triangles; no box or pentagon has a "
                    "Euclidean configuration at this point, so their eps^1, eps^2 rest on D061 (one column, eps^1) "
                    "and the internal two-leg route")
    return out


def d061_control(tr):
    ref = head_or_file(D061)
    acc = ref["accepted_scalar"]
    sol = tr["channels"]["gg"]["solution"]
    inv = ref["refined"]["invariants_mt2_mh2_s_t13_t14_t23_t24"]
    same_chart = sol["point"]["h"] == inv[1] and sol["point"]["coordinates"] == inv[2:]
    T = transported(sol)
    rows = []
    for k, power in enumerate(range(acc["range"][0], acc["range"][1] + 1)):
        rr, ri = (float(x) for x in acc["coefficients"][k])
        z, e = T[power][72]
        d = abs(z - complex(rr, ri))
        rows.append({"power": power, "abs_diff": d, "rel_diff": d / abs(complex(rr, ri)), "transport_error": e,
                     "diff_over_transport_error": d / e if e else 0.0})
    return {"column": 72, "lines": len(sol["masters"][72]["masses"]), "same_binary64_chart": same_chart,
            "d061_record_sha256": acc["record_sha256"], "d061_verified_digits": acc["verified_digits"],
            "rows": rows, "limit": "one gg pentagon column, eps^-2..eps^1 only; no external eps^2 reference exists"}


def chart_control(doc, tr):
    """The transport chart is the binary64 chart of the fixture momenta; the decimal chart (OneLOop) is
    within 3.6e-16 relative."""
    sol = tr["channels"]["qqbar"]["solution"]
    pt = sol["point"]
    mt, mh = doc["kinematics"]["top_mass"], doc["kinematics"]["higgs_mass"]
    h_ok = Fraction(pt["h"]) == Fraction((mh / mt) ** 2)
    runs = json.loads((ROOT / PROBES).read_text())["ttH_MadLoop"]["runs"]
    mom = [r for r in runs if r["id"] == "archived"][0]["momenta_E_px_py_pz_GeV"]

    def chart(p, m):
        p = [[Fraction(c) / m for c in v] for v in p]
        dot = lambda a, b: a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
        return [2 * dot(p[0], p[1]), 1 - 2 * dot(p[0], p[2]), 1 - 2 * dot(p[0], p[3]),
                1 - 2 * dot(p[1], p[2]), 1 - 2 * dot(p[1], p[3])]
    dec = chart(mom, Fraction(1733, 10))
    b64 = [Fraction(c) for c in pt["coordinates"]]
    fixture_float = chart(doc["kinematics"]["momenta"], Fraction(mt))
    off = max(abs(float((a - b) / b)) for a, b in zip(b64, dec))
    off_h = abs(float((Fraction(pt["h"]) - Fraction(125, 1) ** 2 / Fraction(1733, 10) ** 2) / Fraction(pt["h"])))
    ff = max(abs(float((a - b) / b)) for a, b in zip(b64, fixture_float))
    same = all(tr["channels"][ch]["solution"]["point"] == pt for ch in rs.CHANNELS)
    return {"binary64_chart": pt, "h_is_binary64_(125/173.3)^2": h_ok, "both_channels_same_chart": same,
            "max_rel_offset_binary64_vs_exact_decimal_chart": max(off, off_h),
            "max_rel_offset_binary64_chart_vs_exact_chart_of_fixture_momenta": ff}


def boundary_control(tr):
    out = {}
    for ch in rs.CHANNELS:
        sol = tr["channels"][ch]["solution"]
        packed = gzip.decompress((FIXTURES / f"squared_masters_{ch}_1tev.json.gz").read_bytes())
        m1 = json.loads(packed)
        sf = sol["source_fit"]
        out[ch] = {"same_published_files_as_1tev_release": sf["original_sha256"] == m1["original_sha256"],
                   "fit_powers": [sf["fit_lowest_power"], sf["fit_highest_power"]],
                   "samples": sf["all_sample_count"], "leave_one_out_fits": sf["leave_one_out_fits"],
                   "max_relative_uncertainty_by_order": sf["max_relative_uncertainty_by_order"],
                   "eps3_fit_uncertainty_of_1tev_release": m1["max_relative_uncertainty_by_order"][-1],
                   "certificate": sol["real_contour_certificate"], "accepted_charts": sol["accepted_charts"],
                   "working_bits": sol["working_bits"],
                   "two_leg_route_max_diff_over_allowance": max(
                       c["maximum_difference_over_combined_allowance"] for c in tr["two_leg"][ch]["comparisons"]),
                   "two_leg_certificates": tr["two_leg"][ch]["certificates"],
                   "eps3_attempt": tr["eps3_attempts"][ch]["refusal"]}
    return out


# --------------------------------------------------------------------------- squares
def point_report(doc, verify_light=True):
    data = {ch: rs.channel_data(doc, ch) for ch in rs.CHANNELS}
    out = {"channels": {}}
    for ch in rs.CHANNELS:
        d = data[ch]
        models = {m: rs.channel_result(ch, d, m) for m in rs.ERROR_MODELS}
        res = models["all"]
        c = {"amplitude_complete_through_epsilon_power": d["meta"]["complete_through_epsilon_power"],
             "r_universal_double_pole": rs.r_universal(ch), "schemes": {}}
        for s in rs.SCHEMES:
            sc = res[s]
            orders = {}
            for piece in rs.PIECES:
                orders[piece] = {}
                for n in range(-4, 3):
                    if n in sc["sums"][piece]:
                        v = sc["sums"][piece][n]
                        orders[piece][str(n)] = {
                            "status": "complete", "value": v[0], "modelled_abs_error": v[1],
                            "alpha_s_over_4pi_squared_coefficient": v[0] * (16 * math.pi ** 2) ** 2,
                            "error_breakdown": {m: models[m][s]["sums"][piece][n][1] for m in rs.BREAKDOWN}}
                    elif n <= 1:
                        orders[piece][str(n)] = {"status": "incomplete", "value": None, "modelled_abs_error": None,
                                                 "reason": "needs M1 or L beyond the supplied Laurent orders"}
            cmax = min(sc["complete"].values())
            closure = max(abs(sc["sums"]["total"][n][0] - sum(rs.N_LIGHT ** i * sc["sums"][p][n][0]
                                                              for i, p in enumerate(("nl0", "nl1", "nl2"))))
                          / abs(sc["sums"]["total"][n][0]) for n in range(-4, cmax + 1))
            herm = max(v[2] for p in ("total", "nl0", "nl2") for v in sc["sums"][p].values())
            c["schemes"][s] = {"complete_through": sc["complete"], "orders": orders,
                               "flavour_closure_max_rel": closure, "hermiticity_imag_over_abs_max": herm,
                               "light_error_unestimated_orders_used": sc["light_null_used"],
                               "helicities": sc["per_hel"]}
        c["exact_pole_identities"] = rs.exact_pole_identities(ch, d, c["schemes"])
        c["checks"] = rs.structure_checks(ch, d)
        c["checks"].update(rs.explicit_checks(ch, d))
        c["checks"]["explicit_colour_signed_convolution_max_rel"] = signed_convolution(ch, d)
        c["madloop_anchor"] = rs.madloop_anchor(ch, d, "archived")
        c["flavour_reconstruction_from_n_0_1_2"] = rs.flavour_reconstruction(ch, d)
        out["channels"][ch] = c
    out["light_checks"] = rs.light_checks("archived", data)
    return out, data


def signed_convolution(ch, d):
    """Every order n <= 0 of sum_hel sum_{i+j=n} conj(M_i^{abcd}) M_j^{abcd} with explicit SU(3) indices
    (no Gram constants), both schemes, compared with the Gram convolution; the sign of each coefficient
    must agree (several orders are negative)."""
    C = rs.colour_tensors(ch)
    G = rs.gram(ch)
    worst = 0.0
    for s in rs.SCHEMES:
        for n in range(-4, 1):
            exp = gram = 0.0
            for r in d["rows"]:
                T = [np.tensordot(v, C, axes=1) for v in r["amps"][s]]
                hi = len(T) - 3
                if n > hi - 2:
                    continue
                for i in range(-2, n + 3):
                    j = n - i
                    if -2 <= j <= hi and i <= hi:
                        exp += float(np.sum(np.conj(T[i + 2]) * T[j + 2]).real)
                        gram += float((np.conj(r["amps"][s][i + 2]) @ G @ r["amps"][s][j + 2]).real)
            if exp == gram == 0.0:
                continue
            if math.copysign(1, exp) != math.copysign(1, gram):
                return math.inf
            worst = max(worst, abs(exp - gram) / abs(gram))
    return worst


def variant_difference(rep, ctrl_doc):
    """|M1|^2 from the transport-only masters minus the hybrid result, per entry, over the modelled error."""
    other, _ = point_report(ctrl_doc)
    worst, worst_ratio = 0.0, 0.0
    for ch in rs.CHANNELS:
        for s in rs.SCHEMES:
            for p in rs.PIECES:
                for n, v in rep["channels"][ch]["schemes"][s]["orders"][p].items():
                    w = other["channels"][ch]["schemes"][s]["orders"][p][n]
                    if v["status"] != "complete":
                        continue
                    d = abs(v["value"] - w["value"])
                    worst = max(worst, d)
                    if v["modelled_abs_error"]:
                        worst_ratio = max(worst_ratio, d / (v["modelled_abs_error"] + w["modelled_abs_error"]))
    return {"max_abs_difference": worst, "max_difference_over_combined_modelled_error": worst_ratio}


def scale_control(doc, ctrl):
    """Bare M1(mu = 1 GeV) = (1/m_t^2)^eps M1(mu = m_t) coefficientwise through eps^2."""
    out = {}
    for ch in rs.CHANNELS:
        b = ctrl["mu_mt_variant"][ch]
        L = math.log(doc["kinematics"]["mu_squared"] / b["mu_squared"])
        worst = {}
        for ha, hb in zip(doc["channels"][ch]["helicities"], b["helicities"]):
            assert ha["helicities"] == hb["helicities"]
            A = rs.cvec(ha["bare"])
            B = rs.cvec(hb["bare"])
            scale = max(np.linalg.norm(x) for x in A) or 1.0
            for k in range(len(A)):
                pred = sum(L ** j / math.factorial(j) * B[k - j] for j in range(k + 1))
                worst[k - 2] = max(worst.get(k - 2, 0.0), float(np.linalg.norm(A[k] - pred) / scale))
        out[ch] = {"log_mu2_ratio": L, "max_diff_over_max_norm_by_power": {str(k): v for k, v in worst.items()}}
    return out


def historical_control(rep, fixtures=FIXTURES):
    """Every complete archived entry of the historical expectation is reproduced; every incomplete
    historical total equals its stored known_part + r Re V_{n+2}, now with V from M1 through eps^2."""
    old = json.loads((fixtures / "squared_expected.json").read_text())
    worst_complete, worst_partial, n_c, n_p = 0.0, 0.0, 0, 0
    for key, (val, err) in old.items():
        point, ch, s, piece, n = key.split("/")
        if point != "archived":
            continue
        new = rep["channels"][ch]["schemes"][s]["orders"][piece][n]
        if val == "incomplete":
            if piece == "total" and err is not None:
                # the historical known_part holds every term with both indices <= 0; add the rest
                n_p += 1
                G = rs.gram(ch)
                rest = 0.0
                for h in load_json(AMPS, fixtures)["channels"][ch]["helicities"]:
                    M = rs.cvec(h[s])
                    for i in range(-2, int(n) + 3):
                        j = int(n) - i
                        if j >= -2 and max(i, j) > 0:
                            rest += (np.conj(M[i + 2]) @ G @ M[j + 2]).real
                pred = err + rest
                worst_partial = max(worst_partial, abs(pred - new["value"]) / abs(new["value"]))
            continue
        n_c += 1
        tol = (err or 0.0) + new["modelled_abs_error"]
        d = abs(val - new["value"])
        worst_complete = max(worst_complete, d / tol if tol else (0.0 if d == 0 else math.inf))
    return {"complete_entries_compared": n_c, "max_diff_over_combined_modelled_error": worst_complete,
            "incomplete_totals_completed": n_p, "partial_formula_max_rel": worst_partial}


def light_dv_assembly(rep):
    """Per-n_l^2 double virtual: [n_l^2] 2Re<M0|M2> from light_squared_double_virtual plus
    [n_l^2] |M1|^2 from this release. NOT the total double virtual (n_l^0, n_l^1 of 2Re<M0|M2> are not
    available anywhere in pp_tth at this point)."""
    man = LIGHT_DV / "manifest.json"
    if not man.exists():
        return {"status": "skipped: light_squared_double_virtual not present in this checkout"}
    m = json.loads(man.read_text())
    if fsha(LIGHT_DV / "summary.json") != m["sha256"]["light_squared_double_virtual/fixtures/summary.json"]:
        return {"status": "refused: light_squared_double_virtual summary does not match its manifest"}
    rows = json.loads((LIGHT_DV / "summary.json").read_text())
    pw = rows["epsilon_powers"]
    out = {"status": "assembled", "definition": "coefficient of n_l^2 only, HV, native GeV^-2; total double "
           "virtual needs 2Re<M0|M2> at n_l^0 and n_l^1, which is not provided", "rows": [], "max_rel_nl2_vs_light_dv": 0.0}
    for r in rows["rows"]:
        if r["event"] != "archived_500gev" or r["scheme"] == "hard":
            continue
        ours = rep["channels"][r["channel"]]["schemes"][r["scheme"]]["orders"]["nl2"]
        sq = {}
        for k, n in enumerate(pw):
            o = ours.get(str(n))
            if o and o["status"] == "complete":
                sq[n] = o["value"]
                ref = r["one_loop_squared_hv"][k]
                scale = max(abs(x) for x in r["one_loop_squared_hv"])
                out["max_rel_nl2_vs_light_dv"] = max(out["max_rel_nl2_vs_light_dv"], abs(o["value"] - ref) / scale)
        out["rows"].append({"channel": r["channel"], "scheme": r["scheme"], "epsilon_powers": pw,
                            "born_two_loop_nl2": r["born_two_loop_hv"],
                            "one_loop_squared_nl2_this_release": [sq.get(n) for n in pw],
                            "double_virtual_nl2": [r["born_two_loop_hv"][k] + sq[n] if n in sq else None
                                                   for k, n in enumerate(pw)]})
    return out


def campaign_model_regression(doc, ctrl):
    """Rebuild the uncertainty model of the campaign script (colour scalar + projection roundoff only, no
    numerator roundoff, no light-source error, |r| err(V_-2)/2 added to eps^-4) and show where it fails;
    the release model (replay_squared ERROR_MODELS['all']) must pass the same identities."""
    rs.ERROR_MODELS.setdefault("campaign_script", ("scalar+round", "master+round", None))
    out = {}
    for variant, d0 in (("hybrid", doc), ("transport", ctrl["transport_variant"])):
        worst_old, worst_new, zero_old, small = 0.0, 0.0, [], {}
        for ch in rs.CHANNELS:
            d = rs.channel_data(d0, ch)
            old = rs.channel_result(ch, d, "campaign_script")
            new = rs.channel_result(ch, d, "all")
            r = rs.r_universal(ch)
            vs = rs.v_error(d["meta"], "master+round", d["lo"])
            born = sum(x["born_sq"] for x in d["rows"])
            for s in rs.SCHEMES:
                c = rs.LIGHT_LEADING_RATIO.get((ch, s), 0.0)
                cases = [("total", -4, r * r * born), ("nl0", -4, r * r * born), ("nl1", -3, 2 * r * c * born)]
                if c:
                    cases.append(("nl2", -2, c * c * born))
                for p, n, exact in cases:
                    v, e_old = old[s]["sums"][p][n][:2]
                    if n == -4:
                        e_old += abs(r) * vs[-2] / 2
                    e_new = new[s]["sums"][p][n][1]
                    res = abs(v - exact)
                    if e_old == 0:
                        zero_old.append(f"{ch}/{s}/{p}/eps^{n}") if res > 0 else None
                    else:
                        worst_old = max(worst_old, res / e_old)
                    worst_new = max(worst_new, res / e_new if e_new else (0.0 if res == 0 else math.inf))
                for p in ("nl1", "nl2"):
                    eo, en = old[s]["sums"][p][0][1], new[s]["sums"][p][0][1]
                    small[f"{ch}/{s}/{p}"] = en / eo if eo else math.inf
        out[variant] = {"campaign_model_max_identity_residual_over_error": worst_old,
                        "campaign_model_nonzero_residual_with_zero_error": zero_old,
                        "release_model_max_identity_residual_over_error": worst_new,
                        "finite_small_flavour_error_release_over_campaign": small}
    return out


def costs(fixtures=FIXTURES):
    tr = load_json(TRANSPORT, fixtures)
    return tr["costs"]


# --------------------------------------------------------------------------- report
def report(fixtures=FIXTURES, verify=True, historical=True):
    t0 = time.perf_counter()
    manifest = verify_release(fixtures) if verify else None
    doc = load_json(AMPS, fixtures)
    ctrl = load_json(CONTROLS, fixtures)
    tr = load_json(TRANSPORT, fixtures)
    rep500, _ = point_report(doc)
    proof = demand_proof(fixtures)
    rep = {"release": RELEASE, "conventions": rs.CONVENTIONS, "error_scope": ERROR_SCOPE_500,
           "point": {"description": doc["description"], "mu_squared": doc["kinematics"]["mu_squared"],
                     "top_mass": doc["kinematics"]["top_mass"], **rep500},
           "demand_proof": proof,
           "controls": {"chart": chart_control(doc, tr), "boundary_1tev_and_paths": boundary_control(tr),
                        "scalars_transport_vs_oneloop_and_exact": scalar_controls(tr),
                        "d061": d061_control(tr), "transport_variant": variant_difference(rep500, ctrl["transport_variant"]),
                        "mu_scale": scale_control(doc, ctrl), "historical_500gev_release": historical_control(rep500, fixtures),
                        "positive_order_anchors": positive_anchors(tr),
                        "uncertainty_model_regression": campaign_model_regression(doc, ctrl)},
           "per_nl2_double_virtual": light_dv_assembly(rep500),
           "external_comparison_limits": EXTERNAL_LIMITS,
           "costs": costs(fixtures)}
    if manifest:
        rep["fixtures_sha256"] = {k: v["sha256"] for k, v in manifest["files"].items()}
    if historical:
        rep["authors_1tev"] = rs.report(fixtures, verify=False)["points"]["authors"]
    rep["timing_seconds"] = time.perf_counter() - t0
    return rep


EXTERNAL_LIMITS = {
    "MadLoop": "eps^-2..eps^0 of the Born interference 2Re<M0|M1> at mu = 1 GeV only (16 helicities); it does not "
               "test the colour-resolved eps^1, eps^2 amplitudes that the finite |M1|^2 needs",
    "OneLOop": "every master eps^-2..eps^0 (binary128, exact-decimal chart); no positive orders",
    "exact_elementary": "tadpole and bubble eps^1..eps^3 only",
    "D061": "one gg pentagon column (72), eps^-2..eps^1, 12 verified digits, same binary64 chart",
    "eps2_of_3_5_line_masters": "no external value; only the internal two-leg route (1 TeV -> sqrt490 -> 500 GeV) "
                                "and the boundary-fit uncertainty model",
    "quadratic_light": "the n_l^2 piece |L|^2 is checked against the closed form (q qbar) and MadLoop (gg, eps<=0), "
                       "and against light_squared_double_virtual; it does not test nl0 or nl1",
    "one_loop_squared_itself": "no published or independent |M1|^2 exists at this point; all |M1|^2 values are new",
}


def compact(rep):
    out = {}
    for ch, c in rep["point"]["channels"].items():
        for s, sc in c["schemes"].items():
            for piece, orders in sc["orders"].items():
                for n, v in orders.items():
                    out[f"archived_positive/{ch}/{s}/{piece}/{n}"] = (
                        [v["value"], v["modelled_abs_error"]] if v["status"] == "complete" else ["incomplete", None])
    return out


def summary(rep):
    s = {"component": "one_loop_squared", "release": RELEASE,
         "units": "native GeV^-2, spin and colour summed, no average; x (16 pi^2)^2 for (alpha_s/4pi)^2",
         "physical_all_flavour_one_loop_squared": {}, "per_nl2_double_virtual_finite": {},
         "timing_seconds": rep["timing_seconds"]}
    for ch, c in rep["point"]["channels"].items():
        for sc, v in c["schemes"].items():
            s["physical_all_flavour_one_loop_squared"][f"archived_500gev/{ch}/{sc}"] = {
                p: {"value": v["orders"][p]["0"]["value"], "modelled_abs_error": v["orders"][p]["0"]["modelled_abs_error"]}
                for p in rs.PIECES}
    if "authors_1tev" in rep:
        for ch, c in rep["authors_1tev"]["channels"].items():
            for sc, v in c["schemes"].items():
                o = v["orders"]["total"]["0"]
                s["physical_all_flavour_one_loop_squared"][f"authors_1tev/{ch}/{sc}"] = {
                    "total": {"value": o["value"], "modelled_abs_error": o["modelled_abs_error"]}}
    dv = rep["per_nl2_double_virtual"]
    if dv.get("status") == "assembled":
        for r in dv["rows"]:
            k = r["epsilon_powers"].index(0)
            s["per_nl2_double_virtual_finite"][f"archived_500gev/{r['channel']}/{r['scheme']}"] = r["double_virtual_nl2"][k]
    else:
        s["per_nl2_double_virtual_finite"] = dv["status"]
    s["demand_proof_ok"] = all(c["ok"] for c in rep["demand_proof"]["channels"].values())
    return s


def same(a, b, rel=1e-12):
    return rs.same(a, b, rel)


def write_manifest(fixtures=FIXTURES):
    tr = load_json(TRANSPORT, fixtures)
    prov = {
        "release": RELEASE,
        "generator": "one_loop_squared/archive_positive.py on the stored outputs of the native campaign "
                     "checks/native-campaign/pp-loop-squared-500gev-20261208 (master_bank mass-ray + a standalone "
                     "cargo exporter using VirtualProcess::project_at(point, 2) and assemble_supplied); no native "
                     "or Symbolica work was repeated for this packaging",
        "chart": "binary64 BankPoint::from_point of the archived momenta (h = fl((125/173.3)^2)); identical to the "
                 "D061 record chart; exact-decimal OneLOop chart within 3.6e-16 relative",
        "boundary": tr["boundary"],
        "transport_raw_sha256": {ch: tr["channels"][ch]["raw_sha256"] for ch in rs.CHANNELS},
        "campaign_build": {"git_head": "183e71eb5a6e9115d36a49473d45a6140e7f218d",
                           "note": "built from a shared working tree with other workers' uncommitted edits "
                                   "(examples/master_bank.rs and others); master_bank sha256 "
                                   "47ff889fbe1f8a0d8ca9c668bfc78c3c6e2a4e7ea946caf05806e8c6c645b273, exporter "
                                   "a478fdec24bfc26e2baa84028538f9d5ae0c63ccbd835b4030a6f0d5bd979e70. Native "
                                   "regeneration from a clean checkout is therefore NOT claimed; the replay is.",
                           "light_loop": "data/light_archived.json, byte-identical to the historical raw export "
                                         "(sha256 23034bd7...)"},
        "costs": tr["costs"],
    }
    files = {n: {"sha256": fsha(fixtures / n), "bytes": (fixtures / n).stat().st_size} for n in RELEASE_FILES}
    pins = {n: fsha(fixtures / n) for n in HISTORICAL}
    (fixtures / MANIFEST).write_text(json.dumps({"files": files, "historical_pins": pins, "provenance": prov},
                                                indent=1, sort_keys=True) + "\n")


def main(argv):
    if "--write-manifest" in argv:
        write_manifest()
        return 0
    if "--write-expected" in argv:
        rep = report(verify=False, historical=False)
        (FIXTURES / EXPECTED).write_text(json.dumps(compact(rep), indent=1, sort_keys=True) + "\n")
        return 0
    rep = report()
    if "--out" in argv:
        Path(argv[argv.index("--out") + 1]).write_text(json.dumps(rep, indent=1, default=float) + "\n")
    if "--check" in argv:
        want = load_json(EXPECTED)
        got = compact(rep)
        bad = [k for k in want if not same(want[k], got.get(k))]
        hist = rs.compact({"points": {"authors": rep["authors_1tev"]}})
        old = json.loads((FIXTURES / "squared_expected.json").read_text())
        bad += [k for k in old if k.startswith("authors/") and not same(old[k], hist.get(k))]
        proof = all(c["ok"] for c in rep["demand_proof"]["channels"].values())
        print(json.dumps({"compared": len(want) + sum(k.startswith("authors/") for k in old),
                          "differences": bad, "demand_proof_ok": proof}, indent=1))
        return 1 if bad or set(got) != set(want) or not proof else 0
    print(json.dumps(summary(rep), indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
