"""Replay the fixed-event double-heavy coefficient from public directed and amplitude inputs."""

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path

from reconstruct import (
    CHANNELS,
    SCHEMES,
    G,
    c,
    gg,
    near,
    qqbar,
    require,
    sc,
    transfer_fit_uncertainties,
)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIX = HERE / "fixtures/fixed_events.json.gz"
MANIFEST = HERE / "fixtures/manifest.json"
EVENTS = {"archived": "500gev", "authors": "1tev"}


def load(path):
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as src:
        return json.load(src)


def deterministic(v):
    """Remove only native wall-clock timing objects."""
    if isinstance(v, dict):
        return {k: deterministic(r) for k, r in v.items() if k != "seconds"}
    if isinstance(v, list):
        return [deterministic(item) for item in v]
    return v


def gauss(n):
    pairs = []
    for k in range(n):
        x = math.cos(math.pi * (k + 0.75) / (n + 0.5))
        for _ in range(12):
            a, b = 1.0, x
            for j in range(2, n + 1):
                a, b = b, ((2 * j - 1) * x * b - (j - 1) * a) / j
            slope = n * (a - x * b) / (1 - x * x)
            change = b / slope
            if abs(change) < 8e-16:
                break
            x -= change
        pairs.append(((1 + x) / 2, 1 / ((1 - x * x) * slope * slope)))
    return pairs


def vacuum(x, log_scale, n=72):
    """Direct weighted parameter integral on the cut; Δ−i0 fixes the imaginary sign."""
    rule = gauss(n)
    moments = [0j] * 3

    def cell(t, w, logd):
        l = log_scale - logd
        scale = -8 * 0.5 / (16 * math.pi**2) * t * (1 - t) * w
        for i, y in enumerate((1.0, l, l * l / 2 + math.pi**2 / 12)):
            moments[i] += scale * y

    if x > 4:
        split = (1 - math.sqrt(1 - 4 / x)) / 2
        # Exploit t↔1−t. Integrate both intervals outwards from the logarithmic cut.
        for end, imag in ((0.0, 0.0), (0.5, -math.pi)):
            for u, w in rule:
                diff = (end - split) * u**4
                t = split + diff
                logd = complex(math.log(abs(x * diff * (t - 1 + split))), imag)
                cell(t, 8 * abs(end - split) * w * u**3, logd)
    else:
        for t, w in rule:
            cell(t, w, math.log1p(-x * t * (1 - t)))
    return dict(zip((-1, 0, 1), moments))


def check_kinematics(e):
    public = load(ROOT / f"one_loop_squared/fixtures/squared_amplitudes_{EVENTS[e['event']]}.json")
    k = public["kinematics"]
    require(
        e["momenta_GeV"] == k["momenta"] and e["bank_vs_release_momenta_max_abs_GeV"] == 0,
        "mismatched fixed event",
    )
    near(e["top_mass_GeV"], k["top_mass"], "m_t", 2e-14, 0)
    near(e["higgs_mass_GeV"], k["higgs_mass"], "m_H", 2e-14, 0)
    near(e["mu_squared_GeV2"], k["mu_squared"], "mu²", 0, 0)
    for ch in CHANNELS:
        current = e[ch]
        other = public["channels"][ch]
        near(
            current["born_spin_colour_sum"], other["born_spin_colour_sum"], f"{ch} published Born", 3e-14
        )
        for h, o in zip(current["helicities"], other["helicities"], strict=True):
            require(h["helicity"] == o["helicities"], "helicity convention")
            v = h["born_ordered"] if ch == "gg" else [h["born_amplitude"]]
            for a, b in zip([*v, [0, 0]], o["born"], strict=True):
                near(c(a), c(b), f"{ch} Born phase", 1e-13)
    g = e["gg"]
    v = g["checks"]["assembly"]["virtualities_over_mt2"]

    def square(a):
        return a[0] ** 2 - sum(x * x for x in a[1:])

    def diff(a, b, sign):
        return [x + sign * y for x, y in zip(a, b, strict=True)]

    p = e["momenta_GeV"]
    mt = e["top_mass_GeV"]
    mu2 = e["mu_squared_GeV2"]
    calc = [
        square(diff(p[2], p[3], 1)),
        square(diff(p[0], p[1], 1)),
        square(diff(p[4], p[0], -1)),
        square(diff(p[4], p[1], -1)),
    ]
    for got, x in zip(v, calc, strict=True):
        near(got, x / mt**2, "bridge q²/mt²", 3e-13)
    require(v[0] > 4 and v[1] > 4 and max(v[2:]) < 0, "two timelike cuts and two spacelike transfers")
    log = math.log(mu2 / mt**2)
    for label, x in zip(("K2", "s", "r1", "r2"), v, strict=True):
        native = sc(g["checks"]["assembly"]["polarizations"][label], -1, 1)
        for j, a in vacuum(x, log).items():
            near(a, native[j], f"{label} cut vacuum epsilon^{j}", 8e-12, 5e-16)
    return v


def independent_transfer(e, v):
    # Independently released direct single-heavy Hgg* currents, in physical units.
    module = ROOT / "benchmarks/renormalization/gg-heavy-mass-insertion/independent_currents.py"
    spec = importlib.util.spec_from_file_location("fixed_sign_currents", module)
    lib = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    mt = e["top_mass_GeV"]
    mu2 = e["mu_squared_GeV2"]
    mh = e["higgs_mass_GeV"]
    for a, row in enumerate(e["gg"]["sewing_inputs"]["transfer"]):
        f = lib.eval_Hgg_triangle_FV(v[a + 2] * mt**2, mh**2, mu2, mt, n=42)
        direct = sc(row["form_factor"], 0, 1)
        factor = (1 if a == 0 else -1) / (mt * v[a + 2] * v[0])
        for q in (0, 1):
            near(f[q + 1] * factor, direct[q], "signed direct Hgg* transfer", 2e-13, 1e-19)


def scalar_and_vertex_controls(e, production):
    g = e["gg"]
    q = e["qqbar"]
    checks = g["checks"]
    cap = 3e-11 if production else 1e-7
    require(
        q["checks"]["polarization_library_vs_independent_bubble_max_abs"] < 1e-13,
        "quark vacuum cross-check",
    )
    require(q["checks"]["native_nh2_counterterm_vs_(P+z)^2_max_abs"] < 1e-18, "quark native UV")
    require(
        checks["one_loop_vs_native_mixed_module_finite_max_abs"] < 5e-14
        and checks["one_loop_vs_native_mixed_module_eps1_max_abs"] < 5e-13,
        "one-loop massive parents",
    )
    require(
        checks["parent_negative_power_max_abs"] < 5e-14
        and g["open_line"]["open_W_pole_residual_before_finiteness_constraint"] < 1e-13,
        "massive finiteness",
    )
    require(checks["native_addition_vs_direct_z_h_M1_h_max_abs"] < 1e-17, "gg native UV")
    require(g["open_line"]["P_h_s_library_columns_minus_independent"] < 1e-13, "open vacuum polarization")
    for key, n, lam in (("kernel", 360, 1.0), ("kernel_variation", 280, 0.7)):
        kernels = checks[key]
        if production:
            require((kernels["nodes_per_axis"], kernels["contour_scale"]) == (n, lam), "production grids")
        near(c(kernels["constant"]), 1 / (64 * math.pi**2), "fixed proper-vertex normalization", 2e-15)
        near(
            c(kernels["measured_raw_pole_over_tree"]),
            8 / 3,
            "orientation sign and local UV residue",
            3e-13,
        )
        sr = kernels["s_vertex"]
        require(sr["ratio_minus_native_open_line_W_h_minus_P_h_max_abs"] < cap, "two-on-shell-leg vertex")
        for item in (sr, *kernels["transfer"]):
            require(
                item["contour_max_im_delta"] <= 2e-14 and item["contour_min_abs_delta"] > 0.0,
                "wrong contour sheet",
            )
            furry_limit = (3e-11 if key == "kernel" else 3e-9) if production else 3e-2
            require(
                item["furry_relative_to_largest_orientation"] < furry_limit,
                "fermion orientation reversal",
            )
        for item in kernels["transfer"]:
            require(item["local_uv_pole_relative"] < 1e-10, "proper transfer pole")
    fit = checks["assembly"]["transfer_form_factor_comparisons"]
    require(
        sorted(x["beam"] for x in fit) == [0, 1] and max(x["relative"] for x in fit) < 2e-11,
        "transfer fits",
    )
    require(len(g["ir_operator_comparison"]) == 4, "IR pole coverage")
    for p, row in zip(range(-4, 0), g["ir_operator_comparison"], strict=True):
        require(row["power"] == p and c(row["ir_operator_nh2_hv"]) == 0, "nonzero minimal hh IR pole")
        near(c(row["native_uv_renormalized_times_(16pi2)^2"]), 0, "native renormalized pole", 0, 3e-13)
    # The negative controls test ordering, UV/LSZ combinatorics, Higgs placement,
    # the K² box bridge, conjugation, and the absorptive sheet.
    for ch, names in [
        ("qqbar", ("doubled_ordered_vacuum_pair", "uv_counterterm_twice", "closed_H_dressing_dropped")),
        ("gg", ("doubled_open_vacuum_pair", "uv_counterterm_twice", "closed_H_two_loop_dropped")),
    ]:
        x = e[ch]
        ref = sc(x["spin_colour_sum"]["uv_renormalized"]["interference_2M0M2"], -2, 0)
        wrong = (
            x["negative_controls"]
            if ch == "gg"
            else x["spin_colour_sum"]["negative_controls_uv_renormalized_interference"]
        )
        for n in names:
            row = sc(wrong[n], -2, 0)
            require(max(abs(row[p] - ref[p]) for p in (-2, -1)) > 1e-13, f"{ch} {n} pole control")
        require(
            abs(sc(wrong["born_not_conjugated"], -2, 0)[0] - ref[0]) > 1e-12, f"{ch} conjugation control"
        )
        if ch == "gg":
            require(
                abs(sc(wrong["box_vacuum_at_s_instead_of_K2"], -2, 0)[0] - ref[0]) > 1e-12,
                "box bridge control",
            )
            sq = sc(x["spin_colour_sum"]["bare"]["square_M1"], -2, 0)
            require(
                abs(sc(wrong["square_left_factor_not_conjugated"], -2, 0)[0] - sq[0]) > 1e-12,
                "square conjugation",
            )


def literature(data):
    with (ROOT / "benchmarks/oracle/two_loop/agarwal_components.csv").open() as f:
        table = {
            (r["point"], r["scheme"], int(r["epsilon_power"])): r
            for r in csv.DictReader(f)
            if r["structure"] == "hh" and int(r["epsilon_power"]) >= -2
        }
    rows = data["agarwal_qqbar_hh"]["rows"]
    require(len(rows) == len(table) == 12, "Agarwal row count")
    for r in rows:
        ref = table.pop((r["point"], r["scheme"], r["power"]))
        v = float(ref["value"])
        err = float(ref["absolute_error"])
        delta = r["calculated"] - v
        near(r["published"], v, "Agarwal central", 0, 0)
        near(r["difference"], delta, "signed difference", 0, 0)
        near(r["csv_display_tolerance"], err, "source display tolerance", 0, 0)
        if "(" in ref["printed"]:
            near(r["published_absolute_uncertainty"], err, "Agarwal quoted uncertainty", 0, 0)
            near(r["difference_over_uncertainty"], delta / err, "signed published pull", 3e-14, 1e-15)
            require(abs(delta) <= 1.5 * err, "Agarwal quoted precision")
        else:
            require(
                r["published_absolute_uncertainty"] is None and r["difference_over_uncertainty"] is None,
                "unquoted printed digit is not a statistical uncertainty",
            )
            near(r["calculated"], v, "Agarwal leading pole", 5e-15, 0)
    require(not table, "missing Agarwal component")
    with (ROOT / "benchmarks/oracle/two_loop/chen_components.csv").open() as f:
        chen = [
            r
            for r in csv.DictReader(f)
            if r["structure"] in ({"F_h"} if r["channel"] == "qqbar" else {"H_h", "I_h"})
        ]
    addresses = {(r["point"], r["channel"], r["structure"], int(r["epsilon_power"])) for r in chen}
    expect = {
        (f"chen{p}", ch, s, j)
        for p in range(1, 5)
        for ch, ss in [("qqbar", ("F_h",)), ("gg", ("H_h", "I_h"))]
        for s in ss
        for j in range(-4, 0)
    }
    require(
        len(chen) == 48
        and addresses == expect
        and all(
            float(r["value"]) == 0 and r["printed"] == "blank" and r["scheme"] == "six_flavour_uv_ren"
            for r in chen
        ),
        "Chen CDR pole table",
    )
    return rows


def compute(data, production=True):
    require(data["schema"] == "pp_tth.double_heavy.hv.fixed_events.v1", "fixed-event schema")
    require(
        data["coverage"]
        == {
            "qqbar": True,
            "gg": True,
            "bare_two_loop_laurent_powers": [-2, -1, 0],
            "two_loop_higher_orders_available": False,
            "structurally_zero_two_loop_powers": [-4, -3],
            "one_loop_heavy_export": {"qqbar": [-1, 2], "gg": [0, 1]},
            "external_states": "HV",
            "colour_summed": True,
            "initial_state_averaged": False,
        },
        "complete directed sector and Laurent depth",
    )
    require([r["event"] for r in data["events"]] == list(EVENTS), "exactly the 500 GeV and 1 TeV events")
    results = {}
    for e in data["events"]:
        v = check_kinematics(e)
        independent_transfer(e, v)
        scalar_and_vertex_controls(e, production)
        qt, qe = qqbar(e)
        gt, ge = gg(e)
        variations = {}
        for scheme in SCHEMES:
            variations[scheme] = {}
            for term, row in gt[scheme].items():
                alt = sc(e["gg"]["resolution_variation"][scheme][term], -2, 0)[0]
                variations[scheme][term] = [alt.real - row["0"][0], alt.imag - row["0"][1]]
        results[e["event"]] = {
            "qqbar": {"spin_colour_sum": qt, "conditional_finite_errors": qe},
            "gg": {
                "spin_colour_sum": gt,
                "conditional_finite_errors": ge,
                "variation_minus_production_finite": variations,
                "diagnostic_fit_uncertainties": transfer_fit_uncertainties(e["gg"]),
            },
        }
    return {"events": results, "agarwal_C_hh": literature(data), "su3_gram": G}


def hashes(m):
    for name, h in {**m["source_sha256"], **m["input_sha256"], **m["fixture_sha256"]}.items():
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == h, f"SHA-256 mismatch: {name}")


def compare_report(actual, expected, address=()):
    """Check every field while allowing platform-dependent floating-point summation."""
    label = "/".join(map(str, address))
    if isinstance(expected, dict):
        require(isinstance(actual, dict) and actual.keys() == expected.keys(), f"report fields {label}")
        for key in expected:
            compare_report(actual[key], expected[key], (*address, key))
    elif isinstance(expected, list):
        require(isinstance(actual, list) and len(actual) == len(expected), f"report rows {label}")
        for i, (a, b) in enumerate(zip(actual, expected, strict=True)):
            compare_report(a, b, (*address, i))
    elif isinstance(expected, float):
        if "conditional_finite_errors" in address or "diagnostic_fit_uncertainties" in address:
            near(actual, expected, label, rtol=1e-9, atol=1e-29)
        elif "difference_over_uncertainty" in address:
            near(actual, expected, label, rtol=2e-8, atol=2e-8)
        else:
            near(actual, expected, label)
    else:
        require(actual == expected, f"report metadata {label}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", type=Path, help="reconstruct a fresh native JSON and compare the signed results"
    )
    parser.add_argument(
        "--exact", action="store_true", help="also require every deterministic native field to match"
    )
    parser.add_argument(
        "--report", type=Path, help="write the complex coefficients and conditional finite error ledgers"
    )
    args = parser.parse_args()
    m = load(MANIFEST)
    hashes(m)
    frozen = load(FIX)
    reference = load(HERE / "fixtures/results.json")
    data = load(args.check) if args.check else frozen
    result = compute(data)
    if args.exact:
        require(deterministic(data) == frozen, "fresh native fields differ after removing only timings")
    compare_report(result, reference)
    if args.report:
        args.report.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(
        "2 events, 2 channels, 64 HV helicity rows, 12 Agarwal C_hh values and 48 Chen pole entries verified."
    )
    for name, res in result["events"].items():
        for ch, item in res.items():
            print(
                f"{name:8} {ch:5}  UV finite sum {item['spin_colour_sum']['uv_renormalized']['sum']['0'][0]:+.12e} GeV^-2"
            )


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, TypeError, IndexError, OverflowError) as exc:
        sys.exit(f"double-heavy replay failed: {exc}")
