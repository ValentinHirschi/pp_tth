"""Massive two-loop cusp continuation check for the boosted pure-gluon simple poles.

The native gg -> ttH pole pipeline (pure_gluon_simple.py, unchanged) uses the
C_A part of the two-loop massive cusp, Gamma_1 ⊃ -T_t.T_tbar 8 N F(beta), with
beta = b - i pi and x = exp(-2b) in (0, 1).  This check reruns that pipeline with
only F replaced by its value on a second branch, beta = i pi - b with
x = exp(2b) ∓ i0 > 1, and tests the outcome against fixed thresholds:

* the monodromy identity F(i pi - b; x - i0) - F_native = 4 pi^2 coth b (b coth b - 1),
  evaluated at high precision by two independent routes at many b;
* all twelve boosted A-D simple-pole coefficients (2, 5, 10 TeV) against the
  printed Wang et al. intervals, native and crossed;
* held-out Chen points, where the crossed branch must be excluded wherever a
  committed native closure exists, and the boosted inclusive SU(3) sums.

Every file opened for reading is recorded through an audit hook, digested, and
(by default) required to be tracked and unmodified in git.  The output is JSON
on stdout; all fields except "wall_seconds" are deterministic.  Exit status is 0
only if every check passes and every negative control is detected.

Run from anywhere:
    python -B benchmarks/renormalization/massive_cusp_branch_check.py > out.json
"""

import os
import sys

_OPENED = []


def _audit(event, args):
    """Record every path opened by this process (data files and imported modules)."""
    if event == "open" and args and isinstance(args[0], (str, bytes, os.PathLike)):
        mode = args[1] if len(args) > 1 and isinstance(args[1], str) else "r"
        _OPENED.append((args[0], mode))


sys.addaudithook(_audit)

import argparse  # noqa: E402
import copy  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import subprocess  # noqa: E402
import tarfile  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

_T0 = time.perf_counter()

import mpmath as mp  # noqa: E402
import numpy  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import pure_gluon_simple as P  # noqa: E402
from maximally_subleading_colour import (  # noqa: E402
    GLUON, ORACLE, colour_operators, massive_angle, momenta, primary_values, read_csv, tree_densities)

_T_IMPORT = time.perf_counter() - _T0

DPS = 80  # same working precision as pure_gluon_simple.main
DEFAULT_INPUTS = (HERE / "pure-gluon-simple-inputs.json", HERE / "pure-gluon-boosted-simple-inputs.json")
COMMITTED_POLES = {  # committed outputs of the native pipeline for the same inputs
    "pure-gluon-simple-inputs.json": HERE / "pure-gluon-simple-poles.json",
    "pure-gluon-boosted-simple-inputs.json": HERE / "pure-gluon-boosted-simple-poles.json",
}
BOOSTED = ("boost1", "boost2", "boost3")
CHEN = ("chen1", "chen2", "chen3", "chen4")
# Native inclusive (all-flavour) CDR simple-pole closures that are committed.
# full-gluon-cdr-chen3.json and -chen4.json are deliberately never opened.
INCLUSIVE_ARCHIVES = {
    "chen1": (HERE / "full-gluon-cdr.json", ("events", "chen1")),
    "chen2": (HERE / "full-gluon-cdr-chen2.json", ()),
    "boost1": (HERE / "full-gluon-cdr-boost1.json", ()),
    "boost2": (HERE / "full-gluon-cdr-boost2.json", ()),
    "boost3": (HERE / "full-gluon-cdr-boost3.json", ()),
}
FORBIDDEN = (HERE / "full-gluon-cdr-chen3.json", HERE / "full-gluon-cdr-chen4.json")
IDENTITY_B = ("0.05", "0.2", "0.5", "0.9", "1.5", "2.5", "3.7", "4.5", "5.6", "6.9", "8.0", "12.0")

THRESHOLDS = {
    "identity_relative": mp.mpf("1e-40"),
    "profile_A_D_relative": mp.mpf("1e-40"),
    "pipeline_float_relative": 1e-10,
    "excluded_in_half_widths": 1e3,
    "inside_in_half_widths": 1.0,
}

PERTURBATIONS = {
    "none": "no perturbation",
    "cusp_shift_scale": "multiply the crossed-minus-native cusp difference by 1+1e-6 in the rerun pipeline",
    "identity_coefficient": "multiply the closed-form 4 pi^2 coefficient by 1+1e-30",
    "reference_two_half_widths": "move the printed boost2 D value by two printed half-widths",
    "plus_i0_as_crossed": "use the +i0 continuation where the crossed (-i0) one is tested",
}


# --------------------------------------------------------------------------- F(beta)

def cusp_function(beta, li2, li3, log_one_minus_x):
    """C_A part of the two-loop massive cusp in the form used by pure_gluon_simple.gamma_one."""
    pi, zeta3 = mp.pi, mp.zeta(3)
    coth = 1 / mp.tanh(beta)
    return (pi**2 / 6 + zeta3 + beta**2
            + coth**2 * (li3 + beta * li2 - zeta3 + pi**2 * beta / 6 + beta**3 / 3)
            + coth * (li2 - 2 * beta * log_one_minus_x - pi**2 * (1 + beta) / 6 - beta**2 - beta**3 / 3))


def f_native(b):
    """beta = b - i pi, x = e^{-2b} < 1 (as in the production gamma_one)."""
    x = mp.exp(-2 * b)
    return cusp_function(mp.mpc(b, -mp.pi), mp.polylog(2, x), mp.polylog(3, x), mp.log1p(-x))


def f_crossed_exact(b, sign):
    """beta = i pi - b, x = e^{2b} + sign i0 (> 1), via the inversion relations.

    Li2(x±i0) = -Li2(1/x) + pi^2/3 - L^2/2 ± i pi L,
    Li3(x±i0) =  Li3(1/x) + pi^2 L/3 - L^3/6 ± i pi L^2/2,
    log(1 - x ∓ i0) = log(x - 1) ∓ i pi,       L = log x = 2b.
    """
    pi, L, y = mp.pi, 2 * b, mp.exp(-2 * b)
    li2 = -mp.polylog(2, y) + pi**2 / 3 - L**2 / 2 + sign * 1j * pi * L
    li3 = mp.polylog(3, y) + pi**2 * L / 3 - L**3 / 6 + sign * 1j * pi * L**2 / 2
    log = mp.log(mp.expm1(L)) - sign * 1j * pi
    return cusp_function(mp.mpc(-b, mp.pi), li2, li3, log)


def f_crossed_offset(b, sign):
    """Same branch from a finite imaginary offset 10^-(dps-10) and mpmath's principal branches."""
    beta = mp.mpc(-b, mp.pi)
    x = mp.exp(-2 * beta) + sign * 1j * mp.mpf(10) ** (-(mp.mp.dps - 10))
    return cusp_function(beta, mp.polylog(2, x), mp.polylog(3, x), mp.log(1 - x))


def closed_form(b, coefficient=1):
    coth = 1 / mp.tanh(b)
    return 4 * mp.pi**2 * coefficient * coth * (b * coth - 1)


# --------------------------------------------------------------------------- Gamma_1 branch

def tt_dipole(n):
    """-T_t.T_tbar in the singlet/antisymmetric/symmetric basis used by gamma_one."""
    return (n**2 - 1) / (2 * n) * mp.eye(3) - n / 2 * mp.diag([0, 1, 1])


def branch_delta_f(angle, branch, scale=1):
    b = mp.mpf(mp.mpc(angle).real)
    if branch == "native":
        return mp.mpf(0)
    sign = {"crossed_minus_i0": -1, "crossed_plus_i0": +1}[branch]
    return scale * (f_crossed_exact(b, sign) - f_native(b))


def make_gamma_one(branch, scale=1):
    production = P.gamma_one

    def gamma_one(n, event, angle):
        n = mp.mpf(n)
        return production(n, event, angle) + 8 * n * branch_delta_f(angle, branch, scale) * tt_dipole(n)

    return gamma_one


def run_pipeline(source, event, context, branch, scale=1):
    production = P.gamma_one
    if branch != "native":
        P.gamma_one = make_gamma_one(branch, scale)
    try:
        return P.event_result(source, event, *context)
    finally:
        P.gamma_one = production


def tt_profile(event, angle, born0):
    """(A, B, C, D) of N<B0|T_t.T_tbar|B0>, plus the held-out colour residual."""
    values = {}
    for colour in range(2, 9):
        n = mp.mpf(colour)
        _, _, transform, metric = colour_operators(n, event, angle, 0)
        values[colour] = -n * P.contraction(born0, transform.T * (metric / (n**2 - 1)) * tt_dipole(n) * transform)
    return P.split_colours(values, P.POLE_POWERS)


def su3_shift(event, angle, branch):
    """Real SU(3) shift of the unaveraged 2<B|M2> simple pole from the Born density alone."""
    n = mp.mpf(3)
    born0 = mp.matrix([[mp.mpc(c) for c in row] for row in tree_densities(event)[0]])
    _, _, transform, metric = colour_operators(n, event, angle, 0)
    delta = 8 * n * branch_delta_f(angle, branch) * tt_dipole(n)
    return (n**2 - 1) * P.contraction(born0, transform.T * (metric / (n**2 - 1)) * delta * transform) / 4


# --------------------------------------------------------------------------- provenance

def rel(path):
    try:
        return str(Path(path).resolve().relative_to(ROOT))
    except ValueError:
        return None


def git_state(relative):
    try:
        tracked = subprocess.run(["git", "-C", str(ROOT), "ls-files", "--error-unmatch", "--", relative],
                                 capture_output=True).returncode == 0
        clean = subprocess.run(["git", "-C", str(ROOT), "diff", "--quiet", "HEAD", "--", relative],
                               capture_output=True).returncode == 0
        return {"tracked": tracked, "unmodified_from_HEAD": tracked and clean}
    except OSError:
        return {"tracked": None, "unmodified_from_HEAD": None}


def provenance():
    data, code = {}, {}
    for raw, mode in list(_OPENED):
        if any(m in mode for m in "wax+"):
            continue
        path = Path(os.fsdecode(raw))
        relative = rel(path)
        if relative is None or "__pycache__" in path.parts or not path.is_file():
            continue
        bucket = code if path.suffix == ".py" else data
        if relative not in bucket:
            bucket[relative] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), **git_state(relative)}
    me = rel(__file__)
    code[me] = {"sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), **git_state(me)}
    try:
        head = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True,
                              text=True).stdout.strip() or None
    except OSError:
        head = None
    return head, dict(sorted(data.items())), dict(sorted(code.items()))


# --------------------------------------------------------------------------- measurement

def identity_rows(perturb):
    coefficient = 1 + mp.mpf("1e-30") if perturb == "identity_coefficient" else 1
    rows = []
    for text in IDENTITY_B:
        b = mp.mpf(text)
        native = f_native(b)
        target = closed_form(b, coefficient)
        row = {"b": text, "closed_form_4pi2_coth_b_(b_coth_b_minus_1)": mp.nstr(target, 30)}
        for route, f in (("inversion", f_crossed_exact), ("offset", f_crossed_offset)):
            minus, plus = f(b, -1), f(b, +1)
            row[route] = {
                "relative_real_deviation": float(abs((minus - native).real - target) / abs(target)),
                "relative_imaginary_part": float(abs((minus - native).imag) / abs(target)),
                "plus_i0_minus_native_relative": float(abs(plus - native) / max(1, abs(native))),
            }
        row["routes_relative_difference"] = float(
            max(abs(f_crossed_exact(b, s) - f_crossed_offset(b, s)) for s in (-1, 1)) / max(1, abs(native)))
        rows.append(row)
    return rows


def committed_pole_values(inputs):
    values = {}
    for path in inputs:
        poles_path = COMMITTED_POLES.get(path.name)
        if poles_path is None:
            continue
        committed = json.loads(poles_path.read_bytes())
        if committed["input_sha256"] != hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError(f"{rel(poles_path)} was produced from a different {path.name}")
        for event in committed["events"]:
            values[event["point"]] = {ch: event["strict_zero_fermion_colour_poles"][ch]["calculation"]
                                      for ch in "ABCD"}
    return values


def scalar_binding(sources):
    archive = ROOT / "benchmarks/transport/six-invariant-master-solutions.tar.gz"
    out = {}
    with tarfile.open(archive) as tar:
        for source in sources:
            with tar.extractfile(f"{source['event']}-gg.json") as member:
                digest = hashlib.sha256(member.read()).hexdigest()
            out[source["event"]] = {"archive_member_sha256": digest,
                                    "input_records_it": source["scalar_member_sha256"] == digest}
    return out


def measure(inputs, perturb):
    chen = json.loads((ORACLE / "two_loop/amplitude_points.json").read_bytes())["points"]
    wang = {e["point"]: e for e in json.loads((GLUON / "boosted_born.json").read_bytes())["events"]}
    heavy = {e["point"]: e for e in json.loads((HERE / "wang-closed-heavy-one-loop.json").read_bytes())["events"]}
    chen_rows = read_csv(ORACLE / "two_loop/chen_components.csv")
    wang_rows = read_csv(GLUON / "boosted_components.csv")
    madloop = {}
    for r in read_csv(GLUON / "gg_one_loop_colour_bilinears.csv"):
        if r["helicity"] == "sum":
            madloop[r["point"], P.COLOURS.index(r["born_colour"]), P.COLOURS.index(r["loop_colour"])] = \
                mp.mpc(r["stripped_ms_H1_0_re"], r["stripped_ms_H1_0_im"])
    context = (madloop, (chen_rows, wang_rows), heavy)
    sources = [s for path in inputs for s in json.loads(path.read_bytes())]
    timing = {}

    t = time.perf_counter()
    identity = identity_rows(perturb)
    timing["identity"] = time.perf_counter() - t

    t = time.perf_counter()
    crossed = "crossed_plus_i0" if perturb == "plus_i0_as_crossed" else "crossed_minus_i0"
    scale = 1 + mp.mpf("1e-6") if perturb == "cusp_shift_scale" else 1
    events = {}
    for source in sources:
        name = source["event"]
        event = momenta(name, chen, wang)
        angle = massive_angle(event)
        b = mp.mpf(mp.mpc(angle).real)
        runs = {"native": run_pipeline(source, event, context, "native"),
                "crossed_minus_i0": run_pipeline(source, event, context, crossed, scale),
                "crossed_plus_i0": run_pipeline(source, event, context, "crossed_plus_i0")}
        born0 = P.matrix_density(source["native"]["result"]["born_density"])[0]
        profile, profile_held = tt_profile(event, angle, born0)
        f = 2 * closed_form(b)
        row = {"beta_real_b": float(b), "f_closed_8pi2_coth_b_(b_coth_b_minus_1)": float(f),
               "tt_dipole_profile_ABCD": [P.pair(z) for z in profile],
               "tt_dipole_profile_held_out_colour": profile_held,
               "profile_A_D_over_max_B_C": float(max(abs(profile[0]), abs(profile[3]))
                                                 / max(abs(profile[1]), abs(profile[2]))),
               "branches": {}}
        for branch, result in runs.items():
            poles = result["strict_zero_fermion_colour_poles"]
            row["branches"][branch] = {
                ch: {"calculation": poles[ch]["calculation"], "paper_real": poles[ch]["paper_real"],
                     "half_width": poles[ch]["printing_half_width"],
                     "real_difference": poles[ch]["real_difference"],
                     "in_half_widths": poles[ch]["real_difference"] / poles[ch]["printing_half_width"]}
                for ch in "ABCD"}
            row["branches"][branch]["SU3_weighted_total_real_difference"] = result["SU3_weighted_total_real_difference"]
        native = row["branches"]["native"]
        row["f_from_native_residual"] = {ch: native[ch]["real_difference"] / float(profile[j].real)
                                         for j, ch in ((1, "B"), (2, "C"))}
        row["pipeline_shift_minus_closed_dipole"] = {
            ch: float(abs(mp.mpf(row["branches"]["crossed_minus_i0"][ch]["calculation"]["re"])
                          - mp.mpf(native[ch]["calculation"]["re"]) + scale * f * profile[j].real)
                      / max(1, abs(f * profile[j])))
            for j, ch in enumerate("ABCD")}
        row["SU3_shift_direct_born"] = float(su3_shift(event, angle, "crossed_minus_i0").real) * (
            float(scale) if perturb == "cusp_shift_scale" else 1)
        row["SU3_shift_from_ABCD"] = (row["branches"]["crossed_minus_i0"]["SU3_weighted_total_real_difference"]
                                      - native["SU3_weighted_total_real_difference"])
        events[name] = row
    timing["pipeline_three_branches"] = time.perf_counter() - t

    t = time.perf_counter()
    held_out = {}
    for name in CHEN + BOOSTED:
        event = momenta(name, chen, wang)
        angle = massive_angle(event)
        b = mp.mpf(mp.mpc(angle).real)
        born0 = mp.matrix([[mp.mpc(c) for c in row] for row in tree_densities(event)[0]])
        profile, _ = tt_profile(event, angle, born0)
        f = 2 * closed_form(b)
        entry = {"beta_real_b": float(b),
                 "SU3_shift_crossed_minus_i0": float(su3_shift(event, angle, "crossed_minus_i0").real),
                 "SU3_shift_crossed_plus_i0": float(abs(su3_shift(event, angle, "crossed_plus_i0"))),
                 "regenerated_from": "committed Born kinematics (tree_densities) and the closed-form shift"}
        if name.startswith("chen"):
            per = {}
            for j, ch in ((1, "B"), (2, "C")):
                _, width = primary_values(name, chen_rows, wang_rows, ch)[-1]
                shift = -float(f * profile[j].real)
                per[ch] = {"crossed_shift": shift, "printed_half_width": width,
                           "shift_in_half_widths": shift / width}
            entry["pure_colour_shift_vs_Chen_printed"] = per
        if name in INCLUSIVE_ARCHIVES:
            path, keys = INCLUSIVE_ARCHIVES[name]
            data = json.loads(path.read_bytes())
            for key in keys:
                data = data[key]
            allowance = data["printed_rounding"] + data["scalar_abs_error"] + data["published_geometry_allowance"]
            entry["committed_native_closure"] = {
                "source": rel(path), "native_minus_paper": data["real_difference"],
                "printed_rounding": data["printed_rounding"], "scalar_abs_error": data["scalar_abs_error"],
                "published_geometry_allowance": data["published_geometry_allowance"],
                "combined_allowance": allowance}
            entry["crossed_shift_over_combined_allowance"] = abs(entry["SU3_shift_crossed_minus_i0"]) / allowance
            entry["native_minus_paper_after_crossed_shift"] = (data["real_difference"]
                                                              + entry["SU3_shift_crossed_minus_i0"])
        else:
            entry["committed_native_closure"] = None
            entry["status"] = ("discriminating power only: no committed native inclusive simple-pole closure "
                               "at this point; untracked archives are not read")
        held_out[name] = entry
    chen_poles = {r["point"]: r for r in read_csv(GLUON / "chen_poles.csv") if r["epsilon_power"] == "-1"}
    for name in CHEN:
        rounding = float(chen_poles[name]["rounding_sum_5l_1h"])
        held_out[name]["Chen_printed_inclusive_rounding"] = rounding
        held_out[name]["crossed_shift_over_inclusive_rounding"] = abs(held_out[name]["SU3_shift_crossed_minus_i0"]) / rounding
    timing["held_out"] = time.perf_counter() - t
    return {"identity": identity, "events": events, "held_out": held_out,
            "scalar_archive": scalar_binding(sources),
            "committed_poles": committed_pole_values(inputs)}, timing


def perturb_reference(m):
    """Move the printed boost2 D value by two half-widths (all branches)."""
    m = copy.deepcopy(m)
    for branch in m["events"]["boost2"]["branches"].values():
        entry = branch["D"]
        entry["paper_real"] += 2 * entry["half_width"]
        entry["real_difference"] -= 2 * entry["half_width"]
        entry["in_half_widths"] -= 2
    return m


# --------------------------------------------------------------------------- checks

def check(results, cid, description, threshold, observed, passed):
    results.append({"id": cid, "description": description, "threshold": threshold,
                    "observed": observed, "passed": bool(passed)})


def evaluate(m):
    th = THRESHOLDS
    out = []
    ident = m["identity"]
    for route in ("inversion", "offset"):
        worst = max(r[route]["relative_real_deviation"] for r in ident)
        check(out, f"identity_real_{route}", f"Re[F(i pi-b; x-i0) - F_native] equals 4 pi^2 coth b (b coth b - 1) "
              f"({route} route), {len(ident)} values of b", "relative <= 1e-40", worst,
              worst <= th["identity_relative"])
        worst = max(r[route]["relative_imaginary_part"] for r in ident)
        check(out, f"identity_imaginary_{route}", "the crossed-minus-native difference is real",
              "relative <= 1e-40", worst, worst <= th["identity_relative"])
        worst = max(r[route]["plus_i0_minus_native_relative"] for r in ident)
        check(out, f"plus_i0_equals_native_{route}", "F(i pi-b; x+i0) equals the native F(b-i pi; e^{-2b})",
              "relative <= 1e-40", worst, worst <= th["identity_relative"])
    worst = max(r["routes_relative_difference"] for r in ident)
    check(out, "identity_routes_agree", "inversion and finite-offset evaluations agree on both sides of the cut",
          "relative <= 1e-40", worst, worst <= th["identity_relative"])

    ev = m["events"]
    bind = m["scalar_archive"]
    check(out, "scalar_archive_binding", "each native input records the digest of its physical scalar archive member",
          "all equal", {k: v["input_records_it"] for k, v in bind.items()}, all(v["input_records_it"] for v in bind.values()))
    worst = 0.0
    for name, values in m["committed_poles"].items():
        native = ev[name]["branches"]["native"]
        for ch in "ABCD":
            for part in ("re", "im"):
                a, b = native[ch]["calculation"][part], values[ch][part]
                worst = max(worst, abs(a - b) / max(1, abs(b)))
    check(out, "native_replays_committed_poles", "native branch reproduces the committed pole outputs, A-D complex",
          "relative <= 1e-12", worst, worst <= 1e-12 and set(m["committed_poles"]) == set(ev))
    worst = max(r["profile_A_D_over_max_B_C"] for r in ev.values())
    check(out, "dipole_profile_has_no_A_D", "N<B0|T_t.T_tbar|B0> has zero N^3 and N^-3 components",
          "relative <= 1e-40", worst, worst <= th["profile_A_D_relative"])
    worst = max(max(r["pipeline_shift_minus_closed_dipole"].values()) for r in ev.values())
    check(out, "pipeline_shift_is_closed_dipole", "rerun crossed minus native equals -f(b) N<B0|T_t.T_tbar|B0> "
          "for A-D (A, D zero)", "relative <= 1e-10", worst, worst <= th["pipeline_float_relative"])
    worst = max(abs(r["branches"]["crossed_plus_i0"][ch]["calculation"][p] - r["branches"]["native"][ch]["calculation"][p])
                / max(1, abs(r["branches"]["native"][ch]["calculation"][p]))
                for r in ev.values() for ch in "ABCD" for p in ("re", "im"))
    check(out, "pipeline_plus_i0_equals_native", "rerun with the +i0 continuation reproduces native A-D",
          "relative <= 1e-10", worst, worst <= th["pipeline_float_relative"])
    worst = max(abs(r["SU3_shift_direct_born"] - r["SU3_shift_from_ABCD"]) / abs(r["SU3_shift_direct_born"])
                for r in ev.values())
    check(out, "su3_shift_consistency", "SU(3) shift from the Born density equals 8 sum 3^p shift(A-D)",
          "relative <= 1e-10", worst, worst <= th["pipeline_float_relative"])

    boosted = {k: ev[k] for k in BOOSTED if k in ev}
    table = {k: {ch: r["branches"]["crossed_minus_i0"][ch]["in_half_widths"] for ch in "ABCD"} for k, r in boosted.items()}
    worst = max(abs(x) for t in table.values() for x in t.values())
    check(out, "boosted_crossed_all_12_inside", "crossed branch: all 12 boosted A-D real parts inside the printed "
          "Wang intervals", "|difference| <= 1 half-width", table,
          len(boosted) == 3 and worst <= th["inside_in_half_widths"])
    table = {k: {ch: r["branches"]["native"][ch]["in_half_widths"] for ch in "ABCD"} for k, r in boosted.items()}
    ok = all(abs(t[ch]) <= 1 for t in table.values() for ch in "AD") and \
        all(abs(t[ch]) >= th["excluded_in_half_widths"] for t in table.values() for ch in "BC")
    check(out, "boosted_native_B_C_outside", "native branch: A, D inside and B, C outside the printed intervals "
          "(the discrepancy being explained)", "A,D <= 1; B,C >= 1e3 half-widths", table, len(boosted) == 3 and ok)
    if "chen1" in ev:
        nat = {ch: ev["chen1"]["branches"]["native"][ch]["in_half_widths"] for ch in "ABCD"}
        crs = {ch: ev["chen1"]["branches"]["crossed_minus_i0"][ch]["in_half_widths"] for ch in "ABCD"}
        check(out, "chen1_native_inside", "Chen point 1: native A-D inside the printed intervals",
              "<= 1 half-width", nat, all(abs(x) <= 1 for x in nat.values()))
        check(out, "chen1_crossed_excluded", "Chen point 1: crossed branch moves B, C outside the printed intervals",
              ">= 1e3 half-widths", crs, all(abs(crs[ch]) >= th["excluded_in_half_widths"] for ch in "BC"))

    ho = m["held_out"]
    for name in ("chen1", "chen2"):
        c = ho[name]["committed_native_closure"]
        check(out, f"{name}_inclusive_native_inside", f"{name}: committed native inclusive simple pole inside the "
              "printed rounding", "|native - paper| <= printed rounding", c["native_minus_paper"] / c["printed_rounding"],
              abs(c["native_minus_paper"]) <= c["printed_rounding"])
        ratio = ho[name]["crossed_shift_over_combined_allowance"]
        check(out, f"{name}_inclusive_crossed_excluded", f"{name}: crossed SU(3) shift excluded by the committed "
              "native closure", "|shift| >= 1e3 (rounding + scalar + geometry)", ratio,
              ratio >= th["excluded_in_half_widths"])
    for name in BOOSTED:
        c = ho[name]["committed_native_closure"]
        after = ho[name]["native_minus_paper_after_crossed_shift"]
        check(out, f"{name}_inclusive_crossed_closes", f"{name}: committed native inclusive simple pole plus the "
              "crossed SU(3) shift is inside the printed rounding", "|difference| <= printed rounding",
              after / c["printed_rounding"], abs(after) <= c["printed_rounding"])
    worst = max(ho[n]["SU3_shift_crossed_plus_i0"] for n in ho)
    check(out, "held_out_plus_i0_zero", "+i0 continuation gives no SU(3) shift at any of the 7 points",
          "<= 1e-30", worst, worst <= 1e-30)
    return out


def guard(data, inputs, allow_uncommitted):
    problems = [p for p, s in data.items() if not s["unmodified_from_HEAD"]]
    problems += [f"outside checkout: {p}" for p in inputs if rel(p) is None]
    opened = {rel(Path(os.fsdecode(p))) for p, _ in _OPENED}
    forbidden = [rel(p) for p in FORBIDDEN if rel(p) in opened]
    return problems, forbidden, (not forbidden) and (allow_uncommitted or not problems)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("inputs", nargs="*", type=Path,
                        help="native/angular input arrays (default: the committed chen1+boost1 and boost2+boost3 files)")
    parser.add_argument("--perturb", choices=sorted(PERTURBATIONS), default="none",
                        help="apply one deliberate perturbation to the main run; the run must then fail")
    parser.add_argument("--skip-negative-controls", action="store_true",
                        help="do not rerun the perturbations (faster; exit status then reflects the checks only)")
    parser.add_argument("--allow-uncommitted", action="store_true",
                        help="permit data inputs that are untracked or modified relative to git HEAD")
    parser.add_argument("-o", "--output", type=Path, help="write JSON here instead of stdout")
    args = parser.parse_args()
    inputs = [p.resolve() for p in (args.inputs or DEFAULT_INPUTS)]
    mp.mp.dps = DPS
    wall = {"imports": _T_IMPORT}

    measured, timing = measure(inputs, args.perturb)
    if args.perturb == "reference_two_half_widths":
        measured = perturb_reference(measured)
    wall.update(timing)
    checks = evaluate(measured)

    controls = []
    if not args.skip_negative_controls:
        t = time.perf_counter()
        for name in PERTURBATIONS:
            if name == "none":
                continue
            if name in ("cusp_shift_scale", "plus_i0_as_crossed"):
                perturbed, _ = measure(inputs, name)
            elif name == "reference_two_half_widths":
                perturbed = perturb_reference(measured)
            else:
                perturbed = dict(measured, identity=identity_rows(name))
            failed = [c["id"] for c in evaluate(perturbed) if not c["passed"]]
            controls.append({"perturbation": name, "description": PERTURBATIONS[name],
                             "failed_checks": failed, "detected": bool(failed)})
        wall["negative_controls"] = time.perf_counter() - t

    head, data, code = provenance()
    problems, forbidden, guard_ok = guard(data, inputs, args.allow_uncommitted)
    passed = all(c["passed"] for c in checks) and all(c["detected"] for c in controls) and guard_ok
    wall["total_process"] = time.perf_counter() - _T0
    report = {
        "schema": "massive-cusp-branch-check-v1",
        "observable": "Unaveraged CDR 2<B|M2> simple pole of gg -> ttH at mu=mt, top-mass units, "
                      "[alpha_s^(5)/(4 pi)]^2 stripped; A-D are the zero-closed-fermion colour coefficients "
                      "(N^2-1)(N^3 A + N B + C/N + D/N^3).",
        "branches": {
            "native": "production pure_gluon_simple.gamma_one: beta = b - i pi, x = e^{-2b} in (0,1)",
            "crossed_minus_i0": "beta = i pi - b, x = e^{2b} - i0 (opposite side of the cut from -s_tt - i0)",
            "crossed_plus_i0": "beta = i pi - b, x = e^{2b} + i0 (Feynman-consistent; equals native)",
            "modified_term": "C_A part only: Gamma_1 ⊃ -T_t.T_tbar 8 N F(beta); the delta is applied by wrapping, "
                             "production gamma_one is not edited",
        },
        "identity": "F(i pi - b; e^{2b} - i0) - F(b - i pi; e^{-2b}) = 4 pi^2 coth b (b coth b - 1), real",
        "scope": "One-loop epsilon^+1 hard input and two-loop poles only; no finite two-loop term. "
                 "boost2/boost3 use the reconstructed theta_t = 5 pi/18. chen3/chen4 have no committed native "
                 "simple-pole closure and are reported as discriminating power only. An observable match to a "
                 "branch choice is not a statement about any unpublished implementation.",
        "working_precision_dps": DPS,
        "thresholds": {k: float(v) for k, v in THRESHOLDS.items()},
        "perturbation": args.perturb,
        "passed": passed,
        "checks": checks,
        "negative_controls": controls,
        "provenance": {
            "git_head": head,
            "allow_uncommitted": args.allow_uncommitted,
            "data_inputs": data,
            "uncommitted_or_modified_data_inputs": problems,
            "forbidden_untracked_archives_opened": forbidden,
            "code": code,
            "code_untracked_or_modified": [k for k, v in code.items() if not v["unmodified_from_HEAD"]],
            "python": platform.python_version(), "mpmath": mp.__version__, "numpy": numpy.__version__,
            "thread_environment": {k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
        },
        "measurements": measured,
        "wall_seconds": wall,
    }
    text = json.dumps(report, indent=1) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        sys.stdout.write(text)
    failed = [c["id"] for c in checks if not c["passed"]]
    missed = [c["perturbation"] for c in controls if not c["detected"]]
    print(f"massive_cusp_branch_check: {'PASS' if passed else 'FAIL'}; {len(checks) - len(failed)}/{len(checks)} "
          f"checks; failed={failed}; undetected controls={missed}; untracked/modified inputs={problems}; "
          f"forbidden opened={forbidden}; {wall['total_process']:.2f} s", file=sys.stderr)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
