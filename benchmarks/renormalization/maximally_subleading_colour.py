"""Compute the pure-QCD (N²−1)/N³ double and single poles of gg → ttH."""

import argparse
import cmath
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent / "oracle"
GLUON = ORACLE / "two_loop_gg"
sys.path.insert(0, str(HERE.parent.parent / "tests"))
from check_buccioni_transported import fit, number, rational
from wang_cdr_simple_parts import tree_densities


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def momenta(label, chen, wang):
    if label in wang:
        return wang[label]
    event = chen[label]
    s, a, b, c, d = (float(Fraction(x)) for x in event["native_chart"])
    h = float(Fraction(event["higgs_mass_squared_over_mt_squared"]))
    energy = math.sqrt(s) / 2
    top_energy, anti_energy = (2 - a - c) / (4 * energy), (2 - b - d) / (4 * energy)
    top_z, anti_z = (a - c) / (4 * energy), (b - d) / (4 * energy)
    stt = 4 + h - s - a - b - c - d
    anti_x = math.sqrt(anti_energy**2 - anti_z**2 - 1)
    top_x = (top_energy * anti_energy - top_z * anti_z - (stt - 2) / 2) / anti_x
    top_y = -math.sqrt(top_energy**2 - top_z**2 - top_x**2 - 1)
    momenta = np.array([[energy, 0, 0, energy], [energy, 0, 0, -energy],
                        [top_energy, top_x, top_y, top_z], [anti_energy, anti_x, 0, anti_z]])
    return {"point": label, "mt_GeV": 1, "mH_GeV": math.sqrt(h),
            "native_chart_over_mt2": [s, a, b, c, d],
            "momenta_E_px_py_pz_GeV":
                np.vstack([momenta, momenta[0] + momenta[1] - momenta[2] - momenta[3]]).tolist()}


def massive_angle(event):
    h = (event["mH_GeV"] / event["mt_GeV"])**2
    stt = 4 + h - sum(event["native_chart_over_mt2"])
    return complex(math.acosh((stt - 2) / 2), -math.pi)


def colour_operators(n, event, angle, n_light):
    """One-loop Γ and ordered colour metric in the Chen singlet/octet basis."""
    n = mp.mpf(n)
    cf = (n**2 - 1) / (2 * n)
    beta0 = (11 * n - 2 * n_light) / 3
    s, a, b, c, d = map(mp.mpf, event["native_chart_over_mt2"])
    heavy = 4 * angle / mp.tanh(angle)
    log_s = mp.mpc(mp.log(s), -mp.pi)
    log_octet = mp.mpc(mp.log((1 - a) * (1 - d) / s), mp.pi)
    log_asymmetry = mp.log((1 - a) * (1 - d) / ((1 - b) * (1 - c)))
    mixing = mp.matrix([[0, .5, 0], [1, -n / 4, (n**2 - 4) / (4 * n)],
                        [0, n / 4, -n / 4]])
    scalar = 4 * n * log_s + cf * heavy - 2 * beta0 - 4 * cf
    octet = n * (4 * log_octet - heavy) / 2
    gamma = scalar * mp.eye(3) + mp.diag([0, octet, octet]) + 4 * log_asymmetry * mixing
    # Columns convert TaTb, TbTa, δabδij into singlet, antisymmetric and symmetric octets.
    transform = mp.matrix([[1 / (2 * n), 1 / (2 * n), 1], [.5, -.5, 0], [.5, .5, 0]])
    metric = (n**2 - 1) * mp.diag([n, n / 2, (n**2 - 4) / (2 * n)])

    return beta0, gamma, transform, metric


def born_and_single(n, density, event, angle):
    _, gamma, transform, metric = colour_operators(n, event, angle, 5)

    def projection(operator):
        weighted = transform.T * metric * operator * transform
        return sum(density[i, j] * weighted[i, j] for i in range(2) for j in range(2)) / 2

    return projection(mp.eye(3)), projection(gamma)


def pair(value):
    return {"re": float(value.real), "im": float(value.imag)}


def finite_colour(event, density, angle, samples, madloop):
    """Extract the coefficient of N⁻² in M1/(N²−1), using two unused colours as controls."""
    if samples["event"] != event["point"]:
        raise ValueError("the sampled kinematics do not match the requested event")
    regulators = list(map(rational, samples["regulators"]))
    reduced_finite = {}
    controls = []
    for row in samples["colours"]:
        n = row["N"]
        born = number(row["born"])
        values = [mp.mpc(number(re), number(im)) for re, im in row["renormalized_complex"]]
        double, single, finite, _ = fit(regulators, values)
        # Buccioni extracts (4π)^ε Γ(1+ε); convert its finite term to reduced MS.
        finite += mp.pi**2 * double / 12
        reduced_finite[n] = finite / (n**2 - 1)
        tree_check, single_check = born_and_single(n, density, event, angle)
        controls.append([float(abs(born - tree_check) / born),
                         float(abs(double + 4 * n * born) / born),
                         float(abs(single - single_check) / born)])
        if n == 3:
            def raw(power):
                return 16 * mp.pi**2 * mp.mpc(madloop["five_light_one_top_re_" + power],
                                               madloop["five_light_one_top_im_" + power])
            # MadLoop instead extracts (4π)^ε/Γ(1−ε).
            physical_su3_error = float(abs(finite - raw("0") + mp.pi**2 * raw("m2") / 12) / born)
    colours = sorted(reduced_finite)
    if colours != list(range(2, 9)):
        raise ValueError("the Laurent projection needs the seven distinct colour samples 2…8")
    powers = [2, 1, 0, -1, -2]
    matrix = mp.matrix([[mp.mpf(n)**power for power in powers] for n in colours[:5]])
    coefficients = mp.lu_solve(matrix, mp.matrix([reduced_finite[n] for n in colours[:5]]))
    held_out = []
    for n in colours[5:]:
        estimate = sum(v * mp.mpf(n)**k for k, v in zip(powers, coefficients))
        held_out.append(float(abs(estimate - reduced_finite[n]) / max(1, abs(reduced_finite[n]))))
    checks = np.max(controls, axis=0).tolist()
    if max(checks) > 1e-9 or physical_su3_error > 1e-7 or max(held_out) > 1e-15:
        raise ValueError(f"colour, phase, or normalization check failed at {event['point']}")
    return dict(zip(powers, coefficients)), {
        "colours_used": colours[:5], "held_out_colours": colours[5:],
        "held_out_finite_colour_residuals_scaled": held_out,
        "max_generic_N_Born_double_single_residuals_over_born": checks,
        "SU3_complex_finite_difference_from_MadLoop_over_born": physical_su3_error,
        "authors_code_sha256": samples["authors_code_sha256"],
        "dotted_input_sha256": samples["dotted_input_sha256"],
    }


def primary_values(label, chen, wang, colour="D"):
    boosted = label.startswith("boost")
    rows = wang if boosted else chen
    factor = 2 * .173**2 if boosted else 1
    selected = {int(r["epsilon_power"]): r for r in rows if r["point"] == label
                and r["structure"] == colour and (r["evaluation"] == "exact" if boosted else r["channel"] == "gg")}
    return {key: (factor * float(selected[key]["value"]),
                  factor * float(selected[key]["rounding" if boosted else "absolute_error"]))
            for key in (-4, -3, -2, -1)}


def pure_upper_colour(event, density, angle, finite):
    """Extract A, B, C and D from Z2 B + Z1 H1, keeping n_l^0 n_h^0."""
    degrees = (3, 1, -1, -3)
    colours = (2, 3, 4, 5, 6, 7, 8)
    powers = {p: [] for p in (-4, -3, -2)}
    for n in colours:
        beta0, gamma, change, metric = colour_operators(n, event, angle, 0)
        # Work before multiplying by the overall (N²−1) in the published decomposition.
        metric = metric / (n**2 - 1)
        eye = mp.eye(3)
        prime = -8 * n
        cusp1 = n * (mp.mpf(268) / 9 - 4 * mp.pi**2 / 3)
        z4 = prime**2 / 32 * eye
        z3 = prime / 8 * (gamma - 1.5 * beta0 * eye)
        z2 = (gamma * gamma - 2 * beta0 * gamma) / 8 - 2 * n * cusp1 / 16 * eye

        def project(k, op):
            weight = change.T * metric * op * change
            return sum(density[k][i, j] * weight[i, j] for i in range(2) for j in range(2))

        # Pure one-loop even colour powers and closed-fermion odd powers follow
        # from the two generator strings and the singlet. At this order the
        # finite hard spin sum is physical in both CDR and HV.
        hard0 = sum(finite[d] * mp.mpf(n)**d for d in (2, 0, -2))
        powers[-4].append(project(0, z4))
        powers[-3].append(project(0, z3) + project(1, z4))
        powers[-2].append(project(0, z2) + project(1, z3) + project(2, z4) - 2 * n * hard0)
    # Each rational polynomial has four independent powers; N=6,7,8 check
    # its complete spectrum after all spin and colour contractions.
    vandermonde = mp.matrix([[mp.mpf(n)**k for k in degrees] for n in colours[:4]])
    all_values = {}
    held_out = {}
    for p, values in powers.items():
        coefficients = mp.lu_solve(vandermonde, mp.matrix(values[:4]))
        all_values[p] = dict(zip("ABCD", map(complex, coefficients)))
        held_out[p] = max(float(abs(sum(v * mp.mpf(n)**k for k, v in zip(degrees, coefficients)) - exact)
                                 / max(1, abs(exact))) for n, exact in zip(colours[4:], values[4:]))
    if max(held_out.values()) > 1e-10:
        raise ValueError(f"pure upper colour-power check failed at {event['point']}")
    return all_values, held_out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=Path,
                        help="JSON array with seven-colour finite-regulator data for each event")
    args = parser.parse_args()
    mp.mp.dps = 80
    chen = json.loads((ORACLE / "two_loop/amplitude_points.json").read_text())["points"]
    wang = {e["point"]: e for e in json.loads((GLUON / "boosted_born.json").read_text())["events"]}
    chen_values, wang_values = (read_csv(ORACLE / "two_loop/chen_components.csv"),
                                read_csv(GLUON / "boosted_components.csv"))
    madloop = {r["point"]: r for path in [ORACLE / "two_loop/chen_gg_one_loop.csv",
                                         GLUON / "boosted_gg_one_loop.csv"]
               for r in read_csv(path) if r["helicity"] == "sum"}
    reports = []
    for data in json.loads(args.samples.read_bytes()):
        label = data["event"]
        event = momenta(label, chen, wang)
        angle = massive_angle(event)
        u = 2 * (1 - angle / cmath.tanh(angle))
        density = tree_densities(event)
        b0, b1 = (-block.sum() / 4 for block in density[:2])
        finite, controls = finite_colour(event, density[0], angle, data, madloop[label])
        h0 = complex(finite[-2])
        reference = primary_values(label, chen_values, wang_values)
        poles = {}
        for power, value in [(-2, u**2 * b0 / 8), (-1, u**2 * b1 / 8 + u * h0 / 2)]:
            quoted, rounding = reference[power]
            difference = value.real - quoted
            if abs(difference) > rounding:
                raise ValueError(f"{label} D[{power}] lies outside the printed interval")
            poles[str(power)] = {"calculation": pair(value), "paper_real": quoted,
                                 "paper_rounding_half_width": rounding,
                                 "absolute_real_difference": abs(difference),
                                 "difference_in_printed_half_widths": difference / rounding}
        upper, hold = pure_upper_colour(event, density, angle, finite)
        colours = {}
        for colour in "ABCD":
            refs = primary_values(label, chen_values, wang_values, colour)
            rows = {}
            for power in (-4, -3, -2):
                quoted, rounding = refs[power]
                value = upper[power][colour]
                delta = value.real - quoted
                if (rounding and abs(delta) > rounding) or (not rounding and abs(value) > 1e-50):
                    raise ValueError(f"{label} {colour}[{power}] fails its primary comparison")
                rows[power] = {"calculation": pair(value), "paper_real": quoted,
                               "paper_rounding_half_width": rounding,
                               "real_difference": delta}
            colours[colour] = rows
        controls["upper_colour_fit_heldout_max"] = hold
        reports.append({"point": label, "Born_metric_coefficient_epsilon_0": pair(b0),
                        "Born_metric_coefficient_epsilon_1": pair(b1),
                        "Gamma0_N_minus_1": pair(u), "one_loop_finite_N_minus_2": pair(h0),
                        "poles": poles, "pure_upper_colour_checks": colours, "controls": controls})
    print(json.dumps({
        "structure": "(N²−1)D/N³, T_F=1/2, no closed light or top fermion loop, unaveraged gg CDR 2<B|M2>, stripped [alpha_s^(5)/(4 pi)]² at mu=mt in top-mass units",
        "zero_pole_powers": [-4, -3], "finite_two_loop": None,
        "samples_sha256": hashlib.sha256(args.samples.read_bytes()).hexdigest(), "events": reports,
    }, indent=2))


if __name__ == "__main__":
    main()
