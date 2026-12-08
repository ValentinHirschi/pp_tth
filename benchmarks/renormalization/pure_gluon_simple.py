"""Resolve the four pure-QCD gg → ttH CDR simple-pole colour powers at μ=mt."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path

import mpmath as mp
from maximally_subleading_colour import (
    GLUON,
    ORACLE,
    colour_operators,
    fit,
    massive_angle,
    momenta,
    number,
    pair,
    primary_values,
    rational,
    read_csv,
    tree_densities,
)

HERE = Path(__file__).resolve().parent
HARD_POWERS = (2, 0, -2)
POLE_POWERS = (3, 1, -1, -3)
COLOURS = ("TaTb", "TbTa", "delta")


def value(z):
    return mp.mpc(z["re"], z["im"])


def gamma_one(n, event, angle):
    """Two-loop massive anomalous dimension of Chen et al., no closed quarks."""
    n, beta = mp.mpf(n), mp.mpc(angle)
    cf = (n**2 - 1) / (2 * n)
    s, a, b, c, d = map(mp.mpf, event["native_chart_over_mt2"])
    pi, zeta3 = mp.pi, mp.zeta(3)
    coth = 1 / mp.tanh(beta)
    x = mp.exp(-2 * beta.real)
    log = mp.log1p(-x)
    li2, li3 = mp.polylog(2, x), mp.polylog(3, x)
    massive_correction = (
        pi**2 / 6
        + zeta3
        + beta**2
        + coth**2 * (li3 + beta * li2 - zeta3 + pi**2 * beta / 6 + beta**3 / 3)
        + coth * (li2 - 2 * beta * log - pi**2 * (1 + beta) / 6 - beta**2 - beta**3 / 3)
    )
    three_parton = coth * (beta**2 + 2 * beta * log - li2 + pi**2 / 6) - beta**2 - pi**2 / 6
    cusp = n * (mp.mpf(268) / 9 - 4 * pi**2 / 3)
    heavy_cusp = cusp * beta * coth + 8 * n * massive_correction
    gluon = n**2 * (-mp.mpf(692) / 27 + 11 * pi**2 / 18 + 2 * zeta3)
    heavy = cf * n * (-mp.mpf(98) / 9 + 2 * pi**2 / 3 - 4 * zeta3)
    log_s = mp.mpc(mp.log(s), -pi)
    log_octet = mp.mpc(mp.log((1 - a) * (1 - d) / s), pi)
    log_asymmetry = mp.log((1 - a) * (1 - d) / ((1 - b) * (1 - c)))
    mixing = mp.matrix([[0, 0.5, 0], [1, -n / 4, (n**2 - 4) / (4 * n)], [0, n / 4, -n / 4]])
    triplet = mp.matrix([[0, n / 2, 0], [-n, 0, 0], [0, 0, 0]])
    octet = n * (cusp * log_octet - heavy_cusp) / 2
    return (
        (n * cusp * log_s + cf * heavy_cusp + 2 * (gluon + heavy)) * mp.eye(3)
        + mp.diag([0, octet, octet])
        + log_asymmetry * (cusp * mixing + 4 * three_parton * triplet)
    )


def split_colours(samples, powers):
    """Interpolate in SU(N), checking every unused integer colour."""
    used = list(range(2, 2 + len(powers)))
    matrix = mp.matrix([[mp.mpf(n) ** p for p in powers] for n in used])
    coefficients = mp.lu_solve(matrix, mp.matrix([samples[n] for n in used]))
    held_out = max(
        abs(sum(x * mp.mpf(n) ** p for x, p in zip(coefficients, powers)) - val) / max(1, abs(val))
        for n, val in samples.items()
        if n not in used
    )
    if held_out > mp.mpf("1e-12"):
        raise ValueError(f"wrong colour powers; relative held-out discrepancy {held_out}")
    return list(coefficients), float(held_out)


def angular_primitives(data):
    """Open-colour bilinears, unaveraged. Remove the published Γ(1+ε) factor."""
    regulators = list(map(rational, data["regulators"]))
    samples = data["renormalized_angular"]
    if len(samples) != len(regulators) or any(len(s) != 2 or any(len(r) != 9 for r in s) for s in samples):
        raise ValueError("each regulator must contain two Born rows and nine loop primitives")

    def series(i, j):
        vals = [mp.mpc(number(s[i][j][0]), number(s[i][j][1])) for s in samples]
        double, single, finite, positive = fit(regulators, vals)
        return (
            double,
            single,
            finite + mp.pi**2 * double / 12,
            positive + mp.pi**2 * single / 12 - mp.zeta(3) * double / 3,
        )

    return [[series(i, j) for j in range(9)] for i in range(2)]


def loop_bilinears(primitives, n, k, with_fermions=False):
    # The published generators terminate at the antiquark. Reverse both
    # ordered pairs to obtain (TaTb, TbTa, δabδij) with the top index first.
    rows = []
    for row in reversed(primitives):
        result = []
        for block in (row[4:8], row[:4]):
            ordered = block[1][k] / n + n * block[3][k]
            if with_fermions:
                ordered += 5 * block[0][k] + block[2][k]
            result.append(ordered)
        rows.append(result + [row[8][k]])
    return mp.matrix(rows)


def contraction(density, weight):
    return sum(density[i, j] * weight[i, j] for i in range(density.rows) for j in range(density.cols))


def matrix_density(data):
    return [mp.matrix([[value(z) for z in row] for row in spin]) for spin in data]


def operators(n, event, angle):
    beta0, gamma0, transform, metric = colour_operators(n, event, angle, 0)
    metric /= n**2 - 1

    def project(op):
        return transform.T * metric * op * transform

    identity = mp.eye(3)
    cusp1 = n * (mp.mpf(268) / 9 - 4 * mp.pi**2 / 3)
    z2_double = (gamma0 * gamma0 - 2 * beta0 * gamma0) / 8 - 2 * n * cusp1 * identity / 16
    z2_triple = -n * (gamma0 - mp.mpf("1.5") * beta0 * identity)
    return {
        "identity": project(identity),
        "beta0": beta0,
        "cf": (n**2 - 1) / (2 * n),
        "double": project(-2 * n * identity),
        "single": project(gamma0 / 2),
        "z2_double": project(z2_double),
        "z2_triple": project(z2_triple),
        "z2_single": project(gamma_one(n, event, angle) / 4),
    }


def native_hard(n, op, raw, born, mass, cdr):
    """Add OS mass, Yukawa and field counterterms, and subtract the minimal infrared poles."""
    signed = [
        sum(
            n**p * (value(raw["hv"][j][k]) + (value(raw["cdr_minus_hv"][j][k]) if cdr else 0))
            for j, p in enumerate(HARD_POWERS)
        )
        for k in range(4)
    ]
    uv, ir = [mp.mpc(0)] * 4, [mp.mpc(0)] * 4
    for spin_power in range(3 if cdr else 1):
        tree = born[spin_power]
        tree_norm = contraction(tree, op["identity"])
        field_and_mass = contraction(2 * tree + mass[spin_power], op["identity"])
        for k in range(4):
            power = k - 2 - spin_power
            if power in (-1, 0, 1):
                coefficient = {-1: 3, 0: 4, 1: 8 + mp.pi**2 / 4}[power]
                uv[k] -= op["cf"] * coefficient * field_and_mass
            if power == -1:
                uv[k] -= op["beta0"] * tree_norm
                ir[k] += contraction(tree, op["single"])
            elif power == -2:
                ir[k] += contraction(tree, op["double"])
    renormalized = [bare + shift for bare, shift in zip(signed, uv)]
    return renormalized, [v - sub for v, sub in zip(renormalized, ir)]


def event_result(source, event, madloop, references, heavy):
    name = event["point"]
    if source["angular"]["event"] != name or source["native"]["event"] != name:
        raise ValueError("the angular tensor and native numerator must describe the same event")
    raw = source["native"]["result"]
    if raw["colour_powers"] != list(HARD_POWERS) or raw["epsilon_powers"] != [-2, -1, 0, 1]:
        raise ValueError("unsupported order of the colour or Laurent inputs")
    classes = [set(group) for group in raw["graph_classes"]]
    if [len(x) for x in classes] != [52, 22, 34] or len(set.union(*classes)) != 108:
        raise ValueError("the three pure-gauge graph classes must cover 108 distinct labels")
    angle = massive_angle(event)
    born = matrix_density(raw["born_density"])
    mass = matrix_density(raw["mass_density"])
    spin_trace = [mp.matrix([[mp.mpc(c) for c in row] for row in block]) for block in tree_densities(event)]
    tree_error = max(
        abs(born[k][i, j] - spin_trace[k][i, j]) for k in range(3) for i in range(2) for j in range(2)
    )
    physical_born = (
        (3**2 - 1) * contraction(born[0], operators(mp.mpf(3), event, angle)["identity"]).real / 2
    )
    primitives = angular_primitives(source["angular"])
    full_open_finite = loop_bilinears(primitives, mp.mpf(3), 2, with_fermions=True)
    finite_error = max(
        abs(full_open_finite[i, j] - madloop[name, i, j]) for i in range(2) for j in range(3)
    )
    pieces, h_physical, h_conventional, positive_ancillary = {}, {}, {}, {}
    lower_residuals = [mp.mpf(0)] * 4
    second_pole = [mp.mpf(0)] * 2
    for colour in range(2, 9):
        n = mp.mpf(colour)
        op = operators(n, event, angle)
        finite = loop_bilinears(primitives, n, 2)
        pieces[colour] = (
            contraction(spin_trace[0], op["z2_single"]),
            contraction(spin_trace[1], op["z2_double"]),
            contraction(spin_trace[2], op["z2_triple"]),
            contraction(finite, op["single"]),
        )
        ren, h_physical[colour] = native_hard(n, op, raw, born, mass, False)
        _, h_conventional[colour] = native_hard(n, op, raw, born, mass, True)
        for k in range(4):
            external = contraction(loop_bilinears(primitives, n, k), op["identity"])
            if k == 3:
                # In the published angular convention the MS coupling counterterm
                # is outside the common dimensional loop factor.
                external += op["beta0"] * mp.pi**2 / 12 * contraction(born[0], op["identity"])
                positive_ancillary[colour] = external
            lower_residuals[k] = max(lower_residuals[k], abs(ren[k] - external))
        for spin, hard in enumerate((h_physical[colour], h_conventional[colour])):
            second_pole[spin] = max(second_pole[spin], abs(hard[0]), abs(hard[1]))
    terms = []
    held_out = []
    for term in range(4):
        co, residual = split_colours({n: parts[term] for n, parts in pieces.items()}, POLE_POWERS)
        terms.append(co)
        held_out.append(residual)
    hv, hv_hold = split_colours({n: v[3] for n, v in h_physical.items()}, HARD_POWERS)
    cdr, cdr_hold = split_colours({n: v[3] for n, v in h_conventional.items()}, HARD_POWERS)
    finite_spin_difference = max(abs(h_conventional[n][2] - h_physical[n][2]) for n in h_physical)
    ancillary, ref_hold = split_colours(positive_ancillary, HARD_POWERS)
    held_out.extend([hv_hold, cdr_hold, ref_hold])
    if (
        tree_error > mp.mpf("2e-8") * physical_born
        or finite_error > mp.mpf("1e-6") * physical_born
        or max(lower_residuals) > mp.mpf("1e-4") * max(1, physical_born)
        or max(second_pole) > mp.mpf("1e-4") * max(1, physical_born)
        or finite_spin_difference > mp.mpf("2e-8") * max(1, physical_born)
    ):
        raise ValueError(f"{name} failed an independent spin, colour, UV or IR control")
    # Compute all four signed poles before opening the printed reference rows.
    without_positive = [sum(t[j] for t in terms) for j in range(4)]
    poles = [v - (2 * cdr[j] if j < 3 else 0) for j, v in enumerate(without_positive)]
    term_names = (
        "Gamma1_Born_quarter",
        "Born_epsilon1_Z2_double",
        "Born_epsilon2_Z2_triple",
        "Gamma0_H1_finite_half",
    )
    results, hard_inputs = {}, []
    for j, channel in enumerate("ABCD"):
        target, width = primary_values(name, *references, channel)[-1]
        delta = float(poles[j].real - target)
        factor = 8 * mp.mpf(3) ** POLE_POWERS[j]
        entry = {
            "Nc_power": POLE_POWERS[j],
            "calculation": pair(poles[j]),
            "paper_real": target,
            "printing_half_width": width,
            "real_difference": delta,
            "inside_printed_interval": abs(delta) <= width,
            "SU3_weighted_real_difference": float(factor) * delta,
            "terms": {key: pair(t[j]) for key, t in zip(term_names, terms)},
        }
        if j < 3:
            details = {
                "Nc_power": HARD_POWERS[j],
                "native_HV": pair(hv[j]),
                "ancillary_HV": pair(ancillary[j]),
                "absolute_signed_HV_difference": float(abs(hv[j] - ancillary[j])),
                "native_CDR": pair(cdr[j]),
                "paper_inferred_CDR_real": float((without_positive[j].real - target) / 2),
            }
            for field, stem in (
                ("propagated_scalar_bound", "scalar_error"),
                ("projection_roundoff_estimate", "projection_roundoff"),
                ("fitted_numerator_sensitivity", "numerator_sensitivity"),
            ):
                key = stem + "_hv"
                if key in raw:
                    details[field] = raw[key][j][3] + raw[stem + "_cdr_minus_hv"][j][3]
            entry["propagated_positive_hard_scalar_bound"] = 2 * details["propagated_scalar_bound"]
            hard_inputs.append(details)
        results[channel] = entry
    closure = None
    if name in heavy and "one_light" in source:
        full = json.loads((HERE / f"full-gluon-cdr-{name}.json").read_bytes())["hard"]
        top = heavy[name]
        light = source["one_light"]["result"]
        data = [
            ("HV", hv, "hv", sum(value(r["heavy_h1_hv"]) for r in top["hv_helicities"])),
            ("CDR", cdr, "cdr", value(top["heavy_h1_cdr"])),
        ]
        closure = {}
        for spin, coefficients, key, heavy_value in data:
            pure = 8 * sum(mp.mpf(3) ** p * v for p, v in zip(HARD_POWERS, coefficients))
            expected = (
                value(full[key + "_hard_epsilon_one"])
                - 5 * value(light[key + "_one_light_hard_epsilon_one"])
                - heavy_value
            )
            difference = pure - expected
            if abs(difference) > mp.mpf("1e-4") * max(1, abs(pure)):
                raise ValueError(f"{name} failed the independent SU(3) {spin} flavour recombination")
            closure[spin] = {
                "direct_from_three_powers": pair(pure),
                "full_minus_five_light_minus_one_top": pair(expected),
                "signed_difference": pair(difference),
            }
    abelian = None
    if "abelian" in source:
        dedicated = source["abelian"]["result"]
        abelian = {
            "direct_48_graph_HV_positive": dedicated["hard_hv"][3],
            "direct_48_graph_CDR_positive": dedicated["hard_cdr"][3],
            "signed_HV_minus_108_graphs": pair(value(dedicated["hard_hv"][3]) - hv[2]),
            "signed_CDR_minus_108_graphs": pair(value(dedicated["hard_cdr"][3]) - cdr[2]),
            "seconds": dedicated["seconds"],
        }
    return {
        "point": name,
        "born": float(physical_born),
        "strict_zero_fermion_colour_poles": results,
        "SU3_weighted_total_real_difference": sum(
            x["SU3_weighted_real_difference"] for x in results.values()
        ),
        "one_loop_hard_epsilon_one_over_Nc_squared_minus_one": hard_inputs,
        "SU3_single_split_hard_check": closure,
        "abelian_independent_projection": abelian,
        "max_generic_N_signed_physical_discrepancy_by_epsilon": list(map(float, lower_residuals)),
        "max_pole_in_finite_HV_and_CDR_hard": list(map(float, second_pole)),
        "max_absolute_finite_HV_CDR_hard_difference": float(finite_spin_difference),
        "max_native_Born_density_minus_dirac_trace": float(tree_error),
        "max_SU3_open_finite_angular_minus_MadLoop_over_Born": float(finite_error / physical_born),
        "max_relative_held_out_colour_discrepancy": max(held_out),
        "counts_of_graph_classes": list(map(len, classes)),
        "native_seconds": raw["seconds"],
        "angular_code_sha256": source["angular"]["authors_code_sha256"],
        "angular_scalar_input_sha256": source["angular"]["dotted_input_sha256"],
        "ordered_scalar_member_sha256": source["scalar_member_sha256"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "inputs", type=Path, help="JSON array of native and angular inputs, labelled by event"
    )
    args = parser.parse_args()
    mp.mp.dps = 80
    chen = json.loads((ORACLE / "two_loop/amplitude_points.json").read_bytes())["points"]
    wang = {e["point"]: e for e in json.loads((GLUON / "boosted_born.json").read_bytes())["events"]}
    heavy = {
        e["point"]: e for e in json.loads((HERE / "wang-closed-heavy-one-loop.json").read_bytes())["events"]
    }
    references = (
        read_csv(ORACLE / "two_loop/chen_components.csv"),
        read_csv(GLUON / "boosted_components.csv"),
    )
    madloop = {}
    for r in read_csv(GLUON / "gg_one_loop_colour_bilinears.csv"):
        if r["helicity"] == "sum":
            index = (r["point"], COLOURS.index(r["born_colour"]), COLOURS.index(r["loop_colour"]))
            madloop[index] = mp.mpc(r["stripped_ms_H1_0_re"], r["stripped_ms_H1_0_im"])
    input_bytes = args.inputs.read_bytes()
    events = []
    archive_path = HERE.parent / "transport/six-invariant-master-solutions.tar.gz"
    with tarfile.open(archive_path) as archive:
        for source in json.loads(input_bytes):
            name = source["event"]
            with archive.extractfile(f"{name}-gg.json") as member:
                scalar_bytes = member.read()
            scalar_hash = hashlib.sha256(scalar_bytes).hexdigest()
            scalar_point = json.loads(scalar_bytes)["point"]
            if source["scalar_member_sha256"] != scalar_hash:
                raise ValueError(f"{name} refers to a different ordered scalar source")
            if "scalar_point" in source and source["scalar_point"] != scalar_point:
                raise ValueError(f"{name} input kinematics disagree with the scalar archive")
            for key in ("native", "abelian", "one_light"):
                if key not in source:
                    continue
                record = source[key]
                if record["event"] != name:
                    raise ValueError(f"{name} uses a {key} projection from another event")
                replayed_native = key == "native" and "initial_native_wall_seconds" in source
                if replayed_native or "scalar_member_sha256" in record or "scalar_point" in record:
                    if record.get("scalar_member_sha256") != scalar_hash or record.get("scalar_point") != scalar_point:
                        raise ValueError(f"{name} {key} scalar source differs from the archived input")
            events.append(event_result(source, momenta(name, chen, wang), madloop, references, heavy))
    print(
        json.dumps(
            {
                "observable": "Unaveraged CDR 2<B|M2> at epsilon^-1, mu=mt, in top-mass units; alpha_s^(5)/(4 pi) squared stripped; zero closed light and top fermions.",
                "colour": "(N^2-1)[N^3 A + N B + C/N + D/N^3], T_F=1/2.",
                "positive_hard": "Each of the N^2,1,N^-2 native one-loop CDR hard coefficients contributes with -2 to A,B,C after removing N^2-1. D is independent of the positive hard input.",
                "uncertainties": "The scalar bounds propagate a common 82-master source. Binary64 projection estimates and fitted-numerator sensitivities are separate quantities. The angular calculation shares the scalar source. Primary entries supply rounded real values; imaginary parts are predictions.",
                "flavour_scope": "Strict zero closed fermions. The n_l and n_l^2 coefficients and the n_h-bearing structures are measured separately.",
                "finite_two_loop": None,
                "input_sha256": hashlib.sha256(input_bytes).hexdigest(),
                "events": events,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
