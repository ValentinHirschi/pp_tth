"""Project the two integrated D0409 faces onto both orientations of the light triangle."""

import gzip
import json
from fractions import Fraction
from hashlib import sha256
from math import factorial, fsum, hypot, isfinite, pi
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def number(value):
    return complex(value["re"], value["im"])


def project_orientation_series(tree, factors, first, reverse):
    """Project the two separately fitted first colour components and their transport errors."""
    ordered = [0j, 0j, 0j]
    interferences = {}
    delta = 0j
    bound = 0.0
    for name, scalar in (("D0409", first), ("D0410", reverse)):
        colours = factors[name]
        normalization = colours[0]
        projection = number(tree[name]) / normalization
        for i, colour in enumerate(colours):
            ordered[i] += scalar["value"] * (colour / normalization)
        interferences[name] = 2 * (projection * scalar["value"]).real
        delta += projection * scalar["difference"]
        bound += 2 * (abs(projection.real) + abs(projection.imag)) * scalar["bound"]
    interferences["pair"] = fsum(interferences.values())
    return {
        "pair_ordered_raw": [[v.real, v.imag] for v in ordered],
        "twice_real_Born_interference_GeV_minus2": interferences,
        "pair_s4_minus_s0_GeV_minus2": 2 * delta.real,
        "pair_transport_bound_GeV_minus2": bound,
    }


def verify_two_sources(left, right, point):
    for key in (
        "point",
        "model_fingerprint",
        "physical_edge_order",
        "helicity_index",
        "ordered_colour_index",
    ):
        if left[key] != right[key]:
            raise ValueError(f"the two numerator inputs differ in {key}")
    if any(s["exact_kinematic_chart"] != point for s in (left, right)):
        raise ValueError("numerator and integrated scalar events differ")
    if left["isp_constants"] != [0] * 3 or right["isp_constants"] != [0] * 3:
        raise ValueError("expected homogeneous irreducible scalar products")
    for a, b in zip(left["isp_forms"], right["isp_forms"], strict=True):
        if any(x != -y for x, y in zip(a, b, strict=True)):
            raise ValueError("the opposite native loop routing changes the ISP signs")
    if left["native_light_edges"] != right["native_light_edges"]:
        raise ValueError("the two graphs have different light cycles")
    for a, b in zip(
        left["native_graph_edges"], right["native_graph_edges"], strict=True
    ):
        reversed_edge = a["edge"] in left["native_light_edges"]
        sign = -1 if reversed_edge else 1
        ends = (
            (b["target"], b["source"]) if reversed_edge else (b["source"], b["target"])
        )
        if (
            any(a[k] != b[k] for k in ("edge", "pdg", "massless", "external"))
            or a["loops"] != [sign * b["loops"][0], -sign * b["loops"][1]]
            or a["shift"] != [sign * x for x in b["shift"]]
            or (a["source"], a["target"]) != ends
        ):
            raise ValueError(f"edge reversal failed for {a['edge']}")
    by_power = [
        {tuple(row["powers"]): row for row in source["rows"]}
        for source in (left, right)
    ]
    if by_power[0].keys() != by_power[1].keys() or any(
        len(m) != len(s["rows"]) for m, s in zip(by_power, (left, right))
    ):
        raise ValueError(
            "the two signed numerator supports differ or contain duplicates"
        )
    errors, scales = [0.0] * 3, [0.0] * 3
    for power, a in by_power[0].items():
        b = by_power[1][power]
        for order, (ah, al, bh, bl) in enumerate(
            zip(
                a["epsilon_coefficients"],
                a["epsilon_coefficients_low"],
                b["epsilon_coefficients"],
                b["epsilon_coefficients_low"],
                strict=True,
            )
        ):
            delta = [
                fsum((y, v, -x / 8, -u / 8))
                for x, u, y, v in zip(ah, al, bh, bl, strict=True)
            ]
            value = [fsum((x / 8, u / 8)) for x, u in zip(ah, al, strict=True)]
            if not all(map(isfinite, delta + value)):
                raise ValueError("non-finite source component")
            errors[order] = max(errors[order], hypot(*delta))
            scales[order] = max(scales[order], hypot(*value))
    scaled = [a / (1 + b) for a, b in zip(errors, scales)]
    if max(scaled) > 1e-9:
        raise ValueError("native D0410 does not reproduce one eighth of D0409")
    return {
        "signed_words_per_orientation": len(by_power[0]),
        "scaled_max_per_epsilon": scaled,
    }


def born_check(mixed, native, factors, mt):
    # Two independent ordered vectors determine the two components of 2 B†G.
    rows = mixed["bare_finite"], mixed["bare_single"]
    (a, b, singlet0), (c, d, singlet1) = (map(number, r["ordered"]) for r in rows)
    e, f = (number(r["interference"]) / 2 for r in rows)
    det = a * d - b * c
    if singlet0 or singlet1 or abs(det) < 1e-4 * (abs(a * d) + abs(b * c)) or not det:
        raise ValueError(
            "the two Born controls must be independent ordered-colour vectors"
        )
    u, v = (e * d - b * f) / det, (a * f - e * c) / det
    # Invert the tree block of G = [[16/3,-2/3,4],[-2/3,16/3,4],[4,4,24]].
    born = ((16 * u + 2 * v) / 84, (2 * u + 16 * v) / 84)
    prefactor = -1j / ((16 * pi**2) ** 2 * mt)
    gram = (
        (Fraction(16, 3), Fraction(-2, 3), 4),
        (Fraction(-2, 3), Fraction(16, 3), 4),
    )
    residuals = []
    for graph, factor in factors.items():
        vector = [sum(x * y for x, y in zip(row, factor, strict=True)) for row in gram]
        computed = sum(x * y for x, y in zip(born, vector, strict=True)) * prefactor
        residuals.append(abs(computed / number(native[graph]) - 1))
    if max(residuals) > 2e-13:
        raise ValueError(
            "the independent Born projections disagree with the native colour contraction"
        )
    return max(residuals)


def project():
    bench = ROOT / "benchmarks"
    pair = read(bench / "two-loop-D0409-D0410-charge-conjugation.json")
    scalar = read(ROOT / "reduction/fixtures/two-loop-gg-d0409-e9-e12-physical.json")
    sources = []
    for item in pair["native_source_files"]:
        path = ROOT / item["file"]
        if sha256(path.read_bytes()).hexdigest() != item["sha256"]:
            raise ValueError("native numerator hash mismatch")
        sources.append(read(path))
    a, b = sources
    if [s["native_name"] for s in sources] != ["D0409", "D0410"] or scalar[
        "graph"
    ] != a["native_id"]:
        raise ValueError(
            "expected the two charge-conjugate triangle orientations and their scalar source"
        )
    spin = scalar["native_helicity"]
    if (
        spin != a["helicity_index"]
        or scalar["ordered_colour"] != a["ordered_colour_index"]
        or scalar["ordered_colour"] != 0
    ):
        raise ValueError(
            "the projected scalar must have the same spin and first ordered colour"
        )
    archive = pair["native_cartesian_reversal_check"]
    if archive["graphs"] != [s["native_id"] for s in sources]:
        raise ValueError("the Cartesian control belongs to different graphs")
    coverage = verify_two_sources(a, b, scalar["event"]["coordinates"])
    factors = {
        "D0409": [1, Fraction(1, 8), 0],
        "D0410": [Fraction(1, 8), Fraction(-1, 8), Fraction(3, 16)],
    }
    factors["pair"] = [x + y for x, y in zip(factors["D0409"], factors["D0410"])]
    if [factors["D0409"], factors["D0410"]] != archive[
        "ordered_colour_multipliers_on_D0409_first_component"
    ] or factors["pair"] != archive["ordered_colour_multipliers_of_sum"]:
        raise ValueError("the native Fierz comparison has different colour weights")
    mixed = next(
        e
        for e in read(bench / "two-loop-complete-mixed-gg-helicities.json.gz")
        if e["point"] == "archived"
    )
    h = mixed["helicities"][spin]
    tree = archive["colour_summed_Born_dagger_times_loop_factor_GeV_minus2"][spin]
    if tree["index"] != spin or tree["helicities"] != h["helicities"]:
        raise ValueError("helicity mismatch in the Born controls")
    residual = born_check(h, tree, factors, a["point"]["top_mass_GeV"])
    checks = read(ROOT / "reduction/fixtures/two-loop-gg-d0409-e9-physical-checks.json")
    bounds = checks["two_face_signed_master_error_propagation"]["laurent"]["affine"]
    multiplier = number(tree["pair"])
    output = []
    for power, row, bound in zip(range(-4, 1), scalar["laurent"], bounds, strict=True):
        if row["epsilon"] != power or bound["epsilon"] != power:
            raise ValueError("inconsistent Laurent ordering or scalar errors")
        value = complex(*map(float, row["affine_selected_sum"]))
        fit_shift = complex(*map(float, row["sum_affine_minus_pinned"]))
        components = [value * t for t in factors["pair"]]
        interference = {g: 2 * (number(tree[g]) * value).real for g in factors}
        if abs(
            interference["D0409"] + interference["D0410"] - interference["pair"]
        ) > 1e-14 * abs(number(tree["pair"]) * value):
            raise ValueError(
                "signed Born interference does not close across orientations"
            )
        output.append(
            {
                "epsilon": row["epsilon"],
                "pair_ordered_raw": [[z.real, z.imag] for z in components],
                "twice_real_Born_interference_GeV_minus2": interference,
                "pair_raw_affine_minus_pinned_GeV_minus2": 2
                * (multiplier * fit_shift).real,
                "pair_raw_conditional_scalar_bounds_GeV_minus2": {
                    source: 2
                    * (abs(multiplier.real) + abs(multiplier.imag))
                    * bound["separate_family_bounds"][source]
                    for source in ("s4", "s0")
                },
            }
        )
    # Each of the two MS-bar loop measures contributes exp(gamma_E epsilon).
    twice_gamma = 2 * 0.5772156649015328606
    weights = [twice_gamma**k / factorial(k) for k in range(4, -1, -1)]
    ms_finite = fsum(
        w * r["twice_real_Born_interference_GeV_minus2"]["pair"]
        for w, r in zip(weights, output, strict=True)
    )
    ms_shift = fsum(
        w * r["pair_raw_affine_minus_pinned_GeV_minus2"]
        for w, r in zip(weights, output, strict=True)
    )
    ms_bounds = {
        source: fsum(
            abs(w) * r["pair_raw_conditional_scalar_bounds_GeV_minus2"][source]
            for w, r in zip(weights, output, strict=True)
        )
        for source in ("s4", "s0")
    }
    return {
        "event": scalar["event"]["id"],
        "helicity": h["helicities"],
        "raw_measure": scalar["measure"],
        "scope": "Bare n_l^1 n_h^0 per massless species, with an external top pair, two orientations of the edge-9 and edge-12 projection, fixed spin and no averages. Quartic residual is fit-dependent.",
        "scalar_error_source": "The signed central value uses the separate T2 edge-9 and T1 edge-12 projections from s4. The s4 and s0 bounds propagate each boundary's master errors at fixed numerator. The finite measure conversion uses the triangle inequality across Laurent orders.",
        "input_check": coverage,
        "independent_Born_max_relative_difference": residual,
        "finite_pair_with_exp_2gammaE_epsilon_GeV_minus2": ms_finite,
        "finite_pair_with_exp_2gammaE_epsilon_affine_minus_pinned_GeV_minus2": ms_shift,
        "finite_pair_with_exp_2gammaE_epsilon_conditional_scalar_bounds_GeV_minus2": ms_bounds,
        "laurent": output,
    }


if __name__ == "__main__":
    print(json.dumps(project(), indent=2, allow_nan=False))
