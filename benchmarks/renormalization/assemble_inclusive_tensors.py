"""Assemble the inclusive 2 TeV tensor comparison from its integration measurements."""

import argparse
import gzip
import hashlib
import json
import tarfile
from collections import Counter
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
POLYNOMIALS = HERE / "boost1-pre-ibp-polynomials.jsonl.gz"
KINEMATICS = HERE / "boost1-pre-ibp-kinematics.json"
PDGS = HERE / "gg-one-loop-closed-pdgs.json"


def read(path):
    return json.loads(path.read_bytes())


def pair(value):
    return [value.real, value.imag]


def number(z):
    return complex(z["re"], z["im"])


def rank_zero_control(executable):
    import numpy as np
    from boosted_evanescent_tensors import gram_matrix, run_collier
    from boosted_scalar_quadrature import canonical, distance_matrix, geometries
    from boosted_scalar_response import crossed_box_aliases

    with tarfile.open(HERE.parent / "transport/six-invariant-master-solutions.tar.gz") as archive:
        member = archive.extractfile("boost1-gg.json").read()
    bank = json.loads(member)
    with gzip.open(POLYNOMIALS, "rt") as f:
        header = json.loads(next(f))
    if bank["point"] != {"h": header["h"], "coordinates": header["chart"]}:
        raise ValueError("tensor input and scalar reference have different kinematics")
    groups = {}
    for family in read(HERE.parent / "one-loop-families.json")["channels"]["gg"]["inventory"]["diagram_families"]:
        props = sorted(family["family"]["propagators"], key=lambda p: (any(p["shift"]), p["mass"], p["shift"]))
        key = tuple((p["mass"], tuple(p["shift"])) for p in props)
        groups[key] = {"rank": len(props), "graphs": family["diagram_names"]}
    dd = run_collier(executable, groups, header, mode=2)
    index = {canonical(m, distance_matrix(m, v), range(len(m))): j for j, (m, v) in enumerate(geometries(bank))}
    crossed_box_aliases(bank["point"], index)
    gram = gram_matrix(header)
    rows = []
    for i, key in enumerate(groups):
        masses = tuple(int(label == "top") for label, _ in key)
        intervals = []
        for (_, a), (_, b) in combinations(key, 2):
            q = [x - y for x, y in zip(a, b)]
            intervals.append(sum(q[j] * q[k] * gram[j][k] for j in range(4) for k in range(4)))
        j = index.get(canonical(masses, distance_matrix(masses, intervals), range(len(masses))))
        if j is None:
            continue
        pole2, pole1, finite = [complex(*map(float, order[j][:2])) for order in bank["values"][:3]]
        gamma = float(np.euler_gamma)
        raw = np.array([pole2, pole1 + gamma * pole2, finite + gamma * pole1 + gamma**2 / 2 * pole2])
        measured = dd[i]["C", (0, 0, 0, 0)]
        residual = np.max(abs(raw - measured) / np.maximum(1.0, abs(measured)))
        rows.append({"family": i, "master_column": j, "scaled_residual": float(residual)})
    if len(rows) != 67 or max(v["scaled_residual"] for v in rows) > 1e-10:
        raise ValueError("rank-zero COLLIER comparison failed")
    return {"scalar_member_sha256": hashlib.sha256(member).hexdigest(), "comparisons": rows}


def assemble(bundle):
    source = POLYNOMIALS.read_bytes()
    decoded = gzip.decompress(source)
    header, *graphs = map(json.loads, decoded.splitlines())
    kinematics = read(KINEMATICS)
    pdgs = read(PDGS)
    labels = {g["graph"] for g in graphs}
    if (len(graphs) != 164 or labels != pdgs.keys()
        or kinematics["point"] != {"h": header["h"], "coordinates": header["chart"]}
        or header["event"] != kinematics["event"] or header.get("colour_projection")):
        raise ValueError("the comparison requires the full inclusive graph set at the archived point")
    native = read(HERE / "full-gluon-cdr-boost1.json")
    bare = native["hard"]["bare"]
    signed = [number(z) for z in bare["signed"]]
    tagged = bundle["tagged_measurement"]
    levels = bundle["refinements"]
    for result in [tagged, *(level["measurement"] for level in levels)]:
        family_labels = [name for group in result["by_family"] for name in group["graphs"]]
        if (sorted(family_labels) != sorted(labels) or result["powers"] != [-2, -1, 0, 1]
            or result["point"] != header["event"] or result.get("colour_projection")):
            raise ValueError("every integration must cover each inclusive graph exactly once")
    grids = [level["measurement"]["points_per_primary_sector"] for level in levels]
    if not grids or grids != sorted(set(grids)):
        raise ValueError("the finest distinct integration grid must be last")
    reports = []
    for level in levels:
        result = level["measurement"]
        delta = [complex(*z) - s for z, s in zip(result["total"], signed, strict=True)]
        spread = result["five_point_metric_positive_qmc_spread"]
        if max(map(abs, delta[:3])) > 1e-8 or any(abs(d) > 4.5 * s for d, s in zip(pair(delta[-1]), spread)):
            raise ValueError("Cartesian and native coefficients exceed the recorded comparison tolerances")
        reports.append({
            "points_per_primary_sector": result["points_per_primary_sector"],
            "independent_digital_shifts": result.get("independent_digital_shifts", result.get("scrambled_replicates")),
            "signed_bare_cdr_minus_hv": result["total"],
            "direct_minus_native": list(map(pair, delta)),
            "epsilon_one_empirical_standard_error": spread,
            "independent_integrator_wall_seconds": level["wall_seconds"],
        })
    flavour = dict(tagged["flavour_coefficients"])
    counts = Counter("no_closed_fermion" if p is None else str(p) for p in pdgs.values())
    if counts != flavour["graph_counts_by_closed_pdg"]:
        raise ValueError("closed-cycle counts disagree with the graph PDGs")
    inclusive = [complex(*z) for z in reports[-1]["signed_bare_cdr_minus_hv"]]
    light = [complex(*z) for z in flavour["one_massless_closed_flavour"]]
    top = [complex(*z) for z in flavour["one_closed_top"]]
    constant = [v - 5 * l for v, l in zip(inclusive, light, strict=True)]
    flavour["no_closed_fermion"] = [pair(v - t) for v, t in zip(constant, top, strict=True)]
    flavour["constant_in_light_flavours_at_one_top"] = list(map(pair, constant))
    heavy = next(v for v in read(HERE / "wang-closed-heavy-one-loop.json")["events"] if v["point"] == header["event"])
    heavy_shift = number(heavy["heavy_h1_cdr"]) - sum(number(v["heavy_h1_hv"]) for v in heavy["hv_helicities"])
    analytic_light = complex(*flavour["analytic_one_light_epsilon_one"])
    if max(abs(light[-1] - analytic_light), abs(top[-1] - heavy_shift), *map(abs, light[:3] + top[:3])) > 1e-8:
        raise ValueError("closed-flavour comparison failed")
    rank_zero = bundle["rank_zero_control"]
    with tarfile.open(HERE.parent / "transport/six-invariant-master-solutions.tar.gz") as archive:
        member = archive.extractfile("boost1-gg.json").read()
    if (len(rank_zero["comparisons"]) != 67 or rank_zero["scalar_member_sha256"] != hashlib.sha256(member).hexdigest()
        or json.loads(member)["point"] != kinematics["point"]
        or any(native["scalar_source"][k] != v for k, v in kinematics["point"].items())):
        raise ValueError("rank-zero control and native report require the archived 2 TeV scalar point")
    lower = next(v for v in read(HERE / "wang-cdr-simple-parts.json")["events"] if v["point"] == header["event"])
    family_rows = bundle["refinements"][-1]["measurement"]["by_family"]
    return {
        "event": "Wang 2 TeV, gg -> ttbar H, positive four-volume, mt=mu=1",
        "observable": "Unaveraged signed 2<B|M1_bare> external CDR minus HV, alpha_s^(5)/(4pi) stripped, exp(gamma_E epsilon) raw measure",
        "epsilon_powers": [-2, -1, 0, 1],
        "flavour_scheme": "5 massless flavours, one OS top and OS Yukawa. At one loop the quadratic light coefficient vanishes. CDR keeps the two physical massive top spins.",
        "polynomial_input": {
            "file": POLYNOMIALS.name, "compressed_bytes": len(source), "sha256": hashlib.sha256(source).hexdigest(),
            "uncompressed_sha256": hashlib.sha256(decoded).hexdigest(),
            "kinematics_file": KINEMATICS.name, "kinematics_sha256": hashlib.sha256(KINEMATICS.read_bytes()).hexdigest(),
            "closed_pdg_file": PDGS.name, "closed_pdg_sha256": hashlib.sha256(PDGS.read_bytes()).hexdigest(),
            "graphs": len(graphs), "denominator_families": len(family_rows),
            "pentagons": sum(v["denominators"] == 5 for v in family_rows),
        },
        "native_signed_bare_cdr_minus_hv": list(map(pair, signed)),
        "refinements": reports,
        "flavour_coefficients": flavour,
        "controls": {
            "lower_complex_coefficients_tested": 3,
            "maximum_abs_difference_at_epsilon_minus_two_to_zero": max(abs(complex(*z)) for z in reports[-1]["direct_minus_native"][:3]),
            "native_master_absolute_error": bare["scalar_abs_error"],
            "native_numerator_roundoff_sensitivity": bare["numerator_roundoff_sensitivity"],
            "largest_graph_cartesian_absolute_holdout": max(g["graph_holdout"]["maximum_absolute_cartesian_difference"] for g in graphs),
            "largest_graph_training_signed_value": max(g["graph_holdout"]["maximum_training_signed_value"] for g in graphs),
            "maximum_fitted_coefficient_at_zero_mu_and_four_spin_dimensions": tagged["largest_evanescent_4D_numerator_at_mu_zero"],
            "COLLIER_DD_families": tagged["COLLIER_DD_families"], "COLLIER_COLI_families": tagged["COLLIER_COLI_families"],
            "maximum_DD_COLI_entry_difference_over_max_one_or_tensor": tagged["maximum_two_algorithm_tensor_difference_over_max_one_or_tensor"],
            "signed_DD_minus_COLI": tagged["signed_DD_minus_COLI_where_both_succeeded"],
            "independent_one_heavy_cdr_minus_hv_from_26_one_loop_parents": pair(heavy_shift),
            "analytic_one_light_from_finite_triangle_and_transverse_current": pair(analytic_light),
            "rank_zero_crosscheck_against_native_pole_and_finite_bank_over_max_one_or_scalar": {
                "compared": len(rank_zero["comparisons"]), "maximum": max(v["scaled_residual"] for v in rank_zero["comparisons"]),
            },
        },
        "assumptions": "The upstream HEPKit numerators, signs and external spin density are shared. The whole integration takes the serialized Cartesian monomials. It uses separate COLLIER tensor reductions and numerical D6/D8 pentagons, without native scalar coefficients. Random digital-shift spreads are empirical.",
        "effect_on_two_loop_pole": {
            "native_real_minus_wang_converted": native["real_difference"],
            "native_cdr_hard_real_minus_required": number(native["hard"]["cdr_hard_epsilon_one"]).real - lower["cdr_hard_epsilon_one_real_required_by_table"],
            "two_loop_simple_shift_if_replacing_native_external_bare_positive_with_finest_direct": pair(-6 * (inclusive[-1] - signed[-1])),
        },
        "finest_integrated_families": family_rows,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rank-zero", type=Path, metavar="COLLIER", help="recompute the scalar comparison with this direct-tensor executable")
    p.add_argument("--measurements", type=Path, default=HERE / "boost1-inclusive-tensor-measurements.json.gz")
    a = p.parse_args()
    if a.rank_zero:
        result = rank_zero_control(a.rank_zero)
    else:
        with gzip.open(a.measurements, "rt") as stream:
            result = assemble(json.load(stream))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
