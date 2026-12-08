"""Compare the directly integrated 48-graph external-spin input to the two-loop C colour pole."""

import argparse
import gzip
import hashlib
import json
import math
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_bytes())


def pair(value):
    return [value.real, value.imag]


def as_complex(data):
    return complex(data["re"], data["im"])


def compare(graph_path, levels):
    sources = read(HERE / "pure-gluon-simple-inputs.json")
    scalar_baseline = next(e for e in sources if e["event"] == "boost1")
    original = scalar_baseline["abelian"]["result"]
    previous = next(
        e for e in read(HERE / "pure-gluon-simple-poles.json")["events"] if e["point"] == "boost1"
    )
    native = [as_complex(z) for z in original["bare_cdr_minus_hv"]]
    physical = as_complex(original["hard_hv"][3])
    ultraviolet = as_complex(original["ultraviolet_cdr_minus_hv"][3])
    infrared = as_complex(original["minimal_ir_cdr_minus_hv"][3])
    base = physical + ultraviolet - infrared
    c = previous["strict_zero_fermion_colour_poles"]["C"]
    universal = sum(as_complex(z) for z in c["terms"].values())
    required_hard = (universal.real - c["paper_real"]) / 2
    required_bare = required_hard - base.real
    with gzip.open(graph_path, "rt") if graph_path.suffix == ".gz" else graph_path.open() as stream:
        header = json.loads(next(stream))
        rows = {r["graph"]: r for r in map(json.loads, stream)}
    classes = original["graphs_by_enclosed_beams"]
    if header["event"] != "boost1" or set(rows) != set().union(*map(set, classes)):
        raise ValueError("the Cartesian input must contain exactly the archived 48 abelian graph labels")
    kinematic_path = HERE / "boost1-pre-ibp-kinematics.json"
    kinematics = read(kinematic_path)
    with (
        tarfile.open(HERE.parent / "transport/six-invariant-master-solutions.tar.gz") as archive,
        archive.extractfile("boost1-gg.json") as member,
    ):
        scalar_bytes = member.read()
    scalar_hash = hashlib.sha256(scalar_bytes).hexdigest()
    point = {"h": header["h"], "coordinates": header["chart"]}
    if (
        kinematics["point"] != point
        or json.loads(scalar_bytes)["point"] != point
        or scalar_hash != scalar_baseline["scalar_member_sha256"]
    ):
        raise ValueError("the direct tensor kinematics and native comparison must refer to the same point")
    for enclosed, labels in enumerate(classes):
        expected = 3 / 32 if enclosed == 0 else -3 / 4
        if any(rows[label]["colour_weight_applied_after_graph_holdout"] != expected for label in labels):
            raise ValueError("the exported SU(N) trace-subtraction weights are inconsistent")
    output = []
    for level in levels:
        direct = level["measurement"]
        if not header.get("colour_projection") or direct.get("colour_projection") != header["colour_projection"]:
            raise ValueError("the integration and Cartesian export must use the same Abelian colour projection")
        graph_set = {g for group in direct["by_family"] for g in group["graphs"]}
        if (
            graph_set != set(rows)
            or direct["graphs"] != 48
            or direct["families"] != 36
            or direct["COLLIER_DD_families"] != 36
            or direct["COLLIER_COLI_families"] != 36
        ):
            raise ValueError("both COLLIER tensor algorithms must cover all 36 families")
        values = [complex(*z) for z in direct["total"]]
        if max(abs(a - b) for a, b in zip(values[:3], native[:3])) > 2e-8:
            raise ValueError("the directly integrated lower powers disagree with the scalar reduction")
        standard_errors = direct["five_point_metric_positive_qmc_spread"]
        if any(not math.isfinite(e) or e <= 0 for e in standard_errors):
            raise ValueError("direct ε¹ comparison requires nonzero real and imaginary QMC spreads")
        added = values[3] - native[3]
        hard = base + values[3]
        c_pole = universal - 2 * hard
        output.append(
            {
                "sites_per_primary_sector": direct["points_per_primary_sector"],
                "digital_shifts": direct["independent_digital_shifts"],
                "wall_seconds": level["wall_seconds"],
                "direct_bare_cdr_minus_hv": list(map(pair, values)),
                "independent_signed_DD_minus_COLI": direct["signed_DD_minus_COLI_where_both_succeeded"],
                "maximum_two_tensor_algorithm_difference_scaled": direct[
                    "maximum_two_algorithm_tensor_difference_over_max_one_or_tensor"
                ],
                "epsilon_one_direct_minus_native": pair(added),
                "epsilon_one_standard_errors": standard_errors,
                "epsilon_one_difference_in_empirical_standard_errors": [
                    added.real / standard_errors[0],
                    added.imag / standard_errors[1],
                ],
                "one_loop_hard_CDR_with_direct_extra_spin": pair(hard),
                "two_loop_simple_C_with_direct_extra_spin": pair(c_pole),
                "direct_C_real_minus_Wang": c_pole.real - c["paper_real"],
                "direct_C_empirical_standard_errors": [2 * x for x in standard_errors],
            }
        )
    return {
        "event": "Wang Table 2, 2 TeV, positive orientation",
        "observable": "48 open-line one-loop gg graphs. Coefficient of (N²−1)/N² in the doubled signed bare CDR−HV interference. mt=mu=1, exp(gamma_E epsilon) measure, alpha_s^(5)/(4 pi) stripped.",
        "flavour": "Zero closed light and top loops. This component is independent of n_l and has zero n_l or n_l² coefficient.",
        "spin_and_colour": "Both ordered Born and loop amplitudes are added before multiplying by their Abelian Fierz weights. CDR contains D−2 external gluon polarizations and normalized massive top spins.",
        "integration": "COLLIER provides the Cartesian tensor integrals in two backends. A deformed five-point Feynman-parameter integral supplies the remaining positive-order metric terms. The HEPKit numerator and joint external spin density are shared with the scalar reduction.",
        "uncertainty": "Digital-shift standard errors are empirical. The known angular hard, soft operator, mass and Yukawa counterterm, and phase-space uncertainties are shared when substituting this spin correction.",
        "cartesian_input_sha256": hashlib.sha256(graph_path.read_bytes()).hexdigest(),
        "kinematic_manifest_sha256": hashlib.sha256(kinematic_path.read_bytes()).hexdigest(),
        "scalar_point": point,
        "orientation": kinematics["orientation"],
        "scalar_member_sha256": scalar_hash,
        "scalar_source_use": "The scalar member supplies the earlier native comparison and the shared pole terms. The Cartesian exporter uses the kinematic manifest alone.",
        "graph_counts_by_enclosed_beams": list(map(len, classes)),
        "tensor_families": 36,
        "epsilon_powers": [-2, -1, 0, 1],
        "native_bare_cdr_minus_hv": list(map(pair, native)),
        "physical_hard_epsilon_one": pair(physical),
        "extra_spin_ultraviolet": pair(ultraviolet),
        "extra_spin_minimal_infrared": pair(infrared),
        "universal_C_simple_before_positive_hard": pair(universal),
        "C_real_published": c["paper_real"],
        "C_real_printing_half_width": c["printing_half_width"],
        "extra_spin_bare_epsilon_one_real_required_by_Wang_with_other_terms_fixed": required_bare,
        "native_CDR_positive_hard_scalar_bound": original["scalar_error_hv"][3]
        + original["scalar_error_cdr_minus_hv"][3],
        "refinements": output,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cartesian", type=Path)
    p.add_argument("measurements", type=Path, help="list of direct tensor integrations with wall_seconds")
    a = p.parse_args()
    print(json.dumps(compare(a.cartesian, read(a.measurements)), indent=2))


if __name__ == "__main__":
    main()
