"""Join the signed native Wang pole, independent HV controls and flavour checks."""

import argparse
import hashlib
import json
import math
import tarfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
POINTS = {"boost1": 2, "boost2": 5, "boost3": 10}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def point_record(label, bank, flavours, soft):
    native_path = HERE / f"full-gluon-cdr-{label}.json"
    independent_path = HERE / f"{label}-ancillary-hv-comparison.json"
    samples = HERE / f"{label}-ancillary-hv-samples.json"
    native, physical = read(native_path), read(independent_path)
    member = f"{label}-gg.json"
    data = bank.extractfile(member).read()
    source = json.loads(data)
    if (
        source["event"],
        source["channel"],
        source["first_power"],
        source["last_power"],
        len(source["masters"]),
    ) != (label, "gg", -2, 2, 82):
        raise ValueError(f"unexpected scalar source for {label}")
    if (
        native["point"] != label
        or physical["point"] != label
        or len(native["off_scale_direct_assemblies"]) != 2
    ):
        raise ValueError(f"incorrect event or incomplete scale coverage for {label}")
    if [r["mu_over_mt"] for r in native["off_scale_direct_assemblies"]] != [0.5, 2.0]:
        raise ValueError(f"unexpected scale labels at {label}")
    delta = native["cdr"]["single"]["re"] - soft["published_converted_real"]
    if not math.isclose(delta, native["real_difference"], abs_tol=2e-9):
        raise ValueError(f"inconsistent reference normalization at {label}")
    expected = native["hard"]["hv_hard_epsilon_one"]
    for part in ("re", "im"):
        if not math.isclose(
            expected[part],
            physical["native_complex_hv_hard_epsilon_one"][part],
            rel_tol=2e-13,
            abs_tol=1e-12,
        ):
            raise ValueError(
                f"the HV comparison uses a different native amplitude at {label}"
            )
    flavour_rows = flavours["homogeneous_flavour_monomials"]
    poles = {
        k: complex(row["native_re"], row["native_im"])
        for k, row in flavour_rows.items()
    }
    coefficients = [
        poles["nf0"] + poles["nh"] + poles["nh2"],
        poles["nl"] + poles["nl_nh"],
        poles["nl2"],
    ]
    inclusive = sum(5**i * z for i, z in enumerate(coefficients))
    signed = native["cdr"]["single"]
    if abs(inclusive - complex(signed["re"], signed["im"])) > 2e-8:
        raise ValueError(
            f"the flavour monomials do not reproduce the inclusive pole at {label}"
        )
    off_scale = []
    for row in native["off_scale_direct_assemblies"]:
        off_scale.append(
            {
                k: row[k]
                for k in (
                    "mu_over_mt",
                    "mu_squared",
                    "signed",
                    "reference_real",
                    "real_difference",
                    "source_and_geometry_allowance",
                    "scaled_complex_rg_change_difference",
                    "scalar_abs_error",
                    "projection_roundoff_estimate",
                    "numerator_roundoff_sensitivity",
                )
            }
        )
    return {
        "event": label,
        "sqrt_s_TeV": POINTS[label],
        "Wang_table": {2: 2, 5: 4, 10: 6}[POINTS[label]],
        "scalar_archive_member": member,
        "scalar_input_sha256": digest(data),
        "native_report_sha256": digest(native_path.read_bytes()),
        "Buccioni_finite_regulator_samples_sha256": digest(samples.read_bytes()),
        "Buccioni_HV_comparison_sha256": digest(independent_path.read_bytes()),
        "born": native["cdr"]["born"],
        "mu_squared_over_mt_squared": 1.0,
        "HV_one_loop_hard_epsilon_one": {
            "native": expected,
            "published_ancillary": physical[
                "ancillary_complex_hv_powers_m2_m1_0_plus1"
            ][3],
            "independent_minus_native_over_born": physical[
                "maximum_ancillary_minus_native_over_born"
            ],
            "maximum_leave_one_regulator_out_change": physical[
                "leave_one_regulator_out_max_abs"
            ][3],
        },
        "CDR_one_loop_hard_epsilon_one": {
            "native": native["hard"]["cdr_hard_epsilon_one"],
            "real_required_by_Wang_using_independent_Born_and_finite_mixing": soft[
                "cdr_hard_epsilon_one_real_required_by_table"
            ],
            "propagated_scalar_abs_error": native["hard"]["cdr_hard_scalar_abs_error"],
        },
        "CDR_two_loop_simple": {
            "native": native["cdr"]["single"],
            "Wang_converted_real": soft["published_converted_real"],
            "native_minus_Wang_real": delta,
            "difference_over_born": native["difference_over_born"],
            "paper_rounding_half_width": native["printed_rounding"],
            "estimated_published_geometry_allowance": native[
                "published_geometry_allowance"
            ],
            "propagated_scalar_abs_error": native["scalar_abs_error"],
            "projection_roundoff_estimate": native["projection_roundoff_estimate"],
            "numerator_roundoff_sensitivity": native["numerator_roundoff_sensitivity"],
            "independent_signed_lower_loop_coefficients": native[
                "independent_signed_lower_loop_coefficients"
            ],
            "maximum_lower_loop_error_over_its_born": native[
                "lower_loop_max_component_difference_over_its_born"
            ],
        },
        "light_flavour_coefficients_with_one_top": dict(
            zip(
                ["constant", "linear", "quadratic"],
                [{"re": z.real, "im": z.imag} for z in coefficients],
            )
        ),
        "no_closed_fermion_inferred_after_independent_fermion_projections": flavour_rows[
            "nf0"
        ],
        "individual_fermion_monomials": {
            k: v for k, v in flavour_rows.items() if k != "nf0"
        },
        "off_scale_CDR_two_loop_simple": off_scale,
        "native_two_loop_pole_assembly_seconds": native["seconds"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "flavour_report",
        type=Path,
        help="output of wang_heavy_comparison.py with the inclusive points",
    )
    parser.add_argument("--points", nargs="+", choices=POINTS, default=list(POINTS))
    args = parser.parse_args()
    flavours = {r["point"]: r for r in read(args.flavour_report)["events"]}
    parts = {r["point"]: r for r in read(HERE / "wang-cdr-simple-parts.json")["events"]}
    archive = HERE.parent / "transport" / "six-invariant-master-solutions.tar.gz"
    with tarfile.open(archive) as bank:
        rows = [
            point_record(label, bank, flavours[label], parts[label])
            for label in args.points
        ]
    print(
        json.dumps(
            {
                "observable": "Spin- and colour-summed, unaveraged signed 2<B|M2> UV-renormalized interference, in units of 1/mt² with a² stripped. The one-loop-squared term is excluded.",
                "couplings": "a = alpha_s^(5)/(4 pi), unit gs and Htt, five massless quarks, one decoupled massive top, on-shell top mass and Yukawa.",
                "spins": "CDR sums D−2 polarizations for each incoming gluon and two normalized on-shell massive-top spin states. HV uses two physical beam polarizations.",
                "paper_conversion": "Each unaveraged Wang colour sum is multiplied by 2*(0.173 TeV)^2. At mu=mt, six-to-five-flavour matching shifts the real simple pole by −4 pi² B/3 solely in the one-closed-top coefficient. The published targets are real.",
                "uncertainties": "The numerical scalar bound is propagated through the amplitude. The displayed-numbers rounding allowance and estimated effect of rounded phase-space coordinates are separate. The numerator condition and final arithmetic estimates are diagnostics. Off-scale benchmarks evolve the published central value with independent lower-loop controls.",
                "scalar_archive": str(archive.relative_to(HERE.parent.parent)),
                "scalar_archive_sha256": digest(archive.read_bytes()),
                "primary_component_table_sha256": digest(
                    (
                        HERE.parent
                        / "oracle"
                        / "two_loop_gg"
                        / "boosted_components.csv"
                    ).read_bytes()
                ),
                "events": rows,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
