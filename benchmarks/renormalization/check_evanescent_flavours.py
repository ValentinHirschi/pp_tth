"""Test direct seven-sector CDR−HV bare gg spin sums against a full graph contraction."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path

from boosted_evanescent_tensors import analytic_light_epsilon_one

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_bytes())


def value(z):
    return complex(z["re"], z["im"])


def pair(z):
    return {"re": z.real, "im": z.imag}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def compare(raw_path, manifest, massive, event_definitions, archive):
    raw = read(raw_path)
    point = raw["event"]
    complete_path = HERE / f"full-gluon-cdr-{point}.json"
    complete = read(complete_path)
    old = complete["hard"]["bare"]
    versions = {"ttH-gg-bare-external-flavour-partition-v1", "ttH-gg-bare-external-flavour-partition-v2"}
    if raw["schema"] not in versions:
        raise ValueError("unsupported flavour input")
    if (raw["orientation"], raw["scalar_columns"], old["graphs"]) != ("positive", 82, 164):
        raise ValueError("the direct groups and full matrix require the same boosted gluon event")
    independent = massive[point]
    native_light = value(raw["exact_one_light_bare_epsilon_one"])
    event = event_definitions[point]
    momenta = [[c / event["mt_GeV"] for c in leg] for leg in event["momenta_E_px_py_pz_GeV"]]
    light = complex(analytic_light_epsilon_one({"momenta": momenta}))
    if abs(light - native_light) > 2e-11:
        raise ValueError(f"{point} native and independent six-dimensional light currents disagree")
    # The independent 26-parent calculation supplies an inclusive CDR hard
    # and a signed physical hard per helicity. Heavy UV and IR additions
    # cancel in the 5F gluon channel, so their spin difference is bare here.
    heavy_hv = sum(value(h["heavy_h1_hv"]) for h in independent["hv_helicities"])
    heavy = value(independent["heavy_h1_cdr"]) - heavy_hv
    classes = {row["closed_pdg"]: row for row in raw["groups"]}
    if set(classes) != {None, 1, 2, 3, 4, 5, 6} or len(raw["groups"]) != 7:
        raise ValueError("all seven disjoint closed-fermion classes must be present")
    summed = [0j] * 4
    error = [0.0] * 4
    projection = [0.0] * 4
    sensitivity = [0.0] * 4
    signed = {}
    positive = {}
    for pdg, row in classes.items():
        labels = sorted(k for k, v in manifest.items() if v == pdg)
        b = row["bare"]
        if (
            sorted(row["labels"]) != labels
            or b["graphs"] != len(labels)
            or b["epsilon_powers"] != [-2, -1, 0, 1]
            or b["mu_squared"] != 1
        ):
            raise ValueError(f"{point} has inconsistent routing provenance for PDG {pdg}")
        key = "no_closed_fermion" if pdg is None else str(pdg)
        vals = list(map(value, b["signed"]))
        signed[key] = list(map(pair, vals))
        for k in range(4):
            summed[k] += vals[k]
            error[k] += b["scalar_abs_error"][k]
            projection[k] += b["projection_roundoff_estimate"][k]
            sensitivity[k] += b["numerator_roundoff_sensitivity"][k]
        if pdg is not None:
            expected = heavy if pdg == 6 else light
            delta = vals[3] - expected
            scale = max(1.0, abs(expected))
            comparison = 5e-8 * scale + b["scalar_abs_error"][3]
            if max(map(abs, vals[:3])) > 5e-8 * scale or abs(delta) > comparison:
                raise ValueError(f"{point} independent closed-PDG {pdg} control failed")
            positive[key] = {
                "expected": pair(expected),
                "direct_minus_expected": pair(delta),
                "max_abs_at_lower_orders": max(map(abs, vals[:3])),
                "direct_scalar_bound": b["scalar_abs_error"][3],
                "projection_roundoff_estimate": b["projection_roundoff_estimate"][3],
                "numerator_roundoff_sensitivity": b["numerator_roundoff_sensitivity"][3],
            }
    residual = [v - value(r) for v, r in zip(summed, old["signed"])]
    combined = [a + b for a, b in zip(error, old["scalar_abs_error"])]
    for k, v in enumerate(residual):
        # Both accumulations use the same scalar solution. Take the sum of
        # absolute propagated errors; numerical graph and weight reductions
        # supply independent small arithmetic diagnostics.
        if abs(v) > combined[k] + 2e-9 * max(1.0, abs(summed[k])):
            raise ValueError(f"{point} direct graph partition fails at ε^{k - 2}")
    inferred = value(old["signed"][3]) - 5 * light - heavy
    direct = value(classes[None]["bare"]["signed"][3])
    member = archive.extractfile(f"{point}-gg.json").read()
    scalar_point = json.loads(member)["point"]
    member_hash = digest(member)
    if any(scalar_point[key] != complete["scalar_source"][key] for key in ("h", "coordinates")):
        raise ValueError(f"{point} scalar archive and full amplitude refer to different kinematics")
    recorded_source = raw["schema"].endswith("-v2") or any(
        key in raw for key in ("scalar_member_sha256", "scalar_point")
    )
    if recorded_source and (raw.get("scalar_member_sha256") != member_hash or raw.get("scalar_point") != scalar_point):
        raise ValueError(f"{point} direct partition scalar hash or kinematics disagree with the archive")
    return {
        "point": point,
        "born": event["native_born_unit_mt_higgs_vertex"],
        "raw_sha256": digest(raw_path.read_bytes()),
        "full_native_sha256": digest(complete_path.read_bytes()),
        "scalar_member_sha256": member_hash,
        "direct_partition_scalar_source_verified": recorded_source,
        "counts": {str(p) if p else "no_closed_fermion": len(r["labels"]) for p, r in classes.items()},
        "epsilon_powers": [-2, -1, 0, 1],
        "signed_by_class": signed,
        "sum_independent_accumulators": list(map(pair, summed)),
        "original_164": old["signed"],
        "complex_difference": list(map(pair, residual)),
        "closure_absolute_difference_over_born": [
            abs(v) / event["native_born_unit_mt_higgs_vertex"] for v in residual
        ],
        "summed_absolute_scalar_bounds": error,
        "summed_projection_roundoff_estimates": projection,
        "summed_fitted_numerator_sensitivities": sensitivity,
        "closure_combined_scalar_bound_without_correlation_assumption": combined,
        "independent_six_dimensional_one_light_trace": pair(light),
        "native_one_light_formula_minus_independent_trace": pair(native_light - light),
        "independent_top_restricted_closed_H_commutator_scalar_bound": independent[
            "closed_H_commutator_external_spin_scalar_abs_error"
        ],
        "independent_positive_closed_fermion_checks": positive,
        "zero_closed_fermion_positive_direct": pair(direct),
        "zero_closed_fermion_positive_inferred_using_independent_fermion_inputs": pair(inferred),
        "zero_closed_fermion_positive_direct_minus_inferred": pair(direct - inferred),
        "separately_timed_group_projection_seconds": [r["seconds"] for r in raw["groups"]],
        "full_partition_wall_seconds": raw["seconds"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path, nargs="+", help="native cdr_flavour_split output per point")
    args = parser.parse_args()
    manifest_path = HERE / "gg-one-loop-closed-pdgs.json"
    heavy_path = HERE / "wang-closed-heavy-one-loop.json"
    heavy = {r["point"]: r for r in read(heavy_path)["events"]}
    momentum_path = HERE.parent / "oracle/two_loop_gg/boosted_born.json"
    events = {r["point"]: r for r in read(momentum_path)["events"]}
    archive_path = HERE.parent / "transport/six-invariant-master-solutions.tar.gz"
    with tarfile.open(archive_path) as archive:
        rows = [compare(p, read(manifest_path), heavy, events, archive) for p in args.raw]
    print(
        json.dumps(
            {
                "observable": "Direct bare one-loop signed 2<B|M1>_CDR−HV in top-mass units; all external spins and SU(3) colours summed, a=alpha_s^(5)/(4 pi) stripped, mu=mt",
                "interpretation": "Seven independent contractions of disjoint graph subsets use the same HEPKit Feynman rules, physical 82 scalars and crossed phase. The full 164-graph result was accumulated in one earlier reduction. The per-flavour light commutator and the independent analytic/massive-parent top calculation supply separate signed controls.",
                "flavour_order": "At one loop the no-closed class is degree zero. The five per-PDG light classes are the coefficient linear in the light-flavour count. The one-top class is separate. All quadratic closed-flavour coefficients are zero at this order.",
                "uncertainties": "Scalar bounds, numerical projection estimates and fitted-numerator sensitivities are given separately. All label groups share their scalar source. The external massive-parent fixture only supplies a restricted scalar bound for its closed-Higgs commutator, so the top agreement is also reported as an observed complex difference.",
                "scope": "This partition checks the one-loop extra-polarization input to the two-loop simple pole. The primary-table flavour projections and their two-loop finite terms are separate observables.",
                "manifest_sha256": digest(manifest_path.read_bytes()),
                "independent_top_sha256": digest(heavy_path.read_bytes()),
                "independent_momenta_sha256": digest(momentum_path.read_bytes()),
                "scalar_archive_sha256": digest(archive_path.read_bytes()),
                "events": rows,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
