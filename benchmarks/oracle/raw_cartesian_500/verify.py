"""Check raw-source digests, original scalar packet identities, signed H11 rows and the validation receipt."""
import argparse
import json
import sys
from copy import deepcopy
from fractions import Fraction
from math import isclose
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from boundary import BENCH, FIX, HERE, PACKETS, SPINS, canonical_json_sha256, check_joins, check_signed_directions, protected_inputs, read
from replay import validate_reports
from offline_controls import check_binary, check_build_summary, check_route_and_affine_receipts
from sources import ARCHIVE, members, read_archive, require
from spin_checks import check_raw_H11_quadratic, light_box_degree, raw_H11_quadratic_at_witnesses



def check_fixed_loop_projection(unconstrained):
    anchor = read(BENCH / "two-loop-D0937-uncut-scalar-numerator.json.gz")
    born = read(FIX / "two-loop-gg-light-box-born.json")
    require(born["point"] == anchor["point"], "The Born projection uses different external momenta")
    ordered = born["helicities"][anchor["helicity_index"]]["ordered"]
    gram = ((Fraction(16, 3), Fraction(-2, 3), 4), (Fraction(-2, 3), Fraction(16, 3), 4), (4, 4, 24))
    light_weights = tuple(sum(x * y for x, y in zip(row, (-6, -6, 1), strict=True)) for row in gram)
    require(light_weights == (-24, -24, -24) and len(ordered) == 2, "Unexpected signed SU(3) light-box Born colour direction")
    # The tree amplitude has only the two ordered generator products. Its separate singlet coefficient is zero.
    projector = complex(float(sum(w * Fraction(z["re"]) for w, z in zip(light_weights[:2], ordered, strict=True))),
                        float(-sum(w * Fraction(z["im"]) for w, z in zip(light_weights[:2], ordered, strict=True))))
    require(unconstrained["H11_colour_Born_projector_before_loop_measure"] == [projector.real, projector.imag],
            "The H11 projector differs from the original signed Born colour weights")
    for probe, witness in zip(unconstrained["fixed_loop_chart_witnesses"], anchor["witnesses"], strict=True):
        require(all(probe[k] == witness[k] for k in ("cartesian_and_mu", "scalar_coordinates")),
                "Unconstrained comparison is at different loop momenta")
        quadratic = complex(*probe["unconstrained_complex_epsilon2"])
        scale = max(abs(complex(*z)) for z in witness["epsilon_coefficients"][:2])
        projected = 2 * (projector * quadratic)
        require(probe["largest_certified_affine_magnitude"] == scale and
                probe["epsilon2_over_largest_certified_affine_magnitude"] == abs(quadratic) / scale and
                probe["twice_Born_colour_times_quadratic_real_imag_at_fixed_loop_momenta"] ==
                [projected.real, projected.imag], "Incorrect fixed-loop scale or signed complex Born projection")


def check_direct_dimensions(graph, probe):
    anchor = read(BENCH / f"two-loop-{graph}-uncut-scalar-numerator.json.gz")
    rows = probe["controls"]
    require(probe["training_dimensions"] == [6, 7, 8] and probe["held_out_dimension"] == 9 and len(rows) == 4,
            "Missing native dimension or fixed loop configuration")
    for row, witness in zip(rows, anchor["witnesses"], strict=True):
        require(row["cartesian_and_mu"] == witness["cartesian_and_mu"], "Direct spin control moved to a different chart point")
        direct = [complex(*v) for v in row["direct_H11_colour2_by_Ds_6_7_8_9"]]
        a, b, c, d = direct
        errors = [abs(b - (a + c) / 2), abs(d - (3 * c - a) / 2)]
        affine_residual = [errors[0] / (1 + abs(b)), errors[1] / (1 + abs(d))]
        require(errors == row["D7_D9_affine_prediction_abs_residual"] and
                affine_residual == row["D7_D9_affine_residual_over_one_plus_direct"] and max(affine_residual) < 1e-10,
                "Direct HEPKit spin interpolation differs")
        for dimension, measured, saved in zip(range(6, 10), direct, row["native_scalar_vs_DOT_residual_over_one_plus_direct"], strict=True):
            epsilon = (4 - dimension) / 2
            scalar = 0j
            for coefficient in reversed(witness["epsilon_coefficients"]):
                scalar = scalar * epsilon + complex(*coefficient)
            scaled = abs(scalar - measured) / (1 + abs(measured))
            require(isclose(scaled, saved, rel_tol=1e-14), "Direct native residual differs from the certified scalar polynomial")
    for summary, field, size in (("maximum_D7_D9_affine_scaled_residual", "D7_D9_affine_residual_over_one_plus_direct", 2),
                                 ("maximum_scalar_vs_DOT_scaled_residual_by_Ds", "native_scalar_vs_DOT_residual_over_one_plus_direct", 4)):
        require(probe[summary] == [max(row[field][i] for row in rows) for i in range(size)],
                "Reported spin residual envelope differs from its pointwise values")


def validate_science(science, counts, published, topology, records):
    require(science["source_archive"] == counts and science["published_boundary"] == published and
            science["source_reports"] == topology, "Stored receipt differs from an independent source or topology join")
    check_route_and_affine_receipts(science)
    for name, expected in published["packet_bytes"].items():
        data = science["generated_packets"][name]
        for field in ("logical_bytes", "logical_sha256"):
            require(data[field] == expected[field], "Regenerated logical packet differs: "+name)
        require(data["all_logical_bytes_identical"] and data["all_gzip_bytes_identical"] ==
                (data["gzip_bytes"] == expected["gzip_bytes"] and data["gzip_sha256"] == expected["gzip_sha256"]),
                "Stored gzip comparison is inconsistent")
    require(science["signed_scalar_components"] == {"pair_sum":631680, "orientation_difference":631680,"D0496":784168},
            "Incomplete signed scalar packets")
    raw = science["distinct_fit_Cartesian_affine_comparison"]
    for graph,n in (("D0937",3616),("D0496",4062)):
        res = raw[graph]
        require(res["shape_monomial_epsilon_spin_colour"] == [n,3,16,3] and res["complex_components_per_fit"] == n*3*16*3
                and res["differing_raw_complex_components"]>0 and res["differing_affine_complex_components"] == 0
                and res["differing_affine_binary64_bit_patterns"] == 0, "Source-level affine comparison failed")
    box_checks = science["light_box_colour_and_charge_reversal"]
    require(box_checks["ordered_colour_multipliers_from_singlet"] == [-6,-6,1] and
            box_checks["colour_comparisons_complex"] == 694272 and box_checks["exact_spin_trace_comparisons"] == 40 and
            box_checks["closed_loop_orders"] == ["adbc","acbd"], "Incomplete independent charge-flow controls")
    heavy = science["D0496_colour"]
    require(heavy["multipliers"] == ["0","0","1"] and heavy["D0937_control_multipliers"] == ["-6","-6","1"] and
            all(q["complex_components_compared"] == 584928 for q in heavy["Cartesian_checks"].values()) and
            science["D0496_scalar_rows_identical_across_fits_for_all_16"] and science["D0496_H11_identical"] and
            science["D0496_nonzero_words_per_column"] == [10318]*19, "Incomplete D0496 source checks")
    require(science["D0937_H11_source"]["canonical_signed_rows_by_spin"] ==
            {f"h{h}":published["pair_signed_row_sha256"][f"D0937-h{h}"] for h in SPINS} and
            published["H11_signed_row_sha256"]["D0937"] == published["pair_signed_row_sha256"]["D0937-h11"] and
            published["H11_signed_row_sha256"]["D0939"] == published["pair_signed_row_sha256"]["D0939-h11"],
            "Distinct D0937 H11-source fit or signed H11 anchor changed")
    uncon = science["D0937_H11_source"]["old_model_report_H11"]
    require(uncon["signed_words"] == 9870 and uncon["differing_components_before_affine"] == [19740]*3 and
            uncon["largest_absolute_difference_before_affine"][2]>0 and len(uncon["fixed_loop_chart_witnesses"])==4,
            "Untouched older model-fingerprint control did not produce its unbounded comparison")
    check_fixed_loop_projection(uncon)
    for graph in ("D0937","D0939"):
        require(science["independent_light_box_trace_degree"][graph] == light_box_degree(records[graph+"-all-graph.jsonl"]),
                "Normalized light-quark trace topology or spin-degree bound differs")
    for graph, probe in science["independent_direct_DOT_spin_dimensions"].items():
        check_direct_dimensions(graph, probe)
    require(set(science["independent_direct_DOT_spin_dimensions"])==set(published["native_graph_ids"]),
            "Missing a direct spin-dimension graph")


def negative_controls(science, counts, published, topology, reports, dots, raw_H11):
    caught=[]
    def reject(label, fn, *args):
        try:
            fn(*args)
        except (KeyError, ValueError):
            caught.append(label)
        else:
            raise ValueError("Undetected corruption: "+label)
    cert="D0937-H11-source-certified-graph.jsonl"
    data=members()
    data["D0937-H11-source.jsonl"]["raw_sha256"]=data["D0937-all.jsonl"]["raw_sha256"]
    reject("production fit substituted for the separately hashed H11 source",check_joins,
           data,published["protected_raw_identities"],published["independently_pinned_native_reports_and_DOTs"])
    data=members()
    data["D0496-independent-fit.jsonl"]["raw_sha256"]=data["D0496-all.jsonl"]["raw_sha256"]
    reject("primary D0496 fit submitted twice",check_joins,
           data,published["protected_raw_identities"],published["independently_pinned_native_reports_and_DOTs"])
    changed=deepcopy(reports)
    changed[cert]["model_fingerprint"]=changed[cert]["post_contraction_model_fingerprint"]
    reject("legacy post-contraction fingerprint used as the degree certificate",validate_reports,changed,dots,published)
    changed=deepcopy(reports)
    changed[cert]["check"]["max_scaled_error"] *= 2
    reject("certified sidecar changes a second fit field",validate_reports,changed,dots,published)
    changed=dots.copy()
    changed["D0937.dot"]=changed["D0937.dot"]+b"\n"
    reject("different DOT bytes with unchanged readable model string",validate_reports,reports,changed,published)
    summed,difference,heavy=(read(BENCH/PACKETS[n]) for n in ("sum","difference","D0496"))
    difference["orientation_difference"]="D0937 minus D0939 in the common scalar basis."
    reject("signed orientation difference reversed",check_signed_directions,summed,difference,heavy,published["native_graph_ids"])
    changed=deepcopy(science)
    wrong=changed["D0937_H11_source"]["canonical_signed_rows_by_spin"]
    wrong["h10"],wrong["h11"]=wrong["h11"],wrong["h10"]
    reject("H11 exchanged with another spin",validate_science,changed,counts,published,topology,reports)
    changed=deepcopy(science)
    changed["independent_direct_DOT_spin_dimensions"]["D0937"]["controls"][0]["direct_H11_colour2_by_Ds_6_7_8_9"][3][0]+=.01
    reject("held-out transverse-spin contraction perturbed",validate_science,changed,counts,published,topology,reports)
    changed=deepcopy(science["D0937_H11_source"]["old_model_report_H11"]["fixed_loop_chart_witnesses"])
    changed[2]["unconstrained_complex_epsilon2"][1]*=-1
    reject("unconstrained H11 imaginary quadratic sign changed",check_raw_H11_quadratic,raw_H11,changed)
    changed = deepcopy(science["D0937_H11_source"]["old_model_report_H11"])
    changed["fixed_loop_chart_witnesses"][0]["twice_Born_colour_times_quadratic_real_imag_at_fixed_loop_momenta"][1] *= -1
    reject("fixed-loop Born projection imaginary sign reversed", check_fixed_loop_projection, changed)
    changed = deepcopy(science["independent_direct_DOT_spin_dimensions"]["D0496"])
    changed["controls"][0]["native_scalar_vs_DOT_residual_over_one_plus_direct"][3] *= 2
    reject("wrong scalar-to-DOT residual at the held-out spin dimension", check_direct_dimensions, "D0496", changed)
    changed = deepcopy(reports["D0937-all-graph.jsonl"])
    edge = next(e for e in changed["native_graph"]["edges"] if e["edge"] == 9)
    edge["source"], edge["target"] = edge["target"], edge["source"]
    reject("one internal quark link breaks the directed four-vertex trace", light_box_degree, changed)
    changed = deepcopy(science)
    changed["D0496_quadratic_order_Cartesian_control"].update(c_at_epsilon0_equals_half_of_2c_column_exactly=False,
                                                              relative_to_largest_3c_coefficient=0.5)
    reject("D0496 quadratic placement and residual changed", check_route_and_affine_receipts, changed)
    changed = deepcopy(science)
    changed["light_box_colour_and_charge_reversal"].update(max_colour_scaled_per_helicity_by_epsilon=[0.5, 0.5, 0.0],
                                                           max_reversal_scaled_per_component_by_epsilon=[0.5, 0.5, 0.0])
    reject("light-box colour and reversal residuals changed", check_route_and_affine_receipts, changed)
    changed = deepcopy(science)
    changed["D0496_colour"]["Cartesian_checks"]["primary"]["max_deviation_over_helicity_scale_by_epsilon_order"] = [0.5, 0.5, 0.0]
    reject("D0496 primary colour residual changed", check_route_and_affine_receipts, changed)
    changed = deepcopy(science["independent_direct_DOT_spin_dimensions"]["D0937"])
    changed["maximum_scalar_vs_DOT_scaled_residual_by_Ds"] = [0.5] * 4
    reject("incorrect scalar-to-DOT envelope across dimensions", check_direct_dimensions, "D0937", changed)
    changed = deepcopy(science["D0937_H11_source"]["old_model_report_H11"])
    changed["H11_colour_Born_projector_before_loop_measure"] = [-v for v in changed["H11_colour_Born_projector_before_loop_measure"]]
    for witness in changed["fixed_loop_chart_witnesses"]:
        key = "twice_Born_colour_times_quadratic_real_imag_at_fixed_loop_momenta"
        witness[key] = [-v for v in witness[key]]
    reject("Born projector and every complex projection negated together", check_fixed_loop_projection, changed)
    changed = deepcopy(science)
    changed["D0937_H11_source"]["old_model_report_H11"]["largest_absolute_difference_if_affine_applied_after_conversion"] = [1e-3, 1e-3]
    reject("post-conversion affine residual against all signed rows changed", check_route_and_affine_receipts, changed)
    changed = deepcopy(reports)
    changed["D0496-all-graph.jsonl"]["fingerprint_provenance"]["native_dot_sha256"] = "0" * 64
    reject("D0496 graph report points to a different DOT", validate_reports, changed, dots, published)
    reject("wrong archival executable digest", check_binary, {"runtime": {"contract_graph_sha256": "0" * 64}}, None, True)
    return caught


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls",action="store_true",help="Exercise the source and signed scientific joins")
    parser.add_argument("--receipt",type=Path,default=HERE/"verification.json")
    parser.add_argument("--binary", type=Path, help="Verify the executable digest for a locally rebuilt converter")
    parser.add_argument("--match-archived", action="store_true",
                        help="Require the entire scientific record to equal the archived run, disregarding platform and timing metadata")
    args=parser.parse_args()
    metadata={}
    counts=read_archive(metadata=metadata)
    reports={n:json.loads(v) for n,v in metadata.items() if n.endswith("graph.jsonl")}
    dots={n:v for n,v in metadata.items() if n.endswith(".dot")}
    published=protected_inputs()
    topology=validate_reports(reports,dots,published)
    receipt=read(args.receipt)
    require(receipt["schema"]=="ttH-raw-Cartesian-to-dyadic-500-v1","Unknown Cartesian provenance record")
    check_build_summary()
    check_binary(receipt, args.binary, args.receipt.resolve() == (HERE / "verification.json").resolve())
    validate_science(receipt["scientific"],counts,published,topology,reports)
    witnesses=receipt["scientific"]["D0937_H11_source"]["old_model_report_H11"]["fixed_loop_chart_witnesses"]
    raw_H11=raw_H11_quadratic_at_witnesses(witnesses,ARCHIVE)
    differences=check_raw_H11_quadratic(raw_H11,witnesses)
    digest = canonical_json_sha256(receipt["scientific"])
    if args.match_archived:
        expected_scientific = read(HERE / "verification.json")["scientific"]
        require(digest == canonical_json_sha256(expected_scientific), "Scientific record differs from the archived run")
    print(json.dumps({"scientific_canonical_json_sha256":digest,"archive":counts,"logical_packet_sha256":{tag:r["logical_sha256"] for tag,r in published["packet_bytes"].items()},
        "D0937_H11_signed_rows":9870,"direct_Cartesian_minus_native_quadratic_abs":differences,
        "semantic_corruptions_rejected":
        negative_controls(receipt["scientific"],counts,published,topology,reports,dots,raw_H11) if args.controls else []},indent=2))


if __name__=="__main__":
    main()
