"""Regenerate the three all-helicity dyadic packets from the losslessly archived native Cartesian inputs."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from boundary import BENCH, FIX, HERE, PACKETS, ROOT, SPINS, canonical_json_sha256, packet_bytes, protected_inputs, read
from sources import read_archive, require, sha

ORACLE = BENCH / "oracle"
CLUSTER = ROOT / "reduction/cluster"


def check_reports(restored, expected):
    records = {p.name:read(p) for p in restored.glob("*graph.jsonl")}
    dots = {p.name:p.read_bytes() for p in restored.glob("*.dot")}
    return validate_reports(records, dots, expected)


def validate_reports(records, dots, expected):
    from boundary import sha_bytes
    native_ids = expected["native_graph_ids"]
    aliases = {}
    for graph, gid in native_ids.items():
        group = {name:doc for name,doc in records.items() if name.startswith(graph)}
        report = next(iter(group.values()))
        require(all(q["native_graph"] == report["native_graph"] for q in group.values()),
                "Native report topology or event changes between fits: "+graph)
        require(report["native_graph"]["id"] == gid and report["native_graph"]["name"] == graph,
                "Wrong native report identity: "+graph)
        anchor = read(BENCH / f"two-loop-{graph}-uncut-scalar-numerator.json.gz")
        require(all(q["point"] == anchor["point"] for q in group.values() if "point" in q) and
                any("point" in q for q in group.values()),"Native source momenta differ from the published scalar anchor")
        dot = dots[graph+".dot"].decode()
        require(f'feynkit_name="{graph}"' in dot and f'model_fingerprint="{anchor["model_fingerprint"]}"' in dot,
                "Native DOT does not certify the graph and model in the scalar packet")
        if "native_dot_sha256" in anchor:
            require(anchor["native_dot_sha256"]==sha_bytes(dots[graph+".dot"]),
                    "Native DOT bytes differ from the signed H11 input: "+graph)
        aliases[graph] = {"reports":sorted(group),"native_id":gid,"edges":len(report["native_graph"]["edges"]),
                          "source_model_fingerprint":anchor["model_fingerprint"],
                          "reports_omitting_point":[n for n,q in group.items() if "point" not in q]}
    previous_pair = read(FIX / "two-loop-gg-light-box-pair-checks.json")["native_fits"]
    for graph in ("D0937", "D0939"):
        saved = previous_pair[graph]
        report = records[graph + "-all-graph.jsonl"]
        require(saved["graph_generation_seconds"] == report["generation_seconds"] and
                saved["training_spin_dimensions"] == report["training_dimensions"] and
                saved["heldout_spin_dimension"] == report["held_out_spin_dimension"] and
                saved["model_fingerprint"] == report["model_fingerprint"] and
                saved["certified_maximum_spin_degree"] == report["check"]["cubic_spin_degree"]["maximum_degree"],
                "Recovered graph report differs from the independent published fit metadata: " + graph)
        for field in ("held_out_vectors", "training_sites_per_dimension", "ranks_total_l1_l2", "compile_seconds",
                      "interpolation_seconds", "heldout_seconds", "max_absolute_error", "max_scaled_error",
                      "max_independent_colour_error", "max_coherent_spin_error", "max_rotation_error",
                      "largest_unconstrained_weight_above_spin_degree"):
            require(saved[field] == report["check"][field], "Original fit sidecar differs at " + graph + " " + field)
    old, certified = records["D0937-H11-source-graph.jsonl"], dict(records["D0937-H11-source-certified-graph.jsonl"])
    dot_digest = certified.pop("model_fingerprint_source_dot_sha256")
    source_model = certified["model_fingerprint"]
    certified["model_fingerprint"] = certified.pop("post_contraction_model_fingerprint")
    require(certified == old and dot_digest == sha_bytes(dots["D0937.dot"]) and
            source_model == aliases["D0937"]["source_model_fingerprint"] != old["model_fingerprint"],
            "D0937 certified sidecar changes fields beyond its DOT-attested model correction")
    require(records["D0496-all-graph.jsonl"]["fingerprint_provenance"]["native_dot_sha256"]==sha_bytes(dots["D0496.dot"]),
            "Archived D0496 model is not bound to its native DOT")
    return {"native_reports":aliases, "D0937_post_contraction_fingerprint":old["model_fingerprint"],
            "D0937_DOT_attested_source_fingerprint":source_model}


def legacy_helicities(binary, restored, pair_work, work, expected):
    from compare_fits import unconstrained_projection

    work.mkdir()
    anchor = read(BENCH/"two-loop-D0937-uncut-scalar-numerator.json.gz")
    cart = restored/"D0937-H11-source.jsonl"
    certified = restored/"D0937-H11-source-certified-graph.jsonl"
    original = restored/"D0937-H11-source-graph.jsonl"
    env = {**os.environ, "PP_TTH_POINT_INDEX":"0"}
    def convert(report, chart):
        result = subprocess.run([binary, "two-loop-scalar-requests", report, cart, chart],
                                check=True, capture_output=True, env=env, cwd=ROOT)
        return json.loads(result.stdout)

    validated = {}
    for h in SPINS:
        chart = work/f"chart-h{h}.json"
        chart.write_text(json.dumps({**anchor["input_chart"], "helicity":h})+"\n")
        first = convert(certified, chart)
        second = read(pair_work/f"D0937-h{h}.json")
        digest = canonical_json_sha256(first["rows"])
        require(first["rows"] == second["rows"] and digest == expected["pair_signed_row_sha256"][f"D0937-h{h}"],
                f"The original D0937 H11-source fit differs at helicity {h}")
        require(first["cubic_spin_degree_certificate"] == second["cubic_spin_degree_certificate"] and
                first["exact_kinematic_chart"] == second["exact_kinematic_chart"] and
                (first["helicity_index"], first["ordered_colour_index"]) == (h, 2), "Wrong legacy spin or chart")
        validated[f"h{h}"] = digest
        if h == 11:
            require(first["rows"] == anchor["rows"],"Separate D0937 H11 anchor differs")
            from offline_controls import unbounded_h11_rows
            unbounded = convert(original, chart)
            require(unbounded["rows"] == unbounded_h11_rows(), "Original-report conversion changed a signed unbounded H11 row")
            diagnostics = unconstrained_projection(unbounded, first)
    return {"canonical_signed_rows_by_spin":validated,"old_model_report_H11":diagnostics}


def convert_packets(work, binary):
    import reproduce_d0496_helicities as top
    import reproduce_light_box_helicities as light
    import pack_light_box_orientation_fits as oriented
    from compare_fits import compare_fits
    from spin_checks import light_box_degree, direct_spin_checks

    started = perf_counter()
    work.mkdir(parents=True, exist_ok=False)
    restored = work/"inputs"
    counts = read_archive(restored)
    stages = {"unpack_validate_raw_seconds":perf_counter()-started}
    expected = protected_inputs()
    fixture_join = check_reports(restored, expected)
    paths = {tag:work/file for tag,file in PACKETS.items()}
    pair_work = work/"light-box-native-conversions"
    pair_inputs = [restored/f for f in ("D0937-all-graph.jsonl","D0937-all.jsonl","D0939-all-graph.jsonl","D0939-all.jsonl")]
    before = perf_counter()
    light_result = light.build(binary, pair_work, pair_inputs, paths["sum"])
    stages["pair_sum_32_conversions_seconds"] = perf_counter()-before
    require(packet_bytes(paths["sum"])["logical_sha256"] == expected["packet_bytes"]["sum"]["logical_sha256"],
            "Converted pair sum differs from the published packet")
    before = perf_counter()
    # The original packer normally opens the committed sum. Use the sum made from these inputs.
    oriented.SUM_FILE = paths["sum"]
    delta = oriented.build(pair_work, paths["difference"])
    stages["signed_difference_from_32_conversions_seconds"] = perf_counter()-before
    before = perf_counter()
    old_result = legacy_helicities(binary, restored, pair_work, work/"D0937-legacy", expected)
    stages["D0937_separate_source_16_spins_and_unconstrained_H11_seconds"] = perf_counter()-before
    before = perf_counter()
    primary = (restored/"D0496-all-graph.jsonl", restored/"D0496-all.jsonl")
    repeated = (restored/"D0496-independent-graph.jsonl", restored/"D0496-independent-fit.jsonl")
    heavy = top.build(work/"D0496-native-conversions", binary, primary, [repeated], pair_inputs[0], paths["D0496"])
    stages["D0496_two_fits_32_spins_and_five_Cartesian_controls_seconds"] = perf_counter()-before
    before = perf_counter()
    affine = compare_fits(restored)
    for g, record in affine.items():
        require(record["differing_affine_binary64_bit_patterns"] == 0 and record["differing_raw_complex_components"]>0,
                "Distinct source fits changed after the native affine certificate: "+g)
    stages["Cartesian_affine_comparison_seconds"] = perf_counter()-before
    before = perf_counter()
    degrees = {g:light_box_degree(read(restored/(g+"-all-graph.jsonl"))) for g in ("D0937","D0939")}
    independent_spin = direct_spin_checks(binary, restored, work/"native-spin-dimensions")
    stages["independent_DOT_spin_6_7_8_9_all_three_graphs_seconds"] = perf_counter()-before
    files = {}
    for tag, path in paths.items():
        output = packet_bytes(path)
        prior = expected["packet_bytes"][tag]
        require(output["logical_sha256"] == prior["logical_sha256"] and output["logical_bytes"] == prior["logical_bytes"],
                "Converted logical packet differs: "+tag)
        files[tag] = {**output, "all_logical_bytes_identical":True, "all_gzip_bytes_identical":output==prior}
    require(heavy["H11_rows_identical_to_archived_anchor"] and heavy["scalar_rows_identical_across_Cartesian_files_for_all_16"],
            "Independent D0496 source or H11 does not agree")
    science = {"source_archive":counts,"published_boundary":expected,"source_reports":fixture_join,"generated_packets":files,
               "signed_scalar_components":{"pair_sum":9870*16*4, "orientation_difference":delta["exact_real_component_sums_checked"],
                                            "D0496":10318*19*4},
               "light_box_colour_and_charge_reversal":light_result["native_checks"],
               "distinct_fit_Cartesian_affine_comparison":affine, "D0937_H11_source":old_result,
               "D0496_colour":heavy["colour"],"D0496_quadratic_order_Cartesian_control":heavy["degree_two_raw_Cartesian_control"],
               "independent_light_box_trace_degree":degrees,"independent_direct_DOT_spin_dimensions":independent_spin,
               "D0496_scalar_rows_identical_across_fits_for_all_16":True,"D0496_H11_identical":True,
               "D0496_nonzero_words_per_column":heavy["nonzero_words_per_column"]}
    stages["wall_total_including_receipt_construction"] = perf_counter()-started
    result = {"schema":"ttH-raw-Cartesian-to-dyadic-500-v1","scientific":science,"timing_seconds":stages,
              "runtime":{"python":sys.version.split()[0],"contract_graph_sha256":sha(binary),
                         "native_interpolation_included":False,"integral_reduction_included":False}}
    (work/"receipt.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path, help="Fresh directory for restored inputs, fits and receipt")
    parser.add_argument("--binary", type=Path, required=True, help="contract_graph built from the repository's release example")
    args = parser.parse_args()
    for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","RAYON_NUM_THREADS"):
        os.environ[name] = "1"
    os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
    sys.path.insert(0, str(ORACLE))
    sys.path.insert(0, str(CLUSTER))
    result = convert_packets(args.output_directory.resolve(), args.binary.resolve())
    print(json.dumps({"timing_seconds":result["timing_seconds"],"generated_packets":result["scientific"]["generated_packets"]},indent=2))


if __name__ == "__main__":
    main()
