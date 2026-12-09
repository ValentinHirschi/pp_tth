"""Reconcile offline receipts against earlier signed runs and the complete unbounded D0937 H11 rows."""
import json
import lzma
from functools import cache

from boundary import BENCH, FIX, HERE, canonical_json_sha256, read, sha_bytes
from sources import require, sha


@cache
def unbounded_h11_rows():
    record = read(HERE / "converter.json")["D0937_unbounded_H11_signed_rows"]
    packed = (HERE / record["name"]).read_bytes()
    require(len(packed) == record["xz_bytes"] and sha_bytes(packed) == record["xz_sha256"],
            "Derived unbounded H11 compressed rows differ from their archived digest")
    raw = lzma.decompress(packed)
    require(len(raw) == record["logical_bytes"] and sha_bytes(raw) == record["logical_sha256"],
            "Derived unbounded H11 logical row digest differs")
    return json.loads(raw)


@cache
def h11_affine_reference():
    from compare_fits import unconstrained_projection

    anchor = read(BENCH / "two-loop-D0937-uncut-scalar-numerator.json.gz")
    unbounded = {"rows": unbounded_h11_rows(), "witnesses": [], "cubic_spin_degree_certificate": None}
    result = unconstrained_projection(unbounded, {**anchor, "witnesses": []})
    result.pop("fixed_loop_chart_witnesses")
    result.pop("H11_colour_Born_projector_before_loop_measure")
    peer = read(HERE / "independent-review.json")["independent_unbounded_H11_rows"]
    fields = {"signed_words":"signed_words", "differing_components_before_affine":"differing_real_imag_components_by_eps",
              "largest_absolute_difference_before_affine":"max_abs_shift_before_affine_by_eps",
              "largest_absolute_bounded_component":"max_abs_certified_component_by_eps",
              "largest_absolute_difference_if_affine_applied_after_conversion":"max_abs_delta_if_affine_applied_after_conversion"}
    require(all(result[key] == peer[other] for key, other in fields.items()),
            "Independent review of the unbounded H11 rows differs from the offline exact rational calculation")
    return result


@cache
def earlier_colour_controls():
    light = read(FIX / "two-loop-gg-light-box-all-helicity-checks.json")["native_colour_tests"]
    heavy = read(FIX / "two-loop-gg-d0496-all-helicity-checks.json")["replays"]["raw_fits_to_result_in_clean_git_archive_tree"]["receipt"]
    return light, heavy["colour"], heavy["degree_two_raw_Cartesian_control"]


def check_route_and_affine_receipts(science):
    light, heavy, quadratic = earlier_colour_controls()
    require(science["light_box_colour_and_charge_reversal"] == light,
            "Light-box colour or orientation residual differs from its archived all-helicity comparison")
    require(science["D0496_colour"] == heavy,
            "D0496 colour residual differs from the independent earlier checks on both full Cartesian fits")
    require(science["D0496_quadratic_order_Cartesian_control"] == quadratic,
            "D0496 quadratic-order placement, sign or rounding differs from its previous full-packet control")
    observed = science["D0937_H11_source"]["old_model_report_H11"]
    for field, expected in h11_affine_reference().items():
        require(observed[field] == expected, "Unbounded H11 affine shift differs from the complete signed row arrays: " + field)


def check_binary(receipt, binary=None, archive_reference=False):
    from pathlib import Path

    known = {read(HERE / "converter.json")["archived_contract_graph_sha256"]}
    measured = receipt["runtime"]["contract_graph_sha256"]
    if binary is not None:
        require(measured == sha(Path(binary)), "Receipt does not identify the supplied native executable")
    elif not archive_reference and (HERE / "build-verification.json").is_file():
        known.add(read(HERE / "build-verification.json")["rebuilt_contract_graph"]["sha256"])
    if binary is None or archive_reference:
        require(measured in known, "Unrecognized native executable digest. Supply the actual executable with --binary.")


def check_build_summary():
    build = read(HERE / "build-verification.json")
    converter = read(HERE / "converter.json")
    archived = read(HERE / "verification.json")
    expected = canonical_json_sha256(archived["scientific"])
    require(build["native_source_revision"] == converter["source_tree_revision"] and
            build["archived_contract_graph"]["sha256"] == converter["archived_contract_graph_sha256"] and
            build["rebuilt_contract_graph"]["sha256"] != build["archived_contract_graph"]["sha256"],
            "Rebuilt or historical executable metadata changed")
    require(build["scientific_canonical_json_sha256_by_run"] == {k:expected for k in ("archived", "clean_archived", "clean_rebuilt")} and
            build["generated_packets"] == archived["scientific"]["generated_packets"] and
            build["rebuilt_gg_born_colours_equals_archived_complex_tree_fixture_at_all_16_spins"],
            "Rebuilt scientific result differs from the archived numerator or Born controls")
    sources = archived["scientific"]["source_archive"]
    require(build["clean_repack_archive"] == {k:sources[k] for k in ("archive_bytes", "archive_sha256")},
            "Independent reconstruction changed the raw source archive")
    return expected
