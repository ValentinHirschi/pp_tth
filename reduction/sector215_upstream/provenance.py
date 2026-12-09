"""Report the checked primitive inputs, equation plan and shared implementation."""

import gzip
import hashlib
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

from pipeline import plan_digest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EX = ROOT / "reduction/examples"


def main(dest):
    plan_path = HERE / "fixtures/plan.json"
    plan = json.loads(plan_path.read_bytes())
    modules = re.findall(r'#\[path = "([^"]+)"\]', (EX / "sector215_outer.rs").read_text())
    implementations = [
        "sector215_outer.rs", "d0409_s95_input.rs", "d0409_deep.rs",
        "d0409_lower/deep_fit.rs", "d0409_lower/deep_plan.rs", *modules,
    ]
    fresh = json.loads((HERE / "fixtures/plan-rediscovery.json").read_bytes())
    digest = plan_digest(plan_path)
    if digest != fresh["logical_sha256"] or set(fresh["omitted_json_member_names"]) != {"seconds"}:
        raise ValueError("Archived rediscovery differs from the shared ordinary plan")
    document = {
        "plan_logical_sha256": digest,
        "event": plan["event"], "prime": plan["prime"], "epsilon": plan["epsilon"],
        "targets": plan["input_targets"], "scaleless": plan["scaleless"],
        "sectors_and_final_ladder_rung": {r["paper_sector"]: r["attempts"][-1]["limits"] for r in plan["sectors"]},
        "source_sha256_relative_to_reduction_examples": {
            p: hashlib.sha256((EX / p).read_bytes()).hexdigest() for p in sorted(implementations)
        },
    }
    bench = ROOT / "benchmarks"
    packets = {}
    for label in ("D0937-D0939", "D0939-minus-D0937", "D0496"):
        src = bench / f"two-loop-{label}-all-helicity-numerator.json.gz"
        raw = gzip.decompress(src.read_bytes())
        data = json.loads(raw)
        point = data["point"]
        if (data["chart"] != plan["event"] or data["regulator_degree"] != 1
                or Fraction(plan["event"][0]) != Fraction.from_float(point["higgs_mass_GeV"]**2 / point["top_mass_GeV"]**2)):
            raise ValueError(f"Primitive numerator has the wrong chart, regulator degree or mass: {label}")
        packets[label] = {
            "path": str(src.relative_to(ROOT)), "logical_json_sha256": hashlib.sha256(raw).hexdigest(),
            "Cartesian_source_sha256_recorded_by_producer": data["Cartesian_sha256"], "rows": len(data["words"]),
            "row_encoding": data["row_encoding"], "spin_order": data["spin_order"],
            "model_fingerprint": data["model_fingerprint"], "affine_regulator_degree": data["regulator_degree"],
        }
    anchors = {}
    for graph in ("D0937", "D0939", "D0496"):
        src = bench / f"two-loop-{graph}-uncut-scalar-numerator.json.gz"
        data = json.loads(gzip.decompress(src.read_bytes()))
        anchors[graph] = {"path": str(src.relative_to(ROOT)), "rows": len(data["rows"]),
                          "source_cartesian_sha256": data["source_numerator_sha256"],
                          "cartesian_monomials_in_original_fit": data["cartesian_monomials"],
                          "native_id": data["native_id"], "helicity_index": data["helicity_index"],
                          "ordered_colour_index": data["ordered_colour_index"],
                          "cubic_spin_degree_bound": data["cubic_spin_degree_certificate"]["maximum_degree"]}
    previous = ROOT / "reduction/fixtures/two-loop-gg-d0496-all-helicity-checks.json"
    record = json.loads(previous.read_bytes())["replays"]["raw_fits_to_result_in_clean_git_archive_tree"]["receipt"]
    if (record["packet_logical_sha256"] != packets["D0496"]["logical_json_sha256"]
            or not record["scalar_rows_identical_across_Cartesian_files_for_all_16"]):
        raise ValueError("D0496 source-conversion receipt does not match the primitive packet")
    document.update({
        "primitive_helicity_packets": packets, "single_helicity_native_anchors": anchors,
        "mass": {"archived_h": plan["event"][0], "decimal_h": str(Fraction(125)**2 / Fraction("173.3")**2),
                 "binary64_mt_GeV": str(Fraction.from_float(173.3)), "decimal_mt_GeV": str(Fraction("173.3"))},
        "earlier_D0496_Cartesian_conversion": {"path": str(previous.relative_to(ROOT)),
             "degree_two_control": record["degree_two_raw_Cartesian_control"],
             "same_scalar_rows_across_fits_all_16": record["scalar_rows_identical_across_Cartesian_files_for_all_16"]},
    })
    Path(dest).write_text(json.dumps(document, indent=1) + "\n")
    print("Ordinary plan and source provenance verified")


if __name__ == "__main__":
    main(sys.argv[1])
