"""Join immutable Cartesian byte hashes to the published 500 GeV H11 and all-spin packets."""
import gzip
import hashlib
import json
from pathlib import Path

from sources import HERE, members, require, sha

ROOT = HERE.parents[2]
BENCH = ROOT / "benchmarks"
FIX = ROOT / "reduction/fixtures"
PACKETS = {
    "sum": "two-loop-D0937-D0939-all-helicity-numerator.json.gz",
    "difference": "two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz",
    "D0496": "two-loop-D0496-all-helicity-numerator.json.gz",
}
SPINS = tuple(range(16))


def read(path):
    data = Path(path).read_bytes()
    return json.loads(gzip.decompress(data) if Path(path).suffix == ".gz" else data)


def sha_bytes(data):
    return hashlib.sha256(data).hexdigest()


def canonical_json_sha256(value):
    return sha_bytes(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


def packet_bytes(path):
    compressed = Path(path).read_bytes()
    logical = gzip.decompress(compressed)
    return {"gzip_bytes": len(compressed), "gzip_sha256": sha_bytes(compressed),
            "logical_bytes": len(logical), "logical_sha256": sha_bytes(logical)}


def check_joins(entries, raw, graph):
    for name, expected in {**raw, **graph}.items():
        require(name in entries and entries[name]["raw_sha256"] == expected, "Incorrect source identity for " + name)
    return len(raw), len(graph)


def check_signed_directions(summed, difference, current, ids):
    require(summed["schema"] == "ttH-D0937-D0939-all-spin-singlet-numerator-v1" and
            difference["schema"] == "ttH-D0939-minus-D0937-all-spin-singlet-numerator-v1" and
            difference["orientation_difference"] == "D0939 minus D0937 in the common scalar basis.",
            "Incorrect ordered light-box sum or orientation difference")
    require(summed["native_graphs"] == difference["native_graphs"] == [ids["D0937"], ids["D0939"]] and
            current["native_graph"] == ids["D0496"], "Wrong directed native graphs")
    require(summed["colour_multipliers"] == difference["colour_multipliers"] == [-6, -6, 1] and
            current["colour_multipliers_of_reference"] == ["0", "0", "1"] and current["reference_colour_index"] == 2,
            "Incorrect signed colour direction")
    require(summed["point"] == difference["point"] == current["point"] and
            summed["spin_order"] == difference["spin_order"] == current["spin_order"] and
            all(doc["regulator_degree"] == 1 for doc in (summed, difference, current)), "Wrong event or spin ordering")
    expected = {f"{g}-h{h}" for g in ("D0937", "D0939") for h in SPINS}
    require(set(difference["native_rows_sha256"]) == expected, "Missing independently signed graph/helicity row hash")
    require(len(summed["words"]) == len(difference["words"]) == 9870 and len(current["words"]) == 10318 and
            all(len(row[2]) == 64 for doc in (summed, difference) for row in doc["words"]) and
            all(len(row[1]) == 19 * 5 for row in current["words"]) and len(current["columns"]) == 19,
            "Wrong scalar support, spin count or control-column count")


def protected_inputs():
    converter = read(HERE/"converter.json")
    for source, digest in converter["source_sha256"].items():
        require(sha(ROOT/source)==digest, "Published conversion source differs from the verified release: "+source)
    ids = read(HERE / "sources.json")["native_ids"]
    pair, diff, heavy = [read(BENCH / file) for file in PACKETS.values()]
    check_signed_directions(pair, diff, heavy, ids)
    compiled_event = read(BENCH / "one-loop-probes.json")["ttH_MadLoop"]["runs"][0]
    momenta = [[float(component) for component in momentum] for momentum in compiled_event["momenta_E_px_py_pz_GeV"]]
    require(pair["point"] == {"external_momenta_GeV": momenta, "top_mass_GeV": 173.3, "higgs_mass_GeV": 125.0},
            "Scalar packets differ from event zero compiled into the native converter")
    pair_meta = read(FIX / "two-loop-gg-light-box-pair-checks.json")
    pair_run = read(FIX / "two-loop-gg-light-box-all-helicity-checks.json")
    heavy_run = read(FIX / "two-loop-gg-d0496-all-helicity-checks.json")
    anchors = {g: read(BENCH / f"two-loop-{g}-uncut-scalar-numerator.json.gz") for g in ids}
    raw = {name + "-all.jsonl": digest for name, digest in zip(("D0937", "D0939"), pair["Cartesian_sha256"], strict=True)}
    raw["D0937-H11-source.jsonl"] = anchors["D0937"]["source_numerator_sha256"]
    raw["D0496-all.jsonl"] = heavy["Cartesian_sha256"]
    raw["D0496-independent-fit.jsonl"] = heavy_run["raw_inputs_not_in_repository"]["fresh_fit"]["Cartesian"]
    heavy_meta = heavy_run["raw_inputs_not_in_repository"]
    require(heavy_meta["contract_graph_binary_sha256"] == converter["archived_contract_graph_sha256"],
            "Historical converter executable differs from the pinned independent D0496 receipt")
    graphs = {"D0496-all-graph.jsonl": heavy_meta["archived_fit"]["graph_report"],
              "D0496-independent-graph.jsonl": heavy_meta["fresh_fit"]["graph_report"],
              "D0937-all-graph.jsonl": heavy_meta["D0937_control_graph_report_sha256"],
              "D0937.dot": anchors["D0937"]["native_dot_sha256"], "D0496.dot": anchors["D0496"]["native_dot_sha256"]}
    require(diff["Cartesian_sha256"] == pair["Cartesian_sha256"] ==
            [pair_meta["native_fits"][g]["constrained_Cartesian_sha256"] for g in ("D0937", "D0939")] and
            anchors["D0939"]["source_numerator_sha256"] == raw["D0939-all.jsonl"] and
            anchors["D0496"]["source_numerator_sha256"] == heavy["archived_H11_anchor_source_Cartesian_sha256"] ==
            heavy_meta["archived_fit"]["Cartesian"] == raw["D0496-all.jsonl"], "Public Cartesian and H11 source identities differ")
    for g, anchor in anchors.items():
        require(anchor["native_id"] == ids[g] and anchor["point"] == pair["point"] and
                (anchor["helicity_index"], anchor["ordered_colour_index"]) == (11, 2), "Wrong H11 anchor")
    for g in ("D0937","D0939"):
        digest=packet_bytes(BENCH / f"two-loop-{g}-uncut-scalar-numerator.json.gz")["logical_sha256"]
        require(digest==pair_meta["H11_input_uncompressed_sha256"][g],"Changed historical separate H11 packet")
    check_joins(members(), raw, graphs)
    weights = {tag: packet_bytes(BENCH / file) for tag, file in PACKETS.items()}
    require(weights["sum"]["gzip_sha256"] == pair_run["source_sha256"] and
            weights["sum"]["logical_sha256"] == diff["pair_sum_logical_sha256"] == pair_run["uncompressed_source_sha256"] and
            weights["D0496"]["logical_sha256"] == heavy_run["packet"]["logical_sha256"] and
            weights["D0496"]["gzip_sha256"] == heavy_run["packet"]["file_sha256"], "Published packet provenance differs")
    return {"protected_raw_identities": raw, "independently_pinned_native_reports_and_DOTs": graphs,
            "packet_bytes": weights, "H11_signed_row_sha256": {g: canonical_json_sha256(x["rows"]) for g, x in anchors.items()},
            "pair_signed_row_sha256": diff["native_rows_sha256"], "native_graph_ids": ids}
