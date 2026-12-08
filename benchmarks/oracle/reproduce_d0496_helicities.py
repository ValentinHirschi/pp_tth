"""Build the packed D0496 all-helicity numerator from raw native (HEPKit) Cartesian fits.

This is the raw-input entry point of the D0496 all-helicity release
(reduction/NONPLANAR_D0496_HELICITIES.md). It runs no native solve. Given the graph report and raw
Cartesian weights of one existing D0496 fit, it

1. derives the ordered colour direction of D0496 from the graph's vertices and checks it on every
   helicity, colour and epsilon component of the Cartesian file; the same code applied to the D0937
   graph report must reproduce the light-box multipliers (-6,-6,1);
2. converts the colour-2 component of all 16 helicities to scalar numerators with
   `contract_graph two-loop-scalar-requests` and requires helicity 11 to equal the archived
   benchmarks/two-loop-D0496-uncut-scalar-numerator.json.gz byte for byte;
3. optionally converts further fits (--compare-cartesian) and requires identical scalar rows;
4. applies the Born projector to the raw Cartesian polynomial before conversion (route C), to the
   two colour components that vanish exactly, and to the affine-spin-bound shift (2c,3c);
5. converts two raw-Cartesian controls of the quadratic order c, which are not packed: the projected
   c placed at epsilon^0 must convert to exactly half the epsilon^0 part of the (2c,3c) column (the
   column the release uses for the c eps^2 term), and c placed at epsilon^2 must come back from the
   native spin bound as exactly minus that epsilon^0 part, i.e. as -(2c, 3c);
6. writes the packet (schema in reduction/cluster/project_d0496_helicities.py) and, with
   --physical-output, runs the reduction and integration on it.

To regenerate a raw fit first, use benchmarks/reproduce-two-loop-nonplanar-numerators.sh; its
OUTPUT/D0496/graph.jsonl and OUTPUT/D0496/weights/0506b4a19e9837e954e4db7920bb4796.jsonl are valid
--cartesian inputs. The receipt (provenance, checks, timings) is printed to standard output.
"""

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[2]
CLUSTER = ROOT / "reduction/cluster"
sys.path.insert(0, str(CLUSTER))
from d0496_colour import (  # noqa: E402
    GRAM,
    beam_exchange_asymmetry,
    check_cartesian,
    check_gram,
    colour_direction,
    read_graph,
)
from project_d0496_helicities import (  # noqa: E402
    CONTROL_ID,
    GRAPH_ID,
    SCHEMA,
    encode_words,
    graph_projectors,
)
from shared_triangle_chain import native_weights  # noqa: E402

ZERO = (Q(0), Q(0))

ANCHOR = ROOT / "benchmarks/two-loop-D0496-uncut-scalar-numerator.json.gz"
BORN = ROOT / "reduction/fixtures/two-loop-gg-light-box-born.json"
SAME = (
    "point",
    "model_fingerprint",
    "physical_edge_order",
    "isp_forms",
    "isp_constants",
    "exact_kinematic_chart",
    "native_id",
    "cubic_spin_degree_certificate",
)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def component_projectors(born):
    """p[h][c] = sum_c' conj(B_{h,c'}) G_{c'c}, exact rationals of the binary64 ordered tree."""
    out = []
    for row in born["helicities"]:
        b = [(Q(z["re"]), Q(z["im"])) for z in row["ordered"]] + [(Q(0), Q(0))]
        out.append(
            [
                (
                    sum(b[k][0] * GRAM[k][c] for k in range(3)),
                    -sum(b[k][1] * GRAM[k][c] for k in range(3)),
                )
                for c in range(3)
            ]
        )
    return out


def convert(binary, graph, cartesian, chart_path):
    """Run the native scalar conversion and return its parsed output and command wall time."""
    start = perf_counter()
    stdout = subprocess.run(
        [binary, "two-loop-scalar-requests", graph, cartesian, chart_path],
        cwd=ROOT,
        env={**os.environ, "PP_TTH_POINT_INDEX": "0", "RAYON_NUM_THREADS": "1"},
        capture_output=True,
        check=True,
    ).stdout
    return json.loads(stdout), perf_counter() - start


def synthetic_cartesian(path, weights, out_path, mode=None):
    """Write a Cartesian file whose helicity-0, colour-2 slot holds sum_{h,c} w[h][c] N_{h,c}.

    mode "affine_shift": N is replaced by the shift (2c, 3c, 0) that the exact affine spin bound
    removes from the unconstrained quadratic D_s interpolation (c = raw epsilon^2 coefficient).
    mode "quadratic_at_0" / "quadratic_at_2": N is (c, 0, 0) / (0, 0, c).
    The sum is exact in rationals and rounded once to binary64 per component.
    """
    zero = {"re": 0.0, "im": 0.0}
    rows = 0
    with open(path) as src, out_path.open("w") as dst:
        for line in src:
            row = json.loads(line)
            data = row["epsilon_coefficients"]
            quad, empty = data[2], [[zero] * 3 for _ in range(16)]
            if mode == "affine_shift":
                data = [
                    [[{"re": k * z["re"], "im": k * z["im"]} for z in hel] for hel in quad]
                    for k in (2, 3)
                ] + [empty]
            elif mode == "quadratic_at_0":
                data = [quad, empty, empty]
            elif mode == "quadratic_at_2":
                data = [empty, empty, quad]
            elif mode is not None:
                raise ValueError(mode)
            orders = []
            for order in data:
                re = im = Q(0)
                for h, hel in enumerate(order):
                    for c, z in enumerate(hel):
                        u, v = weights[h][c]
                        if u or v:
                            x, y = Q(z["re"]), Q(z["im"])
                            re += u * x - v * y
                            im += u * y + v * x
                slots = [[zero] * 3 for _ in range(16)]
                slots[0] = [zero, zero, {"re": float(re), "im": float(im)}]
                orders.append(slots)
            row["epsilon_coefficients"] = orders
            dst.write(json.dumps(row, separators=(",", ":")) + "\n")
            rows += 1
    return rows


def graph_record(path, graph_id):
    report = read_graph(path, graph_id)
    return {
        "source_report_sha256": sha(path),
        "native_graph": report["native_graph"],
    }


def build(work, binary, primary, compare, control_graph, output):
    t0 = perf_counter()
    work.mkdir(parents=True, exist_ok=False)
    timings = {}
    anchor = json.loads(gzip.decompress(ANCHOR.read_bytes()))
    if anchor["native_id"] != GRAPH_ID or (
        anchor["helicity_index"],
        anchor["ordered_colour_index"],
    ) != (11, 2):
        raise ValueError("unexpected anchor")
    inputs = {"primary": primary, **{f"compare_{i}": p for i, p in enumerate(compare)}}
    hashes = {k: {"graph_report": sha(g), "Cartesian": sha(c)} for k, (g, c) in inputs.items()}

    # 1. Colour from the native graph, checked on all components of every Cartesian file.
    t = perf_counter()
    reports = {k: read_graph(g, GRAPH_ID) for k, (g, _) in inputs.items()}
    graph = reports["primary"]["native_graph"]
    if any(r["native_graph"] != graph for r in reports.values()):
        raise ValueError("native graphs differ between the Cartesian runs")
    direction = colour_direction(graph, reference=2)
    m = direction["multipliers"]
    control = colour_direction(read_graph(control_graph, CONTROL_ID)["native_graph"], reference=2)
    if control["multipliers"] != [Q(-6), Q(-6), Q(1)]:
        raise ValueError("the colour code does not reproduce the D0937 light-box multipliers")
    colour_checks = {k: check_cartesian(c, m, 2) for k, (_, c) in inputs.items()}
    for k, chk in colour_checks.items():
        if max(chk["max_deviation_over_helicity_scale_by_epsilon_order"]) > 1e-12:
            raise ValueError(f"{k} Cartesian colour components violate the graph colour")
    timings["colour_algebra_and_Cartesian_colour_checks"] = perf_counter() - t

    born = json.loads(BORN.read_bytes())
    if born["point"] != anchor["point"]:
        raise ValueError("Born and loop events differ")
    components = component_projectors(born)
    projectors = graph_projectors(components, m)

    # 2. Sixteen helicity conversions of the reference colour from every Cartesian file.
    t = perf_counter()
    conversions, columns = [], []
    for h in range(16):
        chart = work / f"chart-h{h:02d}.json"
        chart.write_text(json.dumps({**anchor["input_chart"], "helicity": h, "colour": 2}) + "\n")
        docs = {}
        for k, (g, c) in inputs.items():
            doc, wall = convert(binary, g, c, chart)
            conversions.append(
                {
                    "helicity": h,
                    "cartesian": k,
                    "native_substitution_seconds": doc["substitution_seconds"],
                    "conversion_command_and_readback_seconds": wall,
                }
            )
            for key in SAME:
                if doc[key] != anchor[key]:
                    raise ValueError(f"h{h} {k}: {key} differs from the anchor")
            if (doc["helicity_index"], doc["ordered_colour_index"]) != (h, 2):
                raise ValueError("wrong projection")
            if doc["cubic_spin_degree_certificate"]["maximum_degree"] != 1:
                raise ValueError("affine spin certificate missing")
            if h == 11 and doc["rows"] != anchor["rows"]:
                raise ValueError(f"{k}: H11 differs from the archived scalar numerator")
            docs[k] = doc
        if any(d["rows"] != docs["primary"]["rows"] for d in docs.values()):
            raise ValueError(f"h{h}: the Cartesian files give different scalar rows")
        columns.append(native_weights(docs["primary"]))
    timings["sixteen_helicity_conversions_per_Cartesian_file"] = {
        "files": len(inputs),
        "seconds": perf_counter() - t,
    }

    # 3. Route C and the two probes: projections of the raw Cartesian polynomial before conversion.
    t = perf_counter()
    noise_weights = [[p[0], p[1], (Q(0), Q(0))] for p in components]
    synthetic = {}
    controls = {}
    for name, weights, mode in (
        ("born_all_colours", components, None),
        ("vanishing_colours_only", noise_weights, None),
        ("affine_bound_shift_all_colours", components, "affine_shift"),
        ("control_quadratic_order_at_epsilon0", components, "quadratic_at_0"),
        ("control_quadratic_order_at_epsilon2", components, "quadratic_at_2"),
    ):
        sub = work / name
        sub.mkdir()
        cart = sub / f"{GRAPH_ID}.jsonl"
        rows = synthetic_cartesian(primary[1], weights, cart, mode)
        chart = sub / "chart.json"
        chart.write_text(json.dumps({**anchor["input_chart"], "helicity": 0, "colour": 2}) + "\n")
        doc, wall = convert(binary, primary[0], cart, chart)
        synthetic[name] = {
            "Cartesian_rows": rows,
            "conversion_seconds": wall,
            "native_substitution_seconds": doc["substitution_seconds"],
            "maximum_unconstrained_cartesian_weight_by_epsilon_power": doc[
                "maximum_unconstrained_cartesian_weight_by_epsilon_power"
            ],
        }
        if name.startswith("control"):
            controls[name] = native_weights(doc)
        else:
            columns.append(native_weights(doc))
    timings["Cartesian_level_Born_projections_and_five_conversions"] = perf_counter() - t

    # 3b. The degree-two control. Column 18 is the conversion of (2c', 3c'') with c' the projected,
    # binary64-rounded c and c'' = fl(3 sum); the release takes c' as half its epsilon^0 part.
    shift_col = columns[18]
    at0 = controls["control_quadratic_order_at_epsilon0"]
    at2 = controls["control_quadratic_order_at_epsilon2"]
    half = {w: (v[0][0] / 2, v[0][1] / 2) for w, v in shift_col.items() if any(v[0])}
    if {w: v[0] for w, v in at0.items()} != half or any(any(v[1]) for v in at0.values()):
        raise ValueError("raw control c at epsilon^0 differs from half the (2c,3c) column")
    minus_2c = {w: (-v[0][0], -v[0][1]) for w, v in shift_col.items() if any(v[0])}
    if {w: v[0] for w, v in at2.items() if any(v[0])} != minus_2c:
        raise ValueError("native spin bound does not remove exactly 2c at epsilon^0")
    scale = max(abs(x) for v in shift_col.values() for x in v[1]) or 1
    linear_gap = max(
        max(abs(x + y) for x, y in zip(at2.get(w, [ZERO, ZERO])[1], v[1], strict=True))
        for w, v in shift_col.items()
    )
    if linear_gap > Q(1, 10**9) * scale:
        raise ValueError("native spin bound does not remove 3c at epsilon^1")
    quadratic_control = {
        "words": len(at0),
        "c_at_epsilon0_equals_half_of_2c_column_exactly": True,
        "c_at_epsilon2_minus_bound_equals_minus_2c_column_at_epsilon0_exactly": True,
        "c_at_epsilon2_epsilon1_part_plus_3c_column_max_abs": float(linear_gap),
        "relative_to_largest_3c_coefficient": float(linear_gap / scale),
        "meaning": "The native converter (spin_degree.rs) maps raw (0,0,c) to (-2c,-3c): P-L = 2c+3c eps+c eps^2. Each epsilon order is converted by the same eps-independent linear map, so c eps^2 converts to eps^2 times the converted c, which is half of the packed epsilon^0 shift column.",
    }

    # 4. Pack exact columns.
    t = perf_counter()
    supports = [len(c) for c in columns]
    packet = {
        "schema": SCHEMA,
        "point": anchor["point"],
        "chart": anchor["exact_kinematic_chart"],
        "native_graph": GRAPH_ID,
        "flavour": "n_l^0",
        "model_fingerprint": anchor["model_fingerprint"],
        "Cartesian_sha256": hashes["primary"]["Cartesian"],
        "archived_H11_anchor_source_Cartesian_sha256": anchor["source_numerator_sha256"],
        "spin_order": "h=8i1+4i2+2it+itbar, with bit 0 for negative helicity and 1 for positive.",
        "ordered_colour_basis": ["(T^a T^b)_ij", "(T^b T^a)_ij", "delta^ab delta_ij"],
        "colour_graphs": {
            GRAPH_ID: graph_record(primary[0], GRAPH_ID),
            CONTROL_ID: graph_record(control_graph, CONTROL_ID),
        },
        "colour_multipliers_of_reference": [str(x) for x in m],
        "reference_colour_index": 2,
        "colour_Gram": [[str(x) for x in r] for r in GRAM],
        "component_projectors_conj_B_G": [[[str(u), str(v)] for u, v in p] for p in components],
        "reference_projectors_conj_B_G_m": [[str(u), str(v)] for u, v in projectors],
        "regulator_degree": 1,
        "columns": [f"helicity {h}, colour 2" for h in range(16)]
        + [
            "Cartesian-level sum_{h,c} conj(B)G N_{h,c} (all 48 components) then one conversion",
            "Cartesian-level sum_{h, c=0,1} conj(B)G N_{h,c} (colour components that vanish exactly)",
            "Cartesian-level sum_{h,c} conj(B)G (2c,3c) of the raw quadratic order removed by the affine spin bound",
        ],
        "row_encoding": "[canonical integral, cells]. Each column has five integers b, Re N0, Im N0, Re N1, Im N1; divide each of the last four by 2^b. N0 and N1 are the epsilon^0 and epsilon^1 coefficients.",
        "nonzero_words_per_column": supports,
    }
    packet["words"] = encode_words(columns)
    raw = (json.dumps(packet, separators=(",", ":")) + "\n").encode()
    output.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))
    timings["pack_and_write"] = perf_counter() - t
    timings["end_to_end_driver"] = perf_counter() - t0
    return {
        "packet_logical_sha256": hashlib.sha256(raw).hexdigest(),
        "packet_file_sha256": sha(output),
        "packet_words": len(packet["words"]),
        "nonzero_words_per_column": supports,
        "contract_graph_binary_sha256": sha(binary),
        "input_sha256": hashes,
        "inputs_matching_archived_H11_anchor_source": [
            k for k, v in hashes.items() if v["Cartesian"] == anchor["source_numerator_sha256"]
        ],
        "colour": {
            **{k: (v if k != "multipliers" else [str(x) for x in v]) for k, v in direction.items()},
            "D0937_control_multipliers": [str(x) for x in control["multipliers"]],
            "beam_exchange_asymmetry_of_graph_colour_tensor": beam_exchange_asymmetry(graph),
            "Gram_matrix_numeric_check": check_gram(),
            "Cartesian_checks": colour_checks,
        },
        "H11_rows_identical_to_archived_anchor": True,
        "scalar_rows_identical_across_Cartesian_files_for_all_16": True,
        "synthetic_Cartesian_level_projections": synthetic,
        "degree_two_raw_Cartesian_control": quadratic_control,
        "conversions": conversions,
        "phases_seconds": timings,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("work", type=Path, help="new directory for charts and Cartesian-level inputs")
    p.add_argument("output", type=Path, help="packed numerator to write (.json.gz)")
    p.add_argument(
        "--cartesian",
        nargs=2,
        type=Path,
        required=True,
        metavar=("GRAPH_JSONL", "CARTESIAN_JSONL"),
        help="D0496 graph report and raw Cartesian weights of the fit to pack",
    )
    p.add_argument(
        "--compare-cartesian",
        nargs=2,
        type=Path,
        action="append",
        default=[],
        metavar=("GRAPH_JSONL", "CARTESIAN_JSONL"),
        help="further D0496 fit that must give identical scalar rows (repeatable)",
    )
    p.add_argument(
        "--control-graph",
        type=Path,
        required=True,
        help="D0937 graph report (cartesian_and_transverse_polynomial stage) for the colour control",
    )
    p.add_argument("--binary", type=Path, default=ROOT / "target/release/examples/contract_graph")
    p.add_argument(
        "--physical-output",
        type=Path,
        help="also run reduction/cluster/project_d0496_helicities.py on the packet",
    )
    a = p.parse_args()
    start = perf_counter()
    receipt = build(
        a.work.resolve(),
        a.binary.resolve(),
        tuple(x.resolve() for x in a.cartesian),
        [tuple(x.resolve() for x in pair) for pair in a.compare_cartesian],
        a.control_graph.resolve(),
        a.output.resolve(),
    )
    if a.physical_output:
        t = perf_counter()
        receipt["physical_projection"] = json.loads(
            subprocess.check_output(
                [
                    sys.executable,
                    "-B",
                    CLUSTER / "project_d0496_helicities.py",
                    a.output.resolve(),
                    a.physical_output.resolve(),
                ],
                cwd=ROOT,
            )
        )
        receipt["physical_projection"]["command_wall_seconds"] = perf_counter() - t
    receipt["full_driver_seconds"] = perf_counter() - start
    print(json.dumps(receipt, indent=2))
