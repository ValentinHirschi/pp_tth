"""Add the direct Born weights on the 63 open sector-151 keys to the six light boxes."""

import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify as box

HERE = Path(__file__).resolve().parent
REDUCTION = HERE.parents[1] / "reduction/fixtures"
EXTENSION_SHA = "456139cc82c252f3622d717deacf75865eacf98ff4a005bc88ad336b271672d7"
MANIFEST_SHA = "9f1cb0fb334202afd686b1459d3bca456f77635e989097ec152241e44240d17b"
PLANAR_FIRST_SHA = "e3c1e6ba6c606594a0fe7c77d820c988b1a948a165be92a879440fa3f6e61da0"
PLANAR = ("D0934", "D0938")
NONPLANAR = ("D0937", "D0939")
GROUPS = {
    "new_planar": PLANAR,
    "nonplanar_in_sector151_release": NONPLANAR,
    "light_increment_over_1677": PLANAR + NONPLANAR,
    "zero_light_in_sector151_release": (box.CONTROL,),
}


def load_pinned(path, digest):
    data = path.read_bytes()
    box.require(
        hashlib.sha256(data).hexdigest() == digest, f"Digest mismatch for {path.name}"
    )
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def check_support(packet, census, original):
    sector = [r for r in census["rows"] if r[0] == "D0937/id" and r[3] == 151]
    wanted = {
        tuple(w): set(graphs.split("+"))
        for _, w, _, _, graphs, status, _ in sector
        if status.startswith("no_kernel:")
    }
    rows = {tuple(r["word"]): r for r in packet["rows"]}
    box.require(
        len(sector) == 64
        and len(wanted) == len(rows) == len(packet["rows"]) == 63
        and rows.keys() == wanted.keys(),
        "Incomplete or repeated sector-151 support",
    )
    earlier = {
        tuple(r["word"]) for r in original["requests"] if r["target"] == "D0937/id"
    }
    box.require(
        not rows.keys() & earlier and len(earlier & {tuple(r[1]) for r in sector}) == 1,
        "Overlap with previously evaluated integrals",
    )
    graphs = set(PLANAR + NONPLANAR + (box.CONTROL,))
    for word, row in rows.items():
        weights = row["born_weights"]
        box.require(
            wanted[word] == weights.keys() == graphs, f"Wrong graph support at {word}"
        )
        for g, w in weights.items():
            box.require(
                len(w) == 2 and any(box.pair(z) != box.ZERO for z in w),
                f"Missing direct weight at {word}/{g}",
            )
    # The other route reads original native helicity coefficients and projects before mapping.
    planar_first = {
        g: [
            {"word": list(w), "weights": rows[w]["born_weights"][g]}
            for w in sorted(rows)
        ]
        for g in PLANAR
    }
    digest = hashlib.sha256(
        (json.dumps(planar_first, separators=(",", ":")) + "\n").encode()
    )
    box.require(
        digest.hexdigest()
        == packet["alternate_planar_weights_sha256"]
        == PLANAR_FIRST_SHA,
        "Planar weights differ from the independent order of projection",
    )
    return rows


def contract(rows, orders, mt):
    totals = {
        b: {g: box.empty() for g in PLANAR + NONPLANAR + (box.CONTROL,)}
        for b in ("s4", "s0")
    }
    merged = {b: box.empty() for b in totals}
    errors = {label: dict.fromkeys(box.ORDERS, 0.0) for label in GROUPS}
    scale = 2 / ((16 * math.pi**2) ** 2 * mt)
    for row in rows.values():
        weights = {g: list(map(box.pair, w)) for g, w in row["born_weights"].items()}
        group_weights = {
            label: [
                tuple(
                    sum(z) for z in zip(*(weights[g][e] for g in graphs), strict=True)
                )
                for e in range(2)
            ]
            for label, graphs in GROUPS.items()
        }
        for boundary, parts in totals.items():
            data = row[boundary]
            kernel = dict(zip(orders, map(box.pair, data["laurent"]), strict=True))
            for g, gs in weights.items():
                parts[g] = box.combine(parts[g], box.convolve(gs, kernel))
            contribution = box.convolve(
                group_weights["light_increment_over_1677"], kernel
            )
            merged[boundary] = box.combine(merged[boundary], contribution)
        for k, uncertainty in zip(orders, row["s4"]["L1_transport_error"], strict=True):
            err = float(uncertainty)
            box.require(0 <= err < math.inf, "Invalid scalar transport error")
            for label, group in group_weights.items():
                for e, z in enumerate(group):
                    if k + e in box.ORDERS:
                        errors[label][k + e] += scale * math.hypot(*z) * err
    groups = {
        b: {
            label: box.sum_series(parts[g] for g in graphs)
            for label, graphs in GROUPS.items()
        }
        for b, parts in totals.items()
    }
    for b, combined in merged.items():
        box.require(
            combined == groups[b]["light_increment_over_1677"],
            "Collecting the graph weights changed the light-box increment",
        )
    return totals, groups, errors


def validate_prior(release, groups, mt):
    for label, flavour in (
        ("nonplanar_in_sector151_release", "n_l^1_D0937+D0939"),
        ("zero_light_in_sector151_release", "n_l^0_D0496"),
    ):
        ref = release["Born_interference_GeV_minus2"][flavour]["new_direct_native_part"]
        for b, sums in groups.items():
            value = box.physical(sums[label], mt)
            got = list(value["raw_GeV_minus2"].values()) + [
                value["finite_with_exp_2gammaE_epsilon_GeV_minus2"]
            ]
            expected = ref[b]["twice_real_raw_measure_GeV_minus2"] + [
                ref[b]["finite_with_exp_2gammaE_epsilon_GeV_minus2"]
            ]
            box.require(
                all(
                    math.isclose(x, float(y), rel_tol=5e-14, abs_tol=2e-24)
                    for x, y in zip(got, expected, strict=True)
                ),
                f"Direct weights disagree with the sector-151 release for {flavour}/{b}",
            )


def run(full_scalars=None):
    packet = load_pinned(HERE / "sector151.json.gz", EXTENSION_SHA)
    original, census = (box.checked_input(k) for k in ("weights", "census"))
    manifest = load_pinned(
        REDUCTION / "two-loop-gg-sector151-manifest.json", MANIFEST_SHA
    )
    name = "two-loop-gg-sector151-release.json.gz"
    release = load_pinned(REDUCTION / name, manifest["fixture_sha256"][name])
    orders = packet["scalar_orders"]
    box.require(
        packet["chart"] == original["kinematic_chart"] == release["chart"]
        and orders == list(range(-4, 2)),
        "Wrong chart or Laurent depth",
    )
    rows = check_support(packet, census, original)
    scalar_sha = manifest["intermediate_sha256"]["scalars-500.json.gz"]
    box.require(packet["full_scalars_sha256"] == scalar_sha, "Wrong scalar source")
    if full_scalars:
        scalars = load_pinned(full_scalars, scalar_sha)
        table = {tuple(r["word"]): r for r in scalars["words"]}
        box.require(
            scalars["chart"] == packet["chart"]
            and scalars["scalar_orders"] == orders
            and all(
                row[b] == table[w][b] for w, row in rows.items() for b in ("s4", "s0")
            ),
            "Scalar extraction differs from the full table",
        )
    mt = original["top_mass_GeV"]
    totals, groups, errors = contract(rows, orders, mt)
    validate_prior(release, groups, mt)
    old = box.read_series(original["expected"]["six_box_n_l1"])
    primary = groups["s4"]
    blocks = {
        **primary,
        "six_light_boxes_1740": box.combine(old, primary["light_increment_over_1677"]),
    }
    error_report = {}
    for label, bounds in errors.items():
        change = box.physical(box.combine(primary[label], groups["s0"][label], -1), mt)
        exp_bound = math.fsum(
            u * (2 * box.EULER_GAMMA) ** (-o) / math.factorial(-o)
            for o, u in bounds.items()
        )
        error_report[label] = {
            "s4_minus_s0": change,
            "s4_abs_error_raw_GeV_minus2": bounds,
            "s4_abs_error_finite_with_exp_GeV_minus2": exp_bound,
        }
    original_cells = sum(
        g in box.LIGHT for row in original["requests"] for g in row["born_weights"]
    )
    return {
        "kinematics": "500 GeV, HV, bare, unit couplings, mu=mt=173.3 GeV",
        "distinct_scalar_requests": len(original["requests"]) + len(rows),
        "light_graph_integral_pairs": original_cells
        + len(rows) * len(PLANAR + NONPLANAR),
        "remaining_without_kernels": sum(
            r[5].startswith("no_kernel:") for r in census["rows"]
        )
        - len(rows),
        "finite_and_poles": {label: box.physical(v, mt) for label, v in blocks.items()},
        "per_graph_increment": {
            g: box.physical(v, mt) for g, v in totals["s4"].items()
        },
        "transport_of_increment": error_report,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scalars",
        type=Path,
        help="also compare with the regenerated full scalar table",
    )
    print(json.dumps(run(parser.parse_args().scalars), indent=2))
