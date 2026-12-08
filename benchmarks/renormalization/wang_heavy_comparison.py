"""Compare individual light and heavy flavour powers in the Wang gg simple pole."""

import argparse
import csv
import gzip
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent / "oracle" / "two_loop_gg"
sys.path.insert(0, str(ORACLE))
from authors_hv_single import anomalous_dimensions, ordered_matrix


def signed(z):
    value = complex(z["re"], z["im"])
    if not (math.isfinite(value.real) and math.isfinite(value.imag)):
        raise ValueError("nonfinite signed interference")
    return value


def overlap(tree, operator, heavy):
    return 2 * sum(
        tree[i] * operator[i][j] * heavy[j] for i in range(2) for j in range(3)
    )


def chen_check():
    """Use the independently published soft matrix and MadLoop Born density."""
    aggregate = json.loads(
        (HERE.parent / "two-loop-complete-mixed-gg.json").read_text()
    )["direct_published_point"]
    with gzip.open(
        HERE.parent / "two-loop-complete-mixed-gg-helicities.json.gz", "rt"
    ) as f:
        spins = next(r["helicities"] for r in json.load(f) if r["point"] == "chen1")
    chart = json.loads(
        (ORACLE.parent / "two_loop" / "amplitude_points.json").read_text()
    )["points"]["chen1"]
    numbers = [
        1,
        float(Fraction(chart["higgs_mass_squared_over_mt_squared"])),
        *[float(Fraction(v)) for v in chart["native_chart"]],
    ]
    g0 = anomalous_dimensions(numbers)[0]
    gram = ordered_matrix([[float(i == j) for j in range(3)] for i in range(3)])
    soft = ordered_matrix(
        [[g0[i][j] / 2 - (10 / 3 if i == j else 0) for j in range(3)] for i in range(3)]
    )
    with (ORACLE / "gg_one_loop_colour_bilinears.csv").open() as f:
        bilinears = [r for r in csv.DictReader(f) if r["point"] == "chen1"]
    colours = ["TaTb", "TbTa"]
    weighted = 0j
    largest_phase_modulus_error = 0.0
    norm = 16 * math.pi**2
    for row in spins:
        label = "".join("+" if v > 0 else "-" for v in row["helicities"])
        density = [[0j for _ in range(2)] for _ in range(2)]
        for r in bilinears:
            if r["helicity"] == label and r["loop_colour"] in colours:
                density[colours.index(r["born_colour"])][
                    colours.index(r["loop_colour"])
                ] = complex(float(r["raw_born_re"]), float(r["raw_born_im"]))
        pivot = max(range(2), key=lambda i: density[i][i].real)
        tree = [
            v.conjugate() / math.sqrt(2 * density[pivot][pivot].real)
            for v in density[pivot]
        ]
        heavy = [signed(z) for z in row["heavy_one_loop_finite"]["ordered"]]
        phase = signed(row["heavy_one_loop_finite"]["interference"]) / overlap(
            tree, gram, heavy
        )
        largest_phase_modulus_error = max(
            largest_phase_modulus_error, abs(abs(phase) - 1)
        )
        weighted += norm * phase * overlap(tree, soft, heavy)
    spin = aggregate["CDR_per_light"]["spin_sum"]
    heavy = weighted - 6 * norm * signed(spin["heavy_one_loop_epsilon_one"])
    mixed = (2 / 3) * norm * signed(spin["heavy_one_loop_finite"])
    with (ORACLE / "chen_poles.csv").open() as f:
        ref = next(
            r
            for r in csv.DictReader(f)
            if r["point"] == "chen1" and r["epsilon_power"] == "-1"
        )

    def compare(v, published, width):
        delta = v.real - float(published)
        if abs(delta) > float(width):
            raise ValueError("Chen heavy control exceeds the published rounding")
        return {
            "native_re": v.real,
            "native_im": v.imag,
            "reference_re": float(published),
            "difference_re": delta,
            "absolute_print_half_width": float(width),
        }

    return {
        "point": "chen1",
        "rephasing_modulus_maximum_error": largest_phase_modulus_error,
        "one_heavy": compare(heavy, ref["five_flavour_nh"], ref["rounding_nh"]),
        "one_light_one_heavy": compare(mixed, ref["nl_nh"], ref["rounding_nl_nh"]),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("native_heavy", type=Path)
    p.add_argument("--inclusive", type=Path, nargs="*", default=[])
    args = p.parse_args()
    with (ORACLE / "boosted_interferences.csv").open() as f:
        paper = {
            r["point"]: r
            for r in csv.DictReader(f)
            if r["evaluation"] == "exact" and r["epsilon_power"] == "-1"
        }
    light = {
        r["point"]: r
        for r in json.loads((HERE / "wang-light-flavour-simple.json").read_text())[
            "events"
        ]
    }
    inclusive = {
        r["point"]: r for r in [json.loads(path.read_text()) for path in args.inclusive]
    }
    masses = {
        r["point"]: r["mt_GeV"]
        for r in json.loads((ORACLE / "boosted_born.json").read_text())["events"]
    }
    result = []
    for r in json.loads(args.native_heavy.read_text())["events"]:
        name = r["point"]
        ref = paper[name]
        scale = 2 * (masses[name] / 1000) ** 2
        mixed = signed(r["cdr_single_one_light_one_heavy"])
        heavy = signed(r["cdr_single_one_heavy"])
        heavy2 = signed(r["cdr_single_two_heavy"])
        lin = signed(light[name]["n_light_linear_at_one_top"]["native"])
        quadratic = signed(light[name]["n_light_squared"]["native"])
        native = {
            "nl_nh": mixed,
            "nh": heavy,
            "nh2": heavy2,
            "nl": lin - mixed,
            "nl2": quadratic,
        }
        if name in inclusive:
            if not math.isclose(
                inclusive[name]["cdr"]["born"], r["born"], rel_tol=1e-11
            ):
                raise ValueError(f"{name}: heavy and inclusive Born values differ")
            total = signed(inclusive[name]["cdr"]["single"])
            native["nf0"] = total - 5 * lin - 25 * quadratic - heavy - heavy2
        comparisons = {}
        for k, v in native.items():
            expected = scale * float(ref[k])
            if k == "nh":
                expected -= 4 * math.pi**2 * r["born"] / 3
            width = scale * float(ref["rounding_" + k])
            if k != "nf0" and abs(v.real - expected) > width:
                raise ValueError(
                    f"{name} {k}: native result exceeds the printed rounding width"
                )
            comparisons[k] = {
                "native_re": v.real,
                "native_im": v.imag,
                "reference_re": expected,
                "difference_re": v.real - expected,
                "absolute_print_half_width": width,
                "inferred_from_inclusive": k == "nf0",
            }
        result.append(
            {
                "point": name,
                "born": r["born"],
                "homogeneous_flavour_monomials": comparisons,
            }
        )
    print(
        json.dumps(
            {
                "observable": "Unaveraged CDR 2<B|M2> simple pole, m_t=mu=1, a=alpha_s^(5)/(4pi) stripped",
                "scheme_conversion": "Wang six- to five-flavour changes only the one-heavy coefficient by -(4 pi²/3) B. Each coefficient is per indicated monomial.",
                "fixed_one_top_light_powers": {
                    "0": ["nf0", "nh", "nh2"],
                    "1": ["nl", "nl_nh"],
                    "2": ["nl2"],
                },
                "methods": "26-parent one-loop top finite vector and CDR epsilon coefficient. The one-heavy pole is the n_l=0 Gamma0 H_h[0]/2 minus 6 H_h[1]. The mixed pole is (2/3)H_h[0]. The pure single-light coefficient follows from the independently assembled fixed-one-top linear result and the mixed term. The zero-closed-loop result uses a supplied inclusive scalar where available.",
                "independent_chen_control": chen_check(),
                "events": result,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
