"""Independently check the D0409 T2 convolution and its shared T1 subintegrals."""

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
import re
from d0409_shared_master_errors import daughter_weights


def load(p):
    if p.suffix == ".gz":
        with gzip.open(p, "rt") as f:
            return json.load(f)
    return json.loads(p.read_bytes())


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[1] * b[0] + a[0] * b[1]


def pair(cell, prefix=""):
    return Q(cell[prefix + "re"]), Q(cell[prefix + "im"])


def taylor(c):
    n, d = ([Q(x) for x in c[k]] for k in ("numerator", "denominator"))
    if not any(n):
        return {}
    ni = next(i for i, x in enumerate(n) if x)
    di = next(i for i, x in enumerate(d) if x)
    first = ni - di
    if first < -4:
        raise ValueError("T2 input needs additional master orders")
    out = {}
    for k in range(first, 1):
        i = di + k
        rhs = n[i] if i < len(n) else Q(0)
        for j in range(1, min(k - first + 1, len(d) - di)):
            rhs -= d[di + j] * out[k - j]
        out[k] = rhs / d[di]
    return out


def convolution(source, masters):
    out = {}
    for r in source["canonical"]:
        label = r["divide_by"]
        a, b = map(Q, source["root_values"][label]) if label != "one" else (Q(1), Q(0))
        norm = a * a + b * b
        inverse = a / norm, -b / norm
        re, im = map(taylor, r["coefficient"])
        by_order = {}
        for k in range(-4, 1):
            ans = [(Q(0), Q(0)), (Q(0), Q(0))]
            for cell in masters[r["T2_row"]]:
                j = k - cell["weight"]
                z = mul(inverse, (re.get(j, 0), im.get(j, 0)))
                for i, prefix in enumerate(("", "alternate_")):
                    ans[i] = add(ans[i], mul(z, pair(cell, prefix)))
            by_order[k] = ans
        out[r["T2_row"]] = by_order
    return out


def literal(s):
    m = re.fullmatch(r"Topology\[\{([\d, ]+)\}, Insertion\[(.+)\]\],?", s.strip())
    if not m:
        raise ValueError("incomplete literal published topology")
    return [int(w) for w in m[1].split(",")], m[2].replace(" ", "")


def shared_propagators(native, t2, t1):
    e = {x["edge"]: x["loops"] + x["shift"] for x in native["edges"]}
    swap = {5: 5, 6: 6, 7: 7, 10: 11, 11: 10}
    for i, j in swap.items():
        outer, inner, beam, *rest = e[i]
        image = [outer - inner, -inner, beam - 2 * inner, *rest]
        sign = -1 if i != j else 1
        assert image == [sign * x for x in e[j]]
    # Each edge sign disappears in its squared denominator.
    a, b = ({x["edge"]: x["rho"] for x in t["edges"]} for t in (t2, t1))
    mapping = {a[i]: b[j] for i, j in swap.items()}
    assert mapping == {2: 1, 3: 2, 4: 3, 5: 5, 6: 8}
    return mapping


def compare_shared(e9, e12, native, t2, t1, other):
    # The two sunset rows use translated loop momenta and the separate beta integrals.
    # The other nine use a single native loop substitution at fixed outer momentum.
    match = {
        1: 4,
        2: 9,
        3: 10,
        4: 1,
        6: 22,
        8: 23,
        9: 24,
        10: 25,
        11: 26,
        16: 53,
        17: 54,
    }
    mapping = shared_propagators(native, e9["route"], t1["native_routing_witness"])
    defs_t2 = {r["row"]: literal(r["source"]) for r in e9["published_insertions"]}
    defs_t1 = {r["row"]: literal(r["source"]) for r in e12["literal_paper_definitions"]}
    for i, j in match.items():
        if i in (1, 4):
            continue
        powers, ins = defs_t2[i]
        image = [0] * 11
        for rho, power in enumerate(powers, 1):
            if power:
                image[mapping[rho] - 1] = power
        shifted = re.sub(r"z(\d+)", lambda m: "z" + str(mapping[int(m[1])]), ins)
        assert (image, shifted) == defs_t1[j]
    a, b, c = (
        {r["published_row"]: r["coefficients"] for r in v["canonical"]}
        for v in (t2, t1, other)
    )
    pairs = []
    for i, j in match.items():
        worst = Q(0)
        biggest = Q(0)
        for w in range(5):
            x, y, alt = a[i][w], b[j][w], c[j][w]
            assert x["weight"] == y["weight"] == alt["weight"] == w
            for left, error_left in (
                ("", "primary_error"),
                ("alternate_", "alternate_error"),
            ):
                u = pair(x, left)
                for right, error_right in (
                    ("", "primary_error"),
                    ("alternate_", "alternate_error"),
                ):
                    v = pair(alt if right else y, right)
                    squared = sum((o - p) ** 2 for o, p in zip(u, v))
                    bound = Q(x[error_left]) + Q(alt[error_right])
                    assert squared <= bound**2, (
                        i,
                        j,
                        w,
                        left,
                        right,
                        float(squared) ** 0.5,
                        float(bound),
                    )
                    biggest = max(biggest, squared)
                    if bound:
                        worst = max(worst, squared / bound**2)
        pairs.append(
            {
                "T2": i,
                "T1": j,
                "max_norm": float(biggest) ** 0.5,
                "max_fraction_of_error_bound": float(worst) ** 0.5,
            }
        )
    summary = {
        "T2_to_T1_propagators_after_inner_exchange": mapping,
        "equal_literal_insertions": 9,
        "one_scale_gamma_pairs": 2,
        "complex_comparisons_per_seed_pair": 55,
        "sources_per_family": 2,
        "complex_comparisons_across_both_family_and_seed_choices": 220,
        "canonical_pairs": pairs,
    }
    shared_t1 = {
        i: [
            dict(
                primary,
                alternate_re=alt["alternate_re"],
                alternate_im=alt["alternate_im"],
            )
            for primary, alt in zip(b[j], c[j])
        ]
        for i, j in match.items()
    }
    return summary, shared_t1


def finite_part(results, ids):
    with localcontext() as ctx:
        ctx.prec = 40
        parts = {}
        for source, key in enumerate(("primary", "alternate")):
            values = [sum(results[i][0][source][j] for i in ids) for j in (0, 1)]
            parts[key] = [
                str(Decimal(v.numerator) / Decimal(v.denominator)) for v in values
            ]
    return parts


def summed_master_errors(ordinary, t1, other, t2, match, joint):
    """Use each physical scalar once before applying its numerical error."""
    t1_weights = daughter_weights(t1, None)
    source = {}
    for family, table in (("T1", t1), ("T2", t2)):
        for row in table["canonical"]:
            for cell in row["coefficients"]:
                source[family, row["published_row"], cell["weight"]] = dict(cell)
    for row in other["canonical"]:
        for cell in row["coefficients"]:
            source["T1", row["published_row"], cell["weight"]].update(cell)

    def include(weights, family, row, power, pair):
        key = family, row, power
        weights[key] = add(weights[key], pair)

    def evaluate(weights, k):
        ans = [(Q(0), Q(0)), (Q(0), Q(0))]
        errors = [Q(0) for _ in range(3)]
        for (family, row, power), prefactor in weights.items():
            if power > k or not any(prefactor):
                continue
            cell = source[family, row, k - power]
            norm = abs(prefactor[0]) + abs(prefactor[1])
            per_source = [Q(cell["primary_error"]), Q(cell["alternate_error"])]
            for axis, prefix in enumerate(("", "alternate_")):
                ans[axis] = add(ans[axis], mul(prefactor, pair(cell, prefix)))
                errors[axis] += norm * per_source[axis]
            errors[2] += norm * max(per_source)
        return ans, dict(zip(("s4", "s0", "per_cell_max"), map(float, errors)))

    def numbers(z):
        with localcontext() as ctx:
            ctx.prec = 40
            return [str(Decimal(x.numerator) / Decimal(x.denominator)) for x in z]

    out = {}
    for spin, channels in (
        ("pinned", ["pinned"]),
        ("affine", ["pinned", "difference"]),
    ):
        separate = defaultdict(lambda: (Q(0), Q(0)))
        common = defaultdict(lambda: (Q(0), Q(0)))
        for (row, power), weight in t1_weights[spin].items():
            for weights in (separate, common):
                include(weights, "T1", row, power, weight)
        for channel in channels:
            f = ordinary[channel + "_canonical"]
            for row in f["canonical"]:
                idx = row["T2_row"]
                label = row["divide_by"]
                a, b = (
                    map(Q, f["root_values"][label]) if label != "one" else (Q(1), Q(0))
                )
                inverse = a / (a * a + b * b), -b / (a * a + b * b)
                re, im = map(taylor, row["coefficient"])
                for power in re.keys() | im.keys():
                    weight = mul(inverse, (re.get(power, 0), im.get(power, 0)))
                    include(separate, "T2", idx, power, weight)
                    family, canonical = (
                        ("T1", match[idx]) if idx in match else ("T2", idx)
                    )
                    include(common, family, canonical, power, weight)
        out[spin] = []
        for entry in joint["laurent"]:
            power = entry["epsilon"]
            before, split_bounds = evaluate(separate, power)
            after, unified_bounds = evaluate(common, power)
            for path, reference in enumerate(
                (spin + "_selected_sum", spin + "_independent")
            ):
                for x, y in zip(before[path], map(Q, entry[reference])):
                    assert abs(x - y) <= Q("1e-34") * max(1, abs(x)), (
                        spin,
                        power,
                        reference,
                    )
            shift = [
                tuple(x - y for x, y in zip(new, old))
                for new, old in zip(after, before)
            ]
            for axis, key in enumerate(("s4", "s0")):
                assert max(map(abs, shift[axis])) <= Q(str(split_bounds[key])) + Q(
                    str(unified_bounds[key])
                )
            out[spin].append(
                {
                    "epsilon": power,
                    "separate_family_bounds": split_bounds,
                    "common_T1_input_bounds": unified_bounds,
                    "common_T1_s4": numbers(after[0]),
                    "common_T1_s0": numbers(after[1]),
                    "common_minus_separate_s4": numbers(shift[0]),
                    "common_minus_separate_s0": numbers(shift[1]),
                }
            )
    return {
        "method": "Add the signed complex Laurent weights of each canonical row before applying its per-source scalar error. The separate-family values use the original T1/e12 and T2/e9 inputs. The common-input values use one T1 input for the eleven proven common rows across both faces. Each bound is per real or imaginary component.",
        "laurent": out,
    }


def verify(root, t2_path, joint_path):
    fx = root / "reduction/fixtures"
    bench = root / "benchmarks"
    ordinary = load(fx / "two-loop-gg-d0409-complete-e9-ordinary.json.gz")
    e12 = load(fx / "two-loop-gg-d0409-complete-215-affine-ordinary.json.gz")
    native = load(fx / "two-loop-gg-d0409-source.json")["native_graph"]
    t1 = load(bench / "two-loop-D0409-matched-masters.json")
    other = load(bench / "two-loop-D0409-independent-sources.json")
    t2 = load(t2_path)
    joint = load(joint_path)
    assert (
        t1["native_event"]["coordinates"]
        == t2["native_event"]["coordinates"]
        == joint["event"]["coordinates"]
    )
    assert t1["measure"] == t2["measure"] == joint["measure"]
    assert t1["top_crossed_paper_chart"] == t2["top_crossed_paper_chart"]
    assert ordinary["pinned_canonical"]["route"] == t2["native_routing_witness"]
    shared, shared_t1 = compare_shared(
        ordinary["pinned_canonical"], e12["difference_physical"], native, t2, t1, other
    )
    masters = {r["published_row"]: r["coefficients"] for r in t2["canonical"]}
    max_deviation = Q(0)
    count = 0
    finite = {}
    for key, saved in (("pinned", "pinned"), ("difference", "affine_minus_pinned")):
        source = ordinary[key + "_canonical"]
        calculated = convolution(source, masters)
        common_from_t1 = convolution(
            dict(
                source,
                canonical=[r for r in source["canonical"] if r["T2_row"] in shared_t1],
            ),
            shared_t1,
        )
        finite[saved] = {
            "eleven_shared_rows_using_T1": finite_part(common_from_t1, shared_t1),
            "eleven_shared_rows_using_T2": finite_part(calculated, shared_t1),
            "eight_additional_rows_using_T2": finite_part(
                calculated, sorted(masters.keys() - shared_t1.keys())
            ),
        }
        for row in joint["e9_canonical_physical_terms"][saved]:
            for value in row["laurent"]:
                actual = calculated[row["T2_row"]][value["epsilon"]]
                for result, field in zip(actual, ("primary", "alternate")):
                    reference = list(map(Q, value[field]))
                    scale = max(1, *(abs(x) for x in result))
                    residual = (
                        max(abs(x - y) for x, y in zip(result, reference)) / scale
                    )
                    assert residual < Q("1e-38")
                    max_deviation = max(max_deviation, residual)
                    count += 1
    assert count == 380
    match = {p["T2"]: p["T1"] for p in shared["canonical_pairs"]}
    return {
        "schema": "pp-tth.d0409.e9.independent-physical-checks.v1",
        "source_precision": "40 significant digits in the stored Rust convolution",
        "complex_convolutions": count,
        "max_scaled_rounding_difference": float(max_deviation),
        "separate_T1_vs_T2_physical_transport": shared,
        "signed_e9_finite_parts": finite,
        "two_face_signed_master_error_propagation": summed_master_errors(
            ordinary, t1, other, t2, match, joint
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("t2_masters", type=Path)
    parser.add_argument("joint", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.root, args.t2_masters, args.joint), indent=2))
