"""Check the dotted scalar integrals by reversing the two remaining parameter integrations."""

import argparse
import gzip
import hashlib
import json
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise
from math import comb
from pathlib import Path
from time import perf_counter

import mpmath as mp
from dotted_null_pair_scalars import MASKS, build, evaluate, scalar, weight_parts
from evaluate_massless_five_line import laurent
from evaluate_shared_five_masters import boundary_data, kinematics
from evaluate_three_line_sunsets import POINTS
from fractional_triangle_kernels import gauss_nodes
from shared_triangle_chain import F, read_gzip
from sunset_integrals import number
from verify_three_line_sunsets import relative


@cache
def pair_integral(a, b, u, beta, z0, z1):
    # Integrate t^(b-1) (1-t)^(a-1) [1-beta*z(t)-i0]^(-u) exactly in t.
    left = 1 - beta * z0
    delta = beta * (z1 - z0)
    right = left - delta
    x = delta / left
    moments = []
    for k in range(a + b - 1):
        if abs(x) < mp.mpf(".02"):
            term = mp.mpf(1)
            acc = term / (k + 1)
            for i in range(1, mp.mp.dps + 1):
                term *= (u + i - 1) * x / i
                acc += term / (i + k + 1)
                if abs(term) < mp.eps:
                    break
            moments.append(left ** (-u) * acc)
        else:
            jump = mp.log(abs(right)) - (mp.j * mp.pi if right < 0 else 0)
            total = mp.mpc(0)
            for j in range(k + 1):
                exponent = j + 1 - u
                total += (
                    (-1) ** j
                    * comb(k, j)
                    * left ** (k - j)
                    * (left**exponent - mp.exp(exponent * jump))
                    / exponent
                )
            moments.append(total / delta ** (k + 1))
    return sum((-1) ** j * comb(a - 1, j) * moments[b - 1 + j] for j in range(a))


def euler(a, b, c, z0, z1, e, nodes):
    total = a + b + c
    h = 2 - e
    v = total - h
    u = total + 1 - 2 * h
    if min(v, h - v) <= 0 or z0 >= 1 or u >= 1:
        raise ValueError("Euler control requires integrable beta endpoints and cut")
    norm = (-1) ** (total + 1) * mp.gammaprod([h - a - b, h - c, u], [a, b, c, h - v])
    bounds = [mp.mpf(0), *([1 / z1] if z1 > 1 else []), mp.mpf(1)]
    acc = mp.mpc(0)
    for left, right in pairwise(bounds):
        half = (right - left) / 2
        for x, w in nodes:
            shift = half * x**24
            jac = half * 24 * w * x**23
            for beta in (left + shift, right - shift):
                acc += (
                    jac
                    * beta ** (v - 1)
                    * (1 - beta) ** (h - v - 1)
                    * pair_integral(a, b, u, beta, z0, z1)
                )
    return norm * acc


def explicit_virtualities(m, chart):
    _, s, t13, _, t23, t24 = chart
    return (t24, Q(1)) if m == 92 else (t13, s + t13 + t23 - 1)


def threshold_T1(weights, physical):
    """Check the exact I112 identity against both published T1 boundary transports."""
    start = perf_counter()
    mp.mp.dps = 85
    raw = gzip.decompress(weights.read_bytes())
    doc = json.loads(raw)
    actual, _ = read_gzip(physical)
    if hashlib.sha256(raw).hexdigest() != actual["five_to_four_weights_logical_sha256"]:
        raise ValueError("unexpected projected weights")
    rules = build(doc["four_line_induced"])[92]["rules"]
    (word,) = [rule["word"] for rule in rules if rule["a_b_c"] == [1, 1, 2]]
    (row,) = [r for r in doc["four_line_induced"] if r[0] == word]
    weights_jet = [
        laurent(p, d, 0)
        for p, d in weight_parts(row, doc["epsilon_factors_constant_then_linear"])
    ]
    points = {}
    for name, path in POINTS:
        table = json.loads(path.read_bytes())
        kinematics(table)
        point = actual["points"][name]
        if point["chart"] != table["native_event"]["coordinates"] or actual[
            "scalar_orders"
        ] != list(range(-4, 2)):
            raise ValueError("incompatible endpoint or scalar regulator orders")
        norm = number(1 / (4 * (1 - Q(point["chart"][5]))))
        scalars = {
            tuple(r["word"]): [mp.mpc(*z) for z in r["laurent"]]
            for r in point["scalars"]
        }
        reference = scalars[tuple(word)]
        residual = max(
            abs(jet[index])
            for w, jet in scalars.items()
            for index in (0, 1)
            if index == 0 or w != tuple(word)
        )
        if residual > mp.mpf("1e-37") or abs(reference[1] - norm) > mp.mpf("1e-37"):
            raise ValueError("unexpected scalar triple or quartic pole")
        masters = {r["published_row"]: r["coefficients"] for r in table["canonical"]}
        bounds = {}
        for source in ("s4", "s0"):
            one, e1 = boundary_data(masters[1], source)
            six, e6 = boundary_data(masters[6], source)
            differences = [
                abs(got + norm * (a + 2 * b))
                for got, a, b in zip(reference[1:], one, six, strict=True)
            ]
            errors = [norm * (a + 2 * b) for a, b in zip(e1, e6, strict=True)]
            if any(
                gap > error + mp.mpf("1e-36") * max(1, abs(z))
                for gap, error, z in zip(
                    differences, errors, reference[1:], strict=True
                )
            ):
                raise ValueError(
                    f"T1 threshold identity failed at {name} from {source}"
                )
            bounds[source] = {
                "max_absolute_difference": mp.nstr(max(differences), 12),
                "max_propagated_scalar_error": mp.nstr(max(errors), 12),
            }
        signed = {}
        for i, flavour in enumerate(doc["flavours"]):
            if not point["signed"]:
                continue
            residue = mp.mpc(
                *(number(weights_jet[2 * i + j].get(-1, 0)) for j in range(2))
            )
            gap = abs(residue * norm - mp.mpc(*point["signed"][flavour][0]))
            if gap > mp.mpf("5e-37") * max(1, abs(residue * norm)):
                raise ValueError(f"wrong signed quartic pole in {flavour}")
            signed[flavour] = mp.nstr(gap, 12)
        points[name] = {
            "T1_comparisons": 10,
            "analytic_triple_pole": str(1 / (4 * (1 - Q(point["chart"][5])))),
            "other_scalar_upper_pole_residual": mp.nstr(residual, 12),
            "boundaries": bounds,
            "signed_quartic_absolute_differences": signed,
        }
    return {
        "T1_rows": [1, 6],
        "native_word": word,
        "points": points,
        "seconds_including_inputs": perf_counter() - start,
    }


def physical_controls(weights, physical):
    start = perf_counter()
    mp.mp.dps = 115
    raw = gzip.decompress(weights.read_bytes())
    doc = json.loads(raw)
    digest_in = hashlib.sha256(raw).hexdigest()
    actual, _ = read_gzip(physical)
    if (
        actual["sources"] != doc["sources"]
        or actual["five_to_four_weights_logical_sha256"] != digest_in
    ):
        raise ValueError("different five-to-four weights or fitted graph sources")
    table = build(doc["four_line_induced"])
    direct = json.loads(
        (F / "two-loop-gg-null-pair-four-line-physical.json").read_bytes()
    )
    by_word = {tuple(r[0]): r for r in doc["four_line_induced"] if min(r[0]) >= 0}
    nodes = gauss_nodes(64)
    primaries, old_gaps, laurent_gaps, signed_gaps = [], [], [], []
    for name, point in actual["points"].items():
        chart = tuple(map(Q, point["chart"]))
        if name == "500_GeV" and list(map(str, chart)) != doc["chart"]:
            raise ValueError("archived chart mismatch")
        for m, e in ((m, e) for m in MASKS for e in (Q(-2, 3), Q(-5, 8))):
            za, zb = explicit_virtualities(m, chart)
            z0, z1, reg = map(number, (za, zb, e))
            original = table[m]["z_affine_endpoints"]
            derived = tuple(
                sum(x * y for x, y in zip(v, (Q(1), *chart), strict=True))
                for v in original
            )
            if derived != (za, zb):
                raise ValueError("wrong pair virtualities")
            for rule in table[m]["rules"]:
                args = rule["a_b_c"]
                ref = euler(*args, z0, z1, reg, nodes)
                got = scalar(*args, z0, z1, reg)
                primaries.append(relative(got, ref))
        old = {
            tuple(row["word"]): row["laurent"]
            for row in direct["points"][name]["tensors"]
        }
        src = {tuple(v["word"]): v["laurent"] for v in point["scalars"]}
        for w in src.keys() & old.keys():
            old_gaps.extend(
                relative(mp.mpc(*a), mp.mpc(*b))
                for a, b in zip(src[w][2:5], old[w], strict=True)
            )
        tighter = evaluate(
            table,
            chart,
            by_word if name == "500_GeV" else None,
            doc["epsilon_factors_constant_then_linear"],
            32,
            ".00029",
        )
        for row in tighter["scalars"]:
            laurent_gaps.extend(
                relative(mp.mpc(*a), mp.mpc(*b))
                for a, b in zip(src[tuple(row["word"])], row["laurent"], strict=True)
            )
        for flavour, jet in tighter["signed"].items():
            signed_gaps.extend(
                relative(mp.mpc(*a), mp.mpc(*b))
                for a, b in zip(point["signed"][flavour], jet, strict=True)
            )
    checks = {
        "Euler_quadrature_at_two_regulators_and_two_endpoints": primaries,
        "archived_unit_scalar_orders": old_gaps,
        "refined_scalar_Laurent_orders": laurent_gaps,
        "refined_signed_Laurent_orders": signed_gaps,
    }
    limits = ("2e-17", "1e-33", "1e-30", "1e-30")
    for (_, gaps), bound in zip(checks.items(), limits, strict=True):
        if not gaps or max(gaps) > mp.mpf(bound):
            raise ValueError(
                f"independent integral or Laurent controls failed: {mp.nstr(max(gaps), 10)} vs {bound}"
            )
    return {
        "checks": {
            k: {"comparisons": len(v), "max_scaled_difference": mp.nstr(max(v), 10)}
            for k, v in checks.items()
        },
        "quadrature_order_per_half_interval": 64,
        "Euler_regulators": ["-2/3", "-5/8"],
        "seconds_including_inputs": perf_counter() - start,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("weights", type=Path)
    parser.add_argument("physical", type=Path)
    parser.add_argument(
        "--T1-threshold",
        action="store_true",
        help="compare the on-shell I112 integral and signed leading poles to published masters",
    )
    args = parser.parse_args()
    check = threshold_T1 if args.T1_threshold else physical_controls
    print(json.dumps(check(args.weights, args.physical), indent=2))
