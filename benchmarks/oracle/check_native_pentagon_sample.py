"""Compare the independent regulator node with the 32-node native grid and COLLIER."""

import argparse
import json
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]


def decimal(value):
    q = Fraction(value)
    return Decimal(q.numerator) / Decimal(q.denominator)


def interpolate(rows, component):
    # Multiply by epsilon^2 before Newton interpolation, then convert to powers of epsilon.
    xs = [decimal(row["epsilon"]) for row in rows]
    coefficients = [x * x * Decimal(row["values"][0][component]) for x, row in zip(xs, rows)]
    for order in range(1, len(xs)):
        for i in reversed(range(order, len(xs))):
            coefficients[i] = (coefficients[i] - coefficients[i - 1]) / (xs[i] - xs[i - order])
    powers = [coefficients[-1]]
    for i in reversed(range(len(xs) - 1)):
        powers = [coefficients[i] - xs[i] * powers[0],
                  *(powers[k - 1] - xs[i] * powers[k] for k in range(1, len(powers))), powers[-1]]
    return powers


def polynomial(powers, x):
    value = Decimal(0)
    for a in reversed(powers):
        value = value * x + a
    return value


def norm(values):
    return sum(v * v for v in values).sqrt()


def symbolic_interval(a, b):
    q = [i - j for i, j in zip(a, b)]
    coefficients = []
    for unit in range(7):
        m, h, s, t, u, v, w = [int(k == unit) for k in range(7)]
        ttbar = 2 * m + h - s - t - u - v - w
        twice_gram = [[0, s, m - t, m - u], [s, 0, m - v, m - w],
                      [m - t, m - v, 2 * m, ttbar], [m - u, m - w, ttbar, 2 * m]]
        numerator = sum(q[i] * q[j] * twice_gram[i][j] for i in range(4) for j in range(4))
        coefficients.append(numerator // 2)
    return coefficients


def physical_family(node):
    inventory = json.loads((BENCH / "one-loop-families.json").read_bytes())
    parent = node["parent"]
    family = next(f for f in inventory["channels"]["gg"]["inventory"]["diagram_families"] if "D061" in f["diagram_names"])
    props = family["family"]["propagators"]
    for order in permutations(props):
        if [p["mass"] for p in order] != parent["masses"]:
            continue
        intervals = [symbolic_interval(a["shift"], b["shift"]) for a, b in combinations(order, 2)]
        if intervals == parent["intervals"]:
            return props
    raise ValueError("the sampled parent differs from D061 as a function of the external invariants")


def collier_coefficients(node, props, executable):
    import numpy as np
    sys.path.insert(0, str(BENCH / "renormalization"))
    from boosted_evanescent_tensors import run_collier

    kin = node["invariants_mt2_mh2_s_t13_t14_t23_t24"]
    events = json.loads((BENCH / "one-loop-probes.json").read_bytes())["ttH_MadLoop"]["runs"]
    event = next(r for r in events if r["id"] == node["event"])
    header = {"h": kin[1], "chart": kin[2:], "momenta": np.array(event["momenta_E_px_py_pz_GeV"], dtype=float) / 173.3}
    key = tuple((p["mass"], tuple(p["shift"])) for p in sorted(props, key=lambda p: (any(p["shift"]), p["mass"], p["shift"])))
    groups = {key: {"rank": 0, "graphs": ["D061"]}}
    out = {}
    for name, mode in (("DD", 2), ("COLI", 1)):
        result = run_collier(executable, groups, header, mode=mode)
        a, b, c = result[0]["C", (0, 0, 0, 0)]
        gamma = float(np.euler_gamma)
        raw = [a, b - gamma * a, c - gamma * b + gamma**2 * a / 2]
        out[name] = [[float(z.real), float(z.imag)] for z in raw]
    return out


def check(measurement, executable):
    grid = measurement["initial"]
    node = measurement["refined"]
    rows = grid["base_grid"]
    index = node["node"] - 1
    if (not 0 <= index < 36 or node["target"] != [1] * 5 or node["grid_size"] != 36
            or Fraction(node["epsilon"]) != Fraction((index // 2 + 1) * (-1)**index, 180000)):
        raise ValueError("the diagnostic requires a refined D061 unit-pentagon node")
    if len(rows) != 32:
        raise ValueError("missing base samples")
    for i, row in enumerate(rows):
        expected = Fraction((i // 2 + 1) * (-1)**i, 16000)
        if Fraction(row["epsilon"]) != expected or row["n"] != i + 1 or len(row["values"]) != 1:
            raise ValueError("wrong grid, node order or scalar multiplicity")
    seen = set()
    for replay in grid["retry_checked_nodes"]:
        if replay["n"] in seen or not 1 <= replay["n"] <= len(rows):
            raise ValueError("invalid repeated base-grid node")
        seen.add(replay["n"])
        reference = rows[replay["n"] - 1]
        if replay["key"] == reference["key"] or replay["payload_blake3"] != reference["payload_blake3"]:
            raise ValueError("base-grid cache comparison failed")
    props = physical_family(node)
    fitted = [interpolate(rows, j) for j in range(2)]
    epsilon = decimal(node["epsilon"])
    prediction = [polynomial(fit, epsilon) / epsilon**2 for fit in fitted]
    measured = [Decimal(x) for x in node["value"]]
    difference = norm([a - b for a, b in zip(measured, prediction)])
    relative = difference / max(Decimal(1), norm(measured))
    if relative > Decimal(10) ** -node["fit_digits"]:
        raise ValueError("the independent regulator node exceeds the requested fit precision")
    holdouts = measurement.get("refined_checkpoints")
    extra = {}
    if holdouts:
        if holdouts["system_key"] != grid["system_key"] or holdouts["max_steps"] != grid["retry_max_proposals"]:
            raise ValueError("refined checkpoints belong to a different flow")
        residuals_by_node = []
        for k, row in enumerate(holdouts["rows"]):
            at = Fraction((k // 2 + 1) * (-1)**k, 180000)
            if k >= node["grid_size"] or row["n"] != k + 1 or Fraction(row["epsilon"]) != at or len(row["values"]) != 1:
                raise ValueError("invalid production refinement sequence")
            x = decimal(at)
            value = [Decimal(v) for v in row["values"][0]]
            if k == index and value != measured:
                raise ValueError("standalone and production sample values differ")
            gap = norm([polynomial(f, x) / x**2 - a for f, a in zip(fitted, value, strict=True)])
            residuals_by_node.append(gap / max(Decimal(1), norm(value)))
        if max(residuals_by_node) > Decimal(10) ** -node["fit_digits"]:
            raise ValueError("a production refinement exceeds the requested fit precision")
        extra = {"refined_checkpoint_count": len(residuals_by_node),
                 "max_relative_refined_difference": str(max(residuals_by_node))}
        if len(holdouts["rows"]) >= 5:
            # The first four regular coefficients of epsilon² I give poles through epsilon¹.
            fine = [interpolate(holdouts["rows"], j) for j in range(2)]
            extra["refined_laurent_minus_two_to_one"] = [
                [str(fine[0][i]), str(fine[1][i])] for i in range(4)
            ]
            extra["absolute_base_refined_laurent_differences"] = [
                str(norm([fine[j][i] - fitted[j][i] for j in range(2)])) for i in range(4)
            ]
    independent = collier_coefficients(node, props, executable) if executable else measurement["collier_raw_laurent"]
    if set(independent) != {"DD", "COLI"}:
        raise ValueError("both scalar algorithms are required")
    laurent = [complex(float(fitted[0][k]), float(fitted[1][k])) for k in range(3)]
    residuals = {name: [abs(a - complex(*b)) for a, b in zip(laurent, coeffs, strict=True)] for name, coeffs in independent.items()}
    if max(v for row in residuals.values() for v in row) > 2e-12:
        raise ValueError("the independent scalar poles or finite term differ")
    return {
        "base_samples": len(rows), "identical_base_payloads_on_retry": len(grid["retry_checked_nodes"]),
        "independent_node_epsilon": node["epsilon"], "base_grid_prediction": list(map(str, prediction)),
        "absolute_difference": str(difference), "relative_difference": str(relative),
        "raw_initial_grid_laurent_minus_two_to_zero": [[z.real, z.imag] for z in laurent],
        "collier_raw_laurent": independent, "collier_absolute_differences": residuals,
        **extra,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurement", type=Path)
    parser.add_argument("--sample", type=Path, help="check fresh gg_amf_refinement output against the archived initial grid")
    parser.add_argument("--collier", type=Path, help="execute the native COLLIER tensor driver in each backend")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 145
        measurement = json.loads(args.measurement.read_bytes())
        if args.sample:
            measurement["refined"] = json.loads(args.sample.read_bytes())
        result = check(measurement, args.collier)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
