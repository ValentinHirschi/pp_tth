"""Recompute all 309 complex Laurent kernels at the archived D0934/id event from its native routing."""

import argparse
import json
import math
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import factorised as f
import moments
from replay import read_pinned

RULES = {"production": {3: (80, 2.4), 4: (60, 9.6)}, "alternative": {3: (60, 1.2), 4: (45, 4.8)}}
ORDERS = range(-4, 1)


def moment_key(lines, x_indices, j):
    return tuple(x_indices.count(i) for i in range(len(lines))), j + 2 - len(lines)


def massive_jet(lines, indices, j, table):
    n = len(lines)
    prefactor = f.j_scale(
        f.j_mul(f.j_mul(f.j_gamma(j + 2, -1), f.j_gamma(n - j - 2, 1)), f.j_inv(f.j_gamma(2, -1))),
        (-1) ** (n + j),
    )
    values = table[moment_key(lines, indices, j)]
    expansion = [(-1) ** k * mp.mpc(complex(value)) / math.factorial(k) for k, value in enumerate(values)]
    return f.j_mul(prefactor, f.j_trim(0, expansion))


def scalar_check(lines, gram, table, archived, driver):
    """OneLOop accepts squared external invariants and squared line masses in cyclic order."""
    n = len(lines)
    pairs = [(0, 1), (1, 2), (2, 0)] if n == 3 else [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]
    invariants = []
    for i, j in pairs:
        shift = tuple(a - b for a, b in zip(lines[i][0], lines[j][0], strict=True))
        invariants.append(f.gdot(shift, shift, gram))
    masses = [m2 for _, m2 in lines]
    key = tuple(map(str, invariants)), tuple(map(str, masses))
    record = archived[key]
    published = complex(*record["olo_eps0"])
    if driver:
        command = (
            ("C" if n == 3 else "D") + " " + " ".join(f"{float(x):.21g}" for x in [*invariants, *masses])
        )
        proc = subprocess.run([driver], input=command + "\n", text=True, capture_output=True, check=True)
        (values,) = [line.split()[1:] for line in proc.stdout.splitlines() if line.startswith("R ")]
        real, imag, *poles = map(float, values)
        reference = complex(real, imag)
        if abs(reference - published) > 1e-13 * abs(published) or any(abs(p) > 1e-25 for p in poles):
            raise ValueError("External OneLOop finite value or poles differ from the archived control")
    else:
        reference = published
    value = (-1) ** n * math.factorial(n - 3) * table[(0,) * n, 2 - n][0]
    return {
        "mask": record["mask"],
        "numerical_scalar_eps0": [float(value.real), float(value.imag)],
        "OneLOop_scalar_eps0": [reference.real, reference.imag],
        "relative_difference": float(abs(value - reference) / abs(reference)),
    }


def run(rule, driver=None, output=None):
    mp.mp.dps = 50
    fixture = read_pinned("fixture.json.gz")
    oracle = read_pinned("physics-checks.json.gz")
    archived = {(tuple(r["invariants"]), tuple(r["masses_sq"])): r for r in oracle["oneloop_scalar_eps0"]}
    gram = f.gram_from_chart(fixture["kinematic_chart"])
    props, functions = f.load_d0934_chart(gram)
    keys = defaultdict(set)
    tensors = []
    for row in fixture["requests"]:
        if row["target"] != "D0934/id" or max(row["word"]) != 1:
            raise ValueError("Unsupported routing or repeated denominator")
        loops, terms = f.word_tensor_terms(props, functions, row["word"], gram)
        loops = tuple(tuple(lines) for lines in loops)
        (massive,) = [i for i, lines in enumerate(loops) if any(m2 for _, m2 in lines)]
        lines = loops[massive]
        keys[lines].add(((0,) * len(lines), 2 - len(lines)))
        for term in terms:
            keys[lines].add(moment_key(lines, term[massive], term[2 + massive]))
        tensors.append((row, loops, terms))
    tables = {}
    scalars = []
    for lines, selected in keys.items():
        tables[lines] = moments.integrate(lines, gram, f.gdot, selected, *RULES[rule][len(lines)])
        scalars.append(scalar_check(lines, gram, tables[lines], archived, driver))
    if len(scalars) != 5 or (
        rule == "production" and max(r["relative_difference"] for r in scalars) > 1e-11
    ):
        raise ValueError("Massive scalar geometry or physical-sheet comparison failed")
    caches = defaultdict(dict)

    def factor_jet(lines, indices, j, G, abs_sign, cache):
        if lines not in tables:
            return f.one_loop_factor_jet(lines, indices, j, G, abs_sign, cache)
        key = indices, j
        if key not in cache:
            cache[key] = massive_jet(lines, indices, j, tables[lines])
        return cache[key]

    by_mask = defaultdict(float)
    worst = None
    new_rows = []
    for row, loops, terms in tensors:
        jet = f.contract_tensor_terms(
            loops, terms, gram, [caches[lines] for lines in loops], (-1, -1), factor_jet
        )
        ref = {
            int(o): mp.mpc(f.scaled_value(z[0]), f.scaled_value(z[1])) for o, z in row["kernel"].items()
        }
        scale = max(abs(v) for v in ref.values())
        values = {o: f.j_get(jet, o) for o in ORDERS}
        error = float(max(abs(values[o] - ref.get(o, 0)) for o in ORDERS) / scale)
        if not math.isfinite(error):
            raise ValueError(f"Non-finite difference on {row['word']}")
        by_mask[row["mask"]] = max(by_mask[row["mask"]], error)
        if worst is None or error > worst["scaled_difference"]:
            worst = {"mask": row["mask"], "word": row["word"], "scaled_difference": error}
        if output:
            new_rows.append(
                {
                    "target": row["target"],
                    "word": row["word"],
                    "kernel": {o: [mp.nstr(z.real, 45), mp.nstr(z.imag, 45)] for o, z in values.items()},
                }
            )
    # Regression tolerances on this event. Changing the rule measures quadrature sensitivity.
    tolerance = 1e-11 if rule == "production" else 3e-8
    if len(tensors) != 309 or len(by_mask) != 10 or worst["scaled_difference"] > tolerance:
        raise ValueError(f"Kernel inventory or comparison failed: {worst}")
    if output:
        with output.open("x") as stream:
            json.dump(
                {"chart": fixture["kinematic_chart"], "rule": rule, "requests": new_rows},
                stream,
                indent=1,
            )
            stream.write("\n")
    return {
        "rule": rule,
        "requests": len(tensors),
        "orders_compared": list(ORDERS),
        "max_scaled_difference_by_mask": dict(by_mask),
        "worst": worst,
        "massive_scalar_comparison": scalars,
        "fresh_OneLOop": bool(driver),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rule", choices=RULES, default="production")
    parser.add_argument(
        "--oneloop-driver", type=Path, help="compiled olo_driver.f90 using OneLOop 3.6 quad precision"
    )
    parser.add_argument(
        "--output", type=Path, help="fresh JSON path for independently assembled complex coefficients"
    )
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.rule, args.oneloop_driver.resolve() if args.oneloop_driver else None, args.output),
            indent=2,
        )
    )
