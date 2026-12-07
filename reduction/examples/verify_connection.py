"""Prove the curvature identities of an exported coefficient map with Singular."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
import os
from pathlib import Path
import re
import subprocess
import time


def polynomial(terms, variables):
    result = []
    for term in terms:
        powers = term["powers"]
        if len(powers) != len(variables) or any(type(n) is not int or n < 0 for n in powers):
            raise ValueError("Invalid exponent vector")
        coefficient = Fraction(term["coefficient"])
        if coefficient:
            factors = [f"({coefficient})"]
            factors.extend(f"{var}^{n}" for var, n in zip(variables, powers) if n)
            result.append("*".join(factors))
    return "+".join(result) or "0"


def make_script(artifact):
    if artifact["schema"] != "pp-tth-rational-map-v1":
        raise ValueError("Expected an exported rational map")
    variables = artifact["variables"]
    if len(set(variables)) != len(variables) or any(
        not re.fullmatch(r"[a-z][a-z0-9]*", var) for var in variables
    ):
        raise ValueError("Invalid polynomial variables")
    code = [f"ring R=0,({','.join(variables)}),dp;"]
    entries, denominators, axes, basis = {}, {}, [], []
    for index, entry in enumerate(artifact["coefficients"]):
        match = re.fullmatch(r"d([01]+)_d([a-z][a-z0-9]*)_from_([01]+)", entry["label"])
        if match is None:
            raise ValueError(f"Invalid connection label {entry['label']}")
        row, axis, col = match.groups()
        if axis not in axes:
            axes.append(axis)
        if row not in basis:
            basis.append(row)
        key = (axis, row, col)
        if key in entries or axis not in variables:
            raise ValueError(f"Invalid connection entry {key}")
        num = polynomial(entry["numerator"], variables)
        den = polynomial(entry["denominator"], variables)
        if den == "0":
            raise ValueError(f"Zero denominator for {key}")
        if den not in denominators:
            name = f"q{len(denominators)}"
            denominators[den] = name
            code.append(f"poly {name}={den};")
            code.append(f'if ({name}==0) {{ print("ZERO DENOMINATOR {index}"); quit; }}')
        name = None
        if num != "0":
            name = f"n{index}"
            code.append(f"poly {name}={num};")
        entries[key] = (name, denominators[den])
    if len(axes) < 2 or set(entries) != set(product(axes, basis, basis)):
        raise ValueError("Incomplete connection matrices")

    code.append("poly residue;")
    counts = {}
    for x, y in combinations(axes, 2):
        counts[f"{x},{y}"] = 0
        for row, col in product(basis, repeat=2):
            terms = []
            # d_x A_y - d_y A_x + A_y A_x - A_x A_y.
            for u, v, sign in [(x, y, "+"), (y, x, "-")]:
                n, q = entries[v, row, col]
                if n:
                    derivative = f"(diff({n},{u})*{q}-{n}*diff({q},{u}))"
                    terms.append((sign, derivative, Counter([q, q])))
                for middle in basis:
                    n1, q1 = entries[v, row, middle]
                    n2, q2 = entries[u, middle, col]
                    if n1 and n2:
                        terms.append((sign, f"({n1}*{n2})", Counter([q1, q2])))
            # A product of the distinct printed denominators, raised to their
            # largest required powers, clears every term even when not minimal.
            common = Counter()
            for _, _, factors in terms:
                common |= factors
            expression = "0"
            for sign, numerator, factors in terms:
                extra = [f"{q}^{power}" for q, power in (common - factors).items()]
                expression += sign + "*".join([numerator, *extra])
            code.append(f"residue={expression};")
            code.append(f'if (residue!=0) {{ print("NONZERO {x},{y} {row},{col}"); quit; }}')
            counts[f"{x},{y}"] += 1
    code.extend(['print("EXACT_CURVATURE_CHECK_COMPLETE");', "quit;"])
    return "\n".join(code), basis, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("map", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = args.map.read_bytes()
    script, basis, counts = make_script(json.loads(data))
    singular = os.environ.get("SINGULAR", "Singular")
    version = subprocess.check_output([singular, "--version"], text=True).splitlines()[0]
    start = time.perf_counter()
    run = subprocess.run(
        [singular, "-q"], input=script, capture_output=True, text=True, check=True
    )
    elapsed = time.perf_counter() - start
    if run.stdout.strip() != "EXACT_CURVATURE_CHECK_COMPLETE" or run.stderr.strip():
        raise SystemExit(f"Exact curvature verification failed\n{run.stdout}\n{run.stderr}")
    record = {
        "schema": "pp-tth-exact-connection-curvature-v1",
        "map": args.map.name,
        "map_sha256": sha256(data).hexdigest(),
        "singular": version,
        "method": "formal quotient derivatives and matrix commutators, with denominators "
        "cleared exactly in the multivariate polynomial ring over Q",
        "basis": basis,
        "entries_proved_zero_per_axis_pair": counts,
        "entries_proved_zero": sum(counts.values()),
        "ibp_probes": 0,
        "singular_wall_seconds": elapsed,
    }
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    print(f"Proved {sum(counts.values())} exact polynomial identities in {elapsed:.3f} s")


if __name__ == "__main__":
    main()
