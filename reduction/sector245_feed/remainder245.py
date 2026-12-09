"""Rebuild the proper-row remainder at three field points without reducing any daughter."""

import argparse
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut245 import NATIVE, UNIT, Plan, load, value
from pack import dump
from source245 import FLAVOURS, Source
from triangle import mask

PRIME = 1210039931
EPS = (13, 1234567, 98765431)
KINDS = ("total", "induced")
LABELS = [f"{f}-{c}-{part}" for f in FLAVOURS for c in KINDS for part in ("Re", "Im")]


def remainder(plan, signed, x):
    p = PRIME
    piv, history = plan.echelon(x, p, track=True)
    cut = plan.kernels(x, p, pivots=piv).physical
    if any(set(r) != plan.targets for r in signed.values()):
        raise ValueError("Wrong 245 source-word set")
    lower_rows = [
        [(w, (value(a, p) + x * value(b, p)) % p) for w, a, b in row]
        for row in plan.lower_rows
    ]
    mu = {w: value(a, p) for w, a in plan.mu.items()}
    result = {}
    for f in FLAVOURS:
        for i in range(4):
            label = f"{f}-{KINDS[i // 2]}-{('Re', 'Im')[i % 2]}"
            weights = signed[f]
            alpha, beta = (
                sum(v[i] * cut[w][j] for w, v in weights.items()) % p for j in (0, 1)
            )
            row = Counter({plan.index[w]: v[i] for w, v in weights.items()})
            row[plan.index[UNIT]] -= alpha
            lower = Counter()
            for w, a in mu.items():
                if mask(w) == NATIVE:
                    row[plan.index[w]] -= beta * a
                else:
                    lower[w] -= beta * a
            # The transposed substitutions below express the projected source as a
            # sum of original IBP equations. Their proper terms are only spectators.
            factors = Counter()
            for lead, terms in sorted(piv.items(), reverse=True):
                a = row.pop(lead, 0) % p
                if a:
                    factors[lead] -= a
                    for k, z in terms:
                        row[k] -= a * z
            if any(a % p for a in row.values()):
                raise ValueError(f"Nonzero 245 remainder in {label}")
            for (lead, inv, used), proper in zip(
                reversed(history), reversed(lower_rows), strict=True
            ):
                a = factors.pop(lead, 0) * inv % p
                if a:
                    for k, z in used:
                        factors[k] -= a * z
                    for w, z in proper:
                        lower[w] += a * z
            if factors:
                raise ValueError("Incomplete original IBP coefficients")
            result[label] = {w: a % p for w, a in lower.items() if a % p}
    return result


def certificate(samples):
    labels = sorted({w for s in samples for r in s.values() for w in r})
    rows = [[s[label].get(w, 0) for w in labels] for s in samples for label in LABELS]
    if any(mask(w) & NATIVE != mask(w) or mask(w) == NATIVE for w in labels):
        raise ValueError("A proper-remainder label is outside the 245 lower sectors")
    return {
        "prime": PRIME,
        "epsilon": list(EPS),
        "components": LABELS,
        "words": labels,
        "values": rows,
    }


def build(output, source=None):
    source = Source() if source is None else source
    inputs = [source.daughters(x, PRIME) for x in EPS]
    packet = load("plans.json.gz")
    for name in ("default", "alternate"):
        plan = Plan(packet, name)
        cert = certificate(
            [remainder(plan, terms, x) for x, terms in zip(EPS, inputs, strict=True)]
        )
        out = output / f"lower-{name}.json.gz"
        dump(out, cert)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    build(args.output_dir)
