#!/usr/bin/env python3
"""Physical events for a list of whole calls: flat in phase space, energies even in the logarithm.

    events.py NUMBER --seed 1 --energies 500 1000 > EVENTS.tsv

Each line: name, then (p1+p2)^2, (p1-t)^2, (p1-tbar)^2, (p2-t)^2, (p2-tbar)^2 over m_t^2 as fractions.
Only events with both squared masses top-Higgs below 9 m_t^2 (the library knows no others).
"""
import argparse
import math
import random
from fractions import Fraction

MT, MH2 = 173.3, (125.0 / 173.3) ** 2
LARGEST = 8.8


def shape(invariants):
    """Squared masses of both pairs top-Higgs, and the cosine between top and antitop across the beam."""
    s, t13, t14, t23, t24 = map(float, invariants)
    w = math.sqrt(s)
    e3, e4 = (2 - t13 - t23) / (2 * w), (2 - t14 - t24) / (2 * w)
    z3, z4 = (t13 - t23) / (2 * w), (t14 - t24) / (2 * w)
    across = [e * e - 1 - z * z for e, z in ((e3, z3), (e4, z4))]
    if min(across) <= 0 or w - e3 - e4 <= 0:
        return None
    higgs = (w - e3 - e4) ** 2 - MH2
    cosine = (higgs - (e3 * e3 - 1) - (e4 * e4 - 1) - 2 * z3 * z4) / (2 * math.sqrt(across[0] * across[1]))
    return s - 2 * w * e4 + 1, s - 2 * w * e3 + 1, cosine


def physical(invariants):
    found = shape(invariants)
    return found is not None and abs(found[2]) < 1


def event(draw, energy):
    """One event at an energy, uniform in both squared masses of the plane and in the directions."""
    s = (energy / MT) ** 2
    w, mh = math.sqrt(s), math.sqrt(MH2)
    while True:
        s35 = draw.uniform((1 + mh) ** 2, (w - 1) ** 2)
        s45 = draw.uniform((1 + mh) ** 2, (w - 1) ** 2)
        e3, e4 = (s + 1 - s45) / (2 * w), (s + 1 - s35) / (2 * w)
        if min(e3, e4) < 1 or w - e3 - e4 < mh:
            continue
        p3, p4 = math.sqrt(e3 * e3 - 1), math.sqrt(e4 * e4 - 1)
        between = ((w - e3 - e4) ** 2 - MH2 - p3 * p3 - p4 * p4) / (2 * p3 * p4)
        if abs(between) >= 1:
            continue
        c, around = draw.uniform(-1, 1), draw.uniform(0, 2 * math.pi)
        z3 = p3 * c
        z4 = p4 * (c * between + math.sqrt((1 - c * c) * (1 - between * between)) * math.cos(around))
        values = [s] + [1 - w * (e - sign * z) for sign in (1, -1) for e, z in ((e3, z3), (e4, z4))]
        rounded = [Fraction(round(1000 * x), 1000) for x in values]
        # Rounding can move an event that lies almost in a plane with the beam out of the region.
        if physical(rounded):
            return rounded


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("number", type=int)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--energies", type=float, nargs=2, default=(500.0, 1000.0), help="GeV")
    parser.add_argument("--name", default="R")
    options = parser.parse_args()
    draw = random.Random(options.seed)
    low, high = map(math.log, options.energies)
    found = 0
    while found < options.number:
        invariants = event(draw, math.exp(draw.uniform(low, high)))
        if max(shape(invariants)[:2]) > LARGEST:
            continue
        found += 1
        print(f"{options.name}{options.seed}-{found:04d}", *invariants, sep="\t")


if __name__ == "__main__":
    main()
