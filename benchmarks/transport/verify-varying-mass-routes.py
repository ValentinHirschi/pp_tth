"""Certify provided real mass-varying gg/qqbar paths with integer Bernstein coefficients.

Inputs are the JSON emitted by certify_mass_routes or a mapping of labels to
paths. All coordinates are exact rational strings [h,s,t13,t14,t23,t24].
"""

import argparse
from collections import defaultdict
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path


def square(v):
    a, b, c, d = v
    cd = c * d
    return (
        (c + d) * (a + b + c + d),
        cd,
        a * b - cd,
        -a * c - cd,
        -a * d - cd,
        -b * c - cd,
        -b * d - cd,
    )


def formal_determinant(matrix):
    n = len(matrix)
    if n == 0:
        return {}
    table = {0: {0: 1}}
    for subset in range(1, 1 << n):
        i = n - subset.bit_count()
        c = defaultdict(int)
        sign = 1
        for j in range(n):
            if not subset & (1 << j):
                continue
            for v, f in enumerate(matrix[i][j]):
                if f == 0:
                    continue
                for word, a in table[subset ^ (1 << j)].items():
                    c[word + (16 ** (v - 1) if v else 0)] += sign * f * a
            sign = -sign
        table[subset] = {w: f for w, f in c.items() if f}
    return table[(1 << n) - 1]


def channel_surfaces(inventory):
    z = (0,) * 7
    s = (0, 0, 1, 0, 0, 0, 0)
    m = (2, 0, 0, 0, 0, 0, 0)
    a, b, c, d = [
        tuple(int(j == 0) - int(j == i) for j in range(7)) for i in range(3, 7)
    ]
    p = (2, 1, -1, -1, -1, -1, -1)
    external = ((z, s, a, b), (s, z, c, d), (a, c, m, p), (b, d, p, m))
    descriptions = {}

    def add(matrix, description):
        poly = formal_determinant(matrix)
        if not any(poly):
            return
        g = math.gcd(*poly.values())
        if poly[min(poly)] < 0:
            g = -g
        key = tuple(sorted((i, v // g) for i, v in poly.items()))
        descriptions.setdefault(key, description)

    add(external, "external four-momentum Gram")
    for family in inventory["diagram_families"]:
        for n in range(1, 1 + len(family["family"]["propagators"])):
            for props in itertools.combinations(family["family"]["propagators"], n):
                x = [p["shift"] for p in props]
                q = [[square([u - v for u, v in zip(i, j)]) for j in x] for i in x]
                masses = [
                    (int(p["mass"] == "top"), int(p["mass"] == "higgs"), 0, 0, 0, 0, 0)
                    for p in props
                ]
                y = [
                    [
                        tuple(
                            a + b - c for a, b, c in zip(masses[i], masses[j], q[i][j])
                        )
                        for i in range(n)
                    ]
                    for j in range(n)
                ]
                gram = [
                    [
                        tuple(a + b - c for a, b, c in zip(q[0][i], q[0][j], q[i][j]))
                        for i in range(1, n)
                    ]
                    for j in range(1, n)
                ]
                add(y, f"{family['diagram_names'][0]} Cayley")
                add(gram, f"{family['diagram_names'][0]} Gram")
    return descriptions


def bernstein(poly, a, delta, denom):
    words = {0: (1,)}

    def monomial(word):
        if word not in words:
            axis = next(i for i in range(6) if (word >> (4 * i)) & 15)
            old = monomial(word - (1 << (4 * axis)))
            row = [0] * (len(old) + 1)
            for i, c in enumerate(old):
                row[i] += a[axis] * c
                row[i + 1] += delta[axis] * c
            words[word] = tuple(row)
        return words[word]

    terms = [(monomial(w), v) for w, v in poly]
    n = max(len(t) for t, _ in terms) - 1
    power = [0] * (n + 1)
    for term, c in terms:
        factor = c * denom ** (n + 1 - len(term))
        for i, v in enumerate(term):
            power[i] += v * factor
    # Multiply every Bernstein coefficient by n! to stay in the integers.
    return [
        sum(
            power[k] * math.comb(i, k) * (math.factorial(n) // math.comb(n, k))
            for k in range(i + 1)
        )
        for i in range(n + 1)
    ]


def certify_bernstein(values, depth=0):
    if min(values) > 0 or max(values) < 0:
        return 1
    if depth >= 20 or values[0] * values[-1] <= 0:
        return 0
    n = len(values) - 1
    # de Casteljau at one half with a common positive scale of 2^n.
    layers = [values]
    for _ in range(n):
        v = layers[-1]
        layers.append([a + b for a, b in zip(v, v[1:])])
    left = [row[0] << (n - k) for k, row in enumerate(layers)]
    right = [row[-1] << (n - k) for k, row in enumerate(layers)][::-1]
    lower = certify_bernstein(left, depth + 1)
    upper = certify_bernstein(right, depth + 1)
    return lower + upper if lower and upper else 0


def physical_endpoint(coords):
    h, s, t13, t14, t23, t24 = coords
    # Energies and longitudinal and transverse momenta are scaled by sqrt(s)
    # in the partonic centre of mass. Products remain rational.
    e3, e4 = (2 - t13 - t23) / 2, (2 - t14 - t24) / 2
    z3, z4 = (t13 - t23) / 2, (t14 - t24) / 2
    tperp = e3**2 - z3**2 - s
    uperp = e4**2 - z4**2 - s
    scalar = (h + 2 - s - t13 - t14 - t23 - t24) / 2
    transverse_dot = e3 * e4 - z3 * z4 - s * scalar
    assert (
        min(h, s, e3, e4, s - e3 - e4, tperp, uperp, tperp * uperp - transverse_dot**2)
        > 0
    )


def segment(surfaces, start, end):
    a, b = (list(map(Fraction, row)) for row in (start, end))
    physical_endpoint(a)
    physical_endpoint(b)
    lcm = math.lcm(*(v.denominator for v in a + b))
    x = [int(lcm * v) for v in a]
    dx = [int(lcm * (v - u)) for u, v in zip(a, b)]
    subdivisions = 1
    for poly, name in surfaces.items():
        bound = certify_bernstein(bernstein(poly, x, dx, lcm))
        if not bound:
            raise ValueError(f"could not certify {name}")
        subdivisions = max(bound, subdivisions)
    return {
        "checked_surfaces": len(surfaces),
        "largest_surface_subdivisions": subdivisions,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nodes", type=Path)
    args = parser.parse_args()
    raw = json.loads(args.nodes.read_bytes())
    paths = raw.get("nodes", raw)
    inv = json.loads(
        (Path(__file__).resolve().parents[1] / "one-loop-families.json").read_bytes()
    )
    output = []
    for chan in ("gg", "qqbar"):
        surfaces = channel_surfaces(inv["channels"][chan]["inventory"])
        for label, points in paths.items():
            sections = [segment(surfaces, a, b) for a, b in zip(points, points[1:])]
            output.append({"channel": chan, "path": label, "segments": sections})
    print(
        json.dumps(
            {
                "schema": "pp-tth-six-invariant-bernstein-check-v1",
                "certificates": output,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
