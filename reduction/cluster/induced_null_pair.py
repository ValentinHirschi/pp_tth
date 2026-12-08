"""Integrate the 714 induced null-pair tensor integrals by Schwinger sources and endpoint primitives."""

from fractions import Fraction
from functools import cache
from math import comb, factorial
from time import perf_counter

import mpmath as mp

from dotted_null_pair_scalars import contour
from evaluate_three_line_sunsets import text_pair
from generic_sector85_daughters import Generic, specialize
from null_pair_four_line import sectors
from null_pair_contiguous_gauss import ContiguousGauss
from sector85_daughters import DaughterExpansion, binom, forms, induced_weights, mask
from sunset_integrals import number

MASKS = (92, 156)
ORDERS = tuple(range(-4, 2))
FIXED_H = Fraction(1562500, 3003289)


def endpoints(sector, chart):
    _, s, t13, _, t23, t24 = chart
    if sector == 92:
        return t24, Fraction(1)
    if sector == 156:
        return t13, s + t13 + t23 - 1
    raise ValueError("expected a null-pair daughter in sector 92 or 156")


def requests():
    data, digest = induced_weights()
    words = {
        sector: sorted(
            tuple(r[0]) for r in data["four_line_induced"] if mask(r[0]) == sector
        )
        for sector in MASKS
    }
    if any(len(rows) != 357 or len(set(rows)) != len(rows) for rows in words.values()):
        raise ValueError("incomplete or duplicate null-pair daughter support")
    return words, digest


class NativeSources(DaughterExpansion):
    symmetric_tail = False

    def __init__(self, sector, chart):
        self.order = sectors()[sector][1]
        u, f, self.labels = forms(self.order, chart)
        z0, z1 = endpoints(sector, chart)
        bare_u = dict.fromkeys([(0, 2), (1, 2), (0, 3), (1, 3), (2, 3)], 1)
        bare_f = {
            (0, 3, 3): 1,
            (1, 3, 3): 1,
            (2, 3, 3): 1,
            (0, 2, 3): 1 - z0,
            (1, 2, 3): 1 - z1,
        }
        for native, expected in ((u, bare_u), (f, bare_f)):
            if {k: v for k, v in native.items() if max(k) < 4} != {
                k: v for k, v in expected.items() if v
            }:
                raise ValueError(
                    "native null-pair Symanzik polynomials disagree with the endpoints"
                )
        super().__init__(self.source_terms(u, f))


class EndpointMoments:
    """Integrals of t^n 2F1(a+2e,b+e;c-e;z0+t(z1-z0)). The integers a,b,c index contiguous functions."""

    def __init__(self, e, z0, z1):
        self.e = e
        self.z = (number(z0), number(z1))
        self.delta = self.z[1] - self.z[0]
        self.banks = [ContiguousGauss(e, z) for z in self.z]
        self.primitive = cache(self.primitive_value)
        self.moment = cache(self.moment_value)

    def gauss_value(self, a, b, c, endpoint):
        return self.banks[endpoint].value(a, b, c)

    def primitive_value(self, a, b, c, n):
        value = 1
        for j in range(1, n + 1):
            value *= (c - self.e - j) / (
                (a + 2 * self.e - j) * (b + self.e - j) * self.delta
            )
        return tuple(value * self.gauss_value(a - n, b - n, c - n, h) for h in (0, 1))

    def moment_value(self, a, b, c, n):
        if not self.delta:
            return self.gauss_value(a, b, c, 0) / (n + 1)
        total = 0
        for j in range(n + 1):
            p0, p1 = self.primitive(a, b, c, j + 1)
            term = p1 - p0 if j == n else p1
            total += (-1) ** j * (factorial(n) // factorial(n - j)) * term
        return total


def node_values(keys, epsilon, zs):
    separation = abs(zs[1] - zs[0]) / max(1, abs(zs[0]), abs(zs[1]))
    lost = max(0, int(mp.ceil(-mp.log10(number(separation))))) if separation else 0
    with mp.extradps(8 + (1 + max(k[3] + k[4] for k in keys)) * lost):
        return _node_values(keys, epsilon, zs)


def _node_values(keys, epsilon, zs):
    fn = EndpointMoments(epsilon, *zs)

    @cache
    def gamma(n, slope):
        return mp.gamma(n + slope * epsilon)

    @cache
    def derivative(delta, j, k):
        return (
            gamma(-delta, 2)
            * binom(3 * epsilon - 2 - delta, j)
            * binom(delta - 2 * epsilon, k)
        )

    @cache
    def weighted(a, b, c, left, right):
        # t is the second null-separated parameter. The first is 1-t.
        return mp.fsum(
            (-1) ** i * comb(left, i) * fn.moment(a, b, c, right + i)
            for i in range(left + 1)
        )

    out = []
    for delta, j, k, left, right, light, heavy in keys:
        a = k - delta
        b = 1 - heavy - delta + j + 2 * k
        c = 2 + j + k
        g1 = light + heavy + delta - j - 2 * k
        g2 = 1 + j + k - light
        prefactor = (
            derivative(delta, j, k)
            * gamma(g1, -1)
            * gamma(g2, -1)
            * gamma(b, 1)
            / gamma(c, -1)
        )
        out.append(prefactor * weighted(a, b, c, left, right))
    return out


def build_symbolic(words):
    sections = {}
    timing = {}
    for sec, rows in words.items():
        start = perf_counter()
        order = sectors()[sec][1]
        basis = Generic(FIXED_H, order, symmetric_tail=False)
        seeded = perf_counter()
        rules = [basis.rule(w) for w in rows]
        composed = perf_counter()
        sections[str(sec)] = {
            "order": list(order),
            "affine_factors": [list(map(str, a)) for a in basis.atoms],
            "rows": [
                [w, [[k, m, str(c)] for k, m, c in row]]
                for w, row in zip(rows, rules, strict=True)
            ],
        }
        timing[str(sec)] = {
            "affine_construction_seconds": seeded - start,
            "symbolic_composition_seconds": composed - seeded,
            "chart_evaluations": 6,
            "affine_factors": len(basis.atoms),
            "symbolic_cells": sum(map(len, rules)),
        }
    return {
        "chart": ["s", "t13", "t14", "t23", "t24"],
        "fixed_h": str(FIXED_H),
        "sectors": sections,
    }, timing


def specialized(table, sec, chart, words):
    if chart[0] != Fraction(table["fixed_h"]) or table["chart"] != [
        "s",
        "t13",
        "t14",
        "t23",
        "t24",
    ]:
        raise ValueError(
            "the five-invariant table has a different mass or coordinate ordering"
        )
    section = table["sectors"][str(sec)]
    if [tuple(w) for w, _ in section["rows"]] != words or tuple(
        section["order"]
    ) != sectors()[sec][1]:
        raise ValueError(
            "symbolic labels or line ordering differ from the requested sector"
        )
    atoms = [tuple(map(Fraction, row)) for row in section["affine_factors"]]
    rules = [
        [(tuple(k), tuple(m), Fraction(c)) for k, m, c in row]
        for _, row in section["rows"]
    ]
    return specialize(atoms, rules, chart[1:])


def evaluate_point(sector, chart, words, table=None, nodes=24, digits=100):
    mp.mp.dps = digits
    start = perf_counter()
    native = NativeSources(sector, chart)
    if table is None:
        rules = [native.rule(w) for w in words]
        specialized_at = perf_counter()
    else:
        rules = specialized(table, sector, chart, words)
        specialized_at = perf_counter()
        if rules != [native.rule(w) for w in words]:
            raise ValueError(
                "fixed-mass specialization differs from native source derivatives"
            )
    ready = perf_counter()
    keys = sorted(set().union(*(r.keys() for r in rules)))
    index = {key: i for i, key in enumerate(keys)}
    matrix = [[(index[k], number(c)) for k, c in r.items()] for r in rules]
    z = endpoints(sector, chart)
    radius = mp.mpf(".00042")
    phases = [mp.expj(2 * mp.pi * (n + mp.mpf(".17")) / nodes) for n in range(nodes)]
    samples = [node_values(keys, radius * q, z) for q in phases]
    integrated = perf_counter()
    jets = [
        [contour(v, phases, radius, n) for n in range(-5, 2)]
        for v in zip(*samples, strict=True)
    ]
    scalar = [
        [mp.fsum(c * jets[i][j] for i, c in row) for j in range(7)] for row in matrix
    ]
    deeper = max(abs(v[0]) for v in scalar)
    if deeper > mp.mpf("1e-38"):
        raise ValueError(("unexpected fifth-order scalar pole", mp.nstr(deeper, 12)))
    result = {
        "z_endpoints": list(map(str, z)),
        "distinct_functions": len(keys),
        "nonzero_cells": sum(map(len, matrix)),
        "words": [
            {"word": w, "laurent": [text_pair(x) for x in v[1:]]}
            for w, v in zip(words, scalar, strict=True)
        ],
    }
    timing = {
        "build_or_specialize_seconds": specialized_at - start,
        "direct_rebuild_comparison_seconds": ready - specialized_at
        if table is not None
        else None,
        "matrix_and_function_evaluation_seconds": integrated - ready,
        "Laurent_and_pack_seconds": perf_counter() - integrated,
        "fifth_order_pole_max": mp.nstr(deeper, 12),
        "total_seconds": perf_counter() - start,
    }
    return result, timing
