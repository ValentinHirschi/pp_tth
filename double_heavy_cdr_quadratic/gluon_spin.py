"""External spin contractions from the QCD diagrams in D=4,5,6, embedded in six dimensions."""

import math

import clifford as cl
import form_factors as ff
from quark import mdot
from series import ordered_sum


def vadd(a, b, scale=1):
    return [x + scale * y for x, y in zip(a, b, strict=True)]


def transverse(p, q):
    pq = mdot(p, q)
    basis = []
    for seed in ([0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]):
        v = vadd(vadd(seed, p, -mdot(seed, q) / pq), q, -mdot(seed, p) / pq)
        for e in basis:
            v = vadd(v, e, mdot(v, e))
        norm = -mdot(v, v)
        if norm > 1e-12:
            basis.append([x / math.sqrt(norm) for x in v])
        if len(basis) == 2:
            return basis
    raise ValueError("failed to span the transverse polarizations")


def product(*matrices):
    out = matrices[0]
    for matrix in matrices[1:]:
        out = cl.matmul(out, matrix)
    return out


def contract(point, mt):
    """Return the BB, BJ, JJ and two B/Compton polynomials from direct diagrams.

    J multiplies [T^a,T^b]. The Compton current multiplies {T^a,T^b}.
    The five-dimensional external state sum embeds one extra polarization in
    the six-dimensional spin algebra, keeping Tr(1)=4.
    """
    p, q, top, anti, k = point
    s = 2 * mdot(p, q)
    dim = 6
    identity = cl.identity(8)

    def slash(v):
        return cl.slash(v, dim)

    vs = [p, q, [-x for x in k]]
    minus_anti = [-x for x in anti]

    def propagator(v):
        d = mdot(v, v) - mt * mt
        return cl.madd(slash(v), identity, coeffs=[1 / d, mt / d])

    left = [propagator(vadd(top, v, -1)) for v in vs]
    right = [propagator(vadd(minus_anti, v)) for v in vs]
    tp = cl.madd(slash(top), identity, coeffs=[1, mt])
    tm = cl.madd(slash(anti), identity, coeffs=[1, -mt])
    dt, db = 2 * mdot(top, k) + mdot(k, k), 2 * mdot(anti, k) + mdot(k, k)
    diff = slash(vadd(p, q, -1))
    hp = cl.madd(identity, slash(k), coeffs=[2 * mt, 1])
    hm = cl.madd(identity, slash(k), coeffs=[2 * mt, -1])
    hdiff = cl.madd(product(hp, diff), product(diff, hm), coeffs=[1 / dt, 1 / db])
    basis = [x + [0, 0] for x in transverse(p, q)] + [
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1],
    ]
    pol = [slash(v) for v in basis]
    gram = ((16 / 3, -2 / 3), (-2 / 3, 16 / 3))

    def inner(a, b):
        left_factors = [product(tm, cl.bar(v, dim)) for v in a]
        right_factors = [product(tp, v) for v in b]
        return ordered_sum(
            gram[i][j] * cl.trace_product(r, l)
            for i, l in enumerate(left_factors)
            for j, r in enumerate(right_factors)
        )

    # Each extra Cartesian polarization has unit norm. N=(0,1,2) gives D=(4,5,6).
    elements = {}
    for i, ei in enumerate(pol):
        for j, ej in enumerate(pol):
            jc = cl.mscale((-1 if i == j else 0) / s, hdiff)
            current = [jc, cl.mscale(-1, jc)]
            born = list(current)
            v = [ei, ej, identity]
            for order, (a, b) in enumerate(((0, 1), (1, 0))):
                for l, m, r in ((2, a, b), (a, 2, b), (a, b, 2)):
                    born[order] = cl.madd(
                        born[order], product(v[l], left[l], v[m], right[r], v[r])
                    )
            symmetric = []
            for a, (beam, pol_index) in enumerate(((p, i), (q, j))):
                other = (ej, ei)[a]
                rv = vadd(k, beam, -1)
                r2 = mdot(rv, rv)
                va = cl.madd(
                    pol[pol_index],
                    slash(beam),
                    coeffs=[
                        mdot(beam, rv) / (mt * r2),
                        -mdot(basis[pol_index][:4], rv) / (mt * r2),
                    ],
                )
                # Decompose T^a T^b and T^b T^a into symmetric/antisymmetric parts.
                # Each ordered scalar current contributes half to the anticommutator.
                ma = cl.madd(
                    product(va, right[1 - a], other),
                    product(other, left[1 - a], va),
                    coeffs=[-0.5, -0.5],
                )
                symmetric.append(inner(born, [ma, ma]))
            elements[i, j] = (
                inner(born, born),
                inner(born, current),
                inner(current, current),
                *symmetric,
            )
    poly = {}
    for j, key in enumerate(("BB", "BJ", "JJ", "BS1", "BS2")):
        raw = [
            ordered_sum(v[j] for (a, b), v in elements.items() if a < n and b < n)
            for n in (2, 3, 4)
        ]
        a, b, d = raw
        poly[key] = {0: a, 1: 3 * a - 4 * b + d, 2: 2 * a - 4 * b + 2 * d}
    return poly


def extra_currents(point, mass, mu2, poly, commutator, n_open=256, n_symmetric=64):
    p, q, _, _, k = point
    weights, _ = ff.eval_open_H_weight(2 * mdot(p, q), mu2, mass, n=n_open)
    coeff = []
    for beam in (p, q):
        t = vadd(k, beam, -1)
        fv = ff.eval_Hgg_triangle_FV(mdot(t, t), mdot(k, k), mu2, mass, n=n_symmetric)[
            1
        ]
        coeff.append(fv)
    return {
        "open_H": 2 * poly["BJ"][1] * weights[1],
        "symmetric_closed_H": 2
        * (poly["BS1"][1] * coeff[0] + poly["BS2"][1] * coeff[1]),
        "commutator_closed_H": commutator,
    }
