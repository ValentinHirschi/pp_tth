"""Independent signed positive-order scalar integrals at a physical ttH point.

Use the masses, propagator intervals and external invariants of an ordered
bank. No scalar value from the bank is used. All triangles and dimension-
shifted boxes are evaluated on the Feynman sheet, with on-shell singular
triangle pinches treated analytically. Integration uses primary projective
sectors with optional ordered-parameter subdivisions.
"""
import argparse
import itertools
import json
import math
from fractions import Fraction
from functools import cache
from pathlib import Path

import mpmath as mp
import numpy as np


def geometries(bank):
    point = bank["point"]
    invariants = [Fraction(1), Fraction(point["h"]), *map(Fraction, point["coordinates"])]
    result = []
    for key in bank["masters"]:
        masses = tuple(int(m == "top") for m in key["masses"])
        intervals = tuple(sum(a*b for a, b in zip(invariants, row)) for row in key["intervals"])
        result.append((masses, intervals))
    return result


def distance_matrix(masses, intervals):
    dist = [[0 for _ in masses] for _ in masses]
    for (i, j), value in zip(itertools.combinations(range(len(masses)), 2), intervals):
        dist[i][j] = dist[j][i] = value
    return dist


def canonical(masses, dist, kept):
    def relabel(order):
        return (tuple(masses[i] for i in order),
                tuple(dist[i][j] for i, j in itertools.combinations(order, 2)))

    return min(map(relabel, itertools.permutations(kept)))


def cayley(masses, intervals):
    dist = distance_matrix(masses, intervals)
    return np.array([[m+v-float(dist[i][j]) for j, v in enumerate(masses)]
                     for i, m in enumerate(masses)])


@cache
def legendre(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return (1+x)/2, w/2


def grid_blocks(dim, order, block=8192):
    nodes, weights = legendre(order)
    for start in range(0, order**dim, block):
        idx = np.arange(start, min(start+block, order**dim))
        multi = np.array(np.unravel_index(idx, (order,)*dim)).T
        yield nodes[multi], np.prod(weights[multi], axis=1)


def quadrature(matrix, dimension, order, height, endpoint_power, subdivide):
    n = len(matrix)
    exponent = n-dimension//2
    psi = sum(1/j for j in range(1, exponent))-float(mp.euler)
    if exponent < 1:
        raise ValueError("convergent integration requires a positive Symanzik exponent")
    scale = np.max(abs(matrix))
    result = np.zeros(2, complex)
    dim = n-1
    for u, weight in grid_blocks(dim, order):
        y = u**endpoint_power/(u**endpoint_power+(1-u)**endpoint_power)
        base_weight = weight*np.prod(endpoint_power*y*(1-y)/(u*(1-u)), axis=1)
        for primary in range(n):
            axes = [j for j in range(n) if j != primary]
            permutations = itertools.permutations(axes) if subdivide else (axes,)
            for axes_order in permutations:
                t = np.cumprod(y, axis=1) if subdivide else y
                jac_sector = np.prod(t[:, :-1], axis=1) if subdivide else 1.
                x = np.ones((len(y), n))
                x[:, axes_order] = t
                gradient = (x @ matrix)[:, axes_order]
                submatrix = matrix[np.ix_(axes_order, axes_order)]
                vanishing = t*(1-t)
                z = x.astype(complex)
                z[:, axes_order] -= 1j*(height/scale)*vanishing*gradient
                f = np.einsum("ij,ij->i", z @ matrix, z)/2
                if np.max(f.imag) > 1e-11:
                    raise ValueError("positive imaginary part on the physical contour")
                big_u = z.sum(axis=1)
                differential = vanishing[:, :, None]*submatrix[None, :, :]
                diagonal = np.arange(dim)
                differential[:, diagonal, diagonal] += (1-2*t)*gradient
                jac = np.linalg.det(np.eye(dim)[None, :, :]-1j*(height/scale)*differential)
                integrand = ((-1)**n*math.factorial(exponent-1)*jac
                             * big_u**(n-dimension)/f**exponent)
                measure = base_weight*jac_sector
                result[0] += np.dot(measure, integrand)
                result[1] += np.dot(measure, integrand*(psi+2*np.log(big_u)-np.log(f)))
    return result


def is_singular(masses, intervals):
    return ((masses == (0, 0, 0) and intervals[:2] == (0, 0))
            or (masses == (0, 0, 1) and intervals[0] == 0)
            or (masses == (0, 1, 1) and intervals[:2] == (1, 1)))


@cache
def singular_triangle(masses, intervals):
    """Physical d=4-2epsilon triangle from its one-dimensional beta integral."""
    with mp.workdps(80):
        s, t, u = [mp.mpf(v.numerator)/v.denominator for v in intervals]
        iprescription = mp.mpc(0, "1e-75")

        def value(eps):
            if masses == (0, 0, 0):
                return (-mp.gamma(1+eps)*(-u-iprescription)**(-1-eps)
                        * mp.gamma(-eps)**2/mp.gamma(1-2*eps))
            if masses == (0, 0, 1) and s == 0:
                def moment(v):
                    if v == 1:
                        return -1/(2*eps)
                    a = 1-v-iprescription
                    return -a**(-eps)*mp.hyp2f1(eps, -eps, 1-eps, -v/a)/eps

                return -mp.gamma(1+eps)*(moment(t)-moment(u))/(eps*(t-u))
            if masses == (0, 1, 1) and s == t == 1:
                a = 1-u/4-iprescription
                return (mp.gamma(1+eps)/(2*eps)*a**(-1-eps)
                        * mp.hyp2f1(mp.mpf(".5"), 1+eps, mp.mpf("1.5"), -u/(4*a)))
            raise ValueError("unknown divergent triangle")

        step = mp.mpf("1e-5")
        sites = [-4, -3, -2, -1, 1, 2, 3, 4]
        vandermonde = mp.matrix([[mp.mpf(i)**k for k in range(len(sites))] for i in sites])
        values = mp.matrix([(i*step)**2*value(i*step) for i in sites])
        fit = mp.lu_solve(vandermonde, values)
        return np.array([complex(fit[k]/step**k) for k in range(4)])


@cache
def triangle(masses, intervals, order, subdivide):
    if is_singular(masses, intervals):
        return singular_triangle(masses, intervals)
    positive = quadrature(cayley(masses, intervals), 4, order, 2.5, 2.5, subdivide)
    return np.array([0j, 0j, *positive])


def values(geometry, order3, order4, subdivide):
    masses, intervals = geometry
    dist = distance_matrix(masses, intervals)
    n = len(masses)
    if n == 3:
        return triangle(*canonical(masses, dist, range(n)), order3, subdivide)
    if n != 4:
        raise ValueError("expected a triangle or a box")
    matrix = cayley(masses, intervals)
    weights = np.linalg.solve(-matrix, np.ones(n))
    pinches = [triangle(*canonical(masses, dist, [j for j in range(n) if j != i]),
                        order3, subdivide) for i in range(n)]
    # I4^(4-2e) = sum_i b_i I3_i^(4-2e) + (1-2e)*sum(b)*I4^(6-2e).
    shifted = quadrature(matrix, 6, order4, 2., 2., subdivide)
    raw = weights @ np.array(pinches)
    raw[2] += sum(weights)*shifted[0]
    raw[3] += sum(weights)*(shifted[1]-2*shifted[0])
    return raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ordered_bank", type=Path)
    parser.add_argument("--columns", default="13-69")
    parser.add_argument("--triangle-order", default=80, type=int)
    parser.add_argument("--box-order", default=30, type=int)
    parser.add_argument("--primary-only", action="store_true")
    args = parser.parse_args()
    geometrical_data = geometries(json.loads(args.ordered_bank.read_text()))
    for item in args.columns.split(","):
        limits = list(map(int, item.split("-")))
        for j in range(limits[0], limits[-1]+1):
            scalar = values(geometrical_data[j], args.triangle_order, args.box_order,
                            not args.primary_only)
            print(json.dumps({"column": j, "raw": [[z.real, z.imag] for z in scalar],
                              "triangle_order": args.triangle_order,
                              "box_order": args.box_order,
                              "ordered_subdivisions": not args.primary_only}), flush=True)


if __name__ == "__main__":
    main()
