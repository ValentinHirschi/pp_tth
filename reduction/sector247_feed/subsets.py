"""Exact projection of the two disjoint native-215 label subsets onto T1 rows 78/79."""

from fractions import Fraction as Q
from functools import lru_cache
from math import lcm

from sector213_rational import pmul, ptrim


def divmod_poly(a, b):
    a = ptrim(a)
    result = [Q(0)] * max(0, len(a) - len(b) + 1)
    while a and len(a) >= len(b):
        i = len(a) - len(b)
        result[i] = a[-1] / b[-1]
        for j, x in enumerate(b):
            a[i + j] -= result[i] * x
        a = ptrim(a)
    return result, a


def common_denominator(dens):
    out = [Q(1)]
    for d in sorted(set(dens)):
        a, b = out, list(map(Q, d))
        while b:
            _, r = divmod_poly(a, b)
            a, b = b, r
        out = pmul(out, divmod_poly(list(map(Q, d)), a)[0])
        out = [q / out[-1] for q in out]
    return out


@lru_cache(maxsize=256)
def rationals(poly):
    return tuple(map(Q, poly))


def integer_coefficients(poly):
    scale = lcm(*(x.denominator for x in poly))
    return [x.numerator * (scale // x.denominator) for x in poly], scale


def add_product(target, a, b):
    """Convolve integer representatives, taking one rational gcd per output coefficient."""
    x, xd = a
    y, yd = b
    if not x or not y:
        return
    prod = [0] * (len(x) + len(y) - 1)
    for i, u in enumerate(x):
        for j, v in enumerate(y):
            prod[i + j] += u * v
    if len(prod) > len(target):
        target.extend([Q(0)] * (len(prod) - len(target)))
    for i, c in enumerate(prod):
        if c:
            target[i] += Q(c, xd * yd)


def project(weights, kernels, earlier):
    words = list(map(tuple, weights["words"]))
    if words != [tuple(w) for w, ks in kernels["kernels"]] or len(set(words)) != 550:
        raise ValueError("Cut kernel and daughter words differ")
    shared = set(words) & earlier
    if len(earlier) != 438 or len(shared) != 115:
        raise ValueError("Wrong overlap with the earlier native-215 release")
    common = common_denominator(
        tuple(d) for _, pair in kernels["kernels"] for _, d in pair
    )
    den = pmul(common, list(map(Q, weights["denominator"])))

    def lift(n, d):
        factor, remainder = divmod_poly(common, rationals(tuple(d)))
        if remainder:
            raise ValueError(
                "Kernel denominator does not divide the common denominator"
            )
        return integer_coefficients(pmul(rationals(tuple(n)), factor))

    table = [[lift(n, d) for n, d in pair] for _, pair in kernels["kernels"]]
    out = {}
    for col, nums in weights["columns"].items():
        sums = {
            key: {
                str(row): [root, [[], []]]
                for row, root in [(78, "sqrtC2"), (79, "sqrtD5")]
            }
            for key in ("shared", "new")
        }
        for w, pair, maps in zip(words, nums, table, strict=True):
            data = sums["shared" if w in shared else "new"]
            for j, n in enumerate(pair):
                wn = integer_coefficients(rationals(tuple(n)))
                for row, ker in zip((78, 79), maps, strict=True):
                    add_product(data[str(row)][1][j], wn, ker)
        for group in sums.values():
            for row, (root, parts) in group.items():
                group[row] = [root, [[ptrim(n), den] for n in parts]]
        out[col] = sums
    return out
