"""Independent scalar corners from the log of a Feynman quadratic, integrating the outer pair first."""

from itertools import pairwise

import mpmath as mp
from fractional_triangle_kernels import gauss_nodes
from null_pair_four_line import form
from sunset_integrals import number
from verify_three_line_sunsets import relative


def roots(a, b, c):
    if a:
        root = mp.sqrt(b * b - 4 * a * c)
        return ((-b - root) / (2 * a), (-b + root) / (2 * a))
    return (-c / b,) if b else ()


def cuts(values):
    ordered = [mp.mpf(0)]
    for r in sorted(mp.re(x) for x in values if not mp.im(x) and 0 < mp.re(x) < 1):
        if r - ordered[-1] > 32 * mp.eps and 1 - r > 32 * mp.eps:
            ordered.append(r)
    return [*ordered, mp.mpf(1)]


def log_quadratic(a, b, c):
    """Integral of log(q-i0) for a real quadratic, including its cut length."""
    rr = roots(a, b, c)

    def primitive(x):
        return x * (mp.log(x) - 1) if x else 0

    leading = a or b or c
    if not leading:
        raise ValueError("identically zero Feynman quadratic")
    real = mp.log(abs(leading)) + sum(
        mp.re(primitive(1 - r) - primitive(-r)) for r in rr
    )
    neg = mp.mpf(0)
    for left, right in pairwise(cuts(rr)):
        t = (left + right) / 2
        if (a * t + b) * t + c < 0:
            neg += right - left
    return real - mp.j * mp.pi * neg


def integrate(function, boundaries, nodes):
    power = 9
    total = mp.mpc(0)
    for left, right in pairwise(boundaries):
        width = (right - left) / 2
        for x, w in nodes:
            step = width * x**power
            total += (
                width
                * power
                * w
                * x ** (power - 1)
                * (function(left + step) + function(right - step))
            )
    return total


def scalar(ma, mb, u, v, s, nodes):
    b0 = mb - ma - s
    b1 = s + u - v
    A0 = log_quadratic(s, b0, ma)

    def square(t):
        y = (1 - t) * ma + t * (mb - (1 - t) * s)
        return (mp.log(abs(y)) - (mp.j * mp.pi if y < 0 else 0)) ** 2

    log2 = integrate(square, cuts(roots(s, b0, ma)), nodes)
    # q(t,x)=m(t)-x R(t)^2. Split the remaining integral where q vanishes
    # at t=0,1 or where its two t-roots coalesce.
    turning = list(
        roots(b1 * b1 - 4 * s * u, 2 * b0 * b1 + 4 * s * (ma + u), b0 * b0 - 4 * s * ma)
    )
    # An endpoint fixed at zero makes the discriminant a perfect square.
    # Locate its repeated zero directly to avoid a spurious complex pair on rounding.
    if ma == 0 and u == 0 and b1:
        turning.append(-b0 / b1)
    if mb == 0 and v == 0 and b1 != 2 * s:
        turning.append(-(b0 + 2 * s) / (b1 - 2 * s))
    if u:
        turning.append(ma / u)
    if v:
        turning.append(mb / v)

    def subtracted(x):
        return (1 - x) * (A0 - log_quadratic((1 - x) * s, b0 + x * b1, ma - x * u)) / x

    finite = integrate(subtracted, cuts(turning), nodes)
    A = 1 - 2 * mp.euler
    return (
        mp.mpf(1) / 2,
        A / 2 - A0,
        (A * A + 1) / 4 + 3 * mp.zeta(2) / 2 - A * A0 + log2 + finite,
    )


def check_scalar_corners(table, chart, physical):
    nodes = gauss_nodes(72)
    unit = {
        tuple(r["word"]): r["laurent"]
        for r in physical["tensors"]
        if min(r["word"]) == 0
    }
    count = 0
    worst = mp.mpf(0)
    for sec in table["sectors"]:
        geo = [number(form(q, (1, *chart))) for q in sec["u2_v2_interval"]]
        ref = scalar(*map(mp.mpf, sec["outer_masses_squared"]), *geo, nodes)
        word = tuple((sec["mask"] >> i) & 1 if i < 8 else 0 for i in range(11))
        for a, b in zip(ref, unit[word], strict=True):
            worst = max(worst, relative(a, mp.mpc(*b)))
            count += 1
    return count, worst
