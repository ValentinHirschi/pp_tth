"""Evaluate integer shifts of a Gauss function from its value and logarithmic derivative."""

from functools import cache
import mpmath as mp
from verify_three_line_sunsets import upper_gauss


class ContiguousGauss:
    """F(a+2e,b+e;c-e;z) on the physical sheet at integer a,b,c."""

    def __init__(self, epsilon, z):
        self.e = epsilon
        self.z = z
        self.pair = cache(self.shifted_pair)
        self.gamma = cache(lambda n, slope: mp.gamma(n + slope * epsilon))

    def value(self, a, b, c):
        if self.z == 1:
            g = self.gamma
            return g(c, -1) * g(c - a - b, -4) / (g(c - a, -3) * g(c - b, -2))
        if not self.z:
            return mp.mpf(1)
        return self.pair(a, b, c)[0]

    def seed(self, a, b, c):
        z = self.z
        A, B, C = a + 2 * self.e, b + self.e, c - self.e
        return upper_gauss(A, B, C, z), z * A * B / C * upper_gauss(
            A + 1, B + 1, C + 1, z
        )

    def shifted_pair(self, a, b, c):
        base = (0, 1, 2)
        target = (a, b, c)
        if target == base:
            return self.seed(*target)
        axis = next(i for i in range(3) if target[i] != base[i])
        step = 1 if target[axis] > base[axis] else -1
        parent = list(target)
        parent[axis] -= step
        p, q = self.pair(*parent)
        forward = step == (1 if axis < 2 else -1)
        i, j, k = parent if forward else target
        A, B, C = i + 2 * self.e, j + self.e, k - self.e
        d = (A, B, C - 1)[axis]
        z = self.z
        # theta = z d/dz. The forward shift is 1+theta/d. The Gauss
        # differential equation expresses theta² in the same pair.
        if not d:
            return self.seed(*target)
        R = z * A * B / (1 - z)
        S = (1 - C + z * (A + B)) / (1 - z)
        if forward:
            return p + q / d, R * p / d + (1 + S / d) * q
        if axis < 2:
            det = (d - C + 1) / (d * (1 - z))
        else:
            det = -z * (d - A) * (d - B) / (d * d * (1 - z))
        if not det:
            return self.seed(*target)
        deriv = (q - R * p / d) / det
        return p - deriv / d, deriv
