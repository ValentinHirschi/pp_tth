"""Independent two-loop IBP identities in the canonical native family.

This module never uses the one-loop picture.  It expresses the eleven loop
scalar products through the eight canonical lines and the three ISPs
X=k.pt, Y=k.ptbar, Z=l.p2, and differentiates the two-loop integrand with
respect to k or l.  Mapping the resulting words through the closed-form bubble
(``sector87_family.BubbleMap``) must give zero identically for every
k-identity, and must reduce to zero on the one-loop masters for every
l-identity.
"""

from collections import defaultdict
from fractions import Fraction as Q

from three_line_sunsets import LINES

# Loop-momentum coefficients (k, l) of each canonical line.
DIRECTION = {"k": (1, 0), "l": (0, 1), "k-l": (1, -1)}
EXT = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))  # p1,p2,pt,ptbar


class TwoLoop:
    """Scalar products of (k,l) as linear forms over 8 lines, 3 ISPs and 1."""

    def __init__(self, kin):
        self.kin = kin
        # Unknowns: kk, ll, kl, k.e0..k.e3, l.e0..l.e3  (11)
        rows = []
        for i, (direction, shift, mass) in enumerate(LINES):
            a, b = DIRECTION[direction]
            vec = [Q(0)] * 11
            # (a k + b l + r)^2 - m
            vec[0] += a * a
            vec[1] += b * b
            vec[2] += 2 * a * b
            for j in range(4):
                vec[3 + j] += 2 * a * shift[j]
                vec[7 + j] += 2 * b * shift[j]
            const = kin.sp(shift, shift) - mass
            rhs = [Q(0)] * 12
            rhs[i] = Q(1)
            rhs[11] = -const
            rows.append([vec, rhs])
        # X = k.pt, Y = k.ptbar, Z = l.p2
        for slot, unknown in zip((8, 9, 10), (3 + 2, 3 + 3, 7 + 1)):
            vec = [Q(0)] * 11
            vec[unknown] = Q(1)
            rhs = [Q(0)] * 12
            rhs[slot] = Q(1)
            rows.append([vec, rhs])
        n = 11
        for c in range(n):
            p = next(r for r in range(c, n) if rows[r][0][c])
            rows[c], rows[p] = rows[p], rows[c]
            inv = 1 / rows[c][0][c]
            rows[c] = [[x * inv for x in rows[c][0]], [x * inv for x in rows[c][1]]]
            for r in range(n):
                if r != c and rows[r][0][c]:
                    f = rows[r][0][c]
                    rows[r] = [
                        [x - f * y for x, y in zip(rows[r][0], rows[c][0])],
                        [x - f * y for x, y in zip(rows[r][1], rows[c][1])],
                    ]
        self.sol = [tuple(rows[i][1]) for i in range(n)]

    def kk(self):
        return self.sol[0]

    def ll(self):
        return self.sol[1]

    def kl(self):
        return self.sol[2]

    def dot(self, loop, ext):
        """(a k + b l).ext as a form; ext is a 4-vector over (p1,p2,pt,ptbar)."""
        a, b = loop
        out = [Q(0)] * 12
        for j in range(4):
            # x.ext = sum_j ext_j (x.e_j)
            if ext[j]:
                for t in range(12):
                    out[t] += ext[j] * (a * self.sol[3 + j][t] + b * self.sol[7 + j][t])
        return out

    def product(self, u, v):
        """(u_loop + u_ext).(v_loop + v_ext) for u=(a,b,ext)."""
        (a1, b1, e1), (a2, b2, e2) = u, v
        out = [Q(0)] * 12
        for coef, form in (
            (a1 * a2, self.kk()),
            (b1 * b2, self.ll()),
            (a1 * b2 + b1 * a2, self.kl()),
        ):
            if coef:
                for t in range(12):
                    out[t] += coef * form[t]
        for x, y in (((a1, b1), e2), ((a2, b2), e1)):
            if any(x):
                f = self.dot(x, y)
                for t in range(12):
                    out[t] += f[t]
        out[11] += self.kin.sp(e1, e2)
        return out

    def identity(self, word, wrt, vector, eps):
        """d/d(wrt) . vector acting on the integrand of ``word``.

        ``wrt`` is "k" or "l"; ``vector`` is (a, b, ext) for a k + b l + ext.
        Returns {word: coefficient}.
        """
        da, db = (1, 0) if wrt == "k" else (0, 1)
        out = defaultdict(Q)
        d = 4 - 2 * eps
        a, b, _ = vector
        if a * da + b * db:
            out[tuple(word)] += d * (a * da + b * db)
        for i, (direction, shift, mass) in enumerate(LINES):
            ca, cb = DIRECTION[direction]
            c = ca * da + cb * db  # dq_i/d(wrt)
            n = word[i]
            if not c or not n:
                continue
            # d (q_i^2)^(-n) = -n (q_i^2)^(-n-1) 2 c q_i.
            form = self.product(vector, (ca, cb, shift))
            self._add(out, word, i, -n * 2 * c, form)
        # ISPs: X^(-w8) with X = k.pt, etc.
        for slot, (loop, ext) in ((8, ("k", EXT[2])), (9, ("k", EXT[3])), (10, ("l", EXT[1]))):
            n = word[slot]
            if not n or loop != wrt:
                continue
            form = self.product(vector, (0, 0, ext))
            self._add(out, word, slot, -n, form)
        return {k: v for k, v in out.items() if v}

    @staticmethod
    def _add(out, word, i, scale, form):
        raised = list(word)
        raised[i] += 1
        for t in range(12):
            c = form[t]
            if not c:
                continue
            w = list(raised)
            if t < 11:
                w[t] -= 1
            out[tuple(w)] += scale * c
