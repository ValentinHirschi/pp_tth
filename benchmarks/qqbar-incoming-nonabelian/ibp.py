"""Small exact Laporta IBP solver for one-scale two-loop families (s = 1), at a rational value of D.

Family: list of 7 'denominators' D_j.  For j < nprop: D_j = q_j^2 (Minkowski, +i0 implicit);
for ISPs: D_j = a scalar product given by its SP index (0..6, see algebra.SP order).
An integral is a tuple of 7 integers nu (power of 1/D_j; negative = numerator).
"""
from fractions import Fraction as Fr
import itertools

from algebra import vdot, vec, BASIS, NSP

K = ("k1", "k2")


def lin_sp(poly):
    """poly of degree <= 1 in SPs (no D) -> (list of 7 coefficients, constant)"""
    c = [Fr(0)] * NSP
    const = Fr(0)
    for m, v in poly.items():
        assert m[7] == 0
        d = sum(m[:7])
        if d == 0:
            const += v
        else:
            assert d == 1
            c[m[:7].index(1)] += v
    return c, const


def solve_lin(A, b):
    """solve A x = b over Fractions (A square)"""
    n = len(A)
    M = [list(map(Fr, row)) + [Fr(x)] for row, x in zip(A, b)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        p = M[col][col]
        M[col] = [x / p for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [M[r][n] for r in range(n)]


def inverse(A):
    n = len(A)
    cols = [solve_lin(A, [1 if i == j else 0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


class Family:
    def __init__(self, name, props, isps):
        """props: list of momentum vectors (dict basis->int); isps: list of SP indices"""
        self.name = name
        self.props = props
        self.isps = isps
        self.nprop = len(props)
        self.n = len(props) + len(isps)
        assert self.n == NSP
        rows, consts = [], []
        for q in props:
            c, k = lin_sp(vdot(q, q))
            rows.append(c)
            consts.append(k)
        for i in isps:
            c = [Fr(0)] * NSP
            c[i] = Fr(1)
            rows.append(c)
            consts.append(Fr(0))
        self.A, self.b = rows, consts
        self.Ainv = inverse(rows)  # SP = Ainv (Dvec - b)
        # SP_i = sum_j Ainv[i][j] D_j + sp_const[i]
        self.sp_const = [-sum(self.Ainv[i][j] * self.b[j] for j in range(NSP)) for i in range(NSP)]

    def sp_in_D(self, i):
        """SP_i as dict: j -> coeff (j = -1 constant)"""
        out = {j: self.Ainv[i][j] for j in range(NSP) if self.Ainv[i][j] != 0}
        if self.sp_const[i] != 0:
            out[-1] = self.sp_const[i]
        return out

    def lin_in_D(self, poly):
        c, k = lin_sp(poly)
        out = {}
        if k:
            out[-1] = k
        for i, ci in enumerate(c):
            if ci:
                for j, v in self.sp_in_D(i).items():
                    out[j] = out.get(j, 0) + ci * v
        return {j: v for j, v in out.items() if v != 0}

    # ------------------------------------------------------------------ integrand -> integrals
    def integrand_to_integrals(self, num, dens_vectors, Dval):
        """num: poly in SPs and D (D substituted by Dval); dens_vectors: list of momentum vectors."""
        base = [0] * NSP
        for q in dens_vectors:
            j = self.match_prop(q)
            base[j] += 1
        spD = [self.sp_in_D(i) for i in range(NSP)]
        out = {}
        cache = {}
        for m, v in num.items():
            coef = v * (Fr(Dval) ** m[7])
            # expand prod_i SP_i^{m_i} as linear combos of D_j
            terms = {(): Fr(1)}  # key: tuple of j's (multiset, sorted), -1 = const
            for i in range(NSP):
                for _ in range(m[i]):
                    new = {}
                    for key, c in terms.items():
                        for j, w in spD[i].items():
                            k2 = tuple(sorted(key + ((j,) if j >= 0 else ())))
                            new[k2] = new.get(k2, 0) + c * w
                    terms = new
            for key, c in terms.items():
                nu = list(base)
                for j in key:
                    nu[j] -= 1
                nu = tuple(nu)
                out[nu] = out.get(nu, 0) + coef * c
        return {k: v for k, v in out.items() if v != 0}

    def match_prop(self, q):
        for j, p in enumerate(self.props):
            if all(p.get(b, 0) == q.get(b, 0) for b in BASIS) or all(p.get(b, 0) == -q.get(b, 0) for b in BASIS):
                return j
        raise KeyError(q)

    # ------------------------------------------------------------------ IBP
    def ibp_equations(self, nu, Dval):
        eqs = []
        for ki, kname in enumerate(K):
            for v in ("k1", "k2", "p1", "p2"):
                vv = {v: 1}
                eq = {}

                def add(key, c):
                    if c != 0:
                        eq[key] = eq.get(key, 0) + c
                        if eq[key] == 0:
                            del eq[key]
                if v == kname:
                    add(tuple(nu), Fr(Dval))
                for j in range(self.n):
                    if nu[j] == 0:
                        continue
                    if j < self.nprop:
                        q = self.props[j]
                        cji = q.get(kname, 0)
                        if cji == 0:
                            continue
                        pref = Fr(-nu[j] * 2 * cji)
                        lin = self.lin_in_D(vdot(vv, q))
                    else:
                        sp = self.isps[j - self.nprop]
                        # SP index -> (a, b) pair
                        a, b = SP_PAIRS[sp]
                        if a != kname and b != kname:
                            continue
                        other = b if a == kname else a
                        mult = 2 if a == b else 1
                        pref = Fr(-nu[j] * mult)
                        lin = self.lin_in_D(vdot(vv, {other: 1}))
                    shifted = list(nu)
                    shifted[j] += 1
                    for l, w in lin.items():
                        key = list(shifted)
                        if l >= 0:
                            key[l] -= 1
                        add(tuple(key), pref * w)
                if eq:
                    eqs.append(eq)
        return eqs


SP_PAIRS = [("k1", "k1"), ("k2", "k2"), ("k1", "k2"), ("k1", "p1"), ("k1", "p2"), ("k2", "p1"), ("k2", "p2")]


def weight(fam, nu):
    pos = [j for j in range(fam.n) if nu[j] > 0]
    sector = sum(1 << j for j in pos)
    dots = sum(nu[j] - 1 for j in pos)
    numer = -sum(nu[j] for j in range(fam.n) if nu[j] < 0)
    return (len(pos), sector, dots + numer, numer, dots, tuple(-x for x in nu))


class Reducer:
    def __init__(self, fam, Dval, zero_sector=None):
        self.fam, self.D = fam, Fr(Dval)
        self.rules = {}
        self.zero_sector = zero_sector or (lambda nu: False)

    def is_zero(self, nu):
        return self.zero_sector(nu)

    def reduce_eq(self, eq):
        """fully substitute known rules"""
        work = dict(eq)
        out = {}
        while work:
            key = max(work, key=lambda x: weight(self.fam, x))
            c = work.pop(key)
            if c == 0:
                continue
            if self.is_zero(key):
                continue
            if key in self.rules:
                for k2, c2 in self.rules[key].items():
                    work[k2] = work.get(k2, 0) + c * c2
                    if work[k2] == 0:
                        del work[k2]
            else:
                out[key] = out.get(key, 0) + c
        return {k: v for k, v in out.items() if v != 0}

    def add_equation(self, eq):
        r = self.reduce_eq(eq)
        if not r:
            return False
        top = max(r, key=lambda x: weight(self.fam, x))
        c = r.pop(top)
        self.rules[top] = {k: -v / c for k, v in r.items()}
        return True

    def run(self, seeds):
        seeds = sorted(seeds, key=lambda x: weight(self.fam, x))
        for nu in seeds:
            for eq in self.fam.ibp_equations(nu, self.D):
                self.add_equation(eq)

    def reduce(self, expr):
        return self.reduce_eq(expr)


def seeds_for(fam, sectors, max_dots, max_numer):
    out = []
    for sec in sectors:
        pos = [j for j in range(fam.n) if sec >> j & 1]
        neg = [j for j in range(fam.n) if not sec >> j & 1]
        for dots in itertools.product(range(max_dots + 1), repeat=len(pos)):
            if sum(dots) > max_dots:
                continue
            for nm in itertools.product(range(max_numer + 1), repeat=len(neg)):
                if sum(nm) > max_numer:
                    continue
                nu = [0] * fam.n
                for j, d in zip(pos, dots):
                    nu[j] = 1 + d
                for j, d in zip(neg, nm):
                    nu[j] = -d
                out.append(tuple(nu))
    return out


def subsectors(top, nprop):
    out = []
    bits = [j for j in range(nprop) if top >> j & 1]
    for r in range(len(bits) + 1):
        for c in itertools.combinations(bits, r):
            out.append(sum(1 << j for j in c))
    return out
