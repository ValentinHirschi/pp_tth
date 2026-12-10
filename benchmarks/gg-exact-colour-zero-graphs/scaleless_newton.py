"""Scaleless demonstration S1: Newton polytope of the Lee-Pomeransky polynomial G = U + F (exact arithmetic).

For a two-loop family with denominators D_i = -(q_i)^2 + m_i^2, q_i = c_i1 k1 + c_i2 k2 + r_i, write
sum_i x_i D_i = -k^T A k - 2 B.k - C' with A_ll' = sum_i x_i c_il c_il', B_l = sum_i x_i c_il r_i,
C' = sum_i x_i (r_i^2 - m_i^2).  Then U = det A and F = B^T adj(A) B - C' det A (so that for the one-loop
massless bubble F = -x1 x2 p^2).  Scalar products r_i.r_j are taken at a generic rational on-shell point
(p1^2 = p2^2 = 0, pt^2 = ptbar^2 = mt^2, (p1 + p2 - pt - ptbar)^2 = mH^2); the support is computed at two
independent points and must agree.

Criterion (Lee and Pomeransky, JHEP 11 (2013) 165): the integral is scaleless in dimensional regularisation,
for every choice of integer powers of the same denominators, iff the Newton polytope of G is not of full
dimension n = number of denominators.  A non-full-dimensional polytope has a normal vector w with w.m
constant on all exponents m of G, i.e. G(lambda^w x) = lambda^c G(x); the change of variables x -> lambda^w x
then multiplies the Lee-Pomeransky integral by lambda^(w.nu - c d/2) with nu the powers, which is not 1 for
generic d, so the integral vanishes.  Tensor integrals with the same denominators are, by Tarasov's
relation, scalar integrals of the same denominators in shifted dimension with raised powers, so they share
the polytope and vanish too.  The vector w is returned and checked numerically.
"""
import random
from fractions import Fraction

# Gram matrix of (p1, p2, pt, ptbar) at a generic rational on-shell point
def gram(seed):
    rnd = random.Random(seed)
    R = lambda: Fraction(rnd.randint(7, 97), rnd.randint(3, 17))
    mt2, mh2 = R(), R()
    p1p2, p1pt, p1pb, p2pt, p2pb = R() * 9, R(), R(), R(), R()
    # (p1 + p2 - pt - pb)^2 = 2 p1p2 + 2 mt2 + 2 ptpb - 2 (p1pt + p1pb + p2pt + p2pb) = mh2
    ptpb = (mh2 - 2 * p1p2 - 2 * mt2) / 2 + p1pt + p1pb + p2pt + p2pb
    G = [[0, p1p2, p1pt, p1pb],
         [p1p2, 0, p2pt, p2pb],
         [p1pt, p2pt, mt2, ptpb],
         [p1pb, p2pb, ptpb, mt2]]
    return G, {"zero": Fraction(0), "top": mt2, "higgs": mh2}


def _dot(r, s, G):
    return sum(r[i] * G[i][j] * s[j] for i in range(4) for j in range(4))


# polynomials: dict exponent-tuple -> Fraction
def _padd(a, b, s=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v != 0}


def _pmul(a, b):
    out = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = tuple(x + y for x, y in zip(k1, k2))
            out[k] = out.get(k, 0) + v1 * v2
    return {k: v for k, v in out.items() if v != 0}


def _var(i, n, c=1):
    e = [0] * n
    e[i] = 1
    return {tuple(e): Fraction(c)}


def symanzik(props, seed):
    """props: list of (coeff[6], mass).  Returns (U, F) as exponent dicts."""
    G, M = gram(seed)
    n = len(props)
    c = [(p[0][0], p[0][1]) for p in props]
    r = [p[0][2:] for p in props]
    A = [[{}, {}], [{}, {}]]
    for l in range(2):
        for m in range(2):
            for i in range(n):
                if c[i][l] * c[i][m]:
                    A[l][m] = _padd(A[l][m], _var(i, n, c[i][l] * c[i][m]))
    U = _padd(_pmul(A[0][0], A[1][1]), _pmul(A[0][1], A[1][0]), -1)
    adj = [[A[1][1], {k: -v for k, v in A[0][1].items()}], [{k: -v for k, v in A[1][0].items()}, A[0][0]]]
    # B_l . B_m = sum_ij x_i x_j c_il c_jm r_i.r_j
    BB = [[{}, {}], [{}, {}]]
    for l in range(2):
        for m in range(2):
            for i in range(n):
                for j in range(n):
                    w = c[i][l] * c[j][m] * _dot(r[i], r[j], G)
                    if w:
                        BB[l][m] = _padd(BB[l][m], _pmul(_var(i, n), _var(j, n, w)))
    F = {}
    for l in range(2):
        for m in range(2):
            F = _padd(F, _pmul(adj[l][m], BB[l][m]))
    Cp = {}
    for i in range(n):
        w = _dot(r[i], r[i], G) - M[props[i][1]]
        if w:
            Cp = _padd(Cp, _var(i, n, w))
    F = _padd(F, _pmul(Cp, U), -1)
    return U, F


def _rank(rows):
    rows = [list(map(Fraction, r)) for r in rows]
    rank, ncol = 0, len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(rank, len(rows)) if rows[i][col] != 0), None)
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for i in range(len(rows)):
            if i != rank and rows[i][col] != 0:
                f = rows[i][col] / rows[rank][col]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank, rows[:rank]


def _nullspace(rows, n):
    rank, red = _rank(rows) if rows else (0, [])
    pivots = []
    for r in red:
        pivots.append(next(j for j, v in enumerate(r) if v != 0))
    free = [j for j in range(n) if j not in pivots]
    basis = []
    for fj in free:
        v = [Fraction(0)] * n
        v[fj] = Fraction(1)
        for r, pj in zip(red, pivots):
            v[pj] = -r[fj] / r[pj]
        basis.append(v)
    return basis


def analyse(route, seeds=(11, 29)):
    props = [(p["coeff"], p["mass"]) for p in route["family"]["propagators"]]
    n = len(props)
    supports = []
    for s in seeds:
        U, F = symanzik(props, s)
        Gpoly = _padd(U, F)
        supports.append((frozenset(U), frozenset(F), Gpoly))
    if len({(a, b) for a, b, _ in supports}) != 1:
        raise ValueError("support depends on the kinematic point")
    Usup, Fsup, Gpoly = supports[0]
    pts = sorted(Usup | Fsup)
    m0 = pts[0]
    diffs = [[a - b for a, b in zip(m, m0)] for m in pts[1:]]
    dim = _rank(diffs)[0] if diffs else 0
    normals = _nullspace(diffs, n) if dim < n else []
    check = None
    if normals:
        w = normals[0]
        # numerical check of the scaling G(lambda^w x) = lambda^c G(x), c = w.m0
        rnd = random.Random(5)
        x = [Fraction(rnd.randint(1, 9), rnd.randint(1, 9)) for _ in range(n)]
        lam = Fraction(3, 2)
        den = 1
        for v in w:
            den = den * v.denominator // __import__("math").gcd(den, v.denominator)
        wi = [int(v * den) for v in w]
        ev = lambda xs: sum(c * eval_mono(m, xs) for m, c in Gpoly.items())
        lhs = ev([lam ** wi[i] * x[i] for i in range(n)])
        c = sum(a * b for a, b in zip(wi, m0))
        rhs = lam ** c * ev(x)
        check = {"w": wi, "degree": c, "G(lam^w x) == lam^c G(x)": lhs == rhs}
    return {"n_denominators": n, "U_terms": len(Usup), "F_terms": len(Fsup), "polytope_dimension": dim,
            "scaleless": dim < n, "scaling_vector_check": check}


def eval_mono(m, xs):
    out = Fraction(1)
    for e, x in zip(m, xs):
        if e:
            out *= x ** e
    return out
