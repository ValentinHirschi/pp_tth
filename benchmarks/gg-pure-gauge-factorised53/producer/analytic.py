"""Independent analytic massless one-loop pieces (sympy; no code shared with the public engine).

Conventions (Peskin-Schroeder, g = 1): ggg vertex f^{abc} V^{mu nu rho}(k1,k2,k3), V = g^{mu nu}(k1-k2)^rho
+ cyclic, momenta incoming; ghost vertex -f^{a b c} p_out^mu (a outgoing ghost, b gluon, c incoming
ghost); quark-gluon vertex i gamma^mu T^a; propagators gluon -i g/k^2, ghost i/k^2, quark i kslash/k^2;
closed ghost or quark loop -1; gluon bubble symmetry factor 1/2.
Insertion X^{mu nu}_{ab}(q) = delta_ab (i/16 pi^2) mu^{2 eps} B0(s) [A s g^{mu nu} + B q^mu q^nu] with
B0(s) = int d^Dk/(i pi^{D/2}) 1/(k^2 (k+q)^2) = Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps) (-s-i0)^(-eps)
(QCDLoop form r_Gamma/(eps(1-2eps)) (-s)^(-eps)); scalar massless triangle with p1^2 = p2^2 = 0:
C0 = r_Gamma/eps^2 (-s-i0)^(-eps)/s.
Reduction: after contracting with g_{mu nu} and q_mu q_nu, k^2 -> 0 and k.q -> -s/2 (every dropped term
cancels a propagator and leaves a scaleless massless tadpole).
"""
import itertools

import mpmath as mp
import sympy as sp

D, s = sp.symbols("D s")
KK, KQ, QQ = sp.symbols("KK KQ QQ")
CA, TF = sp.Integer(3), sp.Rational(1, 2)
DOT = {("k", "k"): KK, ("k", "q"): KQ, ("q", "k"): KQ, ("q", "q"): QQ}


class T:
    """Sum of terms coeff * prod(factors); factor ('g', i, j) or ('v', name, i)."""

    def __init__(self, terms):
        self.terms = terms  # list of (coeff, [factors])

    def __mul__(self, o):
        if not isinstance(o, T):
            return T([(c * o, f) for c, f in self.terms])
        return T([(c1 * c2, f1 + f2) for (c1, f1), (c2, f2) in itertools.product(self.terms, o.terms)])

    __rmul__ = __mul__

    def __add__(self, o):
        return T(self.terms + o.terms)

    def __neg__(self):
        return self * -1

    def __sub__(self, o):
        return self + (o * -1)


def g(i, j):
    return T([(sp.Integer(1), [("g", i, j)])])


def v(p, i):
    """p: dict name -> coefficient (linear combination of k and q)."""
    return T([(sp.Integer(c), [("v", n, i)]) for n, c in p.items() if c])


def padd(*ps):
    out = {}
    for sgn, p in ps:
        for n, c in p.items():
            out[n] = out.get(n, 0) + sgn * c
    return out


def V3(i, j, l, p1, p2, p3):
    return g(i, j) * v(padd((1, p1), (-1, p2)), l) + g(j, l) * v(padd((1, p2), (-1, p3)), i) + g(l, i) * v(padd((1, p3), (-1, p1)), j)


def contract(t):
    """Fully contract every repeated index; returns {tuple(sorted free factors): coeff}."""
    out = {}
    for c, fs in t.terms:
        fs = list(fs)
        coeff = c
        changed = True
        while changed:
            changed = False
            idx = {}
            for n, f in enumerate(fs):
                for x in (f[1:] if f[0] == "g" else f[2:]):
                    idx.setdefault(x, []).append(n)
            for x, where in idx.items():
                if len(where) == 1:
                    continue
                if where[0] == where[1]:  # g(x, x) = D
                    coeff *= D
                    del fs[where[0]]
                    changed = True
                    break
                a, b = where
                fa, fb = fs[a], fs[b]
                if fa[0] == "g" or fb[0] == "g":
                    if fa[0] != "g":
                        fa, fb, a, b = fb, fa, b, a
                    other = fa[2] if fa[1] == x else fa[1]
                    if fb[0] == "g":
                        nb = ("g",) + tuple(other if y == x else y for y in fb[1:])
                    else:
                        nb = ("v", fb[1], other)
                    fs[b] = nb
                    del fs[a]
                else:
                    coeff *= DOT[(fa[1], fb[1])]
                    for n in sorted((a, b), reverse=True):
                        del fs[n]
                changed = True
                break
        key = tuple(sorted(fs))
        out[key] = sp.expand(out.get(key, 0) + coeff)
    return out


def reduce_scalar(t):
    c = contract(t)
    assert set(c) <= {()}, c.keys()
    expr = c.get((), 0)
    return sp.simplify(sp.expand(expr).subs({KK: 0}).subs({KQ: -s / 2, QQ: s}))


def AB(N, mu="mu", nu="nu"):
    """Coefficients A, B of N^{mu nu} = int-reduced [A s g + B q q] (per unit B0)."""
    P1 = reduce_scalar(N * g(mu, nu))
    P2 = reduce_scalar(N * v({"q": 1}, mu) * v({"q": 1}, nu))
    A = sp.simplify((P1 / s - P2 / s**2) / (D - 1))
    B = sp.simplify(P2 / s**2 - A)
    return A, B


K, Q = {"k": 1}, {"q": 1}
KpQ, mKmQ, mK, mQ = {"k": 1, "q": 1}, {"k": -1, "q": -1}, {"k": -1}, {"q": -1}


def gluon_lorentz():
    """V_X V_Y (-i)^2 g g, colour and symmetry stripped (lines: X->Y carries k+q, Y->X carries k)."""
    NX = V3("mu", "r", "si", Q, mKmQ, K)
    NY = V3("nu", "r2", "si2", mQ, KpQ, mK)
    return NX * NY * g("r", "r2") * g("si", "si2") * (-1)


def ghost_lorentz():
    """(-1)(-1) (k+q)^mu k^nu (i)(i), colour and loop sign stripped."""
    return v(KpQ, "mu") * v(K, "nu") * (-1)


def insertion_coefficients():
    Ag, Bg = AB(gluon_lorentz())
    Ah, Bh = AB(ghost_lorentz())
    # full insertions: gluon 1/2 * f^{acd} f^{bcd} = CA/2; ghost: colour f^{cad} f^{dbc} = -CA, loop sign -1
    full = {"gluon": (sp.simplify(CA / 2 * Ag), sp.simplify(CA / 2 * Bg)),
            "ghost": (sp.simplify(-CA * -1 * Ah), sp.simplify(-CA * -1 * Bh))}
    # quark (one flavour): -T_F Tr[gamma^mu kslash gamma^nu (kslash+qslash)], i^4 = 1
    tr = (v(K, "mu") * v(KpQ, "nu") + v(K, "nu") * v(KpQ, "mu") - g("mu", "nu") * v(K, "a") * v(KpQ, "a")) * 4
    Aq, Bq = AB(tr * (-TF))
    full["quark"] = (sp.simplify(Aq), sp.simplify(Bq))
    stripped = {"gluon": (Ag, Bg), "ghost": (Ah, Bh)}
    return full, stripped


def series_in_eps(expr, order=6):
    e = sp.symbols("e")
    x = sp.series(sp.sympify(expr).subs(D, 4 - 2 * e), e, 0, order).removeO()
    return {k: complex(sp.N(x.coeff(e, k), 30)) for k in range(order)}


def B0_series(sval, kmax=6, dps=40):
    with mp.workdps(dps):
        f = lambda e: mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e) / (1 - 2 * e) * mp.power(-mp.mpf(sval) - mp.mpf(0) * 1j, -e) if sval < 0 else \
            mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e) / (1 - 2 * e) * mp.power(sval, -e) * mp.expj(mp.pi * e)
        c = mp.taylor(f, 0, kmax + 1)
    return {k - 1: complex(c[k]) for k in range(len(c))}


def C0_series(sval, kmax=6, dps=40):
    """r_Gamma / eps^2 (-s - i0)^(-eps) / s for s > 0."""
    with mp.workdps(dps):
        f = lambda e: mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e) * mp.power(sval, -e) * mp.expj(mp.pi * e) / sval
        c = mp.taylor(f, 0, kmax + 2)
    return {k - 2: complex(c[k]) for k in range(len(c))}


if __name__ == "__main__":
    full, stripped = insertion_coefficients()
    for k, (A, B) in full.items():
        print(k, "A =", sp.factor(A), " B =", sp.factor(B), " A+B =", sp.factor(A + B))
    print("YM sum A+B:", sp.simplify(full["gluon"][0] + full["ghost"][0] + full["gluon"][1] + full["ghost"][1]))
    print("YM A:", sp.factor(full["gluon"][0] + full["ghost"][0]))
