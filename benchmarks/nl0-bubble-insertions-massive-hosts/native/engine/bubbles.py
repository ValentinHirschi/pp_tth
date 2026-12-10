"""Massless one-loop gluon self-energy insertions derived directly from the Feynman rules.

Conventions (Peskin-Schroeder): D_mu = d_mu - i g A^a_mu t^a, quark-gluon vertex  i g gamma^mu t^a,
three-gluon vertex g f^{abc}[g^{mn}(k-p)^r + g^{nr}(p-q)^m + g^{rm}(q-k)^n] (all momenta incoming),
ghost vertex -g f^{abc} p^mu (p: outgoing ghost momentum, a: outgoing ghost colour, b: gluon, c: incoming ghost),
propagators: gluon -i g^{mn} delta^{ab}/(k^2+i0), quark i(kslash+m)/(k^2-m^2+i0), ghost i delta^{ab}/(k^2+i0).
Loop measure per loop: d^Dl/(2pi)^D -> (i/(16 pi^2)) (mu^2)^eps d^Dl/(i pi^(D/2))   (raw measure; (4pi)^eps dropped).
g = 1.  Colour factors are evaluated numerically with explicit SU(3) generators (not assumed).

Output for X in {quark (one flavour), gluon loop, ghost loop}: the dressed propagator
    D_X^{mn}(k) = (-i/k^2) [i Pi_X^{mn}] (-i/k^2)
written as   i Col_X G(eps) (mu^2)^eps / (16 pi^2) [ cg_X g^{mn}/(-k^2)^(1+eps) + cL_X k^m k^n/(-k^2)^(2+eps) ],
G(eps) = Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps),  with Col_X the colour factor computed here
(T_F for the quark, C_A for the gluon and ghost loops, times delta^{ab}).

Method: the projections g_{mn} N^{mn} and k_m k_n N^{mn} of the unintegrated numerator are formed with a small
index-contraction algebra in D dimensions; the bubble numerator is reduced with l^2 -> 0, (k-l)^2 -> 0 (scaleless
integrals vanish in dimensional regularisation), leaving the master  int d^Dl/(i pi^(D/2)) 1/((-l^2)(-(k-l)^2))
= G(eps) (-k^2)^(-eps).  Symmetry factors and closed-loop signs are inputs per bubble (gluon loop 1/2, ghost and quark
loop -1) and are compared with the census weights by the caller."""
import itertools
import numpy as np
import sympy as sp

D = sp.Symbol('D')
eps = sp.Symbol('eps')
kk = sp.Symbol('kk')      # k.k
lk = sp.Symbol('lk')      # l.k
ll = sp.Symbol('ll')      # l.l


# ---------------- tiny Lorentz-index algebra ----------------
# a term: (coeff, [factors]); factor ('g', i, j) metric, ('v', name, i) vector component; indices are strings
def _dot(a, b):
    key = tuple(sorted((a, b)))
    return {('k', 'k'): kk, ('k', 'l'): lk, ('l', 'l'): ll}[key]


def contract(term):
    c, fs = term
    fs = list(fs)
    changed = True
    while changed:
        changed = False
        # count index occurrences
        occ = {}
        for n, f in enumerate(fs):
            idx = f[1:] if f[0] == 'g' else (f[2],)
            for i in idx:
                occ.setdefault(i, []).append(n)
        for i, ns in occ.items():
            if len(ns) == 1:
                continue
            assert len(ns) == 2, (i, fs)
            a, b = ns
            fa, fb = fs[a], fs[b]
            if a == b:        # g_ii
                assert fa[0] == 'g'
                c = c * D
                fs.pop(a)
            else:
                rest = [f for n, f in enumerate(fs) if n not in (a, b)]
                if fa[0] == 'v' and fb[0] == 'v':
                    c = c * _dot(fa[1], fb[1])
                    fs = rest
                elif fa[0] == 'g' and fb[0] == 'g':
                    oa = fa[2] if fa[1] == i else fa[1]
                    ob = fb[2] if fb[1] == i else fb[1]
                    fs = rest + [('g', oa, ob)]
                else:
                    g, v = (fa, fb) if fa[0] == 'g' else (fb, fa)
                    og = g[2] if g[1] == i else g[1]
                    fs = rest + [('v', v[1], og)]
            changed = True
            break
    assert not fs, fs
    return c


def mul(A, B):
    return [(a[0] * b[0], a[1] + b[1]) for a in A for b in B]


def vec(lin, i):
    """lin: dict name->coeff (vector linear combination), index i -> list of terms"""
    return [(c, [('v', n, i)]) for n, c in lin.items() if c != 0]


def metric(i, j):
    return [(sp.Integer(1), [('g', i, j)])]


def add(*As):
    out = []
    for A in As:
        out += A
    return out


def scal(c, A):
    return [(c * a[0], a[1]) for a in A]


def ggg(i1, k1, i2, k2, i3, k3):
    """Lorentz part of the three-gluon vertex (colour f^{a1 a2 a3}, factor g=1 outside):
    g^{i1 i2}(k1-k2)^{i3} + g^{i2 i3}(k2-k3)^{i1} + g^{i3 i1}(k3-k1)^{i2}; k's are dicts (incoming momenta)"""
    def sub(a, b):
        out = dict(a)
        for n, c in b.items():
            out[n] = out.get(n, 0) - c
        return out
    return add(mul(metric(i1, i2), vec(sub(k1, k2), i3)),
               mul(metric(i2, i3), vec(sub(k2, k3), i1)),
               mul(metric(i3, i1), vec(sub(k3, k1), i2)))


# ---------------- SU(3) ----------------
def su3():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    T = l / 2
    f = np.zeros((8, 8, 8))
    for a, b, c in itertools.product(range(8), repeat=3):
        f[a, b, c] = (-2j * np.trace((T[a] @ T[b] - T[b] @ T[a]) @ T[c])).real
    return T, f


def colour_factors():
    T, f = su3()
    quark = np.einsum('aij,bji->ab', T, T)                 # Tr(T^a T^b)
    gluon = np.einsum('acd,bcd->ab', f, f)                 # f^{acd} f^{bcd}
    # ghost loop: vertex1 (outgoing d, gluon a, incoming c) f^{d a c}; vertex2 (outgoing c, gluon b, incoming d) f^{c b d}
    ghost = np.einsum('dac,cbd->ab', f, f)
    out = {}
    for n, M in (('quark', quark), ('gluon', gluon), ('ghost', ghost)):
        x = M[0, 0].real
        assert np.allclose(M, x * np.eye(8), atol=1e-13), n
        out[n] = sp.nsimplify(round(x, 12))
    return out


# ---------------- bubbles ----------------
def projections_quark():
    """Unintegrated numerator N^{mn} of i Pi^{mn} without the measure, colour and the 1/(l^2 (k-l)^2):
    (-1) (i)^2 [vertices] (i)^2 [propagators] Tr[gamma^m lslash gamma^n (lslash - kslash)]
    routing: k enters at m, the quark line from n to m carries l, from m to n carries l - k."""
    # Tr[g^m a g^n b] = 4 (a^m b^n + a^n b^m - g^{mn} a.b), a = l, b = l - k
    a = {'l': 1}
    b = {'l': 1, 'k': -1}
    tr = add(scal(4, mul(vec(a, 'm'), vec(b, 'n'))), scal(4, mul(vec(a, 'n'), vec(b, 'm'))),
             scal(-4, mul(metric('m', 'n'), mul(vec(a, 'x'), vec(b, 'x')))))
    pref = sp.Integer(-1) * (sp.I) ** 2 * (sp.I) ** 2      # loop sign, vertices i g, propagators i
    return pref, tr


def projections_gluon():
    """(1/2) V^{m r s}(k, -l, l-k) V^{n r' s'}(-k, l, k-l) (-i g_{rr'}) (-i g_{ss'}) ; colour f^{a c d} f^{b c d}.
    vertex 1: (a,m,k in), (c,r, -l in), (d,s, l-k in); vertex 2: (b,n,-k in), (c,r', l in), (d,s', k-l in)."""
    V1 = ggg('m', {'k': 1}, 'r', {'l': -1}, 's', {'l': 1, 'k': -1})
    V2 = ggg('n', {'k': -1}, 'r', {'l': 1}, 's', {'l': -1, 'k': 1})
    pref = sp.Rational(1, 2) * (-sp.I) ** 2               # symmetry factor, two gluon propagators
    # colour: vertex1 f^{a c d}, vertex2 f^{b c d}  -> f^{acd} f^{bcd}
    return pref, mul(V1, V2)


def projections_ghost():
    """(-1) [-f^{d a c} p1^m] [-f^{c b d} p2^n] (i)(i);  ghost c (colour c) runs from vertex 2 to vertex 1 with
    momentum l - k... routing: at vertex 1 the incoming ghost (colour c) carries q1 = l - k, the outgoing ghost
    (colour d) carries p1 = l (k + l - k = l); at vertex 2 the incoming ghost (d) carries l, the outgoing (c) carries
    p2 = l - k.  Colour: f^{dac} f^{cbd}."""
    p1 = {'l': 1}
    p2 = {'l': 1, 'k': -1}
    pref = sp.Integer(-1) * (sp.Integer(-1)) ** 2 * (sp.I) ** 2
    return pref, mul(vec(p1, 'm'), vec(p2, 'n'))


def reduce_master(expr):
    """bubble with denominators l^2 (l-k)^2 (Minkowski, +i0): l^2 -> 0, (l-k)^2 -> 0 => l.k -> k^2/2"""
    return sp.expand(expr.subs({ll: 0}).subs({lk: kk / 2}))


def derive():
    col = colour_factors()
    res = {}
    for name, fn in (('quark', projections_quark), ('gluon', projections_gluon), ('ghost', projections_ghost)):
        pref, N = fn()
        P1 = sum(contract((t[0], t[1] + [('g', 'm', 'n')])) for t in N)
        P2 = sum(contract((t[0], t[1] + [('v', 'k', 'm'), ('v', 'k', 'n')])) for t in N)
        P1 = reduce_master(P1)
        P2 = reduce_master(P2)
        # N^{mn} -> A g^{mn} + B k^m k^n / kk  (after integration, times the master)
        A, B = sp.symbols('A B')
        sol = sp.solve([sp.Eq(D * A + B, P1), sp.Eq(kk * (A + B), P2)], [A, B])
        A_, B_ = sp.simplify(sol[A]), sp.simplify(sol[B])
        # i Pi^{mn} = pref * Col * (i/16pi^2) (mu2)^eps * G (-kk)^(-eps) * [A g + B kk/kk]   (times delta^{ab})
        # dressed = (-i/kk) iPi (-i/kk) = - iPi / kk^2
        #   = -pref*Col*(i/16pi^2) mu2^eps G (-kk)^-eps [A g + B k k/kk] / kk^2
        # target form: i Col G mu2^eps/(16pi^2) [cg g/(-kk)^(1+eps) + cL k k/(-kk)^(2+eps)]
        #   g-part:  -pref*A/kk^2 * (-kk)^-eps  = cg (-kk)^(-1-eps)  -> cg = -pref*A/kk^2 * (-kk) = pref*A/kk
        #   kk-part: -pref*B/kk^3 * (-kk)^-eps = cL (-kk)^(-2-eps) -> cL = -pref*B/kk^3 * kk^2 = -pref*B/kk
        cg = sp.simplify(pref * A_ / kk)
        cL = sp.simplify(-pref * B_ / kk)
        res[name] = dict(pref=pref, P1=P1, P2=P2, A=A_, B=B_, cg=sp.factor(cg), cL=sp.factor(cL), colour=col[name])
    return res


if __name__ == '__main__':
    import json, sys
    r = derive()
    out = {}
    for n, v in r.items():
        print(n, 'colour', v['colour'], ' cg =', v['cg'], ' cL =', v['cL'])
        out[n] = {k: str(v[k]) for k in ('colour', 'cg', 'cL', 'A', 'B', 'pref')}
    q = r['quark']
    gsum_g = sp.factor(sp.simplify((r['gluon']['cg'] * r['gluon']['colour'] + r['ghost']['cg'] * r['ghost']['colour'])))
    gsum_L = sp.factor(sp.simplify((r['gluon']['cL'] * r['gluon']['colour'] + r['ghost']['cL'] * r['ghost']['colour'])))
    print('gluon+ghost (with colour C_A): g', gsum_g, ' kk', gsum_L, ' transverse:', sp.simplify(gsum_g - gsum_L) == 0)
    ratio = sp.factor(sp.simplify(gsum_g / (q['cg'] * q['colour'])))
    print('(gluon+ghost)/(quark) =', ratio, ' at D=4-2eps:', sp.factor(ratio.subs(D, 4 - 2 * eps)))
    out['sum_over_quark'] = str(ratio)
    out['transverse'] = bool(sp.simplify(gsum_g - gsum_L) == 0)
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], 'w'), indent=1)
