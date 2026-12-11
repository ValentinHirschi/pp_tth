"""Direct derivation (Feynman gauge, D dimensions, Peskin & Schroeder rules) of the one-loop gluon self-energy
insertions of a light-quark loop, a gluon loop (symmetry factor 1/2) and a ghost loop, as
    i Pi^{mu nu}_{ab}(k) = i delta_ab X G(eps) (-k^2)^{-eps} [ alpha k^2 g^{mu nu} - beta k^mu k^nu ] / (4 pi)^{D/2}
(G = Gamma(eps) Gamma(1-eps)^2/Gamma(2-2eps)), so that the dressed propagator is
    i X G [ alpha g/(-k^2)^{1+eps} + beta k k/(-k^2)^{2+eps} ]/(4 pi)^{D/2}.
Quark: X = T_F (alpha = beta = c(D)); gluon and ghost: X = C_A.  Compares with the relation of the grouped
scoping:  cg_gluon = (6D-5)/(4(D-1)),  cL_gluon = (7D-6)/(4(D-1)),  cg_ghost = 1/(4(D-1)),
cL_ghost = -(D-2)/(4(D-1)),  c = -2(D-2)/(D-1).
Method: tensor algebra of the vertices done by hand-coded index contraction rules (metric contractions give D),
Feynman parameter x, shift l = q - x k, q^mu q^nu -> g q^2/D, and the master integrals
  int d^Dq/(2pi)^D (q^2)^j/(q^2 - Delta)^2 = i (-1)^j/(4pi)^{D/2} Gamma(j+D/2)/Gamma(D/2) Gamma(2-j-D/2) Delta^{D/2-2+j},
Delta = -x(1-x) k^2; x-integrals as Beta functions.  All in sympy with D symbolic.
Usage: ../py bubble_coeffs.py  -> ../out/bubble_coeffs.json
"""
import json, os
import sympy as sp

D, x = sp.symbols('D x', positive=True)
eps = (4 - D) / 2


class Vec:
    """linear combination of the vectors l and k"""
    def __init__(self, cl, ck):
        self.cl, self.ck = sp.sympify(cl), sp.sympify(ck)

    def __add__(s, o): return Vec(s.cl + o.cl, s.ck + o.ck)
    def __sub__(s, o): return Vec(s.cl - o.cl, s.ck - o.ck)
    def __mul__(s, a): return Vec(s.cl * a, s.ck * a)
    __rmul__ = __mul__
    def __neg__(s): return Vec(-s.cl, -s.ck)


L2, LK, K2 = sp.symbols('L2 LK K2')


def dot(a, b):
    return sp.expand(a.cl * b.cl * L2 + (a.cl * b.ck + a.ck * b.cl) * LK + a.ck * b.ck * K2)


lv, kv = Vec(1, 0), Vec(0, 1)


def V3(p, q, r):
    """three-gluon vertex (all momenta incoming) for legs (mu,p), (alpha,q), (beta,r):
    g^{mu alpha}(p-q)^beta + g^{alpha beta}(q-r)^mu + g^{beta mu}(r-p)^alpha  ->  (a, b, c) with
    V = g^{mu alpha} a^beta + g^{alpha beta} b^mu + g^{beta mu} c^alpha"""
    return (p - q, q - r, r - p)


def contract(V1, V2):
    """G^{mu nu} = V1^{mu alpha beta} V2^{nu}_{alpha beta}, both of the form g^{mu alpha} a^beta + g^{alpha beta} b^mu
    + g^{beta mu} c^alpha.  Returns (gproj, kproj) = (g_{mu nu} G^{mu nu}, k_mu k_nu G^{mu nu})."""
    a, b, c = V1; ap, bp, cp = V2
    # list of (coefficient of g^{mu nu}, list of (u, v) pairs meaning u^mu v^nu)
    gterm = dot(a, ap) + dot(c, cp)
    outer = [(a, bp), (cp, a), (b, ap), (b, bp, D), (b, cp), (ap, c), (c, bp)]
    gp = D * gterm
    kp = K2 * gterm
    for t in outer:
        u, v = t[0], t[1]
        f = t[2] if len(t) > 2 else 1
        gp += f * dot(u, v)
        kp += f * dot(u, kv) * dot(v, kv)
    return sp.expand(gp), sp.expand(kp)


def loop_integral(num):
    """int d^Dl/(2pi)^D num(L2, LK, K2)/(l^2 (l+k)^2) in units of i G (-k^2)^{-eps}/(4pi)^{D/2}, returned as a
    function of K2 (homogeneous).  Feynman: l = q - x k; denominators (q^2 - Delta)^2, Delta = -x(1-x)k^2."""
    q2, qk = sp.symbols('q2 qk')
    # substitute l = q - x k
    sub = {L2: q2 - 2 * x * qk + x ** 2 * K2, LK: qk - x * K2}
    e = sp.expand(num.subs(sub, simultaneous=True))
    # average over q directions: odd in q vanish; qk^2 -> q2 K2 / D
    P = sp.Poly(e, q2, qk)
    res = 0
    for (i, j), cf in P.terms():
        if j % 2:
            continue
        if j == 2:
            term = cf * q2 ** i * q2 * K2 / D
            jj = i + 1
        elif j == 0:
            term = cf * q2 ** i
            jj = i
        else:
            raise ValueError(j)
        c0 = sp.simplify(term / q2 ** jj)
        # master: i (-1)^jj/(4pi)^{D/2} Gamma(jj+D/2)/Gamma(D/2) Gamma(2-jj-D/2) Delta^{D/2-2+jj}
        # Delta = x(1-x)(-K2):  Delta^{D/2-2+jj} = (x(1-x))^{-eps+jj} (-K2)^{-eps} (-K2)^{jj}
        g = sp.gamma(jj + D / 2) / sp.gamma(D / 2) * sp.gamma(2 - jj - D / 2) * (-1) ** jj
        res += c0 * g * (x * (1 - x)) ** jj * (-K2) ** jj          # times (x(1-x))^{-eps}
    # x-integral: polynomial(x) * (x(1-x))^{-eps}:  int x^a (x(1-x))^{-eps} = B(a+1-eps, 1-eps)
    Px = sp.Poly(sp.expand(res), x)
    out = 0
    for (a_,), cf in Px.terms():
        out += cf * sp.gamma(a_ + 1 - eps) * sp.gamma(1 - eps) / sp.gamma(a_ + 2 - 2 * eps)
    # divide by G = Gamma(eps) Gamma(1-eps)^2/Gamma(2-2eps)
    G = sp.gamma(eps) * sp.gamma(1 - eps) ** 2 / sp.gamma(2 - 2 * eps)
    return sp.simplify(sp.gammasimp(out / G))


def _xint(term):
    """integrate c * x^a (1-x)^b over [0,1] where the powers may contain eps; term = c * x^p1 * (1-x)^p2 ..."""
    c, rest = term.as_independent(x)
    pa = 0; pb = 0
    for f in sp.Mul.make_args(rest):
        base, ex = f.as_base_exp()
        if base == x:
            pa += ex
        elif base == 1 - x:
            pb += ex
        elif base == x * (1 - x):
            pa += ex; pb += ex
        elif base == x - 1:
            pb += ex; c *= (-1) ** ex
        else:
            raise ValueError(f)
    return c * sp.gamma(pa + 1) * sp.gamma(pb + 1) / sp.gamma(pa + pb + 2)


def project(gp, kp):
    """Pi^{mu nu} = A k^2 g + B k k  ->  g.Pi = (D A + B) k^2,  kk.Pi = (A + B) k^4  -> (A, B)"""
    A_, B_ = sp.symbols('A_ B_')
    sol = sp.solve([sp.Eq(D * A_ + B_, gp), sp.Eq(A_ + B_, kp)], [A_, B_])
    return sp.simplify(sol[A_]), sp.simplify(sol[B_])


def quark():
    # Tr[gamma^mu l/ gamma^nu (l+k)/] (Tr 1 = 4): 4[l^mu (l+k)^nu + l^nu (l+k)^mu - g l.(l+k)]
    gp = 4 * (2 * dot(lv, lv + kv) - D * dot(lv, lv + kv))
    kp = 4 * (2 * dot(lv, kv) * dot(lv + kv, kv) - K2 * dot(lv, lv + kv))
    Ig = loop_integral(gp) / K2; Ik = loop_integral(kp) / K2 ** 2
    A, B = project(Ig, Ik)
    # i Pi = (-1) (i)^2 (i)^2 T_F int Tr[...]/(l^2 (l+k)^2) = - T_F * int  -> i X G(-k^2)^-eps [alpha k^2 g - beta kk]
    # int = i * (A k^2 g + B kk) (units)  ->  i Pi = -i T_F (A k^2 g + B kk)  ->  alpha = -A, beta = B
    return dict(alpha=sp.simplify(-A), beta=sp.simplify(B))


def gluon():
    # vertex 1 (a, mu): incoming k (mu), l (alpha), -(k+l) (beta); vertex 2 (b, nu): -k (nu), -l (alpha), k+l (beta)
    # colour f^{acd} f^{bcd} = C_A delta^{ab}; Lorentz V1^{mu alpha beta} V2^{nu alpha' beta'} g_{alpha alpha'} g_{beta beta'}
    V1 = V3(kv, lv, -(kv + lv))
    V2 = V3(-kv, -lv, kv + lv)
    gp, kp = contract(V1, V2)
    Ig = loop_integral(gp) / K2; Ik = loop_integral(kp) / K2 ** 2
    A, B = project(Ig, Ik)
    # i Pi = (1/2) (g f V1)(g f V2) (-i/l^2)(-i/(l+k)^2) int  = (1/2) C_A (-1) int ;  int = i (A k^2 g + B kk)
    # -> i Pi = -(i/2) C_A (A k^2 g + B kk):  alpha = -A/2, beta = B/2
    return dict(alpha=sp.simplify(-A / 2), beta=sp.simplify(B / 2))


def ghost():
    # ghost-gluon vertex: -g f^{abc} p^mu, p = outgoing ghost momentum (Peskin 16.10).  Ghost line 1: momentum l+k
    # leaving vertex 1 (a,mu) towards vertex 2 (b,nu); line 2: momentum l from vertex 2 to vertex 1.
    # vertex 1: outgoing ghost (l+k): -f^{a c d} (l+k)^mu ; vertex 2: outgoing ghost l: -f^{b d c} l^nu
    # colour: f^{acd} f^{bdc} = -C_A delta^{ab}; propagators i/l^2 i/(l+k)^2; closed ghost loop -1
    gp = dot(lv + kv, lv)
    kp = dot(lv + kv, kv) * dot(lv, kv)
    Ig = loop_integral(gp) / K2; Ik = loop_integral(kp) / K2 ** 2
    A, B = project(Ig, Ik)
    # i Pi = (-1) (-1)(-1) f f (i)(i) int (l+k)^mu l^nu = (-1)(-C_A)(-1) int = -C_A int,  int = i(A k^2 g + B kk)
    # -> i Pi = -i C_A (A k^2 g + B kk):  alpha = -A, beta = B
    return dict(alpha=sp.simplify(-A), beta=sp.simplify(B))


if __name__ == '__main__':
    c = -2 * (D - 2) / (D - 1)
    q, gl, gh = quark(), gluon(), ghost()
    expect = dict(quark=(c, c), gluon=((6 * D - 5) / (4 * (D - 1)), (7 * D - 6) / (4 * (D - 1))),
                  ghost=(1 / (4 * (D - 1)), -(D - 2) / (4 * (D - 1))))
    out = {}
    ok = True
    for name, r in (('quark', q), ('gluon', gl), ('ghost', gh)):
        da = sp.simplify(r['alpha'] - expect[name][0]); db = sp.simplify(r['beta'] - expect[name][1])
        out[name] = dict(alpha=str(sp.factor(r['alpha'])), beta=str(sp.factor(r['beta'])),
                         expected_alpha=str(sp.factor(expect[name][0])), expected_beta=str(sp.factor(expect[name][1])),
                         agree=bool(da == 0 and db == 0))
        ok &= out[name]['agree']
        print(name, out[name])
    tr = sp.simplify((gl['alpha'] + gh['alpha']) - (gl['beta'] + gh['beta']))
    out['gluon_plus_ghost_transverse'] = bool(tr == 0)
    out['r_ratio'] = str(sp.factor(sp.simplify((gl['alpha'] + gh['alpha']) / c)))
    out['all_agree'] = bool(ok)
    print('transverse', tr, 'ratio', out['r_ratio'])
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'out', 'bubble_coeffs.json'), 'w'),
              indent=1)
