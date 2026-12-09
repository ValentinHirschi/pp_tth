"""Directed top-line graphs (string written from the u-bar(p3) end to the v(p4) end).
Gluon momentum k enters the line at the right gluon vertex and leaves at the left one;
loop tops carry r_t + k.  Fermion numerators (r+k)slash + m; tree tops (q slash + m)/(m^2-q^2).
Metric part: gamma^mu ... gamma_mu with gluon power 1+eps; longitudinal part: kslash ... kslash
with gluon power 2+eps (dressed propagator  i cTG [ g/(-k^2)^{1+eps} + k k/(-k^2)^{2+eps} ])."""
from dirac import Expr, MASS, reduce_loop

E = Expr.tok
GL = 1  # gluon D-dim index label


def top(r):
    return E('L') + E(r) - E('P') + Expr.scalar(MASS)


def top0(r):        # k = 0
    return E(r) + Expr.scalar(MASS)


def tree(q):
    return E(q) + Expr.scalar(MASS)


def kslash():
    return E('L') - E('P')


A = E('A')
G = E(GL)

# name: (native, ordering, tops, offshell index, slot builder(kind))
#  kind 'metric' -> gamma^mu..gamma_mu ; 'long' -> kslash..kslash ; 'zero' -> metric with k=0 in loop tops
GRAPHS = {
    'BOX_A': dict(native='D132', colour='span', tops=['p3', 'qA', 'mp4'], off=1, tree=None,
                  build=lambda g1, g2, T: [g1, T[0], T[1], A, T[2], g2]),
    'BOX_B': dict(native='D131', colour='span', tops=['p3', 'qB', 'mp4'], off=1, tree=None,
                  build=lambda g1, g2, T: [g1, T[0], A, T[1], T[2], g2]),
    'Vg_A': dict(native='D151', colour='span', tops=['qA', 'mp4'], off=0, tree='qA',
                 build=lambda g1, g2, T: [tree('qA'), g1, T[0], A, T[1], g2]),
    'Vg_B': dict(native='D160', colour='span', tops=['p3', 'qB'], off=1, tree='qB',
                 build=lambda g1, g2, T: [g1, T[0], A, T[1], g2, tree('qB')]),
    'VH_A': dict(native='D130', colour='side', tops=['p3', 'qA'], off=1, tree='qA',
                 build=lambda g1, g2, T: [g1, T[0], T[1], g2, tree('qA'), A]),
    'VH_B': dict(native='D128', colour='side', tops=['qB', 'mp4'], off=0, tree='qB',
                 build=lambda g1, g2, T: [A, tree('qB'), g1, T[0], T[1], g2]),
    'SE_A': dict(native='D144', colour='side', tops=['qA'], off=0, tree='qA',
                 build=lambda g1, g2, T: [tree('qA'), g1, T[0], g2, tree('qA'), A]),
    'SE_B': dict(native='D156', colour='side', tops=['qB'], off=0, tree='qB',
                 build=lambda g1, g2, T: [A, tree('qB'), g1, T[0], g2, tree('qB')]),
}


def numerator(name, kind):
    g = GRAPHS[name]
    if kind == 'metric':
        T = [top(r) for r in g['tops']]
        slots = g['build'](G, G, T)
    elif kind == 'long':
        T = [top(r) for r in g['tops']]
        slots = g['build'](kslash(), kslash(), T)
    elif kind == 'metric0':
        T = [top0(r) for r in g['tops']]
        slots = g['build'](G, G, T)
    else:
        raise ValueError(kind)
    e = Expr.scalar()
    for s in slots:
        e = e * s
    return e


def box_remainder_parts(name):
    """metric box: N(k)/D_q(k) = N(0)/D_q(0) + [N(k)-N(0)]/D_q(k) + N(0)(k^2+2kq)/(D_q(0) D_q(k)).
    Returns reduced tables for E1 = N(k)-N(0), E2 = (kk + k q + q k) N(0), E0 = N(0)."""
    g = GRAPHS[name]
    q = g['tops'][g['off']]
    Nk = numerator(name, 'metric')
    N0 = numerator(name, 'metric0')
    pre = kslash() * kslash() + kslash() * E(q) + E(q) * kslash()
    return dict(E1=reduce_loop(Nk - N0), E2=reduce_loop(pre * N0), E0=reduce_loop(N0))
