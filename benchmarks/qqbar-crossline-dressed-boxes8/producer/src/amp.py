"""Generic builder: native census route -> one-loop box integrand of the dressed graph.

Feynman rules (Peskin-Schroeder signs, g_s = |y_t| = 1, colour stripped): quark-gluon vertex i gamma^mu, Yukawa -i,
fermion propagator i(pslash+m)/(p^2-m^2), gluon -i g/p^2, dressed gluon (one light flavour, raw measure)
   i b'(eps) [ g/(-p^2)^{1+eps} + p p/(-p^2)^{2+eps} ],   b' = c(D) G(eps)/(16 pi^2)   (T_F in the colour factor),
loop measure d^Dk/(2pi)^D -> (i/16pi^2) d^Dk/(i pi^{D/2}) (raw, mu^2 = 1).
Born: both orderings, A_B = (i/s) [vbar(p2) g^b u(p1)] [ubar(p3) Gamma_b v(p4)].
Returned quantity: 2 sum_{spins} A_B^* A_G (colour stripped) = pref * int d^Dk/(i pi^{D/2}) N(k) / prod D_i^{nu_i},
D_i = -(k+q_i)^2 + m_i^2 - i0.   N is given as two trace strings for numer.two_trace_table.

Momentum convention of the census (verified on D113 by hand): edge coeff = momentum flowing source -> target over
[k1, k2, p1, p2, p3, p4]; pdg > 0 particle flows source -> target, pdg < 0 target -> source.
part: 'metric' | 'long' | 'int' (integer-power control: bubble factor -> 1, power 1, metric only).
"""
import numpy as np
import numer as N

I4 = np.eye(4, dtype=complex)


def kin_vectors(P):
    p1, p2, p3, p4, pH = [np.array(x, float) for x in P]
    return dict(p1=p1, p2=p2, p3=p3, p4=p4, pH=pH)


def born_bar(K, m):
    """Gamma-bar^beta of the conjugated Born top string (upper beta), denominators real."""
    p3, p4, pH = K['p3'], K['p4'], K['pH']
    qA = p3 + pH
    qB = -p4 - pH
    dA = N.mdot(qA, qA) - m * m
    dB = N.mdot(qB, qB) - m * m
    return np.array([N.GAM[b] @ (N.slash(qA) + m * I4) / dA + (N.slash(qB) + m * I4) @ N.GAM[b] / dB for b in range(4)])


def build(route, P, m, part, swap_light=False):
    K = kin_vectors(P)
    ext = [K['p1'], K['p2'], K['p3'], K['p4']]
    q, qb, t, tb, H = route['external_vertices']
    E = route['edges']
    closed = [f for f in route['fermions'] if not f['external']][0]
    ce = set(closed['edges'])
    Ed = {e['edge']: e for e in E}
    bubv = set()
    for x in ce:
        bubv |= {Ed[x]['source'], Ed[x]['target']}
    gl = [e for e in E if e['pdg'] == 21]
    dressed = [e for e in gl if e['source'] in bubv or e['target'] in bubv]
    und = [e for e in gl if e not in dressed][0]
    li = 0 if und['coeff'][0] else 1

    def mom(e, sign=1):
        c = e['coeff']
        a = sign * c[li]
        if c[1 - li]:
            raise ValueError('box edge depends on the bubble momentum')
        const = sign * sum(c[2 + i] * ext[i] for i in range(4))
        return a, const

    # propagator list: A undressed gluon, then the rest appended while walking
    props = []        # (label, a, const, mass, nu=(n,aeps))

    def add_prop(label, a, const, mass, nu):
        # D = -(a k + c)^2 + m^2 = -(k + a c)^2 + m^2  (a = +-1)
        props.append(dict(label=label, q=a * const, m=mass, nu=nu))

    aA, cA = mom(und)
    add_prop('A_gluon', aA, cA, 0.0, (1, 0))
    # dressed gluon momentum (either of its two edges, sign irrelevant)
    dE = [e for e in dressed if e['source'] not in bubv or e['target'] not in bubv][0]
    aC, cC = mom(dE)
    nuC = {'metric': (1, 1), 'long': (2, 1), 'int': (1, 0)}[part]

    adj = {}
    for e in E:
        for v in (e['source'], e['target']):
            adj.setdefault(v, []).append(e)

    def walk(start, end, pdgs):
        path, used = [start], []
        while path[-1] != end:
            v = path[-1]
            nx = [e for e in adj[v] if abs(e['pdg']) in pdgs and e['edge'] not in ce and e not in used]
            assert len(nx) == 1
            used.append(nx[0])
            path.append(nx[0]['target'] if nx[0]['source'] == v else nx[0]['source'])
        return path, used

    consts = 1.0 + 0j
    qs_placeholder = None
    slots_light, slots_top = [], []

    def vertex_slot(v):
        out = []
        if v == H:
            out.append('H')
        if v in (und['source'], und['target']):
            out.append('mu')
        if any(v in (e['source'], e['target']) for e in dressed) and v not in bubv:
            out.append('nu')
        return out

    # light line: written from vbar(p2) (vertex qb) to u(p1) (vertex q); fermion flow q -> qb
    lpath, ledges = walk(qb, q, {1, 2, 3, 4, 5})
    tpath, tedges = walk(t, tb, {6})
    if swap_light:              # negative control: light line read in the wrong order
        lpath = lpath[::-1]; ledges = ledges[::-1]
    light_items, top_items = [], []
    for k, v in enumerate(lpath):
        for tag in vertex_slot(v):
            light_items.append(('V', tag))
        if k < len(ledges):
            e = ledges[k]
            # particle momentum along fermion flow (towards qb): sign by pdg orientation
            sgn = 1 if e['pdg'] > 0 else -1
            # particle flows from the vertex nearer q to the vertex nearer qb, i.e. from lpath[k+1] to lpath[k]
            src_of_flow = e['source'] if e['pdg'] > 0 else e['target']
            assert swap_light or src_of_flow == lpath[k + 1], 'light fermion flow orientation'
            a, c = mom(e, sgn)
            light_items.append(('P', a, c, 0.0, 'B_quark' if a else 'tree'))
    for k, v in enumerate(tpath):
        for tag in vertex_slot(v):
            top_items.append(('V', tag))
        if k < len(tedges):
            e = tedges[k]
            sgn = 1 if e['pdg'] > 0 else -1
            src_of_flow = e['source'] if e['pdg'] > 0 else e['target']
            assert src_of_flow == tpath[k + 1], 'top fermion flow orientation'
            a, c = mom(e, sgn)
            top_items.append(('P', a, c, m, 'T_top' if a else 'tree'))
    # propagators in the loop: order A, B, C, T
    for it in light_items:
        if it[0] == 'P' and it[1]:
            add_prop('B_quark', it[1], it[2], 0.0, (1, 0))
    add_prop('C_dressed', aC, cC, 0.0, nuC)
    for it in top_items:
        if it[0] == 'P' and it[1]:
            add_prop('T_top', it[1], it[2], m, (1, 0))
    qs = [p['q'] for p in props]

    def to_slots(items, line):
        nonlocal consts
        sl = []
        for it in items:
            if it[0] == 'V':
                tag = it[1]
                if tag == 'H':
                    consts *= -1j; sl.append(N.M(I4))
                elif tag == 'mu':
                    consts *= 1j; sl.append(N.Idx('mu'))
                elif tag == 'nu':
                    consts *= 1j
                    if part == 'long':
                        sl.append(N.loopslot(aC, cC, qs, mass=0.0))
                    else:
                        sl.append(N.Idx('nu'))
            else:
                _, a, c, mass, lab = it
                if a:
                    # i(pslash+m)/(p^2-m^2) = -i (pslash+m)/D
                    consts *= -1j
                    sl.append(N.loopslot(a, c, qs, mass=mass))
                else:
                    consts *= 1j / (N.mdot(c, c) - mass * mass)
                    sl.append(N.M(N.slash(c) + mass * I4))
        return sl

    s1 = to_slots(light_items, 'light') + [N.M(N.slash(K['p1'])), N.Lab('b', N.GAM), N.M(N.slash(K['p2']))]
    s2 = to_slots(top_items, 'top') + [N.M(N.slash(K['p4']) - m * I4), N.Lab('b', born_bar(K, m)), N.M(N.slash(K['p3']) + m * I4)]
    # gluon propagators: undressed -i g/p^2 = i g/D_A ; dressed i b' [...]/D_C^nu (b' applied outside)
    consts *= 1j * 1j
    s = N.mdot(K['p1'] + K['p2'], K['p1'] + K['p2'])
    # Born conjugate (-i/s), factor 2, loop measure i/(16 pi^2)
    pref = 2 * (-1j / s) * consts * (1j / (16 * np.pi ** 2))
    return dict(props=props, s1=s1, s2=s2, pref=pref, nmono=len(props), loop_index=li,
                raw=dict(light=light_items, top=top_items, aC=aC, cC=cC, K=K, s=s),
                light_items=[(x[0], x[1]) if x[0] == 'V' else ('P', x[4]) for x in light_items],
                top_items=[(x[0], x[1]) if x[0] == 'V' else ('P', x[4]) for x in top_items])


def _same(a1, c1, a2, c2):
    """sign sigma with (a1,c1) = sigma (a2,c2) as affine functions of k, else 0."""
    for sg in (1, -1):
        if a1 == sg * a2 and np.allclose(c1, sg * np.asarray(c2), atol=1e-9 * (1 + np.max(np.abs(c2)))):
            return sg
    return 0


def build_longW(route, P, m):
    """Ward-reduced longitudinal part (route W).  Light line: vbar(p2) lslash qslash_B = sigma q_B^2 vbar
    (l = q_B + p2) or qslash_B lslash u(p1) = sigma q_B^2 u (l = q_B - p1): B cancels, factor i sigma_l.
    Top line: S(q1) lslash S(q2) with lslash = sigma_t (q1slash - q2slash):
      f1 f2 (q1+m) l (q2+m) = sigma_t f1 f2 [ (q1^2-m^2)(q2slash+m) - (q1slash+m)(q2^2-m^2) ],
    f = -i (loop prop, 1/D in the denominators, q^2-m^2 = -D) or i/d (tree prop, q^2-m^2 = d).
    Returns a list of pieces, each with props (subset of A, C^(2+eps), T), strings, pref (same normalisation as build)."""
    b = build(route, P, m, 'long')
    R = b['raw']
    K, aC, cC, s = R['K'], R['aC'], R['cC'], R['s']
    L, T = R['light'], R['top']
    tags = [x[1] if x[0] == 'V' else 'P' for x in L]
    if tags == ['nu', 'P', 'mu']:
        _, aB, cB, _, _ = L[1]
        sig_l = _same(aC, cC, aB, cB + K['p2'])
        case_l = 'vbar(p2) l qB, l = qB + p2'
    elif tags == ['mu', 'P', 'nu']:
        _, aB, cB, _, _ = L[1]
        sig_l = _same(aC, cC, aB, cB - K['p1'])
        case_l = 'qB l u(p1), l = qB - p1'
    else:
        raise ValueError('light line pattern %s' % tags)
    if not sig_l:
        raise ValueError('light Ward momentum mismatch')
    ttags = [x[1] if x[0] == 'V' else 'P' for x in T]
    j = ttags.index('nu')
    if not (ttags[j - 1] == 'P' and ttags[j + 1] == 'P'):
        raise ValueError('top line pattern %s' % ttags)
    P1, P2 = T[j - 1], T[j + 1]
    sig_t = _same(aC, cC, P1[1] - P2[1], P1[2] - P2[2])
    if not sig_t:
        raise ValueError('top Ward momentum mismatch')

    def f_and_inv(Pi):
        _, a, c, mass, lab = Pi
        if a:
            return -1j, None                       # loop: f = -i, (q^2-m^2) = -D cancels the propagator
        d = N.mdot(c, c) - mass * mass
        return 1j / d, d

    f1, d1 = f_and_inv(P1)
    f2, d2 = f_and_inv(P2)
    pA = [p for p in b['props'] if p['label'] == 'A_gluon'][0]
    pC = [p for p in b['props'] if p['label'] == 'C_dressed'][0]
    pT = [p for p in b['props'] if p['label'] == 'T_top'][0]
    pieces = []
    # term a: keep (q2slash+m), remove prop 1 if loop;  term b: keep (q1slash+m), remove prop 2 if loop
    for name, keep, other_d, sgn in (('a', P2, d1, 1.0), ('b', P1, d2, -1.0)):
        coef = sig_t * f1 * f2 * sgn * (-1.0 if other_d is None else other_d)
        props = [pA, pC] + ([pT] if keep[1] else [])
        qs = [p['q'] for p in props]
        _, a, c, mass, lab = keep
        kslot = N.loopslot(a, c, qs, mass=mass) if a else N.M(N.slash(c) + mass * I4)
        if a:
            coef = coef * 1.0                      # the kept loop propagator keeps its 1/D_T (already in props)
        s2 = []
        for k2, it in enumerate(T):
            if k2 in (j - 1, j, j + 1):
                if k2 == j:
                    s2.append(kslot)
                continue
            if it[0] == 'V' and it[1] == 'H':
                s2.append(N.M(I4))
            elif it[0] == 'V' and it[1] == 'mu':
                s2.append(N.Idx('mu'))
            else:
                raise ValueError('unexpected top item %s' % (it,))
        s2 = s2 + [N.M(N.slash(K['p4']) - m * I4), N.Lab('b', born_bar(K, m)), N.M(N.slash(K['p3']) + m * I4)]
        s1 = [N.Idx('mu'), N.M(N.slash(K['p1'])), N.Lab('b', N.GAM), N.M(N.slash(K['p2']))]
        # vertices: H (-i), four gluon vertices i^4 = 1; gluon propagators i*i; light Ward i sigma_l; top term coef
        consts = (-1j) * 1.0 * (1j * 1j) * (1j * sig_l) * coef
        pref = 2 * (-1j / s) * consts * (1j / (16 * np.pi ** 2))
        pieces.append(dict(term=name, props=props, s1=s1, s2=s2, pref=pref, nmono=len(props),
                           labels=[p['label'] for p in props]))
    return dict(pieces=pieces, sigma_light=sig_l, sigma_top=sig_t, light_case=case_l, top_tags=ttags)


def bubble_factor(eps):
    """b'(eps) = c(D) G(eps)/(16 pi^2), c = -2(D-2)/(D-1), G = Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps)."""
    import mpmath as mp
    e = mp.mpc(eps)
    D = 4 - 2 * e
    return complex(-2 * (D - 2) / (D - 1) * mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e) / (16 * mp.pi ** 2))
