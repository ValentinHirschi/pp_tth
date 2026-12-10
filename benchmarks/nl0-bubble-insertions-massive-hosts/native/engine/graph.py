"""Native route -> top-line items -> Born-projected Laurent series of a light-bubble graph (own code).

Route format (public fixtures): edges with source/target vertices, pdg, mass and momentum coefficients on
(k, l, p1, p2, pt, ptb) (k: host loop, l: bubble loop); external legs p1, p2, pt, ptb, pH sit at external_vertices.

Supported hosts (n_l^1 partner graphs, light-quark bubble):
  'abelian': both ends of the dressed gluon on the open top line (self energy or a vertex correction spanning one
             vertex H / e1 / e2 / A);
  '3g':      one end on the top line, the other at a loop three- (or four-) gluon vertex that also carries the
             undressed loop gluon and the s-channel momentum p1+p2 (see host3g.py).
Value: 2 sum_{hel,col} B^* M_G per light flavour (g_s = |y_t| = 1, bare, HV, Feynman gauge), as a Laurent series
in eps, raw measure at mu^2 = 1 GeV^2; metric (g) and longitudinal (k k) parts of the dressed propagator separately.
"""
import gzip
import json
import os
import numpy as np
import kin
import series as sr
import host as hostmod

LEG = ['p1', 'p2', 'pt', 'ptb', 'pH']
QUARK = {1, 2, 3, 4, 5}
FIX = {'gg': 'benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz',
       'qq': 'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz'}

# dressed propagator coefficients for one light flavour, derived in bubbles.py: c(D) = -2(D-2)/(D-1) (g and kk)
def c_quark():
    return sr.rational_D([4, -2], [-1, 1])          # (-2D+4)/(D-1)  -> -2(D-2)/(D-1)


def load_routes(channel):
    d = json.load(gzip.open(os.path.join(kin.REPO, FIX[channel])))
    return {r['name']: r for r in d['routes']}, d


def vec_of(coeff, ev):
    """coefficients (k, l, p1, p2, pt, ptb) without loop part -> 4-vector"""
    return coeff[2] * ev.p1 + coeff[3] * ev.p2 + coeff[4] * ev.pt + coeff[5] * ev.ptb


class Parsed:
    pass


def parse(r, channel):
    E = {e['edge']: e for e in r['edges']}
    ext = dict(zip(LEG, r['external_vertices']))
    inc = {}
    for e in r['edges']:
        inc.setdefault(e['source'], []).append(e['edge'])
        inc.setdefault(e['target'], []).append(e['edge'])
    top = [f for f in r['fermions'] if f['pdg'] == 6][0]
    tedges = set(x for x in top['edges'] if x >= 5)
    light = [f for f in r['fermions'] if f['pdg'] in QUARK and not f['external']]
    assert len(light) == 1, (r['name'], 'one closed light-quark loop expected')
    bub_edges = set(light[0]['edges'])
    bub_vertices = set()
    for x in bub_edges:
        bub_vertices |= {E[x]['source'], E[x]['target']}
    assert len(bub_vertices) == 2
    dressed = [x for x, e in E.items() if e['pdg'] == 21 and (e['source'] in bub_vertices or e['target'] in bub_vertices)]
    assert len(dressed) == 2, (r['name'], dressed)
    for x in dressed:
        assert E[x]['coeff'][1] == 0, 'dressed line must not carry the bubble momentum'
    c0 = np.array(E[dressed[0]]['coeff']); c1 = np.array(E[dressed[1]]['coeff'])
    # both outer edges carry the same momentum (up to orientation)
    assert np.array_equal(c0, c1) or np.array_equal(c0, -c1)
    light_ext_vertex = None
    if channel == 'qq':
        lf = [f for f in r['fermions'] if f['pdg'] in QUARK and f['external']][0]
        assert ext['p1'] == ext['p2'], 'q qbar: incoming quarks meet at one vertex (s-channel)'
        light_ext_vertex = ext['p1']
    # walk the top line from the pt end
    v = ext['pt']
    used = set()
    items = []
    while True:
        att = []
        for n in LEG:
            if ext[n] == v and n not in ('pt', 'ptb'):
                att.append(('ext', n))
        for x in inc[v]:
            if x in tedges:
                continue
            e = E[x]
            if e['pdg'] != 21:
                raise ValueError((r['name'], 'unexpected attachment', e['pdg']))
            other = e['target'] if e['source'] == v else e['source']
            sgn_in = 1 if e['target'] == v else -1       # momentum entering v
            mom_in = np.array(e['coeff']) * sgn_in
            if x in dressed:
                att.append(('G', x, mom_in))
            elif not (e['coeff'][0] or e['coeff'][1]):
                # tree gluon: s-channel (gg: to the ggg vertex of both beams; qq: to the light line)
                if channel == 'gg':
                    assert ext['p1'] == other and ext['p2'] == other, (r['name'], 'tree gluon not s-channel')
                else:
                    assert other == light_ext_vertex
                att.append(('A', x, mom_in))
            else:
                att.append(('U', x, mom_in, other))
        assert len(att) == 1, (r['name'], v, att)
        a = att[0]
        if a[0] == 'ext':
            items.append({'kind': {'p1': 'e1', 'p2': 'e2', 'pH': 'H'}[a[1]], 'vertex': v})
        else:
            it = {'kind': a[0], 'vertex': v, 'edge': a[1], 'mom_in': a[2]}
            if a[0] == 'U':
                it['far'] = a[3]
            items.append(it)
        nxt = [x for x in inc[v] if x in tedges and x not in used]
        if not nxt:
            break
        x = nxt[0]
        used.add(x)
        e = E[x]
        nv = e['source'] if e['target'] == v else e['target']
        flow_src = e['source'] if e['pdg'] == 6 else e['target']
        assert flow_src == nv, (r['name'], 'fermion flow')
        c = np.array(e['coeff']) * (1 if e['pdg'] == 6 else -1)
        items.append({'kind': 'P', 'coeff': c, 'edge': x})
        v = nv
    assert v == ext['ptb'], r['name']
    p = Parsed()
    p.name, p.id, p.weight, p.channel = r['name'], r['id'], r['weight'], channel
    p.items = items
    p.route = r
    p.E = E
    p.ext = ext
    p.dressed = dressed
    p.bub_vertices = bub_vertices
    kinds = [it['kind'] for it in items if it['kind'] != 'P']
    if kinds.count('G') == 2:
        p.type = 'abelian'
    elif kinds.count('G') == 1 and kinds.count('U') == 1:
        p.type = '3g'
    else:
        raise ValueError((r['name'], kinds))
    p.kinds = kinds
    return p


def weight_factor(w):
    """census weight string -> number (closed light-quark loop sign handled in the derived bubble; external fermion
    ordering sign is common to the Born of the same generator and cancels in B^* M)"""
    f = 1.0
    if 'AutG(2)' in w:
        f /= 2
    elif 'AutG(1)' not in w:
        raise ValueError(w)
    return f


# --------------------------------------------------------------------------- colour
def colour_tensor(p, ev, drop_host=False):
    """explicit SU(3) colour tensor of the graph (light-bubble colour T_F included unless drop_host, in which case
    the two dressed-gluon generators are removed); gg: [a, b, i, j]; qq: [k, l, i, j] (light x top), same index
    conventions as kin.Event.born"""
    T, f = kin.TSU, kin.FSU
    seq = [it['kind'] for it in p.items if it['kind'] != 'P']
    cs = [None] if drop_host else range(8)

    def chain(c, ext):
        M = np.eye(3, dtype=complex)
        for k in seq:
            if k == 'G':
                if c is not None:
                    M = M @ T[c]
            else:
                M = M @ ext(k)
        return M
    if p.channel == 'gg':
        out = np.zeros((8, 8, 3, 3), complex)
        for a in range(8):
            for b in range(8):
                ext = lambda k: {'e1': T[a], 'e2': T[b]}.get(k) if k in ('e1', 'e2') else (
                    np.einsum('x,xij->ij', f[a, b, :], T) if k == 'A' else np.eye(3))
                for c in cs:
                    out[a, b] += chain(c, ext)
    else:
        out = np.zeros((3, 3, 3, 3), complex)
        for cp in range(8):
            ext = lambda k: T[cp] if k == 'A' else np.eye(3)
            for c in cs:
                out += np.einsum('kl,ij->klij', T[cp], chain(c, ext))
    return out if drop_host else 0.5 * out


def colour_split(p, ev):
    """returns dict structure -> (factor, tree tensor) with C_G = sum factor * C_tree (verified)"""
    CG = colour_tensor(p, ev)
    Ct = colour_tensor(p, ev, drop_host=True)
    seq = [it['kind'] for it in p.items if it['kind'] != 'P']
    iL, iR = [i for i, k in enumerate(seq) if k == 'G']
    spanned = seq[iL + 1:iR]
    CF, CA, TF = 4 / 3, 3.0, 0.5
    if any(k in ('e1', 'e2', 'A') for k in spanned):
        split = {'CF': TF * CF, 'mCA2': TF * (-CA / 2)}
    else:
        split = {'CF': TF * CF}
    resid = np.max(np.abs(CG - sum(split.values()) * Ct))
    assert resid < 1e-12, (p.name, resid)
    return split, Ct, CG


# --------------------------------------------------------------------------- assembly
def vertex_sigma(ev, kind, E):
    """vertex (colour stripped) = sum_sigma c_sigma gamma_sigma(lower); returns c (4,) or None for the Higgs"""
    if kind == 'H':
        return None
    c = np.zeros(4, complex)
    if ev.channel == 'gg':
        al, be = divmod(E, 4)
        if kind == 'e1':
            c[al] = 1j
        elif kind == 'e2':
            c[be] = 1j
        elif kind == 'A':
            c[:] = 1j * ev.Jgg[:, al, be]
    else:
        if kind == 'A':
            c[E] = 1j * (-1j / ev.s) * 1j
    return c


def build_abelian(p, ev, nu0, colour='full'):
    """Host object, mats, closing matrices per open sigma, overall numeric factor."""
    items = p.items
    gpos = [i for i, it in enumerate(items) if it['kind'] == 'G']
    iL, iR = gpos
    dres = items[iL]
    cd = dres['mom_in']                      # momentum entering the line at the left end (k-part s_d)
    s_d = int(cd[0])
    assert s_d in (1, -1)
    props = [(s_d, vec_of(cd, ev), 0.0)]
    factors = []
    factors.append(('pair', 0) if nu0 == 1 else ('k', 0, False))
    inner_kinds = []
    for it in items[iL + 1:iR]:
        if it['kind'] == 'P':
            c = it['coeff']
            assert c[0] in (1, -1) and c[1] == 0
            props.append((int(c[0]), vec_of(c, ev), ev.m))
            factors.append(('k', len(props) - 1, True))
        else:
            inner_kinds.append(it['kind'])
            factors.append(('mat', 'X'))
    factors.append(('pair', 0) if nu0 == 1 else ('k', 0, False))
    assert len(inner_kinds) <= 1
    ntops = len(props) - 1
    # tree parts
    for it in items[:iL] + items[iR + 1:]:
        if it['kind'] == 'P':
            assert it['coeff'][0] == 0 and it['coeff'][1] == 0
    # colour and closing
    split, Ct, CG = colour_split(p, ev)
    cols = ev.born_colours()
    if colour == 'full':
        ov = [np.sum(np.conj(cb) * CG) for cb in cols]
    elif colour == 'tree':
        ov = [np.sum(np.conj(cb) * Ct) for cb in cols]
    else:
        ov = [split.get(colour, 0.0) * np.sum(np.conj(cb) * Ct) for cb in cols]
    Cl = ev.closing(ov)
    # left and right tree strings per E
    Ks = {}   # sigma (or None) -> K matrix
    for E in range(ev.nE):
        Lm = kin.I4.copy()
        for it in items[:iL]:
            Lm = Lm @ (tree_factor(ev, it, E))
        Rm = kin.I4.copy()
        for it in items[iR + 1:]:
            Rm = Rm @ (tree_factor(ev, it, E))
        KE = Rm @ Cl[E] @ Lm
        if inner_kinds and inner_kinds[0] != 'H':
            c = vertex_sigma(ev, inner_kinds[0], E)
            for sg in range(4):
                if c[sg] != 0:
                    Ks[sg] = Ks.get(sg, 0) + c[sg] * KE
        else:
            Ks[None] = Ks.get(None, 0) + KE
    mats = {}
    if inner_kinds and inner_kinds[0] == 'H':
        mats_list = [(None, {'X': -1j * kin.I4})]
    elif inner_kinds:
        mats_list = [(sg, {'X': hostmod.GLOW[sg]}) for sg in Ks]
    else:
        mats_list = [(None, {})]
    h = hostmod.Host(props, factors, nu0)
    # overall: host measure i/16pi^2, dressed propagator i/(16pi^2) [T_F in colour] * c(D) G(eps),
    #          dressed vertices i^2, host tops (-i)^ntops
    over = (1j / (16 * np.pi ** 2)) * (1j / (16 * np.pi ** 2)) * (1j ** 2) * ((-1j) ** ntops)
    return h, mats_list, Ks, over, split


def tree_factor(ev, it, E):
    if it['kind'] == 'P':
        return ev.topprop(vec_of(it['coeff'], ev))
    return ev.vertex_matrix(it['kind'], E)


def evaluate(p, ev, part, colour='full', N=80, lam=0.5):
    """part: 'metric' or 'long'; returns Laurent series (raw, mu^2 = 1) of 2 sum B^* M per light flavour and diag"""
    nu0 = 1 if part == 'metric' else 2
    if p.type != 'abelian':
        import host3g
        return host3g.evaluate(p, ev, part, colour=colour, N=N, lam=lam)
    h, mats_list, Ks, over, split = build_abelian(p, ev, nu0, colour)
    T = None
    for sg, mats in mats_list:
        Tsg = h.table(mats, Ks[sg])
        if T is None:
            T = Tsg
        else:
            for kk, v in Tsg.items():
                T[kk] = hostmod._padd(T.get(kk, np.zeros(1, complex)), v)
    J, diag = h.integrals(T, N=N, lam=lam)
    H = h.value(J)
    val = H * sr.G_bubble() * c_quark() * (2 * over)
    return val, diag
