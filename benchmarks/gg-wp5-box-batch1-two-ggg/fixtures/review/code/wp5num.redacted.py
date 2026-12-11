# redacted copy (sha256 of the original: caefabff99817455ce22b90f478455dcd4b3178e1520bf364d8064eb315e5201); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""WP5 review (reviewer's own code): host network numerators of the dressed one-loop hosts.

Host = native route of the host's light-quark graph (native-five), quark-loop bubble edges removed, the two outer
gluon ends joined by T_{mu nu} = g_{mu nu} ('metric') or q_mu q_nu ('long'), q the dressed momentum.
Feynman rules (Peskin-Schroeder; g_s = |g_Htt| = 1; i M = sum of diagrams):
  ttg i gamma^mu T^a ; ttH -i ; ggg f^{abc} V^{mu nu rho}(k_a, k_b, k_c) (all incoming) ;
  loop top  i(p+m)/(p^2-m^2) = -i(p+m) / (m^2 - p^2)       -> numerator -i(p+m), Euclidean-sign denominator
  loop gluon -i g/q^2 = +i g/(-q^2)                         -> numerator +i g
  tree top i(p+m)/(p^2-m^2), tree gluon -i g/q^2            -> full numeric factors
Dressed light-quark gluon (one flavour, raw measure):  i c(D) T_F G(eps)/(16 pi^2) [g/(-q^2)^{1+eps} + q q/(-q^2)^{2+eps}]
(the bracket's numerators are T; the prefactor is applied in the assembly).  Outer loop: (i/16 pi^2) d^Dk/(i pi^{D/2}).
So  M_q = -i * (i/16pi^2) * (i c T_F G/16pi^2) * E = i c T_F G/(16 pi^2)^2 * E,
E = int d^Dk/(i pi^{D/2}) N(k) / [ (-q^2)^{nu} prod_j (-(k+r_j)^2 + m_j^2) ]   (pySecDec: E = exp(+i pi N_nu) J_psd).
N(k) = 2 sum_{pol, colour, spins} B^* L(k): spin sums as traces in an explicit D-dim Clifford representation of size n,
divided by n/4 (Tr 1 = 4); HV: external states, Born and polarisations four-dimensional.
Units: m_t = 1 (momenta / m_t).
"""
import os, sys, json, gzip, itertools, importlib.util
import numpy as np

W = '<private path>'
NC = '<private path>'
REPO = '<private path>'
sys.path.insert(0, os.path.join(W, '<private directory>', 'code'))
import kinS as K                                    # own Born conventions, gellmann T, F, pols

INPUTS = {
    'native-five': os.path.join(NC, '<private directory>', 'inputs', 'native-five.json.gz'),
    'hosts.jsonl': os.path.join(NC, '<private directory>', 'out', 'hosts.jsonl'),
    'public-common.py': os.path.join(REPO, 'benchmarks', 'qqbar-topline-eight-bubble', 'common.py'),
    'kinS.py': os.path.join(W, '<private directory>', 'code', 'kinS.py'),
}

# hosts of batch 1 (computed), light-quark graph names in cell gg-two_loop_born-1, with their (ghost, gluon) partners
HOSTS = {
    'D0464': ('X46cee4b052', ('D0344', 'D0821')), 'D0471': ('X46cee4b052', ('D0354', 'D0838')),
    'D0159': ('X4a2ee4496e', ('D0263', 'D0545')), 'D0160': ('X4a2ee4496e', ('D0264', 'D0546')),
    'D0165': ('X4a2ee4496e', ('D0269', 'D0559')), 'D0166': ('X4a2ee4496e', ('D0270', 'D0560')),
    'D0466': ('X4c509f1973', ('D0346', 'D0824')), 'D0477': ('X4c509f1973', ('D0360', 'D0847')),
    'D0494': ('X4c509f1973', ('D0374', 'D0866')), 'D0505': ('X4c509f1973', ('D0388', 'D0889')),
}
TEMPLATE = {'X46cee4b052': 'D0464', 'X4a2ee4496e': 'D0159', 'X4c509f1973': 'D0466'}


def events():
    spec = importlib.util.spec_from_file_location('pubcommon', INPUTS['public-common.py'])
    m = importlib.util.module_from_spec(spec)
    sys.path.insert(0, os.path.dirname(INPUTS['public-common.py']))
    spec.loader.exec_module(m)
    ev = m.events()
    return {'archived': ev['archived500'], 'authors1tev': ev['authors1tev']}


# ------------------------------------------------------------------ Clifford algebra in even D
def algebra(D):
    G = [np.array(g, complex) for g in K.GAM]
    d = 4
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]], complex)
    while d < D:
        P = np.eye(G[0].shape[0], dtype=complex)
        for g in G:
            P = P  at  g
        sq = (P  at  P)[0, 0]
        P = P / np.sqrt(sq)                       # chirality, P^2 = 1
        assert np.allclose(P  at  P, np.eye(P.shape[0]))
        I2 = np.eye(2)
        G = [np.kron(g, I2) for g in G] + [np.kron(P, 1j * s1), np.kron(P, 1j * s2)]
        d += 2
    met = np.diag([1.0] + [-1.0] * (D - 1))
    n = G[0].shape[0]
    Ga = np.array(G)
    for a in range(D):
        for b in range(D):
            assert np.allclose(Ga[a]  at  Ga[b] + Ga[b]  at  Ga[a], 2 * met[a, b] * np.eye(n))
    return dict(D=D, G=Ga, met=met, one=np.eye(n, dtype=complex), n=n)


def pad(v, D):
    v = np.asarray(v, complex)
    return np.concatenate([v, np.zeros(D - len(v), complex)])


def mdot(a, b, A):
    return a  at  A['met']  at  b


def slash(p, A):
    return np.einsum('m,mab->ab', A['met']  at  p, A['G'])


# ------------------------------------------------------------------ network
class Net:
    """Lorentz-spinor operands in ops, colour operands in cops (shared label counter)."""
    def __init__(self):
        self.ops = []; self.cops = []; self.n = 0
    def lab(self):
        self.n += 1; return self.n - 1
    def add(self, arr, labs):
        self.ops += [np.asarray(arr), list(labs)]
    def addc(self, arr, labs):
        self.cops += [np.asarray(arr), list(labs)]


def ggg_lorentz(ka, kb, kc, A):
    met = A['met']
    V = (np.einsum('mn,r->mnr', met, ka - kb) + np.einsum('nr,m->mnr', met, kb - kc) + np.einsum('rm,n->mnr', met, kc - ka))
    return V.astype(complex)


def is_loop(c):
    return bool(c[0] or c[1])


class Host:
    """host of a light-quark graph route: loop edges, dressed edges, map native k -> (k1, k2)."""
    def __init__(self, route, hostrec):
        self.route = route
        self.bub = set(hostrec['bubble_edges'])
        self.outer = list(hostrec['outer_edges'])
        E = {e['edge']: e for e in route['edges']}
        self.E = E
        bv = set()
        for b in self.bub:
            bv |= {E[b]['source'], E[b]['target']}
        self.bverts = bv
        # my own check: bubble = light-quark loop edges
        assert all(abs(E[b]['pdg']) in (1, 2, 3, 4, 5) for b in self.bub), [E[b]['pdg'] for b in self.bub]
        assert all(E[o]['pdg'] == 21 for o in self.outer)
        loops = [e for e in route['edges'] if e['edge'] not in self.bub and is_loop(e['coeff'])]
        v = loops[0]['coeff'][:2]
        self.v = v
        self.lam = {}
        for e in loops:
            c = e['coeff'][:2]
            lam = (c[0] * v[0] + c[1] * v[1]) / (v[0] ** 2 + v[1] ** 2)
            assert c[0] == lam * v[0] and c[1] == lam * v[1] and abs(lam) == 1, (e, v)
            self.lam[e['edge']] = int(lam)
        # host propagators: list of (lam, r (4 ints over p1,p2,pt,ptb), mass, dressed)
        props = []
        for e in loops:
            if e['edge'] == self.outer[1]:
                continue                                   # the two outer edges = one dressed propagator
            props.append(dict(edge=e['edge'], lam=self.lam[e['edge']], r=tuple(e['coeff'][2:]),
                              mass=1 if abs(e['pdg']) == 6 else 0, dressed=e['edge'] == self.outer[0]))
        o0, o1 = E[self.outer[0]], E[self.outer[1]]
        c0 = np.array(o0['coeff']); c1 = np.array(o1['coeff'])
        assert np.all(c0 == c1) or np.all(c0 == -c1), (c0, c1)
        self.props = props

    def k12(self, kN):
        a, b = self.v
        if a != 0:
            return kN / a, 0 * kN
        return 0 * kN, kN / b

    def amp(self, P, A, kN, part, ctrl=None, colour=False):
        """numerator network: colour tensor C[a1,a2,i,j] (colour=True) or Lorentz-spinor S[mu1,mu2,alpha(t),beta(tbar)]."""
        route = self.route
        D = A['D']; met = A['met']
        p1, p2, pt, ptb, pH = P
        k1, k2 = self.k12(kN)
        ext = dict(zip(('x1', 'x2', 't', 'tbar', 'H'), route['external_vertices']))
        basis = [k1, k2, p1, p2, pt, ptb]
        mom = {e['edge']: sum(c * b for c, b in zip(e['coeff'], basis)) for e in route['edges']}
        net = Net(); L = {}; free = {}; inc = {}
        for e in route['edges']:
            if e['edge'] in self.bub:
                continue
            for v in (e['source'], e['target']):
                inc.setdefault(v, []).append(e)
        # dressed connection
        o0, o1 = self.outer
        end = {}
        for o in (o0, o1):
            e = self.E[o]
            ends = [v for v in (e['source'], e['target']) if v not in self.bverts]
            assert len(ends) == 1
            end[o] = ends[0]
        q = mom[o0]
        ld0, ld1, cd = net.lab(), net.lab(), net.lab()
        if part == 'metric':
            T = met.astype(complex)
        else:
            ql = met  at  q
            T = np.outer(ql, ql)
        net.add(T, [ld0, ld1])
        L[(o0, end[o0])] = dict(lor=ld0, col=cd); L[(o1, end[o1])] = dict(lor=ld1, col=cd)
        for e in route['edges']:
            ed = e['edge']; pdg = e['pdg']; src, tgt = e['source'], e['target']
            if ed in self.bub or ed in (o0, o1):
                continue
            loop = is_loop(e['coeff'])
            if pdg == 21:
                ls, lt = net.lab(), net.lab(); col = net.lab()
                fac = 1j if loop else -1j / mdot(mom[ed], mom[ed], A)
                net.add(fac * met, [ls, lt]); L[(ed, src)] = dict(lor=ls, col=col); L[(ed, tgt)] = dict(lor=lt, col=col)
            elif abs(pdg) == 6:
                fin, fout = (src, tgt) if pdg > 0 else (tgt, src)
                pf = mom[ed] if pdg > 0 else -mom[ed]
                a_, b_ = net.lab(), net.lab(); col = net.lab()
                num = slash(pf, A) + A['one']
                fac = -1j if loop else 1j / (mdot(pf, pf, A) - 1.0)
                net.add(fac * num, [a_, b_])
                L[(ed, fout)] = dict(sp=a_, col=col, role='in'); L[(ed, fin)] = dict(sp=b_, col=col, role='out')
            elif pdg == 25:
                L[(ed, src)] = {}; L[(ed, tgt)] = {}
            else:
                raise SystemExit(('edge', pdg))
        X = {}
        for nm, v, pp in (('a1', ext['x1'], p1), ('a2', ext['x2'], p2)):
            lb = net.lab(); col = net.lab(); free[nm] = col; free['m' + nm] = lb
            X.setdefault(v, []).append(dict(lor=lb, col=col, pin=pp))
        lt_ = net.lab(); ct = net.lab(); free['i'] = ct; free['al'] = lt_
        X.setdefault(ext['t'], []).append(dict(sp=lt_, col=ct, role='out'))
        lb_ = net.lab(); cb = net.lab(); free['j'] = cb; free['be'] = lb_
        X.setdefault(ext['tbar'], []).append(dict(sp=lb_, col=cb, role='in'))
        nggg = 0
        for vs, kind in route['vertices'].items():
            v = int(vs)
            if v in self.bverts:
                continue
            legs = []
            for e in inc.get(v, []):
                for _ in range([e['source'], e['target']].count(v)):
                    d = dict(L[(e['edge'], v)]); d['edge'] = e; legs.append(d)
            legs += [dict(x) for x in X.get(v, [])]
            gl = [g for g in legs if 'lor' in g]; fe = [f for f in legs if 'sp' in f]
            if kind == 'V_137':
                fo = [f for f in fe if f['role'] == 'out'][0]; fi = [f for f in fe if f['role'] == 'in'][0]
                net.add(1j * A['G'], [gl[0]['lor'], fo['sp'], fi['sp']]); net.addc(K.T, [gl[0]['col'], fo['col'], fi['col']])
            elif kind == 'V_141':
                fo = [f for f in fe if f['role'] == 'out'][0]; fi = [f for f in fe if f['role'] == 'in'][0]
                net.add(-1j * A['one'], [fo['sp'], fi['sp']]); net.addc(np.eye(3), [fo['col'], fi['col']])
            elif kind == 'V_36':
                assert len(gl) == 3
                ks = []
                for g in gl:
                    if 'pin' in g:
                        ks.append(g['pin'])
                    else:
                        e = g['edge']
                        if e['edge'] in (o0, o1):
                            # dressed leg: momentum of that outer edge, incoming at v
                            kk = mom[e['edge']] if e['target'] == v else -mom[e['edge']]
                        else:
                            kk = mom[e['edge']] if e['target'] == v else -mom[e['edge']]
                        if ctrl == 'ggg_mixed':
                            kk = -kk                   # control: loop legs taken outgoing, beam incoming
                        ks.append(kk)
                sgn = -1.0 if (ctrl == 'ggg_flip' and nggg == 0) else 1.0
                nggg += 1
                net.add(sgn * ggg_lorentz(*ks, A), [g['lor'] for g in gl]); net.addc(K.F, [g['col'] for g in gl])
            else:
                raise SystemExit(('vertex', kind))
        self.net, self.free = net, free
        # colour: closed sub-network with free (a1, a2, i, j); Lorentz-spinor: free (mu1, mu2, alpha, beta), upper mu
        if colour:
            return np.einsum(*net.cops, [free[o] for o in ('a1', 'a2', 'i', 'j')], optimize='greedy')
        return np.einsum(*net.ops, [free[o] for o in ('ma1', 'ma2', 'al', 'be')], optimize='greedy')


# ------------------------------------------------------------------ Born (own, open spinors)
def top_line(P, inserts, A):
    q = P[2].copy(); M = A['one'].copy()
    for k, (V, inj) in enumerate(inserts):
        M = M  at  V; q = q - inj
        if k < len(inserts) - 1:
            M = M  at  (1j * (slash(q, A) + A['one']) / (mdot(q, q, A) - 1.0))
    return M


COL = {'AB': np.einsum('aij,bjk->abik', K.T, K.T), 'BA': np.einsum('bij,ajk->abik', K.T, K.T),
       's': np.einsum('abc,cij->abij', K.F, K.T)}


def born_open(P, e1, e2, A):
    """Born = -i sum_c COL[c] (x) M_c ; returns {c: n x n matrix M_c (with the -i)} (4-dim objects embedded)."""
    p1, p2, pt, ptb, pH = P
    V = {'g1': (1j * slash(e1, A), p1), 'g2': (1j * slash(e2, A), p2), 'H': (-1j * A['one'], -pH)}
    out = {'AB': 0, 'BA': 0, 's': 0}
    for order in itertools.permutations(['g1', 'g2', 'H']):
        M = top_line(P, [V[x] for x in order], A)
        gl = [x for x in order if x != 'H']
        out['AB' if gl == ['g1', 'g2'] else 'BA'] = out['AB' if gl == ['g1', 'g2'] else 'BA'] + M
    q = p1 + p2
    k_, p_, r_ = p1, p2, -q
    J = mdot(e1, e2, A) * (k_ - p_) + e2 * mdot(p_ - r_, e1, A) + e1 * mdot(r_ - k_, e2, A)
    Gs = (slash(J, A) / mdot(q, q, A), q)
    for order in (['G', 'H'], ['H', 'G']):
        out['s'] = out['s'] + top_line(P, [Gs if x == 'G' else V['H'] for x in order], A)
    return {c: -1j * M for c, M in out.items()}


class Ctx:
    """event (m_t units) in D dims: momenta, polarisations, Born bars, spin projectors."""
    def __init__(self, ev, D):
        self.A = A = algebra(D)
        mt = ev['mt']
        P4 = [np.asarray(p, float) / mt for p in ev['P']]
        self.P4 = P4
        self.P = [pad(p, D) for p in P4]
        self.E1 = [pad(e, D) for e in K.pols(P4[0], P4[1])]
        self.E2 = [pad(e, D) for e in K.pols(P4[1], P4[0])]
        p1, p2, pt, ptb, pH = self.P
        g0 = A['G'][0]
        self.Pt = slash(pt, A) + A['one']
        self.Ptb = slash(ptb, A) - A['one']
        self.Bbar = {}
        for i1, e1 in enumerate(self.E1):
            for i2, e2 in enumerate(self.E2):
                B = born_open(self.P, e1, e2, A)
                self.Bbar[(i1, i2)] = {c: g0  at  M.conj().T  at  g0 for c, M in B.items()}
        self.met = A['met']

    def colour_proj(self, C):
        """<COL_c, C> = sum conj(COL_c) C"""
        return {c: complex(np.sum(np.conj(T_) * C)) for c, T_ in COL.items()}

    def numerator(self, host, kN, part, ctrl=None, proj=None):
        A = self.A
        if proj is None:
            proj = self.colour_proj(host.amp(self.P, A, kN, part, ctrl, colour=True))
        S = host.amp(self.P, A, kN, part, ctrl)
        met = self.met
        tot = 0j
        for i1, e1 in enumerate(self.E1):
            for i2, e2 in enumerate(self.E2):
                Se = np.einsum('mnxy,m,n->xy', S, met  at  e1, met  at  e2)
                X = Se  at  self.Ptb
                for c, Mb in self.Bbar[(i1, i2)].items():
                    tot += proj[c] * np.trace(X  at  Mb  at  self.Pt)
        return 2 * tot / (A['n'] / 4)

    def born_sq(self):
        """sum_{pol,spin,colour} |B|^2 with the same machinery (calibration)."""
        A = self.A
        G = {c: {d: complex(np.sum(np.conj(COL[c]) * COL[d])) for d in COL} for c in COL}
        tot = 0j
        for i1, e1 in enumerate(self.E1):
            for i2, e2 in enumerate(self.E2):
                B = born_open(self.P, e1, e2, A)
                for d, M in B.items():
                    X = M  at  self.Ptb
                    for c, Mb in self.Bbar[(i1, i2)].items():
                        tot += G[c][d] * np.trace(X  at  Mb  at  self.Pt)
        return tot / (A['n'] / 4)


# ------------------------------------------------------------------ inputs
def load_routes():
    d = json.load(gzip.open(INPUTS['native-five'], 'rt'))
    return {r['id']: r for r in d['routes']}


def load_hostrecs():
    out = {}
    for l in open(INPUTS['hosts.jsonl']):
        h = json.loads(l)
        if h['cell'] == 'gg-two_loop_born-1' and h['name'] in HOSTS:
            assert h['name'] not in out
            out[h['name']] = h
    return out
