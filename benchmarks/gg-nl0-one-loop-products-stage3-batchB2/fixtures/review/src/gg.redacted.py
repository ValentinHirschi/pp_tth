# redacted copy (sha256 of the original: 1f5c19cf9a811f71fdc8ab6a25cd36b1298e8f1ec0aa46ef70835ad4926e02f7); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Reviewer's own gg -> t tbar H evaluator for graphs with both one-loop factors on the open top line.
Reads public native routes (benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz) and the
public events (benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json). Units m_t = 1.
Rules (P&S, g_s = |g_Htt| = 1): ttg i gamma^mu T^a; ttH -i; ggg f^{abc} V^{mu nu rho}(k_a,k_b,k_c) incoming;
fermion i(p+m)/(p^2-m^2); gluon -i g/k^2. iM = sum of diagrams; f = sum_{hel,col} B^* M = sum D_B^* D_G.
Loop measure per loop: (i/16pi^2) d^Dk/(i pi^{D/2}) (raw, mu = m_t)."""
import gzip, json, os, re, itertools, hashlib
from fractions import Fraction
import numpy as np
from alg import gammas, metric, slash, emb, one, bar
from engine import Numerator, Loop

P = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
ROUTES = os.path.join(P, 'benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz')
EVENTS = os.path.join(P, 'benchmarks/gg-nl0-one-loop-products-stage2/fixtures/events.json')
KIND = {"V_141": "ttH", "V_137": "ttg", "V_74": "qqg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}
G4 = np.diag([1., -1, -1, -1])
LOOP = 1j / (16 * np.pi ** 2)

def mdot(a, b): return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]

# ------------------------------------------------------------------ events
class Event:
    def __init__(self, name):
        e = json.load(open(EVENTS))[name]; self.name = name
        if 'mt_GeV' in e: self.mt = float(e['mt_GeV']); self.mh = float(e['mh_GeV'])
        else: self.mt = float(Fraction(e['mt'])); self.mh = float(Fraction(e['mh']))
        self.p = [np.array(x, dtype=float) / self.mt for x in e['momenta_GeV']]   # p1 g, p2 g, p3 t, p4 tbar, p5 H
        p1, p2, p3, p4, p5 = self.p
        assert np.max(np.abs(p1 + p2 - p3 - p4 - p5)) < 1e-12
        assert abs(mdot(p3, p3) - 1) < 1e-11 and abs(mdot(p4, p4) - 1) < 1e-11
        self.s = mdot(p1 + p2, p1 + p2)

# ------------------------------------------------------------------ colour
def gellmann():
    l = np.zeros((8, 3, 3), dtype=complex)
    l[0][0, 1] = l[0][1, 0] = 1; l[1][0, 1] = -1j; l[1][1, 0] = 1j; l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1; l[4][0, 2] = -1j; l[4][2, 0] = 1j; l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j; l[7][0, 0] = l[7][1, 1] = 1 / np.sqrt(3); l[7][2, 2] = -2 / np.sqrt(3)
    return l / 2
TC = gellmann()
FABC = np.zeros((8, 8, 8))
for a in range(8):
    for b in range(8):
        cm = TC[a]  at  TC[b] - TC[b]  at  TC[a]
        for c in range(8): FABC[a, b, c] = np.real(-2j * np.trace(cm  at  TC[c]))   # [Ta,Tb] = i f^{abc} Tc

# ------------------------------------------------------------------ routes
_R = None
def route(name):
    global _R
    if _R is None:
        d = json.load(gzip.open(ROUTES, 'rt')); _R = {r['name']: r for r in d['routes']}
    return _R[name]

def weight_value(w):
    m = re.fullmatch(r"ExternalFermionOrderingSign\((-?\d+)\)/AutG\((\d+)\)", w)
    if m: return int(m.group(1)) / int(m.group(2))
    m = re.fullmatch(r"InternalFermionLoopSign\((-?\d+)\)\*ExternalFermionOrderingSign\((-?\d+)\)/AutG\((\d+)\)", w)
    return int(m.group(1)) * int(m.group(2)) / int(m.group(3))

class Graph:
    """Structure of a native route: fermion line from the external t vertex, loops, attachments."""
    EXT = ('g1', 'g2', 't', 'tbar', 'H')
    def __init__(self, name):
        r = route(name); self.name = name; self.r = r
        self.E = {e['edge']: e for e in r['edges']}
        self.ext = dict(zip(self.EXT, r['external_vertices']))
        self.kind = {int(k): KIND[v] for k, v in r['vertices'].items()}
        self.weight = weight_value(r['weight'])
        assert not r['ghosts'], name
        inc = {}
        for e in r['edges']:
            inc.setdefault(e['source'], []).append(e['edge']); inc.setdefault(e['target'], []).append(e['edge'])
        self.inc = inc
        self.vext = {}
        for n_, v in self.ext.items(): self.vext.setdefault(v, []).append(n_)
        ferm = [e for e in r['edges'] if abs(e['pdg']) == 6]
        fset = {e['edge'] for e in ferm}
        # walk from t
        v = self.ext['t']; prev = None; line_v = [v]; line_e = []
        while v != self.ext['tbar']:
            nxt = [e for e in inc[v] if e in fset and e != prev]
            assert len(nxt) == 1, (name, v, nxt)
            e = nxt[0]; E = self.E[e]; w = E['target'] if E['source'] == v else E['source']
            # particle flow must point toward the t side (v): pdg>0 means particle source->target
            toward_v = (E['target'] == v) == (E['pdg'] > 0)
            assert toward_v, (name, e)
            line_e.append(e); line_v.append(w); prev = e; v = w
        assert len(line_e) == len(fset), name
        self.line_v, self.line_e = line_v, line_e
        # gluon attachments per vertex (internal gluon edges and external gluons)
        self.glu = {}
        for v in self.kind:
            att = [e for e in inc.get(v, []) if self.E[e]['pdg'] == 21]
            for n_ in self.vext.get(v, []):
                if n_ in ('g1', 'g2'): att.append(n_)
            self.glu[v] = att
        self.loopof = {}
        for e, E in self.E.items():
            c = E['coeff']; lv = [i for i in (0, 1) if c[i] != 0]
            assert len(lv) <= 1, (name, e)
            if lv: assert abs(c[lv[0]]) == 1; self.loopof[e] = lv[0]

    def mom(self, e, ev, k=None):
        """4-vector part (and loop coefficient) of edge e along source->target"""
        c = self.E[e]['coeff']
        return sum(ci * p for ci, p in zip(c[2:], ev.p[:4])), (c[0] if c[0] else c[1])

    def factors(self):
        """for each loop: contiguous line segment [i0, i1] of line vertex positions and its loop edges."""
        out = []
        for L in (0, 1):
            pos = [i for i, e in enumerate(self.line_e) if self.loopof.get(e) == L]
            if not pos: return None
            assert pos == list(range(pos[0], pos[-1] + 1)), (self.name, L, pos)
            i0, i1 = pos[0], pos[-1] + 1            # vertices line_v[i0..i1]
            out.append(dict(loop=L, i0=i0, i1=i1))
        out.sort(key=lambda f: f['i0'])
        assert out[0]['i1'] <= out[1]['i0'], (self.name, 'overlapping loops')
        return out

    def describe(self, f):
        """my own label: propagator types and vertex sequence of a factor (for C1)"""
        L = f['loop']; vs = self.line_v[f['i0']:f['i1'] + 1]
        ledges = [e for e in self.E if self.loopof.get(e) == L]
        offline = {self.E[e]['source'] for e in ledges} | {self.E[e]['target'] for e in ledges}
        offline -= set(self.line_v)
        seq = []
        for v in vs:
            k = self.kind[v]; att = [a for a in self.glu[v] if not (isinstance(a, int) and self.loopof.get(a) == L)]
            seq.append(k + ('(' + ','.join(map(str, att)) + ')' if att else '') + ''.join('[ext ' + n_ + ']' for n_ in self.vext.get(v, []) if n_ in ('t', 'tbar')))
        for v in offline:
            att = [a for a in self.glu[v] if not (isinstance(a, int) and self.loopof.get(a) == L)]
            seq.append('offline ' + self.kind[v] + '(' + ','.join(map(str, att)) + ')')
        nt = sum(1 for e in ledges if abs(self.E[e]['pdg']) == 6); ng = len(ledges) - nt
        return dict(n_prop=len(ledges), n_top=nt, n_gluon=ng, seq=seq)


# ------------------------------------------------------------------ loop factor numerator
class Factor:
    """Dirac-matrix valued loop function of a contiguous segment line_v[i0..i1] (incl. offline ggg vertex).
    Open (4-dim) labels: non-loop gluon attachments. Value: tensor [open combos, 4, 4] per eps order."""
    def __init__(self, g, f, ev):
        self.g, self.ev, self.L = g, ev, f['loop']
        L = self.L; E = g.E
        self.vs = g.line_v[f['i0']:f['i1'] + 1]; self.es = g.line_e[f['i0']:f['i1']]
        self.ledges = sorted(e for e in E if g.loopof.get(e) == L)
        self.gl_edges = [e for e in self.ledges if E[e]['pdg'] == 21]
        verts = set(self.vs)
        for e in self.gl_edges: verts |= {E[e]['source'], E[e]['target']}
        self.offline = sorted(verts - set(self.vs))
        assert all(g.kind[v] == 'ggg' for v in self.offline), g.name
        # open labels in order of appearance
        self.open = []
        for v in self.vs + self.offline:
            for a in g.glu[v]:
                if not (isinstance(a, int) and g.loopof.get(a) == L): self.open.append((v, a))
        # loop propagators
        rs, m2s, self.lsign = [], [], {}
        for e in self.ledges:
            r4, s = g.mom(e, ev); self.lsign[e] = s
            rs.append(s * r4); m2s.append(1.0 if abs(E[e]['pdg']) == 6 else 0.0)
        self.loop = Loop(rs, m2s)
        self.rank = sum(1 for e in self.es) + len(self.offline)
        # structural key (factor sharing check)
        self.key = hashlib.sha1(json.dumps([[g.kind[v] for v in self.vs], [len(g.glu[v]) for v in self.vs], len(self.offline),
                                            np.round(np.array(rs), 12).tolist(), m2s, [str(a) for _, a in self.open]]).encode()).hexdigest()[:12]

    def edge_mom(self, e, k, D):
        """D-vector of edge e along source->target for loop momentum k (D-vector)"""
        r4, s = self.g.mom(e, self.ev)
        v = emb(r4, D).astype(complex)
        if self.g.loopof.get(e) == self.L: v = v + s * k
        return v

    def numer(self, k, D):
        g = self.g; E = g.E; G = gammas(D); gm = metric(D); n = G.shape[1]; one_ = np.eye(n, dtype=complex)
        nopen = len(self.open)
        out = np.zeros((4 ** nopen, 4, 4), dtype=complex)
        # loop gluon edges: index summed over D. label -> position
        lg = self.gl_edges
        # momentum of a gluon edge incoming to vertex v
        def inc_mom(e, v):
            q = self.edge_mom(e, k, D) if isinstance(e, int) else None
            if isinstance(e, int): return q if E[e]['target'] == v else -q
            p = self.ev.p[0] if e == 'g1' else self.ev.p[1]
            return emb(p, D).astype(complex)
        # fermion propagator numerators (momentum toward t-side vertex)
        props = []
        for i, e in enumerate(self.es):
            q = self.edge_mom(e, k, D); vt = self.vs[i]
            pf = q if E[e]['target'] == vt else -q
            props.append(1j * (slash(pf, D) + one_))
        for oc, ovals in enumerate(itertools.product(range(4), repeat=nopen)):
            oidx = {self.open[i]: ovals[i] for i in range(nopen)}
            tot = np.zeros((n, n), dtype=complex)
            for lvals in itertools.product(range(D), repeat=len(lg)):
                lidx = dict(zip(lg, lvals))
                # weight from loop gluon propagators: -i g_{aa} each
                w = 1.0 + 0j
                for e in lg: w *= -1j * gm[lidx[e], lidx[e]]
                # offline ggg vertex factors (Lorentz part)
                for v in self.offline:
                    legs = g.glu[v]
                    idx = [lidx[a] if (isinstance(a, int) and a in lidx) else oidx[(v, a)] for a in legs]
                    ks = [inc_mom(a, v) for a in legs]
                    w *= V3(idx, ks, gm)
                    if w == 0: break
                if w == 0: continue
                M = one_.copy()
                for i, v in enumerate(self.vs):
                    kd = g.kind[v]
                    if kd == 'ttH': M = M  at  (-1j * one_)
                    elif kd == 'ttg':
                        a = g.glu[v]; assert len(a) == 1
                        a = a[0]
                        mu = lidx[a] if (isinstance(a, int) and a in lidx) else oidx[(v, a)]
                        M = M  at  (1j * G[mu])
                    else: raise ValueError(kd)
                    if i < len(props): M = M  at  props[i]
                tot += w * M
            out[oc] = ptrace(tot, n)
        return out.reshape(-1)

def ptrace(M, n):
    j = n // 4
    return np.einsum('axbx->ab', M.reshape(4, j, 4, j)) / j

def V3(idx, ks, gm):
    """V^{mu nu rho}(k_a,k_b,k_c) = g^{mu nu}(k_a-k_b)^rho + g^{nu rho}(k_b-k_c)^mu + g^{rho mu}(k_c-k_a)^nu (upper)"""
    m, nn, r = idx; ka, kb, kc = ks
    return gm[m, nn] * (ka - kb)[r] + gm[nn, r] * (kb - kc)[m] + gm[r, m] * (kc - ka)[nn]

def colour_tensor(g):
    """C[a1, a2, i, j] for the graph (T matrices along the line from t, f^{abc} at ggg vertices in leg order)."""
    labels = {}
    for v in g.kind:
        for a in g.glu[v]: labels.setdefault(a, None)
    internal = [a for a in labels if isinstance(a, int)]
    C = np.zeros((8, 8, 3, 3), dtype=complex)
    for vals in itertools.product(range(8), repeat=len(internal)):
        ci = dict(zip(internal, vals))
        for a1 in range(8):
            for a2 in range(8):
                col = dict(ci); col['g1'] = a1; col['g2'] = a2
                w = 1.0
                for v, kd in g.kind.items():
                    if kd == 'ggg':
                        l = g.glu[v]; w *= FABC[col[l[0]], col[l[1]], col[l[2]]]
                        if w == 0: break
                if w == 0: continue
                M = np.eye(3, dtype=complex)
                for v in g.line_v:
                    if g.kind[v] == 'ttg': M = M  at  TC[col[g.glu[v][0]]]
                C[a1, a2] += w * M
    return C

# ------------------------------------------------------------------ Born (8 diagrams) and projections
def born_diagrams(ev):
    """list of (colour C[a1,a2,i,j], Lorentz L[mu1, mu2, 4, 4]) for the 8 tree diagrams, D_B = sum C L."""
    G = gammas(4); I = np.eye(4, dtype=complex); p1, p2, p3, p4, p5 = ev.p
    S = lambda q: 1j * (slash(q, 4) + I) / (mdot(q, q) - 1)
    out = []
    inm = {'g1': p1, 'g2': p2, 'H': -p5}
    for perm in itertools.permutations(('g1', 'g2', 'H')):
        L = np.zeros((4, 4, 4, 4), dtype=complex)
        for m1 in range(4):
            for m2 in range(4):
                vf = {'g1': 1j * G[m1], 'g2': 1j * G[m2], 'H': -1j * I}
                q = p3.copy(); M = I.copy()
                for i, x in enumerate(perm):
                    M = M  at  vf[x]; q = q - inm[x]
                    if i < 2: M = M  at  S(q)
                L[m1, m2] = M
        assert np.allclose(q, -p4)
        cols = [x for x in perm if x != 'H']
        C = np.einsum('aij,bjk->abik', TC, TC) if cols == ['g1', 'g2'] else np.einsum('bij,ajk->abik', TC, TC)
        out.append((C, L, 'line ' + '-'.join(perm)))
    # s-channel: ggg(g1, g2, g*) -> -i g/s -> ttg on the line, H before/after
    q = p1 + p2; s = mdot(q, q); gm = metric(4)
    C = np.einsum('abc,cij->abij', FABC, TC)
    for hfirst in (False, True):
        L = np.zeros((4, 4, 4, 4), dtype=complex)
        for m1 in range(4):
            for m2 in range(4):
                Vr = np.array([V3((m1, m2, r), (p1, p2, -q), gm) for r in range(4)])   # upper rho
                cur = sum(Vr[r] * (-1j * gm[r, r] / s) * 1j * G[r] for r in range(4))    # contract with ttg gamma^sigma
                if hfirst: L[m1, m2] = (-1j * I)  at  S(p3 + p5)  at  cur
                else: L[m1, m2] = cur  at  S(-p4 - p5)  at  (-1j * I)
        out.append((C, L, 's-channel H ' + ('t-side' if hfirst else 'tbar-side')))
    return out

def projector(p, q):
    """P_{mu rho} (lower) = -g + (p q + q p)/(p.q)"""
    pl = G4  at  p; ql = G4  at  q
    return -G4 + (np.outer(pl, ql) + np.outer(ql, pl)) / mdot(p, q)

def refs(ev, name):
    p1, p2, p3 = ev.p[0], ev.p[1], ev.p[2]
    if name == 'helicity': return p2, p1
    if name == 'helicity_ref_top': return p3, p3
    raise ValueError(name)

def kin_overlap(ev, LB, LG, ref):
    """sum_hel (B-Lorentz)^* (G-Lorentz): P1_{mu rho} P2_{nu sigma} Tr[(p4-m) bar(LB^{rho sigma}) (p3+m) LG^{mu nu}]"""
    q1, q2 = refs(ev, ref)
    P1 = projector(ev.p[0], q1); P2 = projector(ev.p[1], q2)
    Pt = slash(ev.p[2], 4) + np.eye(4); Ptb = slash(ev.p[3], 4) - np.eye(4)
    tot = 0j
    for r in range(4):
        for s_ in range(4):
            Bb = Ptb  at  bar(LB[r, s_], 4)  at  Pt
            for m in range(4):
                if P1[m, r] == 0: continue
                for n in range(4):
                    if P2[n, s_] == 0: continue
                    tot += P1[m, r] * P2[n, s_] * np.trace(Bb  at  LG[m, n])
    return tot

def born_sq(ev, ref):
    B = born_diagrams(ev); tot = 0j
    for Cb, Lb, _ in B:
        for Cg, Lg, _ in B:
            tot += np.sum(Cb.conj() * Cg) * kin_overlap(ev, Lb, Lg, ref)
    return tot / ev.mt ** 2
