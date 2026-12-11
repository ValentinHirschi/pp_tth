"""Independent penta-bubble model (reviewer code; nothing imported from the producer's src/ or kernel/).

Graph builder from the route edge data, Born, HV two-trace numerator via an explicit 16x16 Clifford algebra
(first D gammas of the 8-dim algebra, D = 4..8, polynomial in D fitted exactly), Ward reduction of the
longitudinal (l l) part, colour factors via explicit Gell-Mann matrices.

Conventions (mine, derived; calibrated on the released D113):
  vertex q-q-g: i gamma^mu ; Yukawa: -i ; fermion prop i(k/+m)/(k^2-m^2) = -i(k/+m)/D_k, D_k = -k^2+m^2-i0
  gluon -i g/k^2 = i g/D ; dressed gluon i b'(eps)[g/D_C^(1+eps) + l l/D_C^(2+eps)]
  outer loop d^Dl/(2pi)^D -> i/(16 pi^2) d^Dl/(i pi^(D/2)) (raw)
  Q = 2 sum_spins B* M, B = (i/s)[v2 g^b u1][u3 G_b v4]
"""
import gzip
import itertools
import json
import math

import numpy as np

# ---------------- Clifford algebra -----------------
_s0 = np.eye(2, dtype=complex)
_s1 = np.array([[0, 1], [1, 0]], dtype=complex)
_s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
_s3 = np.array([[1, 0], [0, -1]], dtype=complex)


def _kron(ms):
    r = np.array([[1.0 + 0j]])
    for m in ms:
        r = np.kron(r, m)
    return r


_E = []
for _k in range(4):
    _E.append(_kron([_s3] * _k + [_s1] + [_s0] * (3 - _k)))
    _E.append(_kron([_s3] * _k + [_s2] + [_s0] * (3 - _k)))
GUP = np.array([_E[0]] + [1j * _E[m] for m in range(1, 8)])  # gamma^mu, mu = 0..7
GMET = np.diag([1.0] + [-1.0] * 7)
GLO = np.array([GMET[m, m] * GUP[m] for m in range(8)])  # gamma_mu
I16 = np.eye(16, dtype=complex)
TRN = 4.0 / 16.0  # normalised trace: Tr 1 = 4


def check_clifford():
    for a in range(8):
        for b in range(8):
            ac = GUP[a] @ GUP[b] + GUP[b] @ GUP[a]
            assert np.allclose(ac, 2 * GMET[a, b] * I16)
    return True


def slash(p):
    p = np.asarray(p, dtype=float)
    return p[0] * GUP[0] - p[1] * GUP[1] - p[2] * GUP[2] - p[3] * GUP[3]


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


# ---------------- event -----------------
def load_event(path):
    d = json.load(open(path))
    P = [np.array(p, dtype=float) for p in d['momenta_GeV']]
    return P, float(d['mt_GeV']), float(d['mh_GeV'])


# ---------------- graph builder -----------------
def load_routes(path, names):
    d = json.loads(gzip.open(path).read())
    return {r['name']: r for r in d['routes'] if r['name'] in names}


class Graph:
    """Parsed penta-bubble / dressed-box graph. Momenta as (a, e): a*l + sum_i e_i p_i (i = p1..p4)."""

    def __init__(self, route):
        self.name = route['name']
        self.id = route['id']
        self.route = route
        self.vertices = route['vertices']
        E = {e['edge']: e for e in route['edges']}
        self.E = E
        ext = route['external_vertices']
        self.vq, self.vqb, self.vt, self.vtb, self.vH = ext
        bubble = [f for f in route['fermions'] if not f['external']]
        assert len(bubble) == 1
        self.bubble = bubble[0]['edges']
        bverts = set()
        for e in self.bubble:
            bverts |= {E[e]['source'], E[e]['target']}
        self.bverts = bverts
        gl = [e for e in E.values() if e['pdg'] == 21]
        dressed = [e for e in gl if e['source'] in bverts or e['target'] in bverts]
        plain = [e for e in gl if e not in dressed]
        assert len(dressed) == 2 and len(plain) == 1, (self.name, len(dressed), len(plain))
        self.dressed, self.plain = dressed, plain[0]
        c0 = dressed[0]['coeff']
        nz = [k for k in (0, 1) if c0[k] != 0]
        assert len(nz) == 1 and abs(c0[nz[0]]) == 1
        self.kout = nz[0]
        self.sig0 = c0[self.kout]
        self.Q0 = np.array(c0[2:], dtype=float)
        # l := momentum of dressed[0] along source->target
        self.light_int = [e for e in route['fermions'][0]['edges'] if e >= 5]
        self.top_int = [e for e in route['fermions'][1]['edges'] if e >= 5]
        assert route['fermions'][0]['pdg'] == 1 and route['fermions'][1]['pdg'] == 6
        # dressed vertex endpoints and l_in at each
        self.cverts = {}
        for d in dressed:
            a, e = self.mom(d['coeff'])
            assert np.allclose(e, 0) and abs(a) == 1, (self.name, a, e)
            if d['source'] in bverts:
                v = d['target']; lin = a      # momentum a*l flows into v
            else:
                v = d['source']; lin = -a
            self.cverts[v] = lin
        p = self.plain
        self.averts = [p['source'], p['target']]
        for v, lab in list(self.cverts.items()) + [(x, 'A') for x in self.averts]:
            pass

    def mom(self, c):
        """coeff (loop0, loop1, p1..p4) -> (a, e) with momentum = a l + e.p"""
        other = 1 - self.kout
        assert c[other] == 0, c
        a = c[self.kout] * self.sig0
        e = np.array(c[2:], dtype=float) - a * self.Q0
        return int(a), e

    def boson_at(self, v):
        labs = []
        for e in self.E.values():
            if e['pdg'] == 21 and v in (e['source'], e['target']):
                labs.append('C' if e in self.dressed else 'A')
        if v == self.vH:
            labs.append('H')
        assert len(labs) == 1, (self.name, v, labs)
        return labs[0]

    def walk(self, internal, start, end, mass):
        flows = {}
        for eid in internal:
            e = self.E[eid]
            a, ev = self.mom(e['coeff'])
            if e['pdg'] > 0:
                fr, to = e['source'], e['target']
            else:
                fr, to = e['target'], e['source']; a, ev = -a, -ev
            assert fr not in flows
            flows[fr] = (to, a, ev, eid)
        seq = []
        v = start
        while True:
            seq.append(('V', self.boson_at(v), v))
            if v == end:
                break
            to, a, ev, eid = flows[v]
            seq.append(('S', a, ev, mass, eid))
            v = to
        assert len(seq) == 2 * len(internal) + 1
        return seq[::-1]  # left (later in fermion flow) -> right

    def strings(self):
        L = self.walk(self.light_int, self.vq, self.vqb, 'zero')
        T = self.walk(self.top_int, self.vtb, self.vt, 'top')
        return L, T


def vec(e, P):
    return e[0] * P[0] + e[1] * P[1] + e[2] * P[2] + e[3] * P[3]


# ---------------- terms -----------------
class Term:
    """const * Tr_L Tr_T / prod D_i^nu_i ; nu of the dressed propagator = cpow (1 or 2) + eps."""

    def __init__(self, L, T, cont_C, const, cpow, label):
        self.L, self.T, self.cont_C, self.const, self.cpow, self.label = L, T, cont_C, const, cpow, label


def ward_side(seq, lin_sign, end_kin):
    """Replace (i gamma^C) contracted with l by the Ward identity.  Returns list of (coef, seq').
    end_kin: (left_end_zero, right_end_zero): external spinor annihilates (k/ - m) at that end (always True here)."""
    i = [k for k, f in enumerate(seq) if f[0] == 'V' and f[1] == 'C']
    assert len(i) == 1
    i = i[0]
    out = []
    # term 1: S(k_out)(k_out/-m) -> i : remove left S and V ; coef -sigma
    if i - 1 >= 0:
        assert seq[i - 1][0] == 'S'
        out.append((-lin_sign, seq[:i - 1] + seq[i + 1:]))
    # term 2: -(k_in/-m) S(k_in) -> -i : remove V and right S ; coef +sigma
    if i + 1 < len(seq):
        assert seq[i + 1][0] == 'S'
        out.append((+lin_sign, seq[:i] + seq[i + 2:]))
    return out


def build_terms(g, part):
    """part: 'metric' | 'long' | 'int' (nu_C = 1, metric numerator, no b).  const excludes b, measure, Born const."""
    L, T = g.strings()
    vL = [f[2] for f in L if f[0] == 'V' and f[1] == 'C'][0]
    vT = [f[2] for f in T if f[0] == 'V' and f[1] == 'C'][0]
    if part in ('metric', 'int'):
        return [Term(L, T, True, 1j, 1, part)]  # i from i b'
    terms = []
    for cL, Lp in ward_side(L, g.cverts[vL], None):
        for cT, Tp in ward_side(T, g.cverts[vT], None):
            terms.append(Term(Lp, Tp, False, 1j * cL * cT, 2, 'long[%+d,%+d]' % (cL, cT)))
    return terms


# ---------------- numerator / propagators of a term -----------------
def term_props(g, term, P, mt):
    """loop propagators: list of dict(q=4vec, m2, kind) ; kind 'C' dressed, 'A' plain gluon, 'S' fermion."""
    props = [dict(q=np.zeros(4), m2=0.0, kind='C', key='C')]
    tree_const = 1.0 + 0j
    a, e = g.mom(g.plain['coeff'])
    if a != 0:
        props.append(dict(q=a * vec(e, P), m2=0.0, kind='A', key='A'))
    else:
        k = vec(e, P)
        tree_const *= -1j / mdot(k, k)
    slots = []
    for side, seq in (('L', term.L), ('T', term.T)):
        for f in seq:
            if f[0] == 'S' and f[1] != 0:
                m2 = mt * mt if f[3] == 'top' else 0.0
                props.append(dict(q=f[1] * vec(f[2], P), m2=m2, kind='S', key='S%d' % f[4], sig=f[1],
                                  m=(mt if f[3] == 'top' else 0.0), eid=f[4]))
    return props, tree_const


def factor_ops(seq, props, P, mt, D, side):
    """einsum operands for a string. returns list of (array, labels) where labels are open (non-matrix) labels."""
    J = len(props)
    pidx = {p.get('eid'): j for j, p in enumerate(props) if p['kind'] == 'S'}
    ops = []
    const = 1.0 + 0j
    nslot = 0
    for f in seq:
        if f[0] == 'V':
            if f[1] == 'H':
                const *= -1j
                continue
            const *= 1j
            G = GUP if side == 'L' else GLO
            ops.append((G[:D], f[1]))
        else:
            a, e = f[1], f[2]
            m = mt if f[3] == 'top' else 0.0
            if a == 0:  # tree propagator
                k = vec(e, P)
                M = 1j * (slash(k) + m * I16) / (mdot(k, k) - m * m)
                ops.append((M[None], None))
            else:
                const *= -1j
                j0 = pidx[f[4]]
                sig = a
                arr = np.zeros((D + J, 16, 16), dtype=complex)
                arr[:D] = sig * GUP[:D]
                q0 = props[j0]['q']
                for j in range(J):
                    arr[D + j] = sig * slash(q0 - props[j]['q']) + m * I16
                ops.append((arr, 'slot'))
                nslot += 1
    return ops, const


def born_closing(P, mt, D):
    p1, p2, p3, p4, pH = P
    k34 = p3 + pH
    k4H = p4 + pH
    D34 = mdot(k34, k34) - mt * mt
    D4H = mdot(k4H, k4H) - mt * mt
    # Gbar_b (lower b) = gamma_b (p3/+pH/+m)/D34 + (-p4/-pH/+m) gamma_b/D4H
    Gb = np.array([GLO[b] @ (slash(k34) + mt * I16) / D34 + (-slash(k4H) + mt * I16) @ GLO[b] / D4H for b in range(4)])
    closeL = [(slash(p1)[None], None), (GUP[:4], 'b'), (slash(p2)[None], None)]
    closeT = [((slash(p4) - mt * I16)[None], None), (Gb, 'b'), ((slash(p3) + mt * I16)[None], None)]
    return closeL, closeT


_LETTERS = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def _string_trace(ops):
    """trace of the ordered product; returns (tensor, labels) with one axis per indexed op (in order)."""
    X = I16.copy()
    labels = []
    for arr, l in ops:
        if l is None:
            X = X @ arr[0]
        else:
            X = np.matmul(X[..., None, :, :], arr)
            labels.append(l)
    return np.trace(X, axis1=-2, axis2=-1) * TRN, labels


def trace_tensor(g, term, props, P, mt, D):
    """N[s1..sr] (slot indices in range D+J) for given integer D, with A, C(if cont_C), b contracted."""
    opsL, cL = factor_ops(term.L, props, P, mt, D, 'L')
    opsT, cT = factor_ops(term.T, props, P, mt, D, 'T')
    clL, clT = born_closing(P, mt, D)
    tL, labL = _string_trace(opsL + clL)
    tT, labT = _string_trace(opsT + clT)
    letters = iter(_LETTERS)
    fixed = {'A': next(letters), 'C': next(letters), 'b': next(letters)}
    sl = []

    def subs(labs):
        out = ''
        for l in labs:
            if l == 'slot':
                c = next(letters); sl.append(c); out += c
            else:
                out += fixed[l]
        return out
    sL = subs(labL); sT = subs(labT)
    N = np.einsum(sL + ',' + sT + '->' + ''.join(sl), tL, tT)
    return N, cL * cT, len(sl)


def numer_poly(N, D, J, r):
    """dict j -> array over x-index tuples (shape (J,)*(r-2j)) : N_j(x) = sum coef * prod x."""
    gD = GMET[:D, :D]
    out = {}
    slots = list(range(r))
    for j in range(r // 2 + 1):
        acc = np.zeros((J,) * (r - 2 * j), dtype=complex)
        for ell in itertools.combinations(slots, 2 * j):
            for pairing in _pairings(list(ell)):
                rest = [s for s in slots if s not in ell]
                # build einsum
                letters = list(_LETTERS[:r])
                subsN = ''.join(letters)
                ops, subs = [N], [subsN]
                sl = [slice(None)] * r
                for s in rest:
                    sl[s] = slice(D, D + J)
                for s in ell:
                    sl[s] = slice(0, D)
                Ns = N[tuple(sl)]
                ops = [Ns]
                for (u, v) in pairing:
                    ops.append(gD); subs.append(letters[u] + letters[v])
                out_l = ''.join(letters[s] for s in rest)
                acc = acc + np.einsum(','.join(subs) + '->' + out_l, *ops)
        out[j] = acc
    return out


def _pairings(lst):
    if not lst:
        yield []
        return
    a = lst[0]
    for k in range(1, len(lst)):
        b = lst[k]
        rest = lst[1:k] + lst[k + 1:]
        for p in _pairings(rest):
            yield [(a, b)] + p


def term_numerator(g, term, P, mt, Ds=(4, 5, 6, 7, 8)):
    """returns props, const (complex, incl. vertex/prop i's and tree consts and term.const), r,
    poly: dict j -> dict exps(tuple len J) -> np.array of eps-coefficients (D = 4-2eps), and fit diagnostics."""
    props, tconst = term_props(g, term, P, mt)
    J = len(props)
    vals = []
    for D in Ds:
        N, c, r = trace_tensor(g, term, props, P, mt, D)
        vals.append(numer_poly(N, D, J, r))
    const = c * tconst * term.const
    if any(p['kind'] == 'A' for p in props):
        const *= 1j  # -i g/k^2 = i g / D_A
    # fit polynomial in D for each coefficient
    Ds = np.array(Ds, dtype=float)
    V = np.vander(Ds, len(Ds), increasing=True)
    poly = {}
    diag = {}
    for j in vals[0]:
        arrs = np.array([v[j] for v in vals])  # (nD, J,...)
        flat = arrs.reshape(len(Ds), -1)
        cD = np.linalg.solve(V, flat)  # coefficients of D^k
        scale = np.abs(flat).max() + 1e-300
        diag[j] = float(np.abs(cD[-1]).max() * 8 ** 4 / scale)
        # convert to eps: D = 4 - 2 eps
        ce = np.zeros_like(cD)
        for k in range(cD.shape[0]):
            for i in range(k + 1):
                ce[i] += cD[k] * math.comb(k, i) * 4.0 ** (k - i) * (-2.0) ** i
        ce = ce.reshape((len(Ds),) + arrs.shape[1:])
        dct = {}
        rr = arrs.ndim - 1
        for idx in itertools.product(range(J), repeat=rr):
            ex = [0] * J
            for i in idx:
                ex[i] += 1
            ex = tuple(ex)
            dct[ex] = dct.get(ex, 0) + ce[(slice(None),) + idx]
        poly[j] = dct
    return props, const, r, poly, diag


# ---------------- colour -----------------
def gellmann():
    l = np.zeros((8, 3, 3), dtype=complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / math.sqrt(3)
    return l / 2


def colour_factor(g):
    """sum_colours conj(Born colour) x graph colour; bubble Tr(T^c T^d) = T_F delta."""
    T = gellmann()
    L, Tt = g.strings()
    labsL = [f[1] for f in L if f[0] == 'V' and f[1] in 'AC']
    labsT = [f[1] for f in Tt if f[0] == 'V' and f[1] in 'AC']
    TF = 0.5
    tot = 0
    for a in range(8):
        for c in range(8):
            idx = {'A': a, 'C': c}
            ML = np.eye(3, dtype=complex)
            for x in labsL:
                ML = ML @ T[idx[x]]
            MT = np.eye(3, dtype=complex)
            for x in labsT:
                MT = MT @ T[idx[x]]
            for b in range(8):
                # Born: T^b_{ji} (light, row = qbar side) T^b_{kl} (top, row = t side); conj
                tot += TF * np.sum(np.conj(T[b]) * ML) * np.sum(np.conj(T[b]) * MT)
    return tot
