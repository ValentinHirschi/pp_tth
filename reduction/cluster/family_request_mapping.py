"""Canonical scalar-request mapper and merger for two-loop gg -> ttH families.

Everything that decides which integrals are shared is exact and kinematics-free:

* A propagator is an integer momentum q = a k + b l + s.(p1,p2,pt,ptbar) and a rational mass^2
  (top-mass units, so the top has mass^2 = 1).
* A sector (set of propagators with positive powers) is canonicalised under every unimodular
  integer loop change (k,l) -> A(k,l) + S p and momentum reversal of single lines.  Two sectors
  are *identical* iff their keys agree (same Feynman integrand after relabelling, same kinematics).
* Kinematic crossings (p1<->p2, pt<->ptbar, both) give *crossing-equivalent* sectors.  Those share
  the reduction structure only; their values are integrals at crossed kinematics.

Word maps are exact: the source chart's 11 functions (8 propagators, 3 ISPs) are rewritten in
the target chart through the integer loop map, constants use the exact rational Gram matrix of
the event chart, and numerator powers are expanded as polynomials with Fraction coefficients.
A word can only be mapped if all of its denominators land on target propagators exactly.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction as Q
from functools import lru_cache


EXTERNALS = ("p1", "p2", "pt", "ptbar")
# permutation of external labels: crossed momentum list = [p[perm[0]], ..., p[perm[3]]]
CROSSINGS = {"id": (0, 1, 2, 3), "beam": (1, 0, 2, 3), "top": (0, 1, 3, 2), "beam+top": (1, 0, 3, 2)}
BASIS = ("k^2", "l^2", "k.l", "2k.p1", "2k.p2", "2k.pt", "2k.ptbar", "2l.p1", "2l.p2", "2l.pt", "2l.ptbar")
GRAM_INDEX = [(i, j) for i in range(4) for j in range(i, 4)]


# ----------------------------------------------------------------------------- exact kinematics
def gram_from_chart(coords):
    """Exact 4x4 Gram matrix of (p1,p2,pt,ptbar) in top-mass units from the rational event chart.

    Same formula as examples/contract_graph/scalar_requests.rs (p1^2=p2^2=0, pt^2=ptbar^2=1).
    """
    q = [Q(c) for c in coords]
    one, half = Q(1), Q(1, 2)
    g = [[Q(0)] * 4 for _ in range(4)]
    g[2][2] = g[3][3] = one
    g[0][1] = q[1] * half
    g[0][2] = (one - q[2]) * half
    g[0][3] = (one - q[3]) * half
    g[1][2] = (one - q[4]) * half
    g[1][3] = (one - q[5]) * half
    g[2][3] = (q[0] - q[1]) * half - one + g[0][2] + g[0][3] + g[1][2] + g[1][3]
    for i in range(4):
        for j in range(i + 1, 4):
            g[j][i] = g[i][j]
    return g


# ----------------------------------------------------------------------------- affine functions
class Fn:
    """Affine function of the loop scalar products: loop . BASIS + sum_ij gram_ij p_i.p_j + const."""

    __slots__ = ("loop", "gram", "const")

    def __init__(self, loop, gram=None, const=Q(0)):
        self.loop = tuple(Q(x) for x in loop)
        self.gram = tuple(Q(x) for x in (gram if gram is not None else [0] * 10))
        self.const = Q(const)

    @staticmethod
    def propagator(mom, m2):
        a, b, s = mom[0], mom[1], mom[2:]
        loop = [a * a, b * b, 2 * a * b] + [a * x for x in s] + [b * x for x in s]
        gram = [s[i] * s[j] * (1 if i == j else 2) for i, j in GRAM_INDEX]
        return Fn(loop, gram, -Q(m2))

    def constant(self, G):
        return sum((c * G[i][j] for c, (i, j) in zip(self.gram, GRAM_INDEX)), self.const)

    def crossed(self, perm):
        loop = list(self.loop)
        for i in range(4):
            loop[3 + perm[i]] = self.loop[3 + i]
            loop[7 + perm[i]] = self.loop[7 + i]
        gram = [Q(0)] * 10
        for c, (i, j) in zip(self.gram, GRAM_INDEX):
            a, b = sorted((perm[i], perm[j]))
            gram[GRAM_INDEX.index((a, b))] += c
        return Fn(loop, gram, self.const)

    def key(self):
        return (self.loop, self.gram, self.const)


def snap_constant(value, G, tol=1e-9):
    """Express a binary64 ISP constant exactly as c*G_ij + d (small c, d); raises if ambiguous."""
    if abs(value) < 1e-300:
        return [Q(0)] * 10, Q(0)
    hits = []
    for idx, (i, j) in enumerate(GRAM_INDEX):
        for c in (Q(1), Q(-1), Q(1, 2), Q(-1, 2), Q(2), Q(-2)):
            for d in (Q(0), Q(1), Q(-1), Q(1, 2), Q(-1, 2)):
                if abs(float(c * G[i][j] + d) - value) <= tol * max(1.0, abs(value)):
                    gram = [Q(0)] * 10
                    gram[idx] = c * (1 if i == j else 2)  # gram coefficient multiplies p_i.p_j once
                    hits.append((idx, c, d, gram))
    vals = {float(c * G[GRAM_INDEX[idx][0]][GRAM_INDEX[idx][1]] + d) for idx, c, d, _ in hits}
    if not hits or len(vals) > 1:
        raise ValueError(f"cannot snap ISP constant {value!r} uniquely")
    idx, c, d, gram = hits[0]
    # store as coefficient of the symmetric product counted once
    gram = [Q(0)] * 10
    gram[idx] = c
    return gram, d


# ----------------------------------------------------------------------------- loop maps
def mom_dot_basis(x, y):
    """Scalar product of two loop-momentum vectors x=(a,b,s), y=(c,d,t) in BASIS + gram + const."""
    a, b, s = x[0], x[1], x[2:]
    c, d, t = y[0], y[1], y[2:]
    loop = [a * c, b * d, a * d + b * c]
    loop += [Q(a * t[i] + c * s[i], 2) for i in range(4)]
    loop += [Q(b * t[i] + d * s[i], 2) for i in range(4)]
    gram = [Q(0)] * 10
    for i in range(4):
        for j in range(4):
            if s[i] * t[j]:
                gi = GRAM_INDEX.index(tuple(sorted((i, j))))
                gram[gi] += s[i] * t[j]
    return Fn(loop, gram)


def transform_fn(f: Fn, A, S):
    """Rewrite f(k_F,l_F) with (k_F,l_F) = A (k,l) + S p as a Fn of (k,l)."""
    mk = (A[0][0], A[0][1], *S[0])
    ml = (A[1][0], A[1][1], *S[1])
    unit = [(0, 0, *(1 if i == j else 0 for i in range(4))) for j in range(4)]
    images = [mom_dot_basis(mk, mk), mom_dot_basis(ml, ml), mom_dot_basis(mk, ml)]
    images += [scale_fn(mom_dot_basis(mk, unit[j]), 2) for j in range(4)]
    images += [scale_fn(mom_dot_basis(ml, unit[j]), 2) for j in range(4)]
    loop = [Q(0)] * 11
    gram = list(f.gram)
    for coef, img in zip(f.loop, images):
        if coef:
            for i in range(11):
                loop[i] += coef * img.loop[i]
            for i in range(10):
                gram[i] += coef * img.gram[i]
    return Fn(loop, gram, f.const)


def scale_fn(f, c):
    return Fn([c * x for x in f.loop], [c * x for x in f.gram], c * f.const)


def inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    if det not in (1, -1):
        raise ValueError("loop map is not unimodular")
    return ((A[1][1] * det, -A[0][1] * det), (-A[1][0] * det, A[0][0] * det))


def mat2(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(2)) for j in range(len(B[0]))) for i in range(2))


def compose(F_to_C, T_to_C):
    """(k,l)_F = A_F c + S_F p and (k,l)_T = A_T c + S_T p  ->  (k,l)_F = A (k,l)_T + S p."""
    (AF, SF), (AT, ST) = F_to_C, T_to_C
    ATi = inv2(AT)
    A = mat2(AF, ATi)
    AS = mat2(A, ST)
    S = tuple(tuple(SF[i][j] - AS[i][j] for j in range(4)) for i in range(2))
    return A, S


def invert_map(m):
    A, S = m
    Ai = inv2(A)
    AS = mat2(Ai, S)
    return Ai, tuple(tuple(-x for x in row) for row in AS)


# ----------------------------------------------------------------------------- sector keys
def _norm(t):
    for x in t:
        if x:
            return t if x > 0 else tuple(-y for y in t)
    return t


def loop_rank(props):
    vs = [(p[0][0], p[0][1]) for p in props]
    if any(a * d - b * c for (a, b), (c, d) in itertools.combinations(vs, 2)):
        return 2
    return 1 if any(v != (0, 0) for v in vs) else 0


def canonical_sector(props, perm=None):
    """props: tuple of (mom6, m2).  Returns (key, frames); frames map (k,l)_F = A c + S p."""
    if perm is not None:
        props = tuple(((p[0], p[1], *[p[2 + perm.index(i)] for i in range(4)]), m) for p, m in props)
    return _canonical_sector(tuple(props))


@lru_cache(maxsize=None)
def _canonical_sector(props):
    best, frames = None, []
    n = len(props)
    for i, j in itertools.permutations(range(n), 2):
        (qi, mi), (qj, mj) = props[i], props[j]
        for si, sj in itertools.product((1, -1), repeat=2):
            B = ((si * qi[0], si * qi[1]), (sj * qj[0], sj * qj[1]))
            det = B[0][0] * B[1][1] - B[0][1] * B[1][0]
            if det not in (1, -1):
                continue
            Bi = inv2(B)
            C = ((si * x for x in qi[2:]), (sj * x for x in qj[2:]))
            C = tuple(tuple(r) for r in C)
            BiC = mat2(Bi, C)
            S = tuple(tuple(-x for x in r) for r in BiC)  # (k,l)_F = Bi c + S p
            out = []
            for q, m in props:
                ab = (q[0] * Bi[0][0] + q[1] * Bi[1][0], q[0] * Bi[0][1] + q[1] * Bi[1][1])
                s = tuple(q[2 + t] + q[0] * S[0][t] + q[1] * S[1][t] for t in range(4))
                out.append((_norm((*ab, *s)), m))
            key = tuple(sorted(out))
            frame = (Bi, S)
            if best is None or key < best:
                best, frames = key, [frame]
            elif key == best:
                frames.append(frame)
    if best is None:
        return None, []
    return best, frames


# ----------------------------------------------------------------------------- charts
class Chart:
    """8 propagators (native edges in slot order) + 3 ISPs, all as exact Fn."""

    def __init__(self, name, props, isps, G, crossing="id"):
        self.name, self.props, self.G, self.crossing = name, tuple(props), G, crossing
        self.fns = [Fn.propagator(q, m) for q, m in self.props] + list(isps)
        M = [list(f.loop) for f in self.fns]
        self.Minv = mat_inverse(M)
        self.consts = [f.constant(G) for f in self.fns]

    @staticmethod
    def from_native(name, graph, edge_order, isp_forms, isp_constants, G):
        edges = {e["edge"]: e for e in graph["edges"]}
        props = []
        for e in edge_order:
            ed = edges[e]
            if ed["loops"] == [0, 0]:
                raise ValueError("tree edge in loop chart")
            props.append(((*ed["loops"], *ed["shift"]), Q(0) if ed["massless"] else Q(1)))
        isps = []
        for form, c in zip(isp_forms, isp_constants):
            loop = [Q(x) for x in form]
            assert all(abs(float(x) - y) == 0 for x, y in zip(loop, form))
            gram, d = snap_constant(float(c), G)
            isps.append(Fn(loop, gram, d))
        return Chart(name, props, isps, G)

    def crossed(self, cname):
        perm = CROSSINGS[cname]
        props = [((q[0], q[1], *[q[2 + perm.index(i)] for i in range(4)]), m) for q, m in self.props]
        isps = [f.crossed(perm) for f in self.fns[8:]]
        c = Chart(self.name, props, isps, self.G, cname)
        # sanity: crossing a propagator Fn equals propagator of crossed momentum
        for f, g in zip(self.fns[:8], c.fns[:8]):
            assert f.crossed(perm).key() == g.key()
        return c

    def sector_props(self, mask):
        return tuple(self.props[i] for i in range(8) if mask >> i & 1)

    # --- numerics (independent evaluation from Cartesian loop momenta)
    def evaluate(self, k, l, mu, P):
        """Chart functions at Cartesian D-dim loop momenta. P: 4x4 float momenta (top units)."""
        import numpy as np

        gm = np.diag([1.0, -1, -1, -1])
        dot = lambda a, b: a @ gm @ b
        m11, m12, m22 = mu
        sp = [dot(k, k) - m11, dot(l, l) - m22, dot(k, l) - m12]
        sp += [2 * dot(k, p) for p in P] + [2 * dot(l, p) for p in P]
        sp = np.array(sp)
        # external products use the exact rational event chart, exactly as the native scalar conversion does
        if not hasattr(self, "_fl"):
            self._fl = (np.array([[float(x) for x in f.loop] for f in self.fns]), np.array([float(c) for c in self.consts]))
        L, c = self._fl
        return L @ sp + c


def mat_inverse(M):
    n = len(M)
    aug = [list(map(Q, row)) + [Q(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next((r for r in range(c, n) if aug[r][c] != 0), None)
        if p is None:
            raise ValueError("chart functions are not independent")
        aug[c], aug[p] = aug[p], aug[c]
        piv = aug[c][c]
        aug[c] = [x / piv for x in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                f = aug[r][c]
                aug[r] = [x - f * y for x, y in zip(aug[r], aug[c])]
    return [row[n:] for row in aug]


# ----------------------------------------------------------------------------- word maps
class FunctionMap:
    """Source chart functions written in target chart functions: f_i = sum_j alpha_ij g_j + beta_i."""

    def __init__(self, src: Chart, dst: Chart, loop_map):
        A, S = loop_map
        self.loop_map = loop_map
        self.forms = []
        for f in src.fns:
            t = transform_fn(f, A, S)
            alpha = [sum(t.loop[i] * dst.Minv[i][j] for i in range(11)) for j in range(11)]
            beta = t.constant(src.G) - sum(a * c for a, c in zip(alpha, dst.consts))
            self.forms.append((tuple((j, a) for j, a in enumerate(alpha) if a), beta))
        self._pow = {}

    def is_identity_on(self, i):
        terms, beta = self.forms[i]
        return len(terms) == 1 and terms[0][1] == 1 and beta == 0

    def target_slot(self, i):
        terms, beta = self.forms[i]
        if len(terms) == 1 and terms[0][1] == 1 and beta == 0 and terms[0][0] < 8:
            return terms[0][0]
        return None

    def power(self, i, n):
        key = (i, n)
        if key not in self._pow:
            terms, beta = self.forms[i]
            lin = {(): beta} if beta else {}
            for j, a in terms:
                lin[(j,)] = lin.get((j,), Q(0)) + a
            res = {(): Q(1)}
            for _ in range(n):
                res = poly_mul(res, lin)
            self._pow[key] = res
        return self._pow[key]

    def map_word(self, word):
        den = [0] * 11
        for i in range(11):
            if word[i] > 0:
                j = self.target_slot(i)
                if j is None:
                    return None
                den[j] += word[i]
        poly = {(): Q(1)}
        for i in range(11):
            if word[i] < 0:
                poly = poly_mul(poly, self.power(i, -word[i]))
        out = {}
        for mono, c in poly.items():
            if not c:
                continue
            w = list(den)
            for j in mono:
                w[j] -= 1
            w = tuple(w)
            out[w] = out.get(w, Q(0)) + c
        return {w: c for w, c in out.items() if c}


def poly_mul(a, b):
    out = {}
    for ma, ca in a.items():
        for mb, cb in b.items():
            m = tuple(sorted(ma + mb))
            out[m] = out.get(m, Q(0)) + ca * cb
    return {m: c for m, c in out.items() if c}


def word_mask(word):
    return sum(1 << i for i in range(8) if word[i] > 0)


# ----------------------------------------------------------------------------- registry
class Registry:
    """Ordered target charts.  Identity-crossing entries always precede crossed ones.

    For each sector key the first chart (in priority order) that contains it is the canonical
    target; every copy of the key inside that chart (symmetric subsectors) is kept as a candidate.
    """

    def __init__(self, charts, crossings=("id",)):
        self.entries = {}  # key -> (priority, target, [(mask, frame), ...])
        self.charts = {}
        self.order = []
        pri = 0
        for cname in crossings:
            for ch in charts:
                cc = ch if cname == "id" else ch.crossed(cname)
                target = (ch.name, cname)
                self.charts[target] = cc
                self.order.append(target)
                for mask in range(1, 256):
                    props = cc.sector_props(mask)
                    if loop_rank(props) < 2:
                        continue
                    key, frames = canonical_sector(props)
                    hit = self.entries.get(key)
                    if hit is None:
                        self.entries[key] = (pri, target, [(mask, frames[0])])
                    elif hit[1] == target:
                        hit[2].append((mask, frames[0]))
                pri += 1

    def lookup(self, key):
        return self.entries.get(key)


class SourceMapping:
    """Maps every word of one source chart into the registry with automorphism-minimal images."""

    def __init__(self, src: Chart, registry: Registry):
        self.src, self.reg = src, registry
        self.fmaps = {}
        self.sector_info = {}

    def _fmap(self, target, loop_map):
        k = (target, loop_map)
        if k not in self.fmaps:
            self.fmaps[k] = FunctionMap(self.src, self.reg.charts[target], loop_map)
        return self.fmaps[k]

    def sector(self, mask):
        if mask not in self.sector_info:
            props = self.src.sector_props(mask)
            if loop_rank(props) < 2:
                self.sector_info[mask] = None
            else:
                key, frames = canonical_sector(props)
                hit = self.reg.lookup(key)
                if hit is None:
                    raise KeyError("sector absent from registry")
                _, target, copies = hit
                maps = sorted({compose(f, tframe) for f in frames for _, tframe in copies})
                self.sector_info[mask] = (key, target, tuple(m for m, _ in copies), maps, len(frames))
        return self.sector_info[mask]

    def map_word(self, word):
        """Returns (target, loop_map, {target word: Fraction}) or None for a free-loop (zero) sector."""
        info = self.sector(word_mask(word))
        if info is None:
            return None
        key, target, tmask, maps, nauto = info
        best = None
        for m in maps:
            img = self._fmap(target, m).map_word(word)
            if img is None:
                raise AssertionError("sector map does not carry denominators onto target propagators")
            rep = (len(img), tuple(sorted(img.items())))  # fewest terms first, then lexicographic
            if best is None or rep < best[0]:
                best = (rep, m, img)
        return target, best[1], best[2]


def lcm_den(values):
    d = 1
    for v in values:
        d = d * v.denominator // math.gcd(d, v.denominator)
    return d
