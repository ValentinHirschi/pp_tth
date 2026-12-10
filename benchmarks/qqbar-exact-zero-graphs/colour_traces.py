"""Colour demonstration C2: exact SU(N) algebra for general N (standard library only).

Independent of C1 in both the reading of the graph and the algebra:

* the graph is read by walking each quark line along its fermion arrow (from the incoming-quark leg to the
  incoming-antiquark leg for the light line, from the antitop leg to the top leg for the top line), which
  gives ordered products of generators S_light = T^{a_n} ... T^{a_1} and S_top; three-gluon and ghost
  vertices give f^{abc} (legs in increasing edge number), a four-gluon vertex one of its three f f
  structures;
* the projection onto the conjugate Born colour tensor is then the closed expression
      <B|C> = sum over adjoint indices of  Tr(S_light T^g) Tr(S_top T^g) prod f ,
  and onto the singlet  <S|C> = Tr(S_light) Tr(S_top) prod f ;
* every f is rewritten with  f^{abc} = -2i [Tr(T^a T^b T^c) - Tr(T^b T^a T^c)]  and every repeated adjoint
  index is removed with the SU(N) trace identities
      Tr(T^a X T^a Y) = 1/2 Tr(X) Tr(Y) - 1/(2N) Tr(X Y),
      Tr(T^a X) Tr(T^a Y) = 1/2 Tr(X Y) - 1/(2N) Tr(X) Tr(Y),
      Tr(1) = N,  Tr(T^a) = 0,
  with exact rational arithmetic.  The result is a Laurent polynomial in N; dividing by the Born norm
  (N^2 - 1)/4 (singlet norm N^2) gives alpha(N) (beta(N)) exactly, for every N.
"""
from fractions import Fraction

GLUON, GHOST = 21, 9000005
ADJ = {GLUON, GHOST, -GHOST}


class GQ:
    """Gaussian rational."""
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = Fraction(re), Fraction(im)

    def __add__(self, o):
        return GQ(self.re + o.re, self.im + o.im)

    def __mul__(self, o):
        return GQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __bool__(self):
        return bool(self.re or self.im)

    def __repr__(self):
        if not self.im:
            return str(self.re)
        return "(%s%+si)" % (self.re, self.im) if self.re else "%si" % self.im


class Laurent:
    """Laurent polynomial in N with Gaussian-rational coefficients."""

    def __init__(self, d=None):
        self.d = {k: v for k, v in (d or {}).items() if v}

    @staticmethod
    def mono(power, re=1, im=0):
        return Laurent({power: GQ(re, im)})

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, GQ()) + v
        return Laurent(d)

    def __mul__(self, o):
        d = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                d[k1 + k2] = d.get(k1 + k2, GQ()) + v1 * v2
        return Laurent(d)

    def is_zero(self):
        return not self.d

    def at(self, N):
        return sum(complex(float(v.re), float(v.im)) * float(N) ** k for k, v in self.d.items())

    def divide_by_N2_minus_1(self):
        """Exact division by (N^2 - 1); raises if not exact."""
        d = dict(self.d)
        q = {}
        while d:
            top = max(d)
            c = d.pop(top)
            if not c:
                continue
            if top < min(self.d) - 2 - 40:
                raise ArithmeticError("division does not terminate")
            q[top - 2] = c
            d[top - 2] = d.get(top - 2, GQ()) + c   # subtract c N^{top-2} (N^2 - 1): adds + c N^{top-2}
            d = {k: v for k, v in d.items() if v}
            if d and max(d) < min(self.d) - 2:
                raise ArithmeticError("not divisible by N^2 - 1")
        return Laurent(q)

    def scale(self, re, im=0):
        return self * Laurent.mono(0, re, im)

    def __repr__(self):
        if not self.d:
            return "0"
        parts = []
        for k in sorted(self.d, reverse=True):
            parts.append("%s*N^%d" % (self.d[k], k))
        return " + ".join(parts)

    def to_json(self):
        return {str(k): ([str(v.re), str(v.im)] if v.im else str(v.re)) for k, v in sorted(self.d.items())}


# ---------------------------------------------------------------- reading the graph
def _arrow(edge):
    """(tail, head) of the fermion arrow of an internal quark edge."""
    return (edge["source"], edge["target"]) if edge["pdg"] > 0 else (edge["target"], edge["source"])


def read_graph(route):
    q, qb, t, tb, _ = route["external_vertices"]
    edges = {e["edge"]: e for e in route["edges"]}
    adj_at = {}
    for e in route["edges"]:
        if e["pdg"] in ADJ:
            for v in (e["source"], e["target"]):
                adj_at.setdefault(v, []).append("g%d" % e["edge"])
    fermion_vertices = set()

    def walk(start, stop, comp_edges):
        """Follow arrows from vertex start; return the list of adjoint labels met (in arrow order)."""
        seq, v, seen = [], start, set()
        while True:
            if v in seen:
                raise ValueError("cycle on an open line")
            seen.add(v)
            fermion_vertices.add(v)
            here = [a for a in adj_at.get(v, [])]
            if len(here) > 1:
                raise ValueError("two adjoint legs on a fermion vertex")
            seq += here
            nxt = [edges[e] for e in comp_edges if e in edges and _arrow(edges[e])[0] == v]
            if not nxt:
                if v != stop:
                    raise ValueError("open line ends at the wrong vertex")
                return seq
            v = _arrow(nxt[0])[1]

    strings, traces = {}, []
    for comp in route["fermions"]:
        ext = comp["external"]
        if ext == [0, 1]:
            strings["light"] = walk(q, qb, comp["edges"])
        elif ext == [2, 3]:
            strings["top"] = walk(tb, t, comp["edges"])
        elif not ext:
            # closed loop: walk from any vertex back to itself
            e0 = edges[comp["edges"][0]]
            start = _arrow(e0)[0]
            seq, v = [], start
            while True:
                fermion_vertices.add(v)
                seq += adj_at.get(v, [])
                nxt = [edges[e] for e in comp["edges"] if _arrow(edges[e])[0] == v]
                v = _arrow(nxt[0])[1]
                if v == start:
                    break
            traces.append(tuple(reversed(seq)))
        else:
            raise ValueError("unexpected open line %s" % ext)
    gauge = []
    for v in sorted(adj_at):
        if v in fermion_vertices:
            continue
        labels = sorted(adj_at[v], key=lambda s: int(s[1:]))
        if len(labels) not in (3, 4):
            raise ValueError("gauge vertex with %d legs" % len(labels))
        gauge.append(labels)
    # the arrow-ordered product T^{a_n} ... T^{a_1} as a word, leftmost first
    return tuple(reversed(strings["light"])), tuple(reversed(strings["top"])), traces, gauge


def quartic_count(route):
    return sum(1 for g in read_graph(route)[3] if len(g) == 4)


# ---------------------------------------------------------------- trace algebra
def _canon(tr):
    if not tr:
        return tr
    return min(tr[i:] + tr[:i] for i in range(len(tr)))


def _key(traces):
    return tuple(sorted(_canon(t) for t in traces))


def contract(terms):
    """terms: dict key(tuple of traces) -> Laurent coefficient.  Returns the fully contracted Laurent poly."""
    done = Laurent()
    half = Laurent.mono(0, Fraction(1, 2))
    m_half_N = Laurent.mono(-1, Fraction(-1, 2))
    while terms:
        new = {}
        for traces, coef in terms.items():
            # scalar factors
            traces = list(traces)
            if any(len(t) == 1 for t in traces):
                continue
            n_empty = sum(1 for t in traces if not t)
            traces = [t for t in traces if t]
            if n_empty:
                coef = coef * Laurent.mono(n_empty)
            if not traces:
                done = done + coef
                continue
            a = traces[0][0]
            loc = [(i, j) for i, t in enumerate(traces) for j, x in enumerate(t) if x == a]
            assert len(loc) == 2, (a, traces)
            (i1, j1), (i2, j2) = loc
            rest = [t for k, t in enumerate(traces) if k not in (i1, i2)]
            if i1 == i2:
                t = traces[i1]
                t = t[j1:] + t[:j1]            # (a, X, a, Y)
                k = t.index(a, 1)
                X, Y = t[1:k], t[k + 1:]
                outs = [(half, rest + [X, Y]), (m_half_N, rest + [X + Y])]
            else:
                t1 = traces[i1][j1:] + traces[i1][:j1]
                t2 = traces[i2][j2:] + traces[i2][:j2]
                X, Y = t1[1:], t2[1:]
                outs = [(half, rest + [X + Y]), (m_half_N, rest + [X, Y])]
            for c, trs in outs:
                key = _key(trs)
                new[key] = new.get(key, Laurent()) + coef * c
        terms = {k: v for k, v in new.items() if not v.is_zero()}
    return done


def expand_f(base_traces, fs):
    """Multiply the trace product by prod f^{abc}, each f = -2i [Tr(abc) - Tr(bac)]."""
    terms = {_key(base_traces): Laurent.mono(0)}
    for (a, b, c) in fs:
        new = {}
        for key, coef in terms.items():
            for tr, s in (((a, b, c), Fraction(-2)), ((b, a, c), Fraction(2))):
                k2 = _key(list(key) + [tr])
                new[k2] = new.get(k2, Laurent()) + coef * Laurent.mono(0, 0, s)
        terms = {k: v for k, v in new.items() if not v.is_zero()}
    return terms


def f_list(gauge, choice):
    fs, nq = [], 0
    for labels in gauge:
        if len(labels) == 3:
            fs.append(tuple(labels))
        else:
            a, b, c, d = labels
            x = "x%d" % nq
            pairs = [((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))][choice[nq]]
            nq += 1
            fs += [pairs[0] + (x,), pairs[1] + (x,)]
    return fs


def projections(route, choice=()):
    """Exact (alpha(N), beta(N)) as Laurent polynomials."""
    light, top, loops, gauge = read_graph(route)
    fs = f_list(gauge, choice)
    born = expand_f([light + ("born",), top + ("born",)] + loops, fs)
    sing = expand_f([light, top] + loops, fs)
    p_born = contract(born)
    p_sing = contract(sing)
    alpha = p_born.scale(4).divide_by_N2_minus_1()
    beta = p_sing * Laurent.mono(-2)
    return alpha, beta


def describe_strings(route):
    light, top, loops, gauge = read_graph(route)
    return {"light_line_word": list(light), "top_line_word": list(top), "closed_traces": [list(t) for t in loops],
            "gauge_vertices": gauge}
