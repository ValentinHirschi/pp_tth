"""Exact SU(N) colour algebra for the ordered gg -> t tbar basis (standard library only).

A colour tensor C^{AB}_{ij} is a product of factors
    ("T", (a, o, i))   (T^a)_{o i}          ("d", (o, i))   delta_{o i}
    ("f", (a, b, c))   f^{abc}              ("D", (a, b))   delta^{ab}   (adjoint)
with external labels A, B (gluons g1, g2), i (outgoing top) and j (outgoing antitop), all other labels summed.
Every scalar is reduced exactly: f^{abc} = -2i Tr([T^a, T^b] T^c), then the Fierz identity
    T^a_{ij} T^a_{kl} = 1/2 (delta_il delta_kj - delta_ij delta_kl / N)   (Tr T^a T^b = delta^{ab}/2)
removes every adjoint index and each closed fundamental loop gives N.  Coefficients are Gaussian rationals.

basis(): E0 = (T^A T^B)_{ij}, E1 = (T^B T^A)_{ij}, E2 = delta^{AB} delta_{ij}
gram():  G_xy = sum conj(E_x) E_y          coordinates(C): G c = <E|C>, with the exact residual <R|R> = 0 asserted.
"""
from fractions import Fraction as Fr
from itertools import count

N = 3
EXTERNAL = ("A", "B", "i", "j")
_fresh = count()


def _new(prefix):
    return f"{prefix}#{next(_fresh)}"


def cmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def cconj(x):
    return (x[0], -x[1])


def basis():
    return [
        [("T", ("A", "i", "k0")), ("T", ("B", "k0", "j"))],
        [("T", ("B", "i", "k1")), ("T", ("A", "k1", "j"))],
        [("D", ("A", "B")), ("d", ("i", "j"))],
    ]


def conj_factors(fs):
    out = []
    for kind, lab in fs:
        if kind == "T":
            a, o, i = lab
            out.append(("T", (a, i, o)))
        else:  # delta and f are real; delta symmetric
            out.append((kind, lab))
    return out


def _rename(fs, suffix):
    """Rename internal (summed) labels so two tensors can be multiplied without clashes."""
    out = []
    for kind, lab in fs:
        out.append((kind, tuple(x if x in EXTERNAL else f"{x}{suffix}" for x in lab)))
    return out


def _expand_f(terms):
    """f^{abc} -> -2i [Tr(T^a T^b T^c) - Tr(T^b T^a T^c)]."""
    out = []
    for c, fs in terms:
        todo = [(c, fs)]
        while todo:
            c, fs = todo.pop()
            k = next((n for n, f in enumerate(fs) if f[0] == "f"), None)
            if k is None:
                out.append((c, fs))
                continue
            a, b, cc = fs[k][1]
            rest = fs[:k] + fs[k + 1:]
            for sgn, (x, y) in ((1, (a, b)), (-1, (b, a))):
                u, v, w = _new("f"), _new("f"), _new("f")
                tr = [("T", (x, u, v)), ("T", (y, v, w)), ("T", (cc, w, u))]
                todo.append((cmul(c, (Fr(0), Fr(-2 * sgn))), rest + tr))
    return out


def _adjoint_deltas(fs):
    """Remove delta^{ab} by identifying the labels."""
    fs, mult = list(fs), 1
    while True:
        k = next((n for n, f in enumerate(fs) if f[0] == "D"), None)
        if k is None:
            return fs, mult
        a, b = fs[k][1]
        rest = fs[:k] + fs[k + 1:]
        if a == b:  # delta^{aa} = N^2 - 1
            mult *= N * N - 1
            fs = rest
            continue
        fs = [(kind, tuple(a if x == b else x for x in lab)) for kind, lab in rest]


def _fierz(fs):
    """Exact value (Fraction) of a fully contracted product of T's and fundamental deltas."""
    terms = [(Fr(1), fs)]
    done = []
    while terms:
        c, fs = terms.pop()
        adj = {}
        for n, (kind, lab) in enumerate(fs):
            if kind == "T":
                adj.setdefault(lab[0], []).append(n)
        if not adj:
            done.append((c, fs))
            continue
        a, pos = next(iter(adj.items()))
        assert len(pos) == 2, (a, pos)  # every adjoint label is summed over exactly two generators
        (_, (_, i, j)), (_, (_, k, l)) = fs[pos[0]], fs[pos[1]]
        rest = [f for n, f in enumerate(fs) if n not in pos]
        terms.append((c * Fr(1, 2), rest + [("d", (i, l)), ("d", (k, j))]))
        terms.append((-c * Fr(1, 2 * N), rest + [("d", (i, j)), ("d", (k, l))]))
    total = Fr(0)
    for c, fs in done:
        parent = {}

        def find(x):
            while parent.setdefault(x, x) != x:
                x = parent[x]
            return x
        for kind, (i, j) in fs:
            assert kind == "d"
            parent[find(i)] = find(j)
        loops = len({find(x) for x in list(parent)})
        total += c * N ** loops
    return total


def scalar(fs, coeff=(Fr(1), Fr(0))):
    """Exact Gaussian-rational value of a fully contracted colour product (no free labels)."""
    total = (Fr(0), Fr(0))
    for c, f in _expand_f([(coeff, fs)]):
        g, mult = _adjoint_deltas(f)
        v = mult * _fierz(g)
        total = (total[0] + c[0] * v, total[1] + c[1] * v)
    return total


def inner(x, y):
    """sum over all colours of conj(x) y for two tensors with free labels A, B, i, j."""
    return scalar(_rename(conj_factors(x), "_L") + _rename(y, "_R"))


def gram():
    E = basis()
    return [[inner(a, b) for b in E] for a in E]


def solve3(G, rhs):
    """Exact Gaussian-rational solve of a real 3x3 system by Cramer's rule."""
    def det(m):
        return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))
    d = det(G)
    out = []
    for col in range(3):
        parts = []
        for comp in (0, 1):
            m = [[(rhs[r][comp] if c == col else G[r][c]) for c in range(3)] for r in range(3)]
            parts.append(det(m) / d)
        out.append(tuple(parts))
    return out


def coordinates(fs):
    """Exact coordinates c with C = sum_x c_x E_x and the exact squared residual (must be 0)."""
    E = basis()
    Gc = gram()
    assert all(g[1] == 0 for row in Gc for g in row)
    G = [[g[0] for g in row] for row in Gc]
    rhs = [inner(e, fs) for e in E]
    c = solve3(G, rhs)
    # |C - sum c E|^2 = <C|C> - 2 Re sum c_x <C|E_x>... evaluated exactly as <C|C> - c^dagger G c
    cc = inner(fs, fs)
    quad = (Fr(0), Fr(0))
    for x in range(3):
        for y in range(3):
            quad = (quad[0] + (cmul(cmul(cconj(c[x]), (G[x][y], Fr(0))), c[y]))[0],
                    quad[1] + (cmul(cmul(cconj(c[x]), (G[x][y], Fr(0))), c[y]))[1])
    resid = (cc[0] - quad[0], cc[1] - quad[1])
    return c, resid


def route_factors(route):
    """Colour factors of a native two-loop route (vertices V_137 ttg, V_141 ttH, V_36 ggg), as in the census."""
    legs = {v: [] for v in route["vertices"]}
    for e in route["edges"]:
        n = e["edge"]
        for v, sgn in ((str(e["source"]), -1), (str(e["target"]), 1)):
            flow = None
            if abs(e["pdg"]) == 6:
                flow = "out" if (sgn == -1) == (e["pdg"] > 0) else "in"
            legs[v].append(("t" if abs(e["pdg"]) == 6 else "g", f"c{n}", flow))
    ext = route["external_vertices"]
    legs[str(ext[0])].append(("g", "A", None))
    legs[str(ext[1])].append(("g", "B", None))
    legs[str(ext[2])].append(("t", "i", "out"))
    legs[str(ext[3])].append(("t", "j", "in"))
    fac = []
    for v, typ in route["vertices"].items():
        L = legs[v]
        if typ == "V_137":
            g = next(x for x in L if x[0] == "g")
            o = next(x for x in L if x[0] == "t" and x[2] == "out")
            i = next(x for x in L if x[0] == "t" and x[2] == "in")
            fac.append(("T", (g[1], o[1], i[1])))
        elif typ == "V_141":
            o = next(x for x in L if x[0] == "t" and x[2] == "out")
            i = next(x for x in L if x[0] == "t" and x[2] == "in")
            fac.append(("d", (o[1], i[1])))
        elif typ == "V_36":
            fac.append(("f", tuple(x[1] for x in L)))
        else:
            raise ValueError(typ)
    return fac


if __name__ == "__main__":
    print("gram", gram())
