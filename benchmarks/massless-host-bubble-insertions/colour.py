"""Exact SU(N) colour algebra (standard library only).

A colour network is a list of tensors  ('f', a, b, c)  f^{abc};  ('T', a, i, j)  (T^a)_{ij};  ('dA', a, b);  ('dF', i, j).
Tr(T^a T^b) = delta^{ab}/2.  f^{abc} = -2i [Tr(T^a T^b T^c) - Tr(T^a T^c T^b)].  Fully contracted networks are reduced
with  Tr(A T^a B T^a) = 1/2 Tr A Tr B - 1/(2N) Tr(AB)  and  Tr(A T^a) Tr(B T^a) = 1/2 Tr(AB) - 1/(2N) Tr A Tr B.
Values are Laurent polynomials in N with Gaussian-rational coefficients: dict power -> (Re Fraction, Im Fraction).
"""
from fractions import Fraction as Fr


def g_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def n_add(a, b, c=(Fr(1), Fr(0))):
    out = dict(a)
    for k, v in b.items():
        w = g_mul(v, c)
        o = out.get(k, (Fr(0), Fr(0)))
        out[k] = (o[0] + w[0], o[1] + w[1])
    return {k: v for k, v in out.items() if v != (0, 0)}


def n_mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            w = g_mul(x, y)
            o = out.get(i + j, (Fr(0), Fr(0)))
            out[i + j] = (o[0] + w[0], o[1] + w[1])
    return {k: v for k, v in out.items() if v != (0, 0)}


def n_eval(a, N):
    return sum((complex(float(v[0]), float(v[1]))) * N ** k for k, v in a.items())


ONE = {0: (Fr(1), Fr(0))}


def _to_traces(net):
    """network -> list of (Gaussian coefficient, list of traces) ; every fundamental index contracted"""
    terms = [((Fr(1), Fr(0)), [], [])]          # coef, traces (lists of adjoint labels), open chains
    fresh = [0]
    for t in net:
        if t[0] == "f":
            _, a, b, c = t
            new = []
            for co, trs, ch in terms:
                new.append((g_mul(co, (Fr(0), Fr(-2))), trs + [[a, b, c]], ch))
                new.append((g_mul(co, (Fr(0), Fr(2))), trs + [[a, c, b]], ch))
            terms = new
        elif t[0] == "T":
            terms = [(co, trs, ch + [([t[1]], t[2], t[3])]) for co, trs, ch in terms]
        elif t[0] == "dF":
            terms = [(co, trs, ch + [([], t[1], t[2])]) for co, trs, ch in terms]
        elif t[0] == "dA":
            raise ValueError("rename adjoint deltas before calling")
    out = []
    for co, trs, ch in terms:
        chains = [list(c) for c in ch]
        trs = [list(x) for x in trs]
        # join chains: (A)_{ij} (B)_{jk} -> (AB)_{ik}
        while chains:
            labels, i, j = chains.pop()
            if i == j:
                trs.append(labels)
                continue
            k = next((n for n, c in enumerate(chains) if c[1] == j), None)
            if k is not None:
                l2, i2, j2 = chains.pop(k)
                chains.append((labels + l2, i, j2))
                continue
            k = next((n for n, c in enumerate(chains) if c[2] == i), None)
            if k is not None:
                l2, i2, j2 = chains.pop(k)
                chains.append((l2 + labels, i2, j))
                continue
            raise ValueError("open fundamental index in a closed network")
        out.append((co, trs))
    return out


def _reduce(co, trs):
    """fully contracted product of traces -> Laurent polynomial in N"""
    stack = [(co, [list(t) for t in trs], 0)]
    res = {}
    while stack:
        c, trs, npow = stack.pop()
        if any(len(t) == 1 for t in trs):
            continue
        lab = next((x for t in trs for x in t), None)
        if lab is None:
            res = n_add(res, {npow + len(trs): c})
            continue
        locs = [(ti, j) for ti, t in enumerate(trs) for j, x in enumerate(t) if x == lab]
        if len(locs) != 2:
            raise ValueError("adjoint label %r occurs %d times" % (lab, len(locs)))
        (t1, j1), (t2, j2) = locs
        half = (Fr(1, 2) * c[0], Fr(1, 2) * c[1])
        mhalf = (-Fr(1, 2) * c[0], -Fr(1, 2) * c[1])
        if t1 == t2:
            t = trs[t1]
            A, B = t[j1 + 1:j2], t[j2 + 1:] + t[:j1]
            rest = [x for n, x in enumerate(trs) if n != t1]
            stack.append((half, rest + [A, B], npow))
            stack.append((mhalf, rest + [B + A], npow - 1))
        else:
            ta, tb = trs[t1], trs[t2]
            A = ta[j1 + 1:] + ta[:j1]
            B = tb[j2 + 1:] + tb[:j2]
            rest = [x for n, x in enumerate(trs) if n not in (t1, t2)]
            stack.append((half, rest + [A + B], npow))
            stack.append((mhalf, rest + [A, B], npow - 1))
    return res


def _rename(net):
    """remove adjoint deltas by renaming (labels are global, adjoint and fundamental labels never coincide)"""
    net = list(net)
    while True:
        k = next((n for n, t in enumerate(net) if t[0] == "dA"), None)
        if k is None:
            return net
        _, a, b = net.pop(k)
        net = [tuple(b if x == a else x for x in t) for t in net]


def evaluate(net):
    """fully contracted network -> Laurent polynomial in N"""
    net = _rename(net)
    tot = {}
    for co, trs in _to_traces(net):
        tot = n_add(tot, _reduce(co, trs))
    return tot


def conjugate(net, tag="*"):
    """complex conjugate network, with all labels marked so that only the external ones are re-identified later"""
    out = []
    for t in net:
        if t[0] == "f":
            out.append(t)
        elif t[0] == "T":
            out.append(("T", t[1], t[3], t[2]))
        else:
            out.append(t)
    return out


def overlap(graph, ref, external):
    """sum over external labels of conj(ref) * graph; internal labels of ref are renamed apart"""
    def ren(x):
        return x if x in external else ("ref", x)
    r = []
    for t in conjugate(ref):
        r.append((t[0],) + tuple(ren(x) for x in t[1:]))
    return evaluate(list(graph) + r)


def casimir_split(poly, basis):
    """poly in N -> coefficients in a basis of Casimir monomials given as N-polynomials; exact linear solve"""
    powers = sorted(set(k for b in basis.values() for k in b) | set(poly))
    names = list(basis)
    # least-squares free exact solve: pick len(names) powers with an invertible matrix
    import itertools
    for sub in itertools.combinations(powers, len(names)):
        M = [[basis[n].get(p, (Fr(0), Fr(0)))[0] for n in names] for p in sub]
        rhs = [poly.get(p, (Fr(0), Fr(0))) for p in sub]
        sol = _solve(M, rhs)
        if sol is None:
            continue
        recon = {}
        for n, s in zip(names, sol):
            recon = n_add(recon, basis[n], s)
        if recon == {k: v for k, v in poly.items() if v != (0, 0)}:
            return dict(zip(names, sol))
    raise ValueError("colour factor not in the span of the basis")


def _solve(M, rhs):
    n = len(M)
    A = [list(map(Fr, row)) + [rhs[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [A[r][k] - f * A[c][k] if k < n else (A[r][n][0] - f * A[c][n][0], A[r][n][1] - f * A[c][n][1])
                        for k in range(n + 1)]
    return [(A[i][n][0] / A[i][i], A[i][n][1] / A[i][i]) for i in range(n)]


def CA():
    return {1: (Fr(1), Fr(0))}


def CF():
    return {1: (Fr(1, 2), Fr(0)), -1: (Fr(-1, 2), Fr(0))}


def TF():
    return {0: (Fr(1, 2), Fr(0))}


BASIS_NL0 = {"CA^2": n_mul(CA(), CA()), "CA*CF": n_mul(CA(), CF()), "CF^2": n_mul(CF(), CF())}
BASIS_NL1 = {"CA*TF": n_mul(CA(), TF()), "CF*TF": n_mul(CF(), TF())}
