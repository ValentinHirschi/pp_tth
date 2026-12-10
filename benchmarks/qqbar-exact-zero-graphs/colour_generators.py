"""Colour demonstration C1: contraction with explicit SU(N) generator matrices (numpy).

Every internal line carries a colour index (triplet for quarks, adjoint for gluons and ghosts).  The vertex
colour tensors are built from the fields attached to each vertex:

* quark-quark-gluon (light or top):  (T^a)_{out,in}, ``out`` = the triplet leg along which the fermion arrow leaves;
* t-tbar-H:                          delta_{out,in};
* three gluons, or ghost-antighost-gluon:  f^{abc}, legs in increasing edge number;
* four gluons (only in graphs with a quartic vertex): each of its three colour structures f^{abx} f^{cdx},
  f^{acx} f^{bdx}, f^{adx} f^{bcx} (legs a<b<c<d by edge number) separately, because each multiplies a
  different Lorentz structure.

The result is the amputated colour tensor C[qb, q, t, tb] of the graph (row = arrow-out index).  It is
decomposed on the two invariant tensors of 3 x 3bar -> 3 x 3bar,

    octet   B[qb, q, t, tb] = sum_g (T^g)_{qb,q} (T^g)_{t,tb}   (the colour tensor of the Born graph),
    singlet S[qb, q, t, tb] = delta_{qb,q} delta_{t,tb},

which are orthogonal (sum B S* = Tr T^g Tr T^g = 0):  C = alpha B + beta S with
alpha = <B|C>/<B|B>, beta = <S|C>/<S|S>.  alpha is the Born-projected colour factor (the colour sum of
the graph times the conjugate Born, divided by the Born colour norm (N^2 - 1)/4); beta is the colour-singlet
component, which does not enter the two-loop x Born interference.

The generators are the generalised Gell-Mann matrices divided by two (Tr T^a T^b = delta^{ab}/2) and
f^{abc} = -2i Tr([T^a, T^b] T^c) is computed from them, so any N is available (the verifier uses N = 2, 3, 4; N = 5 works but takes about half a minute per graph).
"""
import itertools

import numpy as np

from routes import edge_number, vertex_legs


def generators(N):
    out = []
    for j in range(N):
        for k in range(j + 1, N):
            m = np.zeros((N, N), complex)
            m[j, k] = m[k, j] = 0.5
            out.append(m)
            m = np.zeros((N, N), complex)
            m[j, k], m[k, j] = -0.5j, 0.5j
            out.append(m)
    for l in range(1, N):
        m = np.zeros((N, N), complex)
        for j in range(l):
            m[j, j] = 1.0
        m[l, l] = -l
        out.append(m / np.sqrt(2.0 * l * (l + 1)))
    return np.array(out)


_CACHE = {}
OPT = "greedy"


def algebra(N):
    if N not in _CACHE:
        T = generators(N)
        comm = np.einsum("aij,bjk->abik", T, T) - np.einsum("bij,ajk->abik", T, T)
        f = -2j * np.einsum("abij,cji->abc", comm, T)
        assert np.allclose(f.imag, 0.0)
        f = f.real
        # sanity: Tr T^a T^b = delta/2, [T^a, T^b] = i f^{abc} T^c, f f = N delta
        assert np.allclose(np.einsum("aij,bji->ab", T, T), 0.5 * np.eye(N * N - 1))
        assert np.allclose(comm, 1j * np.einsum("abc,cij->abij", f, T))
        assert np.allclose(np.einsum("acd,bcd->ab", f, f), N * np.eye(N * N - 1))
        _CACHE[N] = (T, f)
    return _CACHE[N]


def quartic_choices(route):
    legs = vertex_legs(route)
    nq = sum(1 for v in legs.values() if sum(1 for x in v if x[1] == "A") == 4)
    return list(itertools.product(range(3), repeat=nq))


def colour_tensor(route, N, choice=(), project=None):
    """Return the numeric colour tensor C[qb, q, t, tb], or, if ``project`` (a tensor P[qb, q, t, tb]) is
    given, the full contraction sum C * conj(P) (cheaper for large N)."""
    T, f = algebra(N)
    d = np.eye(N)
    ops, subs = [], []
    letters = iter("abcdefghijklmnopqrsuvwxyzABCDEFGHIJKLMNOPQRSUVWXYZ")
    idx = {}

    def L(label):
        if label not in idx:
            idx[label] = next(letters)
        return idx[label]

    for ext in ("qb", "q", "t", "tb"):
        L(ext)
    nq = 0
    for v, legs in sorted(vertex_legs(route).items()):
        F = [x for x in legs if x[1] == "F"]
        A = sorted((x[0] for x in legs if x[1] == "A"), key=edge_number)
        if len(F) == 2:
            out = [x[0] for x in F if x[2] == "out"]
            inn = [x[0] for x in F if x[2] == "in"]
            assert len(out) == 1 and len(inn) == 1, legs
            if len(A) == 1:
                ops.append(T)
                subs.append(L(A[0]) + L(out[0]) + L(inn[0]))
            elif not A:
                ops.append(d)
                subs.append(L(out[0]) + L(inn[0]))
            else:
                raise ValueError("vertex %s: %s" % (v, legs))
        elif not F and len(A) == 3:
            ops.append(f)
            subs.append("".join(L(x) for x in A))
        elif not F and len(A) == 4:
            a, b, c, e = A
            x = "quartic%d" % nq
            pairs = [((a, b), (c, e)), ((a, c), (b, e)), ((a, e), (b, c))][choice[nq]]
            nq += 1
            for p in pairs:
                ops.append(f)
                subs.append(L(p[0]) + L(p[1]) + L(x))
        else:
            raise ValueError("vertex %s: %s" % (v, legs))
    out = "".join(L(x) for x in ("qb", "q", "t", "tb"))
    if project is not None:
        return np.einsum(",".join(subs + [out]) + "->", *ops, np.conj(project), optimize=OPT)
    return np.einsum(",".join(subs) + "->" + out, *ops, optimize=OPT)


def born_and_singlet(N):
    T, _ = algebra(N)
    B = np.einsum("gij,gkl->ijkl", T, T)
    d = np.eye(N)
    S = np.einsum("ij,kl->ijkl", d, d)
    return B, S


def projections(route, N, choice=()):
    """(alpha, beta, residual): C = alpha B + beta S + residual.  The residual (which must vanish: the
    invariant space is two-dimensional) is computed from the full tensor for N <= 3; for N > 3 only the two
    projections are contracted and the residual is returned as 0.0."""
    B, S = born_and_singlet(N)
    if N <= 3:
        C = colour_tensor(route, N, choice)
        alpha = np.vdot(B, C) / np.vdot(B, B).real
        beta = np.vdot(S, C) / np.vdot(S, S).real
        resid = float(np.abs(C - alpha * B - beta * S).max())
    else:
        alpha = colour_tensor(route, N, choice, project=B) / np.vdot(B, B).real
        beta = colour_tensor(route, N, choice, project=S) / np.vdot(S, S).real
        resid = 0.0
    return complex(alpha), complex(beta), resid
