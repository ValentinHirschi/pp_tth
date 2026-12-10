"""Route 2, quadrature: Gauss-Jacobi rules (Golub-Welsch), Feynman-parameter rules on the simplex, a fully
symmetric degree-5 cubature for the Gaussian measure in n dimensions, and Lagrange interpolation in n.
numpy + math only; shares no code with route 1."""
import math
import numpy as np


def gauss_jacobi01(N, alpha, beta):
    """nodes/weights on [0, 1] for the weight u^alpha (1 - u)^beta (alpha, beta > -1), exact for degree <= 2N - 1"""
    a, b = beta, alpha                 # weight (1 - x)^a (1 + x)^b on [-1, 1], u = (1 + x)/2
    assert a > -1 and b > -1, (alpha, beta)
    al = np.zeros(N)
    be = np.zeros(N)
    al[0] = (b - a) / (a + b + 2)
    for n in range(1, N):
        s = 2 * n + a + b
        al[n] = (b * b - a * a) / (s * (s + 2))
        if n == 1:
            be[n] = 4 * (1 + a) * (1 + b) / ((2 + a + b) ** 2 * (3 + a + b))
        else:
            be[n] = 4 * n * (n + a) * (n + b) * (n + a + b) / (s * s * (s + 1) * (s - 1))
    J = np.diag(al) + np.diag(np.sqrt(be[1:]), 1) + np.diag(np.sqrt(be[1:]), -1)
    x, V = np.linalg.eigh(J)
    mu0 = 2 ** (a + b + 1) * math.gamma(a + 1) * math.gamma(b + 1) / math.gamma(a + b + 2)
    w = mu0 * V[0] ** 2
    return (1 + x) / 2, w / 2 ** (a + b + 1)


def simplex_rule(gam, N):
    """rule for int_{simplex} prod x_i^{gam_i - 1} f(x) dx (k = 2 or 3 variables, sum x = 1): returns X (M, k), W (M,)"""
    k = len(gam)
    if k == 2:
        u, w = gauss_jacobi01(N, gam[0] - 1, gam[1] - 1)
        return np.stack([u, 1 - u], 1), w
    if k == 3:
        # x0 = u, x1 = (1 - u) v, x2 = (1 - u)(1 - v);  dx0 dx1 = (1 - u) du dv
        u, wu = gauss_jacobi01(N, gam[0] - 1, gam[1] + gam[2] - 1)
        v, wv = gauss_jacobi01(N, gam[1] - 1, gam[2] - 1)
        U, Vv = np.meshgrid(u, v, indexing="ij")
        W = np.outer(wu, wv)
        X = np.stack([U, (1 - U) * Vv, (1 - U) * (1 - Vv)], -1)
        return X.reshape(-1, 3), W.reshape(-1)
    raise ValueError(k)


def gauss_cubature5(n):
    """fully symmetric rule exact to degree 5 for the standard normal measure in n dims:
    0 (2/(n+2)), +-r e_i (r^2 = n+2, (4-n)/(2(n+2)^2)), +-s e_i +- s e_j (s^2 = (n+2)/2, 1/(n+2)^2)"""
    pts, wts = [np.zeros(n)], [2.0 / (n + 2)]
    r = math.sqrt(n + 2)
    for i in range(n):
        for sg in (1, -1):
            p = np.zeros(n)
            p[i] = sg * r
            pts.append(p)
            wts.append((4 - n) / (2 * (n + 2) ** 2))
    s = math.sqrt((n + 2) / 2)
    for i in range(n):
        for j in range(i + 1, n):
            for si in (1, -1):
                for sj in (1, -1):
                    p = np.zeros(n)
                    p[i], p[j] = si * s, sj * s
                    pts.append(p)
                    wts.append(1.0 / (n + 2) ** 2)
    return np.array(pts), np.array(wts)


def minkowski_gauss(n):
    """points l with E[l^mu l^nu] = g^{mu nu} = diag(1, -1, ..., -1) (exact for polynomials of degree <= 5)"""
    z, w = gauss_cubature5(n)
    ph = np.array([1.0] + [1j] * (n - 1))
    return z * ph, w


def lagrange_at(xs, ys, x0):
    xs = list(xs)
    tot = 0
    for i, xi in enumerate(xs):
        L = 1.0
        for j, xj in enumerate(xs):
            if j != i:
                L *= (x0 - xj) / (xi - xj)
        tot = tot + L * ys[i]
    return tot


def self_test():
    out = {}
    # Gauss-Jacobi moments vs Beta functions
    worst = 0
    for al, be in ((-0.6, 0.3), (0.2, -0.45), (1.4, 0.0)):
        u, w = gauss_jacobi01(6, al, be)
        for k in range(12):
            ex = math.gamma(al + k + 1) * math.gamma(be + 1) / math.gamma(al + be + k + 2)
            worst = max(worst, abs(np.sum(w * u ** k) - ex) / ex)
    out["gauss_jacobi_moments_rel"] = worst
    # simplex: Dirichlet moments
    gam = [0.4, 1.3, 0.7]
    X, W = simplex_rule(gam, 6)
    worst = 0
    for e in ((0, 0, 0), (2, 1, 0), (1, 2, 2), (3, 0, 2)):
        num = np.sum(W * np.prod(X ** np.array(e), 1))
        ex = np.prod([math.gamma(g + k) for g, k in zip(gam, e)]) / math.gamma(sum(gam) + sum(e))
        worst = max(worst, abs(num - ex) / ex)
    out["dirichlet_moments_rel"] = worst
    # Gaussian moments with Minkowski covariance
    n = 7
    l, w = minkowski_gauss(n)
    g = np.diag([1.0] + [-1.0] * (n - 1))
    E2 = np.einsum("p,pa,pb->ab", w, l, l)
    E4 = np.einsum("p,pa,pb,pc,pd->abcd", w, l, l, l, l)
    ex4 = np.einsum("ab,cd->abcd", g, g) + np.einsum("ac,bd->abcd", g, g) + np.einsum("ad,bc->abcd", g, g)
    E3 = np.einsum("p,pa,pb,pc->abc", w, l, l, l)
    out["gauss_2nd_moment_err"] = float(abs(E2 - g).max())
    out["gauss_4th_moment_err"] = float(abs(E4 - ex4).max())
    out["gauss_3rd_moment_err"] = float(abs(E3).max())
    return out


if __name__ == "__main__":
    print(self_test())
