"""Direct evaluation of T1 rows 39-44 from their momentum-space definitions.

Nothing here reads a T1 transport, boundary value, IBP table or the repo's
native<->paper maps.  Only the T1 family definition of arXiv:2312.08131v2
(eq. 3.1-3.2: rho_i are Minkowski inverse propagators q^2-m^2, +i0 Feynman
prescription, measure d^dl/(i pi^(d/2)) per loop, no exp(eps*gamma_E)) and the
published row insertions are used.

Each row is a five-line sector rho_{1,a,b,5,7}: the massless l2 bubble
(rho5=(l1+l2)^2, rho7=(l2+p5)^2) inside a one-loop box with lines rho_1=l1^2,
rho_a, rho_b and the bubble line Ft=-(l1-p5)^2-i0 at power nu=f+eps.

Bubble (Minkowski lines, a1 on rho5, a2 on rho7):
  int d^Dl2/(i pi^(D/2)) 1/((rho5+i0)^a1 (rho7+i0)^a2)
     = (-1)^(a1+a2) Gamma(a1+a2-D/2)Gamma(D/2-a1)Gamma(D/2-a2)
       /(Gamma(a1)Gamma(a2)Gamma(D-a1-a2)) Ft^(-nu),   nu=a1+a2-D/2.
Outer box (three Minkowski lines -> (-1)^3) in Euclidean-sign Lee-Pomeransky
form, G=U+F-i0 (all invariants s+i0, masses m^2-i0):
  I_E = Gamma(D/2)/(Gamma(D-a) prod Gamma(a_i)) int_0^inf prod dx x^(a_i-1) G^(-D/2).
x_F (power nu) and x_N (the massless rho_1 line; its coefficient in the x_F
polynomial vanishes because (r_N-r_F)^2=p5^2=0) are integrated in closed form:
  I_E = Gamma(D/2-nu-1)/Gamma(D-a) int_0^inf dx_j dx_k e^-1 d^-nu R^(nu-1+eps)
with e = coefficient of x_N, d = coefficient of x_F, R = G|_(x_F=x_N=0).
The 2-D integral is made projective with x0^(-nu-2eps), the variables whose
e-coefficient is negative are rotated x -> x exp(i theta) (direction fixed by
the -i0 of e: Im e < 0), and the result is sector-decomposed.  Endpoint
singularities u^(-1+a eps) are subtracted at finite complex eps, so the
representation is the analytic continuation on a whole circle |eps|=r, and
Laurent coefficients follow from a discrete Cauchy transform.
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass

import mpmath as mp
import numpy as np

# --------------------------------------------------------------------------
# Paper kinematics -> box data (derived from eq. (3.2) of the paper)
# --------------------------------------------------------------------------

ROWS = {
    # row: (lines (rho_a, rho_b), f, insertion kind)
    39: ((2, 3), 0, "G1"),
    40: ((2, 3), 1, "q+v12 * v15"),
    41: ((2, 4), 0, "G3"),
    42: ((2, 4), 1, "v15*v45"),
    43: ((3, 4), 0, "G4"),
    44: ((3, 4), 1, "v34*v45"),
}


def paper_points(v):
    """Loop-momentum shifts r_i (l1 + r_i) of rho_1..rho_4 and the bubble
    point r_F = -p5 (Ft = -(l1-p5)^2), as squared-distance data.

    Returns ({label: mass^2}, {(a,b): (r_a-r_b)^2}) built from the paper
    invariants only: p_i^2 = (mT,q,mT,0,0), v_ij = 2 p_i.p_j."""
    m, q = v["mTsq"], v["qsq"]
    # momenta as coefficient vectors over (p1..p5); use 4 independent: p5=-(p1+..+p4)
    sp = {}
    P2 = {1: m, 2: q, 3: m, 4: 0, 5: 0}
    vij = dict(v12=v["v12"], v23=v["v23"], v34=v["v34"], v45=v["v45"], v15=v["v15"])
    vij["v13"] = vij["v45"] - vij["v12"] - vij["v23"] - 2 * m - q
    vij["v14"] = vij["v23"] - vij["v45"] - vij["v15"] + q
    vij["v24"] = vij["v15"] - vij["v23"] - vij["v34"] - q
    vij["v25"] = vij["v34"] - vij["v12"] - vij["v15"] - q
    vij["v35"] = vij["v12"] - vij["v34"] - vij["v45"] + q
    for i in range(1, 6):
        for j in range(1, 6):
            sp[i, j] = P2[i] if i == j else vij[f"v{min(i, j)}{max(i, j)}"] / 2
    # consistency: momentum conservation sum_j p_i.p_j = 0
    for i in range(1, 6):
        if abs(sum(sp[i, j] for j in range(1, 6))) > 1e-9 * max(1, abs(v["v45"])):
            raise ValueError("paper chart violates momentum conservation")
    shifts = {
        "N": {},  # rho1 = l1^2
        2: {1: 1},  # rho2 = (l1+p1)^2 - m
        3: {1: 1, 2: 1},  # rho3 = (l1+p12)^2 - m
        4: {1: 1, 2: 1, 3: 1},  # rho4 = (l1+p123)^2
        "F": {5: -1},  # Ft = -(l1-p5)^2
    }
    mass = {"N": 0, 2: m, 3: m, 4: 0, "F": 0}

    def sq(a, b):
        d = {i: shifts[a].get(i, 0) - shifts[b].get(i, 0) for i in range(1, 6)}
        return sum(d[i] * d[j] * sp[i, j] for i in range(1, 6) for j in range(1, 6))

    labels = ["N", 2, 3, 4, "F"]
    dist = {(a, b): sq(a, b) for a in labels for b in labels}
    return mass, dist


def insertion(row, v, eps):
    m, q = v["mTsq"], v["qsq"]
    if row == 39:
        return (1 - 2 * eps) * eps**3 * root(v["v12"] ** 2 - 4 * m * q)
    if row == 40:
        return eps**3 * (q + v["v12"]) * v["v15"]
    if row == 41:
        return (1 - 2 * eps) * eps**3 * root((q + v["v23"] - v["v45"]) ** 2 - 4 * m * v["v45"])
    if row == 42:
        return eps**3 * v["v15"] * v["v45"]
    if row == 43:
        return (1 - 2 * eps) * eps**3 * root((q + v["v12"] - v["v45"]) ** 2 - 4 * m * v["v45"])
    if row == 44:
        return eps**3 * v["v34"] * v["v45"]
    raise ValueError(row)


ROOT_SIGN = 1  # +1: principal root of the real radicand (published 'root[...]')


def root(x):
    return ROOT_SIGN * cmath.sqrt(complex(x))


# --------------------------------------------------------------------------
# Polynomials in projective variables (x0, x1, x2)
# --------------------------------------------------------------------------


@dataclass
class Factor:
    poly: dict  # {(i0,i1,i2): complex}
    e0: float  # exponent = e0 + e1*eps
    e1: float


def box_polys(mass, dist, M, j, k):
    """e, d, R of the reduced 2-D LP integral: massless line M integrated in
    closed form, lines j, k remain."""
    m = {x: mass[x] for x in (M, j, k, "F")}
    if m[M] != 0:
        raise ValueError("the closed-form line must be massless")

    def c(a, b):  # coefficient of x_a x_b in G (a != b)
        return m[a] + m[b] - dist[a, b]

    if abs(c(M, "F")) > 1e-12 * (1 + abs(dist[M, "F"])):
        raise ValueError("x_M appears in the x_F coefficient; closed form invalid")
    # d = 1 + sum_i x_i c(F,i) ; e = 1 + sum_i x_i c(M,i) (with x_F=0)
    d = {(1, 0, 0): 1.0, (0, 1, 0): c("F", j), (0, 0, 1): c("F", k)}
    e = {(1, 0, 0): 1.0, (0, 1, 0): c(M, j), (0, 0, 1): c(M, k)}
    R = {
        (1, 1, 0): 1.0,
        (1, 0, 1): 1.0,
        (0, 2, 0): m[j],
        (0, 0, 2): m[k],
        (0, 1, 1): c(j, k),
    }
    clean = lambda p: {kk: complex(vv) for kk, vv in p.items() if vv != 0}  # noqa: E731
    return clean(e), clean(d), clean(R)


def choose_lines(mass, dist, box):
    """Pick the massless line integrated in closed form: it must not enter the
    x_F coefficient, and every threshold (negative coefficient) must land in
    the linear factor e, so that R and d have no real zeros."""
    out = []
    for M in box:
        if mass[M] != 0 or abs(mass[M] + 0 - dist[M, "F"]) > 1e-12 * (1 + abs(dist[M, "F"])):
            continue
        j, k = [x for x in box if x != M]
        e, d, R = box_polys(mass, dist, M, j, k)
        neg = [c.real < 0 for p in (d, R) for c in p.values()]
        out.append((sum(neg), str(M), (M, j, k)))
    if not out:
        raise ValueError("no admissible closed-form line")
    out.sort()
    if out[0][0]:
        raise ValueError("every choice leaves a threshold in R or d")
    return out[0][2]


def rotate(poly, thetas):
    out = {}
    for mon, c in poly.items():
        ph = sum(n * t for n, t in zip(mon[1:], thetas))
        out[mon] = c * cmath.exp(1j * ph)
    return out


def peval(poly, x0, x1, x2):
    return sum(c * x0 ** a * x1 ** b * x2 ** cc for (a, b, cc), c in poly.items())


# --------------------------------------------------------------------------
# Sector decomposition on the 2-simplex
# --------------------------------------------------------------------------


@dataclass
class Sector:
    factors: list  # [(poly over (u,v) as {(a,b): c}, e0, e1)]
    const: complex
    mono: tuple  # extra Jacobian monomial (a, b) with exponent 1 each


def _primary(factors, kfix):
    """Set x_kfix=1; remaining two homogeneous variables become (u, v)."""
    rest = [i for i in range(3) if i != kfix]
    out = []
    for f in factors:
        p = {}
        for mon, c in f.poly.items():
            key = (mon[rest[0]], mon[rest[1]])
            p[key] = p.get(key, 0) + c
        out.append(({kk: vv for kk, vv in p.items() if abs(vv) > 0}, f.e0, f.e1))
    return out


def _min_mono(p):
    a = min(k[0] for k in p)
    b = min(k[1] for k in p)
    return a, b


def _subst(p, which):
    """which=0: (u,v)->(u, u v); which=1: (u,v)->(u v, v)."""
    out = {}
    for (a, b), c in p.items():
        key = (a + b, b) if which == 0 else (a, a + b)
        out[key] = out.get(key, 0) + c
    return out


def _decompose_with_jac(factors, depth):
    """Same as decompose but carries Jacobians as monomial factors."""
    bad = any(_min_mono(p) not in p for p, _, _ in factors)
    if not bad:
        return [factors]
    if depth > 12:
        raise RuntimeError("sector decomposition did not terminate")
    out = []
    for which in (0, 1):
        new = [(_subst(p, which), e0, e1) for p, e0, e1 in factors]
        new.append(({(1, 0) if which == 0 else (0, 1): 1.0}, 1.0, 0.0))
        out.extend(_decompose_with_jac(new, depth + 1))
    return out


def build_sectors(factors):
    sectors = []
    for kfix in range(3):
        prim = _primary(factors, kfix)
        for fs in _decompose_with_jac(prim, 0):
            # gather monomial exponents
            A0 = A1 = B0 = B1 = 0.0
            regs = []
            for p, e0, e1 in fs:
                a, b = _min_mono(p)
                A0 += a * e0
                A1 += a * e1
                B0 += b * e0
                B1 += b * e1
                q = {(x - a, y - b): c for (x, y), c in p.items()}
                if len(q) == 1 and (0, 0) in q:
                    c0 = q[(0, 0)]
                    if e1 == 0 and e0 == round(e0):
                        regs.append(("const", c0 ** e0))
                    else:
                        regs.append(("cpow", c0, e0, e1))
                else:
                    regs.append(("poly", q, e0, e1))
            sectors.append(dict(kfix=kfix, A=(A0, A1), B=(B0, B1), regs=regs))
    return sectors


# --------------------------------------------------------------------------
# Quadrature
# --------------------------------------------------------------------------


def tanh_sinh(level, tmax=None, dtype=np.float64):
    """Nodes/weights on (0,1); nodes accurate near 0 (u = 1/(1+exp(-pi sinh t)))."""
    h = 2.0 ** (-level)
    if tmax is None:
        tmax = 4.0
    t = np.arange(-tmax, tmax + h / 2, h, dtype=np.float64)
    s = np.pi * np.sinh(t)
    u = 1.0 / (1.0 + np.exp(-s))
    w = h * np.pi * np.cosh(t) * u * (1 - u)  # du/dt = pi cosh t u (1-u)
    keep = (u > 1e-200) & (u < 1.0)
    return u[keep].astype(dtype), w[keep].astype(dtype)


def clog1p(z):
    """Accurate complex log(1+z) for small |z| (principal branch)."""
    re, im = z.real, z.imag
    return 0.5 * np.log1p(2 * re + re * re + im * im) + 1j * np.arctan2(im, 1 + re)


def cexpm1(w):
    """Accurate complex exp(w)-1 = 2 exp(w/2) sinh(w/2)."""
    return 2 * np.exp(w / 2) * np.sinh(w / 2)


def _split(q, u, v, cdtype):
    """P = P00 + A(u) + B(v) + M(u,v) on the tensor grid (no cancellation)."""
    P00 = q.get((0, 0), 0) + 0j
    A = np.zeros(u.shape, dtype=cdtype)
    B = np.zeros(v.shape, dtype=cdtype)
    M = np.zeros((u.size, v.size), dtype=cdtype)
    for (a, b), c in q.items():
        if a and b:
            M += c * np.outer(u**a, v**b)
        elif a:
            A += c * u**a
        elif b:
            B += c * v**b
    return P00, A, B, M


def sector_integral(sec, eps, U1, W1, cdtype=np.complex128):
    """Integral of one sector at every eps (array), with endpoint subtractions.

    H = prod P_k^(e_k) with P_k(0,0) != 0 is written as
    H00 exp(Cu(u) + Cv(v) + Cuv(u,v)) with Cu = C(u,0)-C(0,0), etc., each
    built from log1p of exactly computed polynomial differences, so that the
    subtracted combinations H-H(0,v), H-H(u,0)-H(0,v)+H00 carry no
    cancellation error before they are multiplied by u^(-1+a eps)."""
    eps = np.asarray(eps, dtype=cdtype)
    A0, A1 = sec["A"]
    B0, B1 = sec["B"]
    for X0 in (A0, B0):
        if abs(X0 - round(X0)) > 1e-12 or round(X0) < -1:
            raise RuntimeError(f"unsupported endpoint exponent {X0}")
    su, sv = round(A0) == -1, round(B0) == -1
    u = U1.astype(cdtype)
    n = u.size
    L00 = [0j, 0j]
    Cu = [np.zeros(n, cdtype), np.zeros(n, cdtype)]
    Cv = [np.zeros(n, cdtype), np.zeros(n, cdtype)]
    Cuv = [np.zeros((n, n), cdtype), np.zeros((n, n), cdtype)]
    const = 1 + 0j
    const_e = []
    for r in sec["regs"]:
        if r[0] == "const":
            const = const * r[1]
            continue
        if r[0] == "cpow":
            const_e.append(r[1:])
            continue
        q, e0, e1 = r[1:]
        P00, A, B, M = _split(q, u, u, cdtype)
        if P00 == 0:
            raise RuntimeError("regular factor vanishes at the corner")
        cu = clog1p(A / P00)
        cv = clog1p(B / P00)
        cuv = clog1p((P00 * M - np.outer(A, B)) / np.outer(P00 + A, P00 + B))
        full = P00 + A[:, None] + B[None, :] + M
        if np.min(np.abs(full)) < 1e-10 * np.max(np.abs(full)):
            raise RuntimeError("regular factor nearly vanishes inside the sector")
        l00 = np.log(P00)
        for i, ee in enumerate((e0, e1)):
            if ee:
                L00[i] += ee * l00
                Cu[i] += ee * cu
                Cv[i] += ee * cv
                Cuv[i] += ee * cuv
    w = W1.astype(cdtype)
    lu = np.log(U1).astype(cdtype)
    res = np.zeros(eps.shape, dtype=cdtype)
    for idx, ep in enumerate(eps):
        cst = const
        for c0, e0, e1 in const_e:
            cst = cst * np.exp((e0 + e1 * ep) * np.log(c0 + 0j))
        H00 = np.exp(L00[0] + ep * L00[1])
        cu = Cu[0] + ep * Cu[1]
        cv = Cv[0] + ep * Cv[1]
        cuv = Cuv[0] + ep * Cuv[1]
        a = A1 * ep
        b = B1 * ep
        wu = w * np.exp((A0 + a) * lu)
        wv = w * np.exp((B0 + b) * lu)
        if su and sv:
            core = cexpm1(cu)[:, None] * cexpm1(cv)[None, :] + np.exp(cu[:, None] + cv[None, :]) * cexpm1(cuv)
        elif su:
            core = np.exp(cv)[None, :] * cexpm1(cu[:, None] + cuv)
        elif sv:
            core = np.exp(cu)[:, None] * cexpm1(cv[None, :] + cuv)
        else:
            core = np.exp(cu[:, None] + cv[None, :] + cuv)
        tot = wu @ core @ wv
        if su:
            g = cexpm1(cv) if sv else np.exp(cv)
            tot = tot + (1 / a) * np.sum(wv * g)
        if sv:
            g = cexpm1(cu) if su else np.exp(cu)
            tot = tot + (1 / b) * np.sum(wu * g)
        if su and sv:
            tot = tot + 1 / (a * b)
        res[idx] = cst * H00 * tot
    return res


# --------------------------------------------------------------------------
# Full row evaluation on an eps circle
# --------------------------------------------------------------------------


def setup(row, v, theta):
    """Sectors for the reduced projective integral of `row` at paper chart `v`."""
    (a, b), f, _ = ROWS[row]
    mass, dist = paper_points(v)
    return setup_box(mass, dist, ("N", a, b), f, theta)


def setup_box(mass, dist, box, f, theta):
    """Generic: one-loop box with lines `box` (+ the bubble line "F" at power
    f+eps), squared distances `dist`, masses `mass` (Minkowski, +i0)."""
    M, j, k = choose_lines(mass, dist, box)
    e, d, R = box_polys(mass, dist, M, j, k)
    # rotate the variables with a negative e-coefficient (physical side of e - i0)
    thetas = [theta if (e.get((0, 1, 0), 0).real < 0) else 0.0, theta if (e.get((0, 0, 1), 0).real < 0) else 0.0]
    raw = dict(e=e, d=d, R=R)
    e, d, R = (rotate(p, thetas) for p in (e, d, R))
    x0 = {(1, 0, 0): 1.0 + 0j}
    nu0 = float(f)
    factors = [
        Factor(x0, -nu0, -3.0),  # x0^(-nu-2eps), nu = f+eps
        Factor(e, -1.0, 0.0),
        Factor(d, -nu0, -1.0),
        Factor(R, nu0 - 1.0, 2.0),
    ]
    jac = cmath.exp(1j * sum(thetas))
    sectors = build_sectors(factors)
    return dict(sectors=sectors, jac=jac, thetas=thetas, raw=raw, polys=dict(e=e, d=d, R=R), f=f, lines=(M, j, k), mass=mass, dist=dist)


def lip_check(st, samples=40, steps=64):
    """Follow arg P along the rotation homotopy x_r -> x_r exp(i t theta),
    t: 0 -> 1, from the physical value P - i0 at t=0 (arg = -pi for P<0).
    The principal branch used in the sectors must equal the continued branch
    at t=1 for e, d and R on a log-spaced grid of (x0=1, x1, x2)."""
    xs = np.logspace(-4, 4, samples)
    worst = 0.0
    nonzero = np.inf
    for name, p in st["raw"].items():
        for x1 in xs:
            for x2 in xs:
                prev = None
                for t in np.linspace(0, 1, steps + 1):
                    th = [t * a for a in st["thetas"]]
                    rp = rotate(p, th)
                    val = peval(rp, 1.0, x1, x2)
                    size = sum(abs(peval({mon: c}, 1.0, x1, x2)) for mon, c in rp.items())
                    nonzero = min(nonzero, abs(val) / size)
                    if prev is None:
                        if abs(val.imag) > 1e-12 * abs(val):
                            raise RuntimeError("unrotated polynomial is not real")
                        arg = -math.pi if val.real < 0 else 0.0
                    else:
                        step = cmath.phase(val / prev)
                        arg = arg + step
                    prev = val
                if abs(arg - cmath.phase(prev)) > 1e-9:
                    raise RuntimeError(f"{name}: principal branch differs from the physical continuation")
                worst = max(worst, abs(arg))
    return dict(max_abs_arg=worst, min_modulus_over_term_sum=float(nonzero), grid=f"{samples}x{samples} log-spaced in [1e-4,1e4], {steps} homotopy steps")


def prefactor(f, eps):
    """Two-loop prefactor times Gamma(D/2-nu-1)/Gamma(D-a), mpmath."""
    eps = mp.mpc(eps)
    a1, a2 = (2, 1) if f == 1 else (1, 1)
    Dh = 2 - eps
    nu = a1 + a2 - Dh
    bub = (-1) ** (a1 + a2) * mp.gamma(a1 + a2 - Dh) * mp.gamma(Dh - a1) * mp.gamma(Dh - a2) / (
        mp.gamma(a1) * mp.gamma(a2) * mp.gamma(2 * Dh - a1 - a2)
    )
    a = 3 + nu
    outer = (-1) ** 3 * mp.gamma(Dh - nu - 1) / mp.gamma(2 * Dh - a)
    return complex(bub * outer)


def circle(radius, npts):
    return radius * np.exp(2j * np.pi * (np.arange(npts) + 0.5) / npts)


def integral_on_circle(st, eps, level=5, tmax=4.0, cdtype=np.complex128, rdtype=np.float64):
    """Two-loop integral (Minkowski lines, measure d^Dl/(i pi^(D/2)) per loop)
    at each eps: prefactor x rotation Jacobian x sum of sector integrals."""
    U1, W1 = tanh_sinh(level, tmax, dtype=rdtype)
    tot = np.zeros(len(eps), dtype=cdtype)
    for sec in st["sectors"]:
        tot = tot + sector_integral(sec, np.asarray(eps).astype(cdtype), U1, W1, cdtype)
    pre = np.array([complex(st["jac"]) * prefactor(st["f"], e) for e in eps], dtype=np.complex128)
    return pre * tot.astype(np.complex128)


def taylor(values, eps, n=8, shift=0):
    """Cauchy coefficients c_m of values(eps) = sum_m c_m eps^m, m=shift..shift+n-1."""
    return [complex(np.mean(values * eps ** (-m))) for m in range(shift, shift + n)]


def evaluate_row(row, v, radius=0.1, npts=40, level=5, theta=0.7, tmax=4.0, cdtype=np.complex128, rdtype=np.float64, setup_doc=None, log_mu2=0.0):
    """Taylor coefficients w_0..w_7 of the canonical row (insertion x integral).
    log_mu2 multiplies by exp(-2 eps log_mu2) (rows have dimension (mass^2)^(-2eps))."""
    st = setup_doc or setup(row, v, theta)
    eps = circle(radius, npts)
    integ = integral_on_circle(st, eps, level, tmax, cdtype, rdtype)
    ins = np.array([insertion(row, v, e) for e in eps])
    canon = ins * integ * np.exp(-2 * eps * log_mu2)
    return dict(coefficients=taylor(canon, eps), eps=eps, canonical=canon, integral=integ, setup=st)
