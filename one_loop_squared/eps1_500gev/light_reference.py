"""Portable high-precision reference for the n_l^2 cells: the analytic light loop re-evaluated in decimal arithmetic.

  EPS1_WORKDIR=W python -B light_reference.py   -> W/results/light_reference.json
  python -B light_reference.py --print           (no work directory needed)

Standard library only (decimal, fractions, json): no NumPy, no replay_squared.py, no package module. It shares only
the public binary64 inputs of the 500gev-positive release, read from
one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json and taken as exact binary numbers:
  momenta (s = (p1 + p2)^2), mu^2, the Born colour vectors B_h and the gg light-quark current J_h (light_error_scale).

Per flavour, with LOOP = 1/(16 pi^2), T_F = 1/2, S_eps = (4 pi)^eps e^(-eps gamma_E), D = 4 - 2 eps, HV helicities:
  F(eps)   = e^(eps gamma_E) Gamma(1+eps) Gamma(1-eps)^2 / Gamma(1-2eps) (-s/mu^2 - i0)^(-eps)
           = exp( sum_{k>=2} zeta_k/k ((-1)^k + 2 - 2^k) eps^k - eps (ln(s/mu^2) - i pi) )
  q qbar   L = r(eps) B,   r = LOOP T_F C_bub(D) B_0 = -LOOP 2 T_F (2-2eps) / [eps (3-2eps)(1-2eps)] F(eps)
  gg       L = g(eps) J_h (1, -1, 0),   g = LOOP T_F C_gg(D) B_0 = -LOOP 2 T_F / [(3-2eps)(1-2eps)(1-eps)] F(eps)
           (C_bub(D) = -2(D-2)/(D-1), C_gg(D) = 2(D-4)/[(D-2)(D-1)], B_0 = e^(eps gamma) Gamma(eps) Gamma(1-eps)^2 /
            Gamma(2-2eps) (-s/mu^2 - i0)^(-eps); colour basis (T^aT^b, T^bT^a, delta) and (T^a T^a, delta delta))
  renormalized: L_(-1) += (4/3) T_F LOOP B  (MS-bar alpha_s with n_l light flavours, per flavour)
  nl2[n] = sum_h sum_{i+j=n} L_i,h^dagger G L_j,h with the exact colour Grams below.
pi is computed by Machin's formula and zeta_k by Borwein's alternating-series algorithm, at PREC digits.
"""
import json
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
FIXTURE = HERE.parents[1] / "one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json"
PREC = 60
ORDERS = 6                                   # eps^-1 .. eps^4 of L; nl2 needs L through eps^3
GRAM = {"gg": [[Fraction(16, 3), Fraction(-2, 3), Fraction(4)], [Fraction(-2, 3), Fraction(16, 3), Fraction(4)],
               [Fraction(4), Fraction(4), Fraction(24)]],
        "qqbar": [[Fraction(2), Fraction(0)], [Fraction(0), Fraction(9)]]}


def D(x):
    return Decimal(x) if not isinstance(x, Fraction) else Decimal(x.numerator) / Decimal(x.denominator)


def atan_inv(n):
    x, n2, k, tot, sign = Decimal(1) / n, n * n, 1, Decimal(0), 1
    term = x
    while term != 0:
        tot += sign * term / k
        x /= n2
        term, k, sign = x, k + 2, -sign
    return tot


def pi():
    return 16 * atan_inv(5) - 4 * atan_inv(239)


def zeta(s, n=None):
    """Borwein (1991): eta(s) = -1/d_n sum_{k<n} (-1)^k (d_k - d_n)/(k+1)^s, zeta = eta / (1 - 2^(1-s))."""
    n = n or int(PREC * 1.31) + 10
    d, acc, f = [], Decimal(0), Fraction(0)
    term = Fraction(1, n)            # i = 0: (n-1)!/(n! 0!) = 1/n
    for i in range(n + 1):
        if i:
            term *= Fraction(4 * (n + i - 1) * (n - i + 1), (2 * i) * (2 * i - 1))
        f += term
        d.append(f * n)
    dn = d[n]
    for k in range(n):
        acc += D((-1) ** k * (d[k] - dn)) / (Decimal(k + 1) ** s)
    eta = -acc / D(dn)
    return eta / (1 - Decimal(2) ** (1 - s))


# ---- complex numbers as (re, im) pairs of Decimals; Laurent series as lists from eps^0 upward
def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sermul(a, b, n):
    out = [(Decimal(0), Decimal(0))] * n
    for i in range(n):
        for j in range(n - i):
            out[i + j] = cadd(out[i + j], cmul(a[i], b[j]))
    return out


def serexp(c, n):
    """exp of a series with c[0] = 0: e_m = (1/m) sum_k k c_k e_{m-k}."""
    e = [(Decimal(1), Decimal(0))] + [(Decimal(0), Decimal(0))] * (n - 1)
    for m in range(1, n):
        acc = (Decimal(0), Decimal(0))
        for k in range(1, m + 1):
            acc = cadd(acc, cmul((k * c[k][0], k * c[k][1]), e[m - k]))
        e[m] = (acc[0] / m, acc[1] / m)
    return e


def inv_linear(a, b, n):
    """1/(a - b eps) = (1/a) sum (b/a)^k eps^k."""
    a, b = D(a), D(b)
    return [((b / a) ** k / a, Decimal(0)) for k in range(n)]


def profiles(s, mu2, n=ORDERS + 1):
    """{'qqbar': r_p, 'gg': g_p} for p = -1..n-2 (lists indexed p + 1)."""
    PI = pi()
    zs = {k: zeta(k) for k in range(2, n + 1)}
    lg = (s / mu2).ln()
    c = [(Decimal(0), Decimal(0)), (-lg, PI)] + [(zs[k] / k * ((-1) ** k + 2 - 2 ** k), Decimal(0))
                                                 for k in range(2, n)]
    F = serexp(c, n)
    loop = 1 / (16 * PI * PI)
    tf = Decimal(1) / 2
    common = sermul(inv_linear(3, 2, n), inv_linear(1, 2, n), n)
    # q qbar: -LOOP 2 T_F (2 - 2eps) / (3-2eps)(1-2eps) F / eps   -> shift by one power (index p + 1 = k)
    two_minus = [(Decimal(2), Decimal(0)), (Decimal(-2), Decimal(0))] + [(Decimal(0), Decimal(0))] * (n - 2)
    rq = sermul(sermul(common, two_minus, n), F, n)
    rq = [(-loop * 2 * tf * x[0], -loop * 2 * tf * x[1]) for x in rq]          # coefficient of eps^(k-1)
    gg = sermul(sermul(common, inv_linear(1, 1, n), n), F, n)
    gg = [(-loop * 2 * tf * x[0], -loop * 2 * tf * x[1]) for x in gg]          # coefficient of eps^k
    g = [(Decimal(0), Decimal(0))] + gg[:n - 1]                                 # index p + 1, p = -1 .. n-2
    return {"qqbar": rq[:n], "gg": g}, loop, tf, PI


def cvec(z):
    return (Decimal(z[0]), Decimal(z[1]))


def reference(fixture=FIXTURE, prec=PREC):
    getcontext().prec = prec + 10
    fx = json.loads(Path(fixture).read_text())
    kin = fx["kinematics"]
    p1, p2 = (list(map(Decimal, p)) for p in kin["momenta"][:2])
    P = [a + b for a, b in zip(p1, p2)]
    s = P[0] ** 2 - P[1] ** 2 - P[2] ** 2 - P[3] ** 2
    mu2 = Decimal(kin["mu_squared"])
    prof, loop, tf, PI = profiles(s, mu2)
    out = {"schema": "one_loop_squared.eps1_500gev.light_reference/1", "precision_digits": prec,
           "inputs": "binary64 values of squared_amplitudes_500gev_positive.json taken as exact",
           "s_GeV2": str(s), "mu2_GeV2": str(mu2), "pi_check": str(PI)[:30],
           "zeta3": str(zeta(3))[:40], "profile": {}, "nl2": {}, "nl2_per_helicity": {}}
    for ch in ("qqbar", "gg"):
        c = fx["channels"][ch]
        G = [[D(x) for x in row] for row in GRAM[ch]]
        nc = len(G)
        out["profile"][ch] = {str(p - 1): [str(z[0]), str(z[1])] for p, z in enumerate(prof[ch][:5])}
        Ls = []
        for h in c["helicities"]:
            B = [cvec(z) for z in h["born"]] + [(Decimal(0), Decimal(0))] * (nc - len(h["born"]))
            if ch == "gg":
                J = cvec(h["light_error_scale"])
                vec = [J, (-J[0], -J[1]), (Decimal(0), Decimal(0))]
            else:
                vec = B
            Lb = {p - 1: [cmul(prof[ch][p], v) for v in vec] for p in range(ORDERS - 1)}
            Lr = {p: list(v) for p, v in Lb.items()}
            ct = Decimal(4) / 3 * tf * loop
            Lr[-1] = [cadd(a, (ct * b[0], ct * b[1])) for a, b in zip(Lr[-1], B)]
            Ls.append((Lb, Lr))
        for k, sch in enumerate(("bare", "renormalized")):
            per_h = []
            for n in (-2, -1, 0, 1):
                tot = []
                for Lh in Ls:
                    L = Lh[k]
                    acc = (Decimal(0), Decimal(0))
                    for i in L:
                        j = n - i
                        if j not in L:
                            continue
                        for a in range(nc):
                            if L[i][a] == (0, 0):
                                continue
                            ca = (L[i][a][0], -L[i][a][1])
                            for b in range(nc):
                                if G[a][b] != 0:
                                    acc = cadd(acc, cmul(ca, (G[a][b] * L[j][b][0], G[a][b] * L[j][b][1])))
                    tot.append(acc)
                re = sum((t[0] for t in tot), Decimal(0))
                im = sum((t[1] for t in tot), Decimal(0))
                out["nl2"].setdefault(f"{ch}/{sch}", {})[str(n)] = [f"{+re:.{prec}e}", f"{+im:.{prec}e}"]
                if n == 1:
                    per_h = [f"{+t[0]:.{prec}e}" for t in tot]
            out["nl2_per_helicity"][f"{ch}/{sch}"] = per_h
    getcontext().prec = 28
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    doc = reference()
    if "--print" in argv:
        print(json.dumps(doc["nl2"], indent=1))
        return 0
    work = os.environ.get("EPS1_WORKDIR")
    if not work:
        raise SystemExit("EPS1_WORKDIR is not set (or use --print)")
    (Path(work) / "results/light_reference.json").write_text(json.dumps(doc, indent=1) + "\n")
    for k, v in doc["nl2"].items():
        print(k, "nl2[1] =", v["1"][0][:24])
    return 0


if __name__ == "__main__":
    sys.exit(main())
