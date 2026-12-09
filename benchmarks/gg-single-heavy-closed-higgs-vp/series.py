"""Laurent series in eps (dict order -> complex) and the exact-D self-energy series used by the verifier."""
import math
from fractions import Fraction as Fr

import tensor

GAMMA_E = 0.57721566490153286061
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263,
        6: math.pi ** 6 / 945, 7: 1.0083492773819228268, 8: math.pi ** 8 / 9450, 9: 1.0020083928260822144}
NMAX = 8


def check_zeta():
    for n, z in ZETA.items():
        s = sum(k ** -n for k in range(1, 20001))
        tail = 20000 ** (1 - n) / (n - 1) - 0.5 * 20000 ** -n + n * 20000 ** (-n - 1) / 12  # Euler-Maclaurin tail
        if abs(s + tail - z) > 1e-14:
            raise ValueError(f"zeta({n})")


def mul(a, b, hi=8):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= hi:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def div(a, b, hi):
    """Laurent quotient a/b up to order hi."""
    kb = min(k for k, v in b.items() if v != 0)
    nz = [k for k, v in a.items() if v != 0]
    if not nz:
        return {}
    ka = min(nz)
    q = {}
    for n in range(ka - kb, hi + 1):
        acc = a.get(n + kb, 0) - sum(q[m] * b.get(n + kb - m, 0) for m in q)
        q[n] = acc / b[kb]
    return q


def expo(c):
    """exp of a power series with c[0] = 0 (orders 1..NMAX)."""
    out = {0: 1.0}
    term = {0: 1.0}
    for k in range(1, NMAX + 1):
        term = {n: v / k for n, v in mul(term, c, NMAX).items()}
        for n, v in term.items():
            out[n] = out.get(n, 0) + v
    return out


def b0_series(q2, mu2):
    """Massless bubble B0 = Gamma(1+e)Gamma(1-e)^2/Gamma(2-2e)/e (-q^2/mu^2 - i0)^(-e), raw measure, orders -1..7."""
    logg = {1: 2 - GAMMA_E}
    for n in range(2, NMAX + 1):
        logg[n] = ZETA[n] * ((-1) ** n / n + 2 / n - 2 ** n / n) + 2 ** n / n
    L = math.log(abs(q2 / mu2)) - (1j * math.pi if q2 > 0 else 0)
    logg = {n: v + (-L if n == 1 else 0) for n, v in logg.items()}
    return {n - 1: v for n, v in expo(logg).items()}


def rational_series(num, den, n=NMAX):
    """Taylor coefficients (Fractions) of num(D)/den(D) at D = 4 - 2 eps; num, den polynomials in D (lowest first)."""
    def in_eps(p):
        out = [Fr(0)] * (len(p) + 1)
        for k, c in enumerate(p):
            # binomial expansion of (4 - 2 eps)^k
            term = [Fr(math.comb(k, j)) * 4 ** (k - j) * (-2) ** j for j in range(k + 1)]
            for j, t in enumerate(term):
                out[j] += c * t
        return out
    a, b = in_eps(num), in_eps(den)
    q = []
    for m in range(n + 1):
        acc = (a[m] if m < len(a) else 0) - sum(q[i] * (b[m - i] if m - i < len(b) else 0) for i in range(m))
        q.append(acc / b[0])
    return {k: v for k, v in enumerate(q)}


_DERIVED = None


def derived():
    global _DERIVED
    if _DERIVED is None:
        _DERIVED = tensor.derive("native")
    return _DERIVED


def a_series(species):
    """A_X(D) at D = 4 - 2 eps from the derived exact-D polynomials; species g, gh, q or YM."""
    d = derived()
    dm1 = [Fr(-1), Fr(1)]
    if species == "YM":
        num = [x + y for x, y in zip(d["A_g"] + [Fr(0)] * 4, d["A_gh"] + [Fr(0)] * 4)]
    else:
        num = d["A_" + species]
    return {k: float(v) for k, v in rational_series(num, dm1).items()}


def ratio_series(num_species, den_species):
    d = derived()
    num = [x + y for x, y in zip(d["A_g"] + [Fr(0)] * 4, d["A_gh"] + [Fr(0)] * 4)] if num_species == "YM" else d[
        "A_" + num_species]
    return {k: float(v) for k, v in rational_series(num, d["A_" + den_species]).items()}


def pi_series(species, q2, mu2, branch=1):
    """Pi_X(q^2) = A_X(D) B0(q^2)/(16 pi^2). branch=-1 gives the wrong (conjugated) timelike branch."""
    b = b0_series(q2, mu2)
    if branch == -1:
        b = {k: complex(v).conjugate() for k, v in b.items()}
    return {k: v / (16 * math.pi ** 2) for k, v in mul(a_series(species), b, NMAX).items()}


def exp_factor(loops=2):
    """e^{loops gamma eps} as a series."""
    return {n: (loops * GAMMA_E) ** n / math.factorial(n) for n in range(NMAX + 1)}


def mu_shift(a, L2, hi):
    """M(mu') from M(mu): multiply by e^{L2 eps}, L2 = 2 log(mu'^2/mu^2) for two loops."""
    return mul(a, {k: L2 ** k / math.factorial(k) for k in range(NMAX + 1)}, hi)


def cabs(z):
    return abs(complex(z))


def maxdiff(a, b, orders):
    return max(cabs(a.get(k, 0) - b.get(k, 0)) for k in orders)


def scale_of(a, orders):
    return max([cabs(a.get(k, 0)) for k in orders] + [1e-300])
