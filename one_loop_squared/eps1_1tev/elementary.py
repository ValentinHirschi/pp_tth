"""Tadpole and bubble masters through eps^5 at the authors 1 TeV exact chart (raw d^Dk/(i pi^(D/2)), m_t^2 = 1, F - i0).

  I_1 = -Gamma(-1+eps) (m^2)^(1-eps)
  I_2 = Gamma(eps) int_0^1 dx (F - i0)^(-eps),  F = x m1^2 + (1-x) m2^2 - x (1-x) p^2
Coefficients from J_n = int_0^1 log^n(F - i0) dx by double-exponential (tanh-sinh) quadrature on the
sub-intervals between the real zeros of F. Validated against the released exact elementary table
(benchmarks/oracle/ordered_elementary_positive.csv, eps^1..3, 1e-43) and OneLOop eps^-1..0.

  python -B src/elementary.py   -> results/elementary.json
"""
import csv
import gzip
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
SNAP = paths.ROOT
sys.path.insert(0, str(HERE))
import defs  # noqa: E402

EULER = 0.57721566490153286061
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942854, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263,
        6: math.pi ** 6 / 945, 7: 1.0083492773819228268}
KMAX = 5


def exp_series(c, K):
    out = [0.0] * (K + 1)
    out[0] = 1.0
    for n in range(1, K + 1):
        out[n] = sum(k * c[k] * out[n - k] for k in range(1, n + 1)) / n
    return out


def gamma1p(K):
    """Taylor coefficients of Gamma(1+eps)."""
    lg = [0.0, -EULER] + [(-1) ** k * ZETA[k] / k for k in range(2, K + 1)]
    return exp_series(lg, K)


def ts_nodes(n=60, h=None):
    h = h or 3.2 / n
    out = []
    for k in range(-n, n + 1):
        tau = k * h
        y = 0.5 * math.pi * math.sinh(tau)
        # cancellation-safe endpoint distances (500 GeV review: 0.5(1 - tanh y) underflows for y > 18.7)
        x = 1.0 / (1.0 + math.exp(-2.0 * y)) if y > -350 else 0.0          # in (0,1)
        one_minus = 1.0 / (1.0 + math.exp(2.0 * y)) if y < 350 else 0.0
        w = h * 0.5 * math.pi * math.cosh(tau) / (2 * math.cosh(y) ** 2)
        if 0 < x < 1 and w > 0:
            out.append((x, one_minus, w))
    return out


NODES = ts_nodes(120, 4.0 / 120)


def J(m1, m2, p2, nmax):
    """J_n = int_0^1 log^n(F - i0) dx, n = 0..nmax, F(x) = x m1 + (1 - x) m2 - x (1 - x) p2 (all real).
    F is evaluated in factorised form a (x - r1)(x - r2) with x - r taken from the exact offset to a
    sub-interval edge when r is that edge (no cancellation near thresholds)."""
    a, b, c = p2, m1 - m2 - p2, m2              # F = a x^2 + b x + c
    if a != 0:
        disc = complex(b * b - 4 * a * c)
        r = disc ** 0.5
        q = -0.5 * (b + (r if b >= 0 else -r))   # stable roots
        rts = [q / a, c / q] if q != 0 else [0j, 0j]
        roots = sorted(x.real for x in rts if abs(x.imag) == 0 and 0 < x.real < 1)
        def F(x, d_lo, lo, d_hi, hi):
            v = a
            for rt in rts:
                if rt.imag == 0 and rt.real == lo:
                    v *= d_lo
                elif rt.imag == 0 and rt.real == hi:
                    v *= -d_hi
                else:
                    v *= (x - rt)
            return v.real if isinstance(v, complex) else v
    else:
        roots = []
        if b != 0 and 0 < -c / b < 1:
            roots = [-c / b]
        def F(x, d_lo, lo, d_hi, hi):
            if b != 0 and roots and lo == roots[0]:
                return b * d_lo
            if b != 0 and roots and hi == roots[0]:
                return -b * d_hi
            return b * x + c
    edges = [0.0] + roots + [1.0]
    out = [0j] * (nmax + 1)
    for lo, hi in zip(edges[:-1], edges[1:]):
        L = hi - lo
        for x, om, w in NODES:
            d_lo, d_hi = L * x, L * om
            xx = lo + d_lo if x < 0.5 else hi - d_hi
            Fx = F(xx, d_lo, lo, d_hi, hi)
            if Fx == 0:
                continue
            lg = complex(math.log(abs(Fx)), -math.pi if Fx < 0 else 0.0)
            v = 1.0
            for n in range(nmax + 1):
                out[n] += w * L * v
                v = v * lg
    return out


def tadpole(K=KMAX):
    """-Gamma(-1+eps) = Gamma(1+eps) / (eps (1 - eps)) for m^2 = 1: coefficients eps^-1..eps^K."""
    g = gamma1p(K + 1)
    geo = [1.0] * (K + 2)
    ser = [sum(g[i] * geo[n - i] for i in range(n + 1)) for n in range(K + 2)]
    return {n - 1: complex(ser[n]) for n in range(K + 2)}


def bubble(m1, m2, p2, K=KMAX):
    """Gamma(eps) sum_n (-eps)^n/n! J_n: coefficients eps^-1..eps^K."""
    if m1 == 0 and m2 == 0 and p2 == 0:
        return {n: 0j for n in range(-1, K + 1)}
    Jn = J(m1, m2, p2, K + 1)
    g = gamma1p(K + 1)                     # Gamma(eps) = Gamma(1+eps)/eps
    e = [(-1) ** n * Jn[n] / math.factorial(n) for n in range(K + 2)]
    return {n - 1: sum(g[i] * e[n - i] for i in range(n + 1)) for n in range(K + 2)}


def column_series(master, point):
    m2, pairs = defs.geometry(master, point)
    if len(m2) == 1:
        return tadpole()
    return bubble(float(m2[0]), float(m2[1]), float(pairs[(0, 1)]))


def amflow_conditioned(ch):
    fx = json.loads(gzip.decompress((SNAP / f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz").read_bytes()))
    return [{c["power"]: (complex(float(c["re"]), float(c["im"])), float(c["absolute_error"])) for c in r["coefficients"]}
            for r in fx["master_rows"]]


def mp_series(master, point, K=KMAX, dps=40):
    """Independent high-precision check (mpmath): tadpole exact Gamma series; massless bubble closed form
    (-p^2 - i0)^(-eps) Gamma(eps) Gamma(1-eps)^2 / Gamma(2-2eps); other bubbles by mpmath.quad of log^n(F - i0)
    split at the real zeros of F (exact rational inputs)."""
    sys.path.append(paths.mpmath_path())   # pinned read-only nix mpmath 1.4.1
    import mpmath as mp
    mp.mp.dps = dps
    m2, pairs = defs.geometry(master, point)
    if len(m2) == 1:
        f = lambda x: mp.gamma(1 + x) / (1 - x)          # eps * (-Gamma(-1 + eps)), m^2 = 1
        return {n: complex(c) for n, c in zip(range(-1, K + 1), mp.taylor(f, 0, K + 1))}
    a1, a2, p2 = (mp.mpf(Fraction(v).numerator) / Fraction(v).denominator for v in (m2[0], m2[1], pairs[(0, 1)]))
    if a1 == 0 and a2 == 0:
        if p2 == 0:
            return {n: 0j for n in range(-1, K + 1)}
        lg = mp.log(abs(p2)) - (1j * mp.pi if p2 > 0 else 0)   # log(-p2 - i0)
        f = lambda x: mp.exp(-x * lg) * mp.gamma(1 + x) * mp.gamma(1 - x) ** 2 / mp.gamma(2 - 2 * x)  # times 1/eps
        return {n: complex(c) for n, c in zip(range(-1, K + 1), mp.taylor(f, 0, K + 1))}
    A, B, C = p2, a1 - a2 - p2, a2
    Fx = lambda x: A * x * x + B * x + C
    roots = []
    if A != 0:
        D = B * B - 4 * A * C
        if D >= 0:
            roots = sorted(r for r in ((-B - mp.sqrt(D)) / (2 * A), (-B + mp.sqrt(D)) / (2 * A)) if 0 < r < 1)
    elif B != 0 and 0 < -C / B < 1:
        roots = [-C / B]
    edges = [mp.mpf(0)] + roots + [mp.mpf(1)]
    Jn = []
    for n in range(K + 2):
        def g(x, n=n):
            v = Fx(x)
            return (mp.log(abs(v)) - (1j * mp.pi if v < 0 else 0)) ** n
        Jn.append(mp.quad(g, edges))
    gam = mp.taylor(lambda x: mp.gamma(1 + x), 0, K + 1)
    ee = [(-1) ** n * Jn[n] / mp.factorial(n) for n in range(K + 2)]
    return {n - 1: complex(sum(gam[i] * ee[n - i] for i in range(n + 1))) for n in range(K + 2)}


def table():
    d = defs.build()
    rows = list(csv.DictReader(open(SNAP / "benchmarks/oracle/ordered_elementary_positive.csv")))
    out = {"channels": {}, "check": {}, "mp_check": {}}
    worst = {p: 0.0 for p in range(-1, 4)}
    mpw = {p: 0.0 for p in range(-1, KMAX + 1)}
    for ch in ("gg", "qqbar"):
        amf = amflow_conditioned(ch)
        res = {}
        for c in d["channels"][ch]["columns"]:
            j = c["column"]
            if c["lines"] > 2:
                continue
            b64 = column_series(c, d["point"])
            s = mp_series(c, d["point"])            # central: 40-digit mpmath (binary64 DE kept as a check)
            res[str(j)] = {str(p): [v.real, v.imag] for p, v in s.items()}
            ref = next(r for r in rows if r["point"] == "authors" and r["channel"] == ch and int(r["column"]) == j)
            for p in (1, 2, 3):
                z = complex(float(ref[f"raw_p{p}_re"]), float(ref[f"raw_p{p}_im"]))
                worst[p] = max(worst[p], abs(s[p] - z) / max(1, abs(z)))
            for p in (-1, 0):
                z = amf[j][p][0]
                worst[p] = max(worst[p], abs(s[p] - z) / max(1, abs(z)))
            for p in range(-1, KMAX + 1):
                mpw[p] = max(mpw[p], abs(b64[p] - s[p]) / max(1, abs(s[p])))
        out["channels"][ch] = res
    out["check"] = {"max_scaled_diff_vs_released_by_power": {str(p): v for p, v in worst.items()},
                    "reference": "released AMFlow conditioned fit (eps^-1, eps^0) and exact elementary table 'authors' rows (eps^1..3) at da81c79"}
    out["mp_check"] = {"binary64_DE_minus_mpmath_max_scaled_by_power": {str(p): v for p, v in mpw.items()},
                       "reference": "mpmath 40 digits: exact Gamma series (tadpole), closed form (massless bubble), mpmath.quad (massive bubbles)"}
    out["abs_error_model"] = "central = mpmath 40 digits; contraction keeps the 500 GeV allowance 1e-10 max(1,|z|) per eps^4 cell (conservative; the binary64 DE spread is 7e-11)"
    return out


if __name__ == "__main__":
    o = table()
    (CAMP / "results/elementary.json").write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o["check"], indent=1)); print(json.dumps(o["mp_check"], indent=1))
