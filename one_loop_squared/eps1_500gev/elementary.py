"""Tadpole and bubble masters through eps^5 at the archived chart (raw d^Dk/(i pi^(D/2)), m_t^2 = 1, F - i0).

  I_1 = -Gamma(-1+eps) (m^2)^(1-eps)
  I_2 = Gamma(eps) int_0^1 dx (F - i0)^(-eps),  F = x m1^2 + (1-x) m2^2 - x (1-x) p^2
Coefficients from J_n = int_0^1 log^n(F - i0) dx by double-exponential (tanh-sinh) quadrature on the
sub-intervals between the real zeros of F. Validated against the released exact elementary table
(benchmarks/oracle/ordered_elementary_positive.csv, eps^1..3, 1e-43) and OneLOop eps^-1..0.

  python -B elementary.py [--legacy-endpoint]   -> results/elementary_corrected.json [results/elementary.json]
"""
import csv
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
CAMP = paths.workdir()
SNAP = paths.ROOT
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


def ts_nodes(n=60, h=None, legacy=False):
    """tanh-sinh nodes (x, 1 - x, w) on (0, 1).

    legacy=True is the campaign version (frozen fixtures/elementary.json): 1 - x = 0.5 (1 - tanh y) underflows
    to 0 in binary64 for y > ~18.7, which drops the nodes of the x -> 1 endpoint (and, through the symmetric
    use of the offsets in J, truncates the log^n endpoint tails): 1.1e-11 at eps^3, 8.4e-11 at eps^4 and
    5.2e-10 at eps^5 (independent review). The default computes x and 1 - x separately from exponentials,
    so both endpoint offsets keep full relative precision.
    """
    h = h or 3.2 / n
    out = []
    for k in range(-n, n + 1):
        tau = k * h
        y = 0.5 * math.pi * math.sinh(tau)
        if legacy:
            x = 0.5 * (1 + math.tanh(y))                    # in (0,1)
            one_minus = 0.5 * (1 - math.tanh(y))
            w = h * 0.5 * math.pi * math.cosh(tau) / (2 * math.cosh(y) ** 2)
            if 0 < x < 1 and w > 0:
                out.append((x, one_minus, w))
            continue
        x = 1.0 / (1.0 + math.exp(-2.0 * y))
        one_minus = 1.0 / (1.0 + math.exp(2.0 * y))
        w = h * 0.5 * math.pi * math.cosh(tau) * 2.0 * x * one_minus     # = ... / (2 cosh^2 y)
        if x > 0 and one_minus > 0 and w > 0:
            out.append((x, one_minus, w))
    return out


LEGACY = "--legacy-endpoint" in sys.argv
NODES = ts_nodes(120, 4.0 / 120, legacy=LEGACY)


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


def table():
    t = defs.load_transport()
    rows = list(csv.DictReader(open(SNAP / "benchmarks/oracle/ordered_elementary_positive.csv")))
    bank = list(csv.DictReader(open(SNAP / "benchmarks/oracle/ordered_scalar_bank.csv")))
    out = {"channels": {}, "check": {}}
    worst = {p: 0.0 for p in range(-1, 4)}
    for ch in ("gg", "qqbar"):
        sol = t["channels"][ch]["solution"]
        res = {}
        for j, m in enumerate(sol["masters"]):
            if len(m["masses"]) > 2:
                continue
            s = column_series(m, sol["point"])
            res[str(j)] = {str(p): [v.real, v.imag] for p, v in s.items()}
            ref = next(r for r in rows if r["point"] == "archived" and r["channel"] == ch and int(r["column"]) == j)
            for p in (1, 2, 3):
                z = complex(float(ref[f"raw_p{p}_re"]), float(ref[f"raw_p{p}_im"]))
                worst[p] = max(worst[p], abs(s[p] - z) / max(1, abs(z)))
            b = next(r for r in bank if r["point"] == "archived" and r["channel"] == ch and int(r["column"]) == j)
            for p, tag in ((-1, "m1"), (0, "0")):
                z = complex(float(b[f"raw_{tag}_re"]), float(b[f"raw_{tag}_im"]))
                worst[p] = max(worst[p], abs(s[p] - z) / max(1, abs(z)))
        out["channels"][ch] = res
    out["check"] = {"max_scaled_diff_vs_released_by_power": {str(p): v for p, v in worst.items()},
                    "reference": "OneLOop binary128 (eps^-1, eps^0) and exact elementary table (eps^1..3) at 806e96a"}
    out["abs_error_model"] = "max(1e-14, 4 x max scaled diff at eps^3) x max(1,|z|) for eps^4, eps^5"
    return out


if __name__ == "__main__":
    # default: corrected endpoint -> results/elementary_corrected.json; --legacy-endpoint reproduces the frozen
    # campaign table byte for byte -> results/elementary.json (the input of the published S[1])
    o = table()
    name = "elementary.json" if LEGACY else "elementary_corrected.json"
    o["endpoint"] = "legacy 0.5 (1 - tanh y) (campaign, frozen)" if LEGACY else "exp-based x and 1 - x (corrected)"
    if LEGACY:
        o.pop("endpoint")
    (CAMP / "results" / name).write_text(json.dumps(o, indent=1) + "\n")
    print(json.dumps(o["check"], indent=1))
