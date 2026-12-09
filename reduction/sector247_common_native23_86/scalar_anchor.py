"""Portable, transport-free scalar anchor of the two canonical masters T1[20] and T1[21].

No IBP, differential equation or T1 transport is used.  Native lines (m_t = 1, Minkowski 1/(q^2 + i0), measure
d^Dk/(i pi^{D/2}) per loop, D = 4 - 2 eps, no exp(gamma_E eps)); the only inputs are the paper chart of each event
(tracked bank files of e951f88) and the literal basis.m rows:

  T1[20] = (1-3e)(1-2e) e^2 I(D1 D2 D3 D5)            native 23 = T1 sector 89 (two massless one-loop bubbles chained)
         = 1/2 Gamma(1+e) Gamma(1+2e) Gamma(1-e)^2 Gamma(1-2e) / Gamma(1-3e) (-v45 - i0)^(-2e)     (closed form, exact in e)
  T1[21] = e^3 c21 I(D2 D3^2 D5 D7),  c21 = qsq - v15 + v23   native 86 = T1 sector 90, z5 = rho5 = native D3

For T1[21] the massless k-bubble with the dotted line gives -G(2,1) (-(l-p1)^2)^(-1-e), G(2,1) = Gamma(1+e) Gamma(-e)
Gamma(1-e) / Gamma(1-2e).  The remaining l-triangle (l^2, (l-p1)^2 with index 1+e, (l-Q)^2 - 1) has Feynman
parameters x (on the dotted line), 1-x and the massive-line parameter t (Cheng-Wu), with A = 1 - Q^2 = -(qsq + v23) < 0
and B = 1 - (Q - p1)^2 = -v15 > 0:

  J = Gamma(1+2e)/Gamma(1+e) int_0^inf dt (1+t)^(-1+3e) t^(-1-2e) H(t),
  H(t) = int_0^1 dx x^e (c + x (B - A))^(-1-2e) = c^(-1-2e)/(1+e) 2F1(1+2e, 1+e; 2+e; -(B-A)/c),   c = A + t - i0.

This integrates the x parameter in closed form FIRST and the massive-line parameter t numerically.  (The producer's
reference integrates t first, Gradshteyn 3.197.1, and x numerically; the reviewer used a subtracted eps-series
quadrature.)  The endpoint t -> 0 is subtracted with (1+t)^(-1) H(0), whose Mellin integral is Gamma(-2e) Gamma(1+2e);
the t contour is deformed to t -> t - i mu a t/(a+t)^2, a = -A, so that Im c < 0 (the causal -i0 sheet), which keeps the 2F1
argument in the lower half plane, off its cut.  H(0) is the boundary value from below (c = A - i 0).
T1[21](e) = e^3 c21 (-G(2,1) J); its Taylor coefficients (weights 0..6) come from a Cauchy sum on |e| = R.

Re t = u >= 0 keeps every branch cut (t <= 0, t <= -1, c in [-(B-A), 0]) off the contour for any mu > 0.  The
deformation is scaled to a = -A so that the contour passes the near-singularity c = 0 (u = a) at distance mu/4 at
every event; weaker or unscaled deformations (|Im t| <~ 0.1 there) do not converge at 40 digits.
Two independent internal checks: two deformation strengths mu give the same weights, and the opposite (+i0) sheet,
evaluated at one point e = 1/20, must disagree with the s4 transport.  Usage (Python >= 3.11 with mpmath):

    python -B -I reduction/sector247_common_native23_86/scalar_anchor.py --output OUT.json [--events archived,fresh,paper1]
"""
import argparse
import gzip
import json
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BANK = "benchmarks/oracle/native_planar/bank-{}.json.gz"
TABLE = "benchmarks/two-loop-D0409-matched-masters.json"
EVENTS = ("archived", "fresh", "paper1")
SETTINGS = {"dps": 40, "N": 32, "R": "1/16", "mu": ("1", "2"), "phase_offset": "1/3", "check_eps": "1/20"}


def mpq(q):
    q = Q(q)
    return mp.mpf(q.numerator) / q.denominator


def chart(ev):
    b = json.loads(gzip.decompress((ROOT / BANK.format(ev)).read_bytes()))
    v12, v23, v34, v45, v15, mt2, qsq = (Q(x) for x in b["chart_v12_v23_v34_v45_v15_mt2_q2"])
    assert mt2 == 1
    return {"v45": v45, "A": -(qsq + v23), "B": -v15, "c21": qsq - v15 + v23}, b


def t20(e, s, sheet=-1):
    """Closed form; sheet=-1 is the causal (-v45 - i0)^(-2e), +1 the wrong sheet."""
    return (mp.gamma(1 + e) * mp.gamma(1 + 2 * e) * mp.gamma(1 - e) ** 2 * mp.gamma(1 - 2 * e) / mp.gamma(1 - 3 * e) / 2
            * mp.exp(-2 * e * (mp.log(s) + sheet * 1j * mp.pi)))


def t21(e, A, B, c21, mu, sheet=-1):
    """T1[21](e) on the causal sheet (sheet = -1, Im c < 0) or the wrong one (+1)."""
    d = B - A
    tiny = mp.mpf(10) ** (-3 * mp.mp.dps)

    def H(c):
        return c ** (-1 - 2 * e) / (1 + e) * mp.hyp2f1(1 + 2 * e, 1 + e, 2 + e, -d / c)

    h0 = H(mp.mpc(A, sheet * tiny))

    a = -A          # deformation scaled to the near-singularity c = 0 at u = -A (Im t = -mu/4 there)

    def integrand(u):
        t = u + sheet * 1j * mu * a * u / (a + u) ** 2
        dt = 1 + sheet * 1j * mu * a * (a - u) / (a + u) ** 3
        c = A + t
        return (t ** (-1 - 2 * e) * ((1 + t) ** (-1 + 3 * e) * H(c) - h0 / (1 + t))) * dt

    K = mp.quad(integrand, sorted({mp.mpf(0), a / 2, a, 2 * a, mp.mpf(1), mp.mpf(8), 8 * a}) + [mp.inf])   # increasing
    K += h0 * mp.gamma(-2 * e) * mp.gamma(1 + 2 * e)
    J = mp.gamma(1 + 2 * e) / mp.gamma(1 + e) * K
    G21 = mp.gamma(1 + e) * mp.gamma(-e) * mp.gamma(1 - e) / mp.gamma(1 - 2 * e)
    return e ** 3 * c21 * (-G21 * J)


def cauchy(f, N, R, off, wmax=6):
    pts = [R * mp.expj(2 * mp.pi * (j + off) / N) for j in range(N)]
    vals = [f(z) for z in pts]
    return [mp.fsum(v * mp.expj(-2 * mp.pi * w * (j + off) / N) for j, v in enumerate(vals)) / N / R ** w for w in range(wmax + 1)]


def run(events):
    mp.mp.dps = SETTINGS["dps"]
    N, R, off = SETTINGS["N"], mpq(SETTINGS["R"]), mpq(SETTINGS["phase_offset"])
    table = json.loads((ROOT / TABLE).read_text())
    out = {"schema": "ttH-common247-native23-86-scalar-anchor-v1", "settings": SETTINGS, "events": {}}
    for ev in events:
        t0 = time.perf_counter()
        k, bank = chart(ev)
        A, B, s, c21 = (mpq(k[x]) for x in ("A", "B", "v45", "c21"))
        assert k["A"] < 0 < k["B"] and k["B"] - k["A"] == k["c21"] and k["v45"] > 0, "unexpected sign pattern of the triangle invariants"
        w20 = mp.taylor(lambda e: t20(e, s), 0, 6)
        by_mu = {m: cauchy(lambda e: t21(e, A, B, c21, mpq(m)), N, R, off) for m in SETTINGS["mu"]}
        w21 = by_mu[SETTINGS["mu"][0]]
        spread = max(abs(a - b) for a, b in zip(*by_mu.values()))
        rec = {"invariants": {x: str(k[x]) for x in ("v45", "A", "B", "c21")},
               "T1[20]": {str(w): [mp.nstr(z.real, 36), mp.nstr(z.imag, 36)] for w, z in enumerate(w20)},
               "T1[21]": {str(w): [mp.nstr(z.real, 36), mp.nstr(z.imag, 36)] for w, z in enumerate(w21)},
               "T1[21]_deformation_spread_max": mp.nstr(spread, 5)}
        if ev == "archived":
            # wrong-sheet controls at one point e, against the s4 transport summed to weight 4 (a size check)
            e = mpq(SETTINGS["check_eps"])
            s4 = {r["published_row"]: [mp.mpc(c["re"], c["im"]) for c in r["coefficients"]] for r in table["canonical"]
                  if r["published_row"] in (20, 21)}
            series = {row: mp.fsum(c * e ** w for w, c in enumerate(v)) for row, v in s4.items()}
            right = {20: t20(e, s), 21: t21(e, A, B, c21, mpq(SETTINGS["mu"][0]))}
            wrong = {20: t20(e, s, sheet=+1), 21: t21(e, A, B, c21, mpq(SETTINGS["mu"][0]), sheet=+1)}
            rec["sheet_control_at_eps_1_20"] = {
                f"T1[{row}]": {"causal_vs_s4_series_rel": mp.nstr(abs(right[row] - series[row]) / abs(series[row]), 4),
                               "wrong_sheet_vs_s4_series_rel": mp.nstr(abs(wrong[row] - series[row]) / abs(series[row]), 4)}
                for row in (20, 21)}
        rec["seconds"] = round(time.perf_counter() - t0, 1)
        out["events"][ev] = rec
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--events", default=",".join(EVENTS))
    a = ap.parse_args(argv)
    doc = run([e for e in a.events.split(",") if e])
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(json.dumps({ev: {"seconds": r["seconds"], "spread": r["T1[21]_deformation_spread_max"]} for ev, r in doc["events"].items()}))


if __name__ == "__main__":
    main()
