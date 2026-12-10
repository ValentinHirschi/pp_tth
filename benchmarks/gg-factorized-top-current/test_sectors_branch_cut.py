"""Regression test: Feynman -i0 branch of log Q on the deformed contour of sectors.Sectorized.

The equal-mass bubble above threshold has its stationary point x = (1/2, 1/2) on the Cheng-Wu seam
z -> 1, where tanh-sinh nodes accumulate and the global deformation vanishes quadratically.  There
binary64 rounding leaves Im Q = +0 or slightly positive while Re Q = m^2/s - 1/4 < 0, and np.log
returns +i pi instead of -i pi.  The kernels then plateau near 1e-9 relative at every quadrature
order.  The test compares every degree-three kernel against 40-digit integrals split at the
thresholds, in the regimes the routine is used in, and checks that the fix changes nothing where it
should not.

    python -B benchmarks/gg-factorized-top-current/test_sectors_branch_cut.py      # NumPy, SymPy, mpmath
"""
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import oneloop as ol  # noqa: E402
import sectors  # noqa: E402

mp.mp.dps = 40


def exact(s, m2a, m2b, alpha, a, k):
    """int_0^1 x^a1 (1-x)^a2 (Q - i0)^a log^k(Q - i0),  Q = m2a x + m2b (1-x) - s x (1-x)."""
    s, m2a, m2b = mp.mpf(s), mp.mpf(m2a), mp.mpf(m2b)
    # roots of Q(x) = s x^2 + (m2a - m2b - s) x + m2b
    b, c = m2a - m2b - s, m2b
    pts = {mp.mpf(0), mp.mpf(1), mp.mpf(1) / 2}
    if s != 0:
        disc = b * b - 4 * s * c
        pts.add(-b / (2 * s))
        if disc > 0:
            r = mp.sqrt(disc)
            pts |= {(-b - r) / (2 * s), (-b + r) / (2 * s)}
    pts = sorted(p for p in pts if 0 <= p <= 1)

    def f(x):
        Q = m2a * x + m2b * (1 - x) - s * x * (1 - x)
        L = mp.log(-Q) - 1j * mp.pi if Q < 0 else mp.log(Q)
        return x ** alpha[0] * (1 - x) ** alpha[1] * (mp.exp(a * L) if a else 1) * L ** k
    return complex(mp.quad(f, pts))


def kernels(s, m2a, m2b, a, N=80):
    A = np.array([[m2a, (m2a + m2b - s) / 2], [(m2a + m2b - s) / 2, m2b]])
    fk = sectors.FamilyKernels(A, 3, 4)
    S = sectors.Sectorized(fk.A / fk.scale, lam=fk.lam)
    K = S.kernels(ol.monomials(2, 3), (a,), 4, N=N, logscale=math.log(fk.scale), scale=fk.scale)
    return K[:, 0, :]


def max_rel(s, m2a, m2b, a, N=80):
    K = kernels(s, m2a, m2b, a, N)
    ex = np.array([[exact(s, m2a, m2b, al, a, k) for k in range(5)] for al in ol.monomials(2, 3)])
    return float(np.max(np.abs(K - ex) / np.abs(ex)))


CASES = [  # (label, s, m2a, m2b, tolerance)
    ("equal mass above threshold, 500 GeV", 250000.0, 173.3 ** 2, 173.3 ** 2, 1e-11),
    ("equal mass above threshold, 1 TeV", 1.0e6, 30625.00000000006, 30625.00000000006, 1e-11),
    ("equal mass above threshold, 700 GeV, N160", 490000.0, 170.0 ** 2, 170.0 ** 2, 1e-11),
    ("equal mass just above threshold", 4 * 173.3 ** 2 * 1.01, 173.3 ** 2, 173.3 ** 2, 1e-10),
    ("equal mass below threshold", 100000.0, 173.3 ** 2, 173.3 ** 2, 1e-11),
    ("massless pair, time-like", 250000.0, 0.0, 0.0, 1e-11),
    ("gluon-top, above threshold (unequal masses)", 98221.5, 0.0, 30032.89, 1e-11),
]


def test_causal_log_unit():
    q = np.array([complex(-0.13, 0.0), complex(-0.13, 7.2e-18), complex(-0.13, -0.0),
                  complex(-0.13, -1e-3), complex(0.2, 1e-18), complex(0.2, -0.3)])
    got = sectors.causal_log(q)
    want = np.array([math.log(0.13) - 1j * math.pi, math.log(0.13) - 1j * math.pi, np.log(q[2]),
                     np.log(q[3]), np.log(q[4]), np.log(q[5])])
    assert np.allclose(got, want, rtol=0, atol=1e-15), got
    # no node on the wrong side: identical to np.log bit for bit
    lower = np.array([complex(-0.13, -1e-20), complex(0.3, 0.1), complex(0.3, -0.1)])
    assert np.array_equal(sectors.causal_log(lower), np.log(lower))


def main():
    failures = []
    if not hasattr(sectors, "causal_log"):
        failures.append("sectors.causal_log missing")
    else:
        test_causal_log_unit()
    for label, s, m2a, m2b, tol in CASES:
        N = 160 if "N160" in label else 80
        for a in (0, 1):
            err = max_rel(s, m2a, m2b, a, N)
            ok = err < tol
            print(f"{'ok  ' if ok else 'FAIL'} {label}, Q^{a}: max relative kernel error {err:.2e} (tolerance {tol:.0e})")
            if not ok:
                failures.append(f"{label} a={a}")
    if failures:
        print("FAILED:", "; ".join(failures))
        sys.exit(1)
    print("all branch-cut regression checks passed")


if __name__ == "__main__":
    main()
