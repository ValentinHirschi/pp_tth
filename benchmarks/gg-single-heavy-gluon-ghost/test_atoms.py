"""Independent checks of the closed-top atoms.

1. Dirichlet moments (p=0, k=0) against exact factorials for N=2,3.
2. B0(s;m,m) at eps^0 against the closed form 1/eps - gamma_E - log(m^2/mu^2) + 2 - beta log((1+beta)/(1-beta)) + i pi beta.
3. C0(0,0,s;m,m,m) through eps^4 against an independent formula derived from the x_b-integration:
   C0 = -Gamma(1+eps)/(2 eps s) int_0^1 dx [Delta(x)^{-eps} - M^{-eps}]/(x(1-x)),  Delta(x) = M - x(1-x)s - i0,
   evaluated on a *different* contour (x -> x + i lam x(1-x)(1-2x)) with mp.quad (Gauss-Legendre),
   and at eps^0 against (1/(2s)) [log((1-beta)/(1+beta)) + i pi]^2.
4. Contour independence lam = 0.5 vs 0.25 and quadrature step halving.
Writes ../results/atom_checks.json
"""
import json
import sys
import time
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import atoms  # noqa: E402


def main():
    out = {}
    t0 = time.perf_counter()
    for tag, s, M in (("archived", mp.mpf(250000), (mp.mpf(1733) / 10) ** 2),
                      ("authors1TeV", mp.mpf(10) ** 6, mp.mpf(175) ** 2)):
        mu2 = M
        ev = atoms.AtomEvaluator(s, M, mu2)
        rec = {}
        # 1 Dirichlet
        err = 0
        for N, n in ((2, (0, 0)), (2, (2, 1)), (3, (0, 0, 0)), (3, (1, 0, 2)), (3, (2, 1, 1)), (3, (0, 3, 1))):
            exact = mp.mpf(1)
            for k in n:
                exact *= mp.factorial(k)
            exact /= mp.factorial(sum(n) + N - 1)
            a, b = (0, 1) if N == 2 else (0, 2)
            val = ev.simplex_logs(N, a, b, n, 0)[0]
            err = max(err, abs(val - exact) / exact)
        rec["dirichlet_max_rel"] = mp.nstr(err, 3)
        # 2 B0
        beta = mp.sqrt(1 - 4 * M / s)
        b0 = ev.atom_series("N2|0,1|0,0|0")
        b0_exact = -mp.euler - mp.log(M / mu2) + 2 - beta * mp.log((1 + beta) / (1 - beta)) + 1j * mp.pi * beta
        rec["B0_pole_minus_1"] = mp.nstr(abs(b0[-1] - 1), 3)
        rec["B0_eps0_abs_diff"] = mp.nstr(abs(b0[0] - b0_exact), 3)
        # 3 C0 = (-1)^3 Gamma(1+eps) int Delta^{-1-eps} = -eps * G[N3, p=-1]
        g = ev.atom_series("N3|0,2|0,0,0|-1")
        c0 = {k + 1: -v for k, v in g.items()}  # multiply by -eps
        lam2 = mp.mpf("0.3")

        def xint(k):
            def f(x):
                z = x + 1j * lam2 * x * (1 - x) * (1 - 2 * x)
                dz = 1 + 1j * lam2 * (1 - 6 * x + 6 * x * x)
                d = M - z * (1 - z) * s
                L, LM = atoms.logm(d) - mp.log(mu2), mp.log(M / mu2)
                return dz * (L**k - LM**k) / (z * (1 - z))
            return mp.quad(f, [0, (1 - beta) / 2, mp.mpf(1) / 2, (1 + beta) / 2, 1])
        # [D^{-eps} - M^{-eps}] = sum_{k>=1} (-eps)^k/k! (L^k - LM^k); divide by eps
        ser = {k - 1: (-1) ** k * xint(k) / mp.factorial(k) for k in range(1, 7)}
        gam = mp.taylor(lambda e: mp.gamma(1 + e), 0, 6)
        c0_ind = {}
        for i in range(6):
            for j in range(6 - i):
                c0_ind[i + j] = c0_ind.get(i + j, 0) - gam[i] * ser[j] / (2 * s)
        rec["C0_vs_independent_rel_by_order"] = {
            str(k): mp.nstr(abs(c0[k] - c0_ind[k]) / abs(c0_ind[k]), 3) for k in range(0, 5)}
        c0_closed = (mp.log((1 - beta) / (1 + beta)) + 1j * mp.pi) ** 2 / (2 * s)
        rec["C0_eps0_vs_closed_form_rel"] = mp.nstr(abs(c0[0] - c0_closed) / abs(c0_closed), 3)
        rec["C0_eps0"] = [mp.nstr(mp.re(c0[0]), 15), mp.nstr(mp.im(c0[0]), 15)]
        # 4 contour/step independence on a tensor atom
        name = "N3|0,2|2,1,1|-1"
        a1 = ev.atom_series(name)
        ev2 = atoms.AtomEvaluator(s, M, mu2, lam=mp.mpf("0.25"))
        a2 = ev2.atom_series(name)
        rec["lam_0.5_vs_0.25_max_rel_orders_-1..4"] = mp.nstr(max(abs(a1[k] - a2[k]) / abs(a1[k]) for k in range(-1, 5)), 3)
        out[tag] = rec
    # step halving
    old = atoms.H_STEP, atoms.NODES
    atoms.H_STEP = mp.mpf(1) / 96
    atoms.NODES = atoms._nodes()
    s, M = mp.mpf(250000), (mp.mpf(1733) / 10) ** 2
    e1 = atoms.AtomEvaluator(s, M, M)
    atoms.H_STEP, atoms.NODES = old
    e0 = atoms.AtomEvaluator(s, M, M)
    worst = 0
    for name in ("N3|0,2|2,1,1|-1", "N2|0,1|3,1|1", "N3|0,2|0,0,0|-1", "N3|0,2|1,3,0|0"):
        a, b = e0.atom_series(name), e1.atom_series(name)
        worst = max(worst, max(abs(a[k] - b[k]) / abs(b[k]) for k in range(-1, 6)))
    out["step_halving_max_rel_orders_-1..5"] = mp.nstr(worst, 3)
    out["seconds"] = time.perf_counter() - t0
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
