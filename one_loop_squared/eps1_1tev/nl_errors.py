"""Separate linear worst-case error bars for the n_l^0, n_l^1, n_l^2 pieces of S[1] (central and hybrid variants),
from exact first derivatives (all pieces are quadratic in the masters):
  A = M - 5 L,  nl0 = <A|A>_1, nl1 = 2 Re<A|L>_1, nl2 = <L|L>_1;  gg: L = (light-subset weights / 5) x masters,
  q qbar: L analytic (no master dependence).  Weight roundoff added as in assemble_square.
  python -B src/nl_errors.py -> results/nl_errors.json"""
import json, sys
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.insert(0, str(HERE))
import square as S  # noqa: E402
import assemble_square as A  # noqa: E402
import summarize as Z  # noqa: E402
N_L = 5


def lin(g, masters):
    return sum((abs(gr) + abs(gi)) * masters[j][q][1] for (j, q), (gr, gi) in g.items())


def run(independent):
    out = {}
    for ch in ("qqbar", "gg"):
        d, W, born, mins, hels = S.load_weights(ch)
        fx = S.fixture(ch)
        mu2 = float(fx["doc"]["kinematics"]["mu_squared"])
        mt = d["top_mass"]
        m = Z.central_masters(ch, independent)
        Mb = S.bare_amplitude(W, m, mt, mu2, last=3)
        Mr = S.renormalize(ch, Mb, born, mins, mt, mu2)
        if ch == "gg":
            _, WL, _, _, _ = S.load_weights(ch, CAMP / "results/weights-light/weights_gg_L5_subset.json")
            Lall = S.bare_amplitude(WL, m, mt, mu2, last=3)
            Lsub = {p: v / N_L for p, v in Lall.items() if p >= -1}
            WLs = {k: v / N_L for k, v in WL.items()}
            WA = {k: W.get(k, 0) - WL.get(k, 0) for k in set(W) | set(WL)}
        else:
            Lsub, WLs, WA = None, {}, W
        Lb, Lr = A.light_series(ch, fx, born, mt, Lsub, mu2)
        rec = {}
        for s, M, L in (("bare", Mb, Lb), ("renormalized", Mr, Lr)):
            Mx = {p: v for p, v in M.items() if p >= -2}
            Ax = {p: Mx[p] - N_L * L.get(p, 0) for p in Mx}
            Lx = {p: L.get(p, np.zeros_like(Mx[-2])) for p in Mx}
            g0 = A.grad_S1(ch, Ax, WA, m, mt, mu2)
            e0 = lin(g0, m)
            if WLs:
                g2 = A.grad_S1(ch, Lx, WLs, m, mt, mu2)
                gx1, gx2 = A.grad_S1(ch, Lx, WA, m, mt, mu2), A.grad_S1(ch, Ax, WLs, m, mt, mu2)
                g1 = {k: (gx1.get(k, (0, 0))[0] + gx2.get(k, (0, 0))[0], gx1.get(k, (0, 0))[1] + gx2.get(k, (0, 0))[1]) for k in set(gx1) | set(gx2)}
                e1, e2 = lin(g1, m), lin(g2, m)
            else:
                e1 = 0.0 + lin({k: (0, 0) for k in g0}, m)
                # q qbar: nl1 = 2Re<A|L>, dA = dM -> derivative 2Re<L|dM>
                e1 = lin(A.grad_S1(ch, Lx, W, m, mt, mu2), m)
                e2 = 0.0
            T = S.term_sums(W, m, mt, mu2, last=3)
            rnd = S.roundoff_S(ch, Mx, T, n=1)
            rec[s] = {"nl0_error": e0 + rnd, "nl1_error": e1 + (rnd if ch == "gg" else S.roundoff_S(ch, Lx, T, n=1)),
                      "nl2_error": e2 + (S.roundoff_S(ch, Lx, S.term_sums(WLs, m, mt, mu2, last=3), n=1) if WLs else 0.0),
                      "nl2_error_note": "q qbar L is the analytic massless bubble times the Born: only binary64 rounding (~1e-16 rel)" if not WLs else "gg L from the light-subset weights",
                      "total_error_check": "total error (assemble_square) is computed from the full M and is not the 1/5/25 sum of these"}
        out[ch] = rec
    return out


if __name__ == "__main__":
    doc = {"independent_positive": run(True), "hybrid_published": run(False)}
    (CAMP / "results/nl_errors.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps(doc["independent_positive"], indent=1))
