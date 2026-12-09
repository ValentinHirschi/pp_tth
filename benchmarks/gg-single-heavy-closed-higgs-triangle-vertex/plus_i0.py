"""Holomorphic +i0 control of the closed top (fixes the reversed-sheet diagnostic of review OBJ-4 / REL-3).

Runs inside the producer tree laid out by replay.py, next to the producer's run_tri.py. Neither run_tri.py nor the
imported atoms_g.py is modified: the evaluator classes are replaced in memory for this process only.

The imported control (atoms_g conj_i0=True) conjugates Delta(Z) at the nodes of the -i0 contour while keeping the
contour Z, the Jacobian and the monomials x^n on that contour. That integrand is not holomorphic, so it is neither
branch. The +i0 branch is the same integral with the deformation reversed, lambda -> -lambda, applied consistently
to Z, its Jacobian, the monomials and Delta(Z), with the principal log. Because every input (S, M, mu^2, the GL
nodes) is real, I(+i0) = conj(I(-i0)) holds atom by atom; this script checks that to < 1e-13 for every complex-Delta
(class A, TriangleS) atom and records the size of the old defect atom by atom.

  python -B plus_i0.py --route flip --point archived --out FILE        +i0 by the reversed deformation (production run)
  python -B plus_i0.py --route conj_atoms --point archived --out FILE  +i0 by conjugating each -i0 atom series: an
                                                                       independent route to the same graph/helicity values
Classes B and C have real Delta > 0 on the whole simplex (no deformation); both routes leave them unchanged.
"""
import argparse
import json
import sys
import time

import mpmath as mp

import common_t  # noqa: F401  (producer path setup: imported campaigns on sys.path)
import atoms_g  # noqa: E402
import run_tri  # noqa: E402

ROUTE = {"route": None}
ORIGINAL_NP = atoms_g.AtomEvaluatorNP   # the imported -i0 evaluator, unchanged
ATOM_LOG = {}


class PlusNP(ORIGINAL_NP):
    """complex128 composite rule; conj_i0=True selects the +i0 branch (route 'flip' or 'conj_atoms')."""

    def __init__(self, mu2, m=48, lam="auto", kmax=8, conj_i0=False, m4=None):
        super().__init__(mu2, m=m, lam=lam, kmax=kmax, conj_i0=False, m4=m4)
        self.plus = bool(conj_i0)
        if self.plus:
            # the -i0 production evaluator at identical (m, lambda) settings, for the atom-level identity
            self.minus = ORIGINAL_NP(mu2, m=m, lam=lam, kmax=kmax, conj_i0=False, m4=m4)
            self.buggy = ORIGINAL_NP(mu2, m=m, lam=lam, kmax=kmax, conj_i0=True, m4=m4)

    def _build(self, N, S, M, m, lam, keep=True):
        if self.plus and ROUTE["route"] == "flip":
            return super()._build(N, S, M, m, -lam, keep)   # lambda -> -lambda: Z, Jacobian, x^n, Delta(Z) together
        return super()._build(N, S, M, m, lam, keep)

    def _family(self, N, S, M):
        out = super()._family(N, S, M)
        if self.plus and ROUTE["route"] == "flip" and self.lam == "auto":
            # the automatic lambda_c scan ran on the +i0 contour; it must pick the same lambda_c as production
            key = "|".join([str(N), ",".join(str(x) for x in S), str(M)])
            self.minus._family(N, S, M)
            assert self.choice[key]["lambda_c"] == self.minus.choice[key]["lambda_c"], key
        return out

    def integrals(self, key):
        if not self.plus:
            return super().integrals(key)
        minus = self.minus.integrals(key)
        if ROUTE["route"] == "conj_atoms":
            plus = [mp.conj(c) for c in minus]
        else:
            plus = super().integrals(key)
        buggy = self.buggy.integrals(key)
        scale = max(abs(c) for c in minus)
        ATOM_LOG[key] = {
            "max_rel_plus_minus_conj_minus": float(max(abs(p - mp.conj(q)) for p, q in zip(plus, minus)) / scale),
            "max_rel_old_control_minus_plus": float(max(abs(b - p) for b, p in zip(buggy, plus)) / scale),
            "log_powers": len(minus)}
        return plus


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--route", choices=("flip", "conj_atoms"), required=True)
    ap.add_argument("--point", default="archived")
    ap.add_argument("--mu2", default="mt2")
    ap.add_argument("--set", default="all")
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--m", type=int, default=48)
    ap.add_argument("--lam-c", default="auto")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    ROUTE["route"] = a.route
    atoms_g.AtomEvaluatorNP = PlusNP          # run_tri constructs atoms_g.AtomEvaluatorNP(...) at call time
    a.control, a.vertex, a.sew = "conj_massive", "loop", False
    t0 = time.perf_counter()
    out = run_tri.run(a)
    out["control"] = "plus_i0_closed_top"
    out["plus_i0"] = {"route": a.route, "atoms": ATOM_LOG,
                      "definition": "closed-top atoms on the +i0 sheet: " + (
                          "deformation lambda -> -lambda applied to Z, Jacobian, x^n and Delta(Z)" if a.route == "flip"
                          else "complex conjugate of each -i0 atom integral (log powers 0..kmax-1)"),
                      "max_rel_plus_minus_conj_minus": max((v["max_rel_plus_minus_conj_minus"] for v in ATOM_LOG.values()),
                                                           default=None),
                      "atoms_checked": len(ATOM_LOG), "seconds": time.perf_counter() - t0}
    if not ATOM_LOG:
        raise SystemExit("no complex-Delta atom was evaluated")
    if out["plus_i0"]["max_rel_plus_minus_conj_minus"] >= 1e-13:
        raise SystemExit(f"+i0 atom differs from conj(-i0): {out['plus_i0']['max_rel_plus_minus_conj_minus']}")

    def _js(o):
        if isinstance(o, (complex, mp.mpc)):
            return [float(mp.re(o)), float(mp.im(o))]
        try:
            return float(o)
        except Exception:
            return str(o)
    with open(a.out, "w") as f:
        f.write(json.dumps(out, indent=1, default=_js))
    u = out["subsets"]["all_selected"]["raw"]["two_re"]
    print(a.point, a.route, {k: f"{u[k]:+.10e}" for k in ("-2", "-1", "0", "1")},
          f"atoms {len(ATOM_LOG)} max|I+ - conj I-|/|I| {out['plus_i0']['max_rel_plus_minus_conj_minus']:.1e}",
          f"{out['timing']['total']:.1f}s", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
