"""Deterministic checks of the Gamma-function masters and the variance diagnosis of a Korobov-mapped QMC.

  python -B masters_det.py coeffs.json OUT.json

1. Distinct masters.  Every two-loop master used by the 14 graphs is collected from coeffs.json and
   grouped at three levels: (family, nu) rows; ordered parametric integrands (Symanzik U, F as
   polynomials in the Feynman parameters in family order, up to a relabelling of loop momenta); and
   distinct Feynman functions of D (U, F equal up to a permutation of the parameters).
2. Deterministic values.  Each distinct function is evaluated loop by loop from one-loop Feynman-parameter
   integrals by tanh-sinh quadrature (mpmath, no Monte Carlo) and compared with compute.eval_master,
   Euclidean region s = -1, at D = 3.4, 3.7, 3.85, 23/5, 26/5.
3. Korobov variance.  For the map u -> phi(u) = u^3 (10 - 15u + 6u^2), phi' = 30 u^2 (1-u)^2, applied to a
   stick-breaking simplex parametrisation, an integrand behaving as t^alpha at a face t -> 0 (t = 1 - u_k
   or u_k) becomes, near that face, (1-v)^(3 alpha + 2) (resp. v^(3 alpha + 2)) because
   1 - phi(1 - w) = 10 w^3 + O(w^4) and phi'(1 - w) = 30 w^2 + O(w^3).  The QMC variance is finite iff
   2 (3 alpha + 2) > -1, i.e. alpha > -5/6.  For the bubble product the face where the parameters of one
   bubble vanish together (x3, x4 ~ t) has U ~ t, F ~ t and stick-breaking Jacobian ~ t, so the integrand
   U^(4 - 3D/2) F^(D - 4) J ~ t^(4 - 3D/2 + D - 4 + 1) = t^(1 - D/2): alpha = 1 - D/2, finite variance iff
   D < 11/3.  The exponents of every face of every ordered integrand are measured numerically below.
"""
from fractions import Fraction as Fr
import itertools
import json
import sys
import time

import mpmath as mp
import numpy as np

from common import file_sha, write_json
from ibp import Family
import compute

# the 13 (graph:master) rows of the producer's Korobov-QMC table (labels only; no producer numbers used)
PRODUCER_QMC_ROWS = ["D096:0,1,1,1,0,0,0", "D096:1,0,1,0,1,0,0", "D096:1,1,0,1,1,0,0", "D096:0,0,1,1,1,1,0",
                     "D097:0,1,1,1,0,0,0", "D097:1,0,1,0,1,0,0", "D097:1,1,0,1,1,0,0", "D097:0,0,1,1,1,1,0",
                     "D032:0,1,1,1,0,0,0", "D034:0,1,1,1,0,0,0", "D098:0,1,1,1,1,0,0", "D030:1,1,1,1,0,0,0",
                     "D094:0,1,1,1,1,0,0"]
DS = [mp.mpf("3.4"), mp.mpf("3.7"), mp.mpf("3.85"), mp.mpf(23) / 5, mp.mpf(26) / 5]


# ------------------------------------------------------------------ Symanzik polynomials (own code)
def uf_poly(props):
    """U, F as dicts monomial(tuple of exponents) -> coefficient, Euclidean s = -1 (F = -U (C - B A^-1 B))"""
    n = len(props)
    L = ("k1", "k2")

    def mono(i):
        return tuple(1 if j == i else 0 for j in range(n))

    def padd(a, b, c=1):
        o = dict(a)
        for m, v in b.items():
            o[m] = o.get(m, 0) + c * v
            if o[m] == 0:
                del o[m]
        return o

    def pmul(a, b):
        o = {}
        for m1, v1 in a.items():
            for m2, v2 in b.items():
                m = tuple(x + y for x, y in zip(m1, m2))
                o[m] = o.get(m, 0) + v1 * v2
        return {m: v for m, v in o.items() if v}
    A = [[{} for _ in range(2)] for _ in range(2)]
    B = [dict(), dict()]  # B[a][e] polys, e in (p1, p2)
    Bp = [{"p1": {}, "p2": {}}, {"p1": {}, "p2": {}}]
    Cc = {}
    for i, q in enumerate(props):
        x = {mono(i): Fr(1)}
        for a in range(2):
            for b in range(2):
                c = q.get(L[a], 0) * q.get(L[b], 0)
                if c:
                    A[a][b] = padd(A[a][b], x, c)
            for e in ("p1", "p2"):
                c = q.get(L[a], 0) * q.get(e, 0)
                if c:
                    Bp[a][e] = padd(Bp[a][e], x, c)
        c = 2 * q.get("p1", 0) * q.get("p2", 0) * Fr(-1, 2)  # q_ext^2 with p1.p2 = s/2 = -1/2
        if c:
            Cc = padd(Cc, x, c)
    U = padd(pmul(A[0][0], A[1][1]), pmul(A[0][1], A[1][0]), -1)
    # U (C - B^T A^-1 B) = U C - B^T adj(A) B ; dot(Ba, Bb) = (Ba.p1 Bb.p2 + Ba.p2 Bb.p1)(-1/2)
    adj = [[A[1][1], {m: -v for m, v in A[0][1].items()}], [{m: -v for m, v in A[1][0].items()}, A[0][0]]]

    def dotB(a, b):
        return {m: v * Fr(-1, 2) for m, v in padd(pmul(Bp[a]["p1"], Bp[b]["p2"]), pmul(Bp[a]["p2"], Bp[b]["p1"])).items()}
    BAB = {}
    for a in range(2):
        for b in range(2):
            BAB = padd(BAB, pmul(adj[a][b], dotB(a, b)))
    F = {m: -v for m, v in padd(pmul(U, Cc), BAB, -1).items()}
    return U, F


def canon(P, perm):
    return tuple(sorted((tuple(m[i] for i in perm), v) for m, v in P.items()))


# ------------------------------------------------------------------ deterministic loop-by-loop values
def bubble_det(a, b, D):
    """int d^Dk/(i pi^{D/2}) 1/((-k^2)^a (-(k+Q)^2)^b) at -Q^2 = 1 by 1-D Feynman-parameter quadrature"""
    pref = mp.gamma(a + b - D / 2) / (mp.gamma(a) * mp.gamma(b))
    w = D / 2 - a - b
    return pref * beta_det(a + w, b + w)  # int_0^1 x^(a-1) (1-x)^(b-1) (x (1-x))^w dx


def beta_det(a, b):
    """int_0^1 t^(a-1) (1-t)^(b-1) dt by tanh-sinh quadrature on the two half intervals, continued to
    a, b > -1 (no Gamma-function identity is used).  On [0, 1/2] with g(t) = (1-t)^(q-1):
      p > 0:  t = v^(1/p)        ->  (1/p) int_0^(2^-p) g(v^(1/p)) dv
      p < 0:  subtract g(0) = 1, t = v^(1/(p+1))  ->  (1/(p+1)) int_0^(2^-(p+1)) h(v^(1/(p+1))) dv + 2^-p / p,
              h(t) = (g(t) - 1)/t = expm1((q-1) log1p(-t))/t
    so every quadrature has a bounded integrand."""
    def half(p, q):
        if p > 0:
            return mp.quad(lambda v: (1 - v ** (1 / p)) ** (q - 1), [0, mp.mpf(2) ** (-p)]) / p
        r = p + 1

        def h(v):
            t = v ** (1 / r)
            return mp.expm1((q - 1) * mp.log1p(-t)) / t if t else -(q - 1)
        return mp.quad(h, [0, mp.mpf(2) ** (-r)]) / r + mp.mpf(2) ** (-p) / p
    return half(a, b) + half(b, a)


def triangle_middle_det(n1, n2, n3, D):
    """two-on-shell-leg triangle (middle power n2) at -s = 1.  F = x1 x3 does not involve x2, so with
    x2 = t, (x1, x3) = (1 - t)(u, 1 - u) the Feynman-parameter integral is a product of two 1-D integrals,
    each evaluated by quadrature (continued in the exponent where the middle power makes t^(n2-1)
    non-integrable, i.e. D >= 4)"""
    n = n1 + n2 + n3
    w = D / 2 - n
    pref = mp.gamma(n - D / 2) / (mp.gamma(n1) * mp.gamma(n2) * mp.gamma(n3))
    It = beta_det(n2, n1 + n3 + 2 * w)
    Iu = beta_det(n1 + w, n3 + w)
    return pref * It * Iu


def det_value(kind, D):
    h = D / 2
    if kind == "sunset":
        return bubble_det(1, 1, D) * bubble_det(1, 2 - h, D)
    if kind == "bubble product":
        return bubble_det(1, 1, D) ** 2
    if kind == "glass":
        return bubble_det(1, 1, D) * triangle_middle_det(1, 2 - h, 1, D)
    raise KeyError(kind)


def identify(props):
    """name the distinct function from the loop structure (asserted by U, F comparison below)"""
    n = len(props)
    return {3: "sunset", 4: None}[n]


# ------------------------------------------------------------------ Korobov face exponents
def face_exponents(U, F, n, D, rng):
    a = n
    exps = []

    def g(u):
        x, rem, J = [], 1.0, 1.0
        for k in range(n - 1):
            x.append(rem * u[k])
            J *= rem
            rem = rem * (1 - u[k])
        x.append(rem)
        Uv = sum(float(v) * np.prod([xi ** e for xi, e in zip(x, m)]) for m, v in U.items())
        Fv = sum(float(v) * np.prod([xi ** e for xi, e in zip(x, m)]) for m, v in F.items())
        return J * Uv ** (a - 1.5 * D) * Fv ** (D - a)
    worst = None
    for k in range(n - 1):
        for side in (0, 1):
            vals = []
            for _ in range(3):
                u = list(rng.uniform(0.2, 0.8, n - 1))
                ys = []
                for t in (1e-6, 1e-8):
                    u[k] = t if side == 0 else 1 - t
                    ys.append(abs(g(u)))
                vals.append(np.log(ys[1] / ys[0]) / np.log(1e-8 / 1e-6))
            al = float(np.mean(vals))
            kor = 3 * al + 2
            exps.append({"coordinate": k, "face": "u->0" if side == 0 else "u->1", "alpha": al, "korobov_exponent": kor,
                         "variance_finite": kor > -0.5})
            if worst is None or kor < worst["korobov_exponent"]:
                worst = exps[-1]
    return exps, worst


def main(cpath, outp):
    t0 = time.perf_counter()
    mp.mp.dps = 30
    C = json.load(open(cpath))
    rows = []
    for g, r in C["graphs"].items():
        props = [dict(p) for p in r["family"]["props"]]
        fam = Family(g, props, r["family"]["isps"])
        for key in r["masters"]:
            nu = tuple(int(x) for x in key.split(","))
            rows.append((g, key, fam, nu, [p for p, n in zip(props, nu) if n > 0]))
    # level 2: ordered integrands (U, F in family order), level 3: up to permutation
    ordered, functions = {}, {}
    qmc_lists, qmc_ordered, qmc_functions = {}, {}, {}
    for g, key, fam, nu, sel in rows:
        if "%s:%s" % (g, key) in PRODUCER_QMC_ROWS:
            U, F = uf_poly(sel)
            n = len(sel)
            qmc_lists.setdefault(json.dumps(sel, sort_keys=True), []).append("%s:%s" % (g, key))
            qmc_ordered.setdefault((canon(U, range(n)), canon(F, range(n))), []).append("%s:%s" % (g, key))
            best = min((canon(U, p), canon(F, p)) for p in itertools.permutations(range(n)))
            qmc_functions.setdefault(best, []).append("%s:%s" % (g, key))
    for g, key, fam, nu, sel in rows:
        U, F = uf_poly(sel)
        n = len(sel)
        o = (canon(U, range(n)), canon(F, range(n)))
        ordered.setdefault(o, []).append("%s:%s" % (g, key))
        best = min((canon(U, p), canon(F, p)) for p in itertools.permutations(range(n)))
        functions.setdefault(best, {"rows": [], "n": n, "example": (g, key)})["rows"].append("%s:%s" % (g, key))
    # name the functions: 3 lines = sunset; 4 lines: factorising U = bubble product, else glass
    named = {}
    for k, v in functions.items():
        g, key = v["example"]
        if v["n"] == 3:
            nm = "sunset"
        else:
            U = dict(k[0])
            nm = "bubble product" if len(U) == 4 else "glass"
        named[nm] = v
    out = {"schema": "qqbar-incoming-nonabelian-masters-det/1", "inputs_sha256": {"coeffs": file_sha(cpath)},
           "method": __doc__.strip(),
           "levels": {"family_rows": len(rows), "ordered_parametric_integrands": len(ordered),
                      "distinct_functions": len(functions)},
           "ordered_integrands": [v for v in ordered.values()],
           "producer_qmc_rows": {
               "rows": len(PRODUCER_QMC_ROWS),
               "distinct_ordered_propagator_lists": len(qmc_lists),
               "distinct_ordered_parametric_integrands": len(qmc_ordered),
               "distinct_functions": len(qmc_functions),
               "ordered_integrands": [v for v in qmc_ordered.values()],
               "note": "the producer's QMC uses one seeded rank-1 lattice per number of parameters, so rows with the same "
                       "ordered integrand (U, F as polynomials in the same parameter order) are the same estimate; their "
                       "outputs differ only by floating-point evaluation of U and F through different momentum routings"},
           "functions": {nm: v["rows"] for nm, v in named.items()},
           "deterministic": {}, "korobov": {}}
    worst_rel = 0.0
    for nm, v in named.items():
        g, key = v["example"]
        r = C["graphs"][g]
        fam = Family(g, [dict(p) for p in r["family"]["props"]], r["family"]["isps"])
        nu = tuple(int(x) for x in key.split(","))
        recs = []
        for D in DS:
            eps = (4 - D) / 2
            closed = compute.eval_master(fam, nu, eps) * mp.expj(-2 * mp.pi * eps)  # Euclidean K, real
            det = det_value(nm, D)
            rel = abs(closed - det) / abs(det)
            worst_rel = max(worst_rel, float(rel))
            recs.append({"D": mp.nstr(D, 6), "closed_form_K": mp.nstr(mp.re(closed), 20),
                         "imag_closed_form_K": float(mp.im(closed)), "deterministic_quadrature": mp.nstr(det, 20),
                         "rel_diff": float(rel)})
        out["deterministic"][nm] = {"example": "%s:%s" % (g, key), "rows": recs}
    out["deterministic_max_rel"] = worst_rel
    # Korobov face exponents of every ordered integrand at the producer's D values
    rng = np.random.default_rng(5)
    for o, names in ordered.items():
        g, key = names[0].split(":")
        r = C["graphs"][g]
        nu = tuple(int(x) for x in key.split(","))
        sel = [dict(p) for p, n in zip(r["family"]["props"], nu) if n > 0]
        U, F = uf_poly(sel)
        recs = {}
        for D in (3.4, 3.7, 3.85):
            exps, worst = face_exponents(U, F, len(sel), D, rng)
            recs[str(D)] = {"worst_face": worst, "variance_finite": all(e["variance_finite"] for e in exps)}
        out["korobov"][" = ".join(names)] = recs
    bp = [k for k, v in out["korobov"].items() if any(x in k for x in named["bubble product"]["rows"])]
    out["korobov_bubble_product_prediction"] = {str(D): {"alpha": 1 - D / 2, "korobov_exponent": 3 * (1 - D / 2) + 2,
                                                         "variance_finite": D < 11 / 3} for D in (3.4, 3.7, 3.85)}
    write_json(outp, out, {"seconds": time.perf_counter() - t0})
    print(json.dumps(out["levels"]), json.dumps(out["functions"]))
    print("producer QMC rows", json.dumps({k: v for k, v in out["producer_qmc_rows"].items() if k != "note"}))
    print("deterministic max rel", worst_rel)
    for k, v in out["korobov"].items():
        print(k, {D: (round(x["worst_face"]["alpha"], 3), round(x["worst_face"]["korobov_exponent"], 3), x["variance_finite"]) for D, x in v.items()})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
