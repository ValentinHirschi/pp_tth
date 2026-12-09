"""Held-out validation of a rank-3 word object (all hard checks; exit 1 on any failure).

  1. exact over Q, independent random rational charts AND random h AND random eps
     (scalar pipeline, Fractions) -- 2 points;
  2. physical chart paper1 (h = 1562500/3003289), exact over Q at two eps;
  3. archived exact 500 GeV map (sector94-158 release, h = binary64 value): object restricted to
     the chart must equal the archived b(eps) identically as rational functions of eps;
  4. reversed/alternate Laporta elimination order (plan-158-alternate) mod an unused prime at
     random points incl. random h;
  5. original-variable expansion (eps, h, s, t13, t14, t23, t24): per-variable degrees equal the
     whole-sector certified degrees (cert-158) and the h-survey degree; value equals the adapted form;
  6. root/sheet: the radicand of every root attached to the word's rows equals the certified
     lambda factor at a random chart (b itself is rational, roots sit in T1[r]/root_r);
  7. mutations (coefficient +1, kinematic exponent +1, eps exponent -1, sign flip of one term,
     and the object evaluated at the paper1 h on the 500 GeV chart) must all be caught;
  8. generic-kinematic failure boundary: on rational points of the denominator surfaces lambda=0
     and G=(1-t13)(1-t23)-s=0 the native pipeline is non-generic and the object has a pole.

usage: python -B validate3.py OBJ.json.gz OUT.json [--alt-prime P]
"""

import argparse
import copy
import gzip
import json
import random
import sys
import time
import zlib
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import evalobj3  # noqa: E402
import sparse3 as S  # noqa: E402
import probe  # noqa: E402

import sector94_158_physical as PH  # noqa: E402
import sector126_pinned  # noqa: E402
from sector126_rows import root_radicands  # noqa: E402
from sector94_158_weights import load as load_weights  # noqa: E402

PAPER1 = ["1562500/3003289", "778/21", "-376063/14448", "-159/25", "-103/16", "-134237/8925"]
LAM = "lam=(t13+t23-2)^2-4s" if S.M == 158 else "lam=(t14+t24-2)^2-4s"


def scalar(word, x, eps, h):
    probe.H = Q(h)
    sol, roots = probe.probe(S.M, x, eps, prime=None, words=[tuple(word)])
    return sol[tuple(word)], roots


def cmp_Q(obj, word, x, eps, h):
    ref, _ = scalar(word, x, eps, h)
    got = obj.at_Q(eps, x, h)
    rows = {r["row"] for r in obj.rows}
    bad = [r for r in rows if got[(tuple(word), r)] != ref.get(r, Q(0))]
    extra = [r for r, v in ref.items() if v and r not in rows]  # nonzero rows missing from the object
    return len(rows), bad + extra


def eq_map(obj, chart, mapent, den, h=None):
    """object restricted to the 500 GeV chart vs archived n(eps)/(d*den(eps)): cross-multiplied identity."""
    res = obj.restrict(chart[1:], chart[0] if h is None else h)
    bad = []
    for (w, r), (num, deps, kd) in res.items():
        n, d = mapent.get(r, ([], 1))
        lhs = PH_mul([c * d for c in num], den)                  # num * d * den
        rhs = PH_mul([Q(c) for c in n], [c * kd for c in deps])  # n * deps * kd
        L = max(len(lhs), len(rhs))
        lhs += [Q(0)] * (L - len(lhs))
        rhs += [Q(0)] * (L - len(rhs))
        if lhs != rhs:
            bad.append(r)
    missing = [r for r in mapent if r not in {rr for (_, rr) in res}]
    return len(res), bad + missing


def PH_mul(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def expand_original(obj, word):
    """Exact expansion to Z-polynomials in (eps, h, s, t13, t14, t23, t24); degrees per row."""
    from sympy import ZZ
    from sympy.polys.rings import ring
    R, eps, h, s, t13, t14, t23, t24 = ring("eps,h,s,t13,t14,t23,t24", ZZ)
    if S.M == 158:
        a1, a2 = 1 - t14, 1 - t24
    else:
        a1, a2 = 1 - t13, 1 - t23
    a3 = h + 2 - s - t13 - t14 - t23 - t24
    gens = (eps, a1, a2, a3, s, t13, t23)
    out = {}
    for r in obj.rows:
        groups = {}
        for k, c in r["terms"]:
            groups.setdefault(tuple(k[1:4]), []).append((k, int(c)))
        poly = R(0)
        for akey, terms in groups.items():
            if S.M == 158:
                rest = R({(k[0], 0, k[4], k[5], 0, k[6], 0): c for k, c in terms})
            else:
                rest = R({(k[0], 0, k[4], 0, k[5], 0, k[6]): c for k, c in terms})
            poly += rest * a1 ** akey[0] * a2 ** akey[1] * a3 ** akey[2]
        out[r["row"]] = poly
    return R, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("obj")
    ap.add_argument("out")
    ap.add_argument("--alt-prime", type=int, default=2147482801)
    ap.add_argument("--alt-points", type=int, default=12)
    a = ap.parse_args()
    T = {}
    t0 = time.perf_counter()
    obj = evalobj3.load(a.obj)
    word = obj.word
    rep = {"object": a.obj, "word": list(word), "checks": {}}
    ck = rep["checks"]
    rng = random.Random(20261209 + zlib.crc32(repr(word).encode()))
    # 1. random rational charts, random h, random eps
    pts = []
    for _ in range(2):
        x = [Q(rng.randrange(-400, 400), rng.randrange(1, 300)) for _ in range(5)]
        h = Q(rng.randrange(1, 900), rng.randrange(1, 900))
        e = Q(rng.choice([-1, 1]) * rng.randrange(1, 50), rng.choice([97, 101, 103, 107, 109, 113]))  # generic: no Gamma poles
        pts.append((x, e, h))
    used = []
    t = time.perf_counter()
    ck["random_rational_chart_Q"] = []
    rejected = []
    tries = 0
    while len(ck["random_rational_chart_Q"]) < 2:
        if not pts:  # a drawn point was non-generic for the native pipeline: draw the next one
            x = [Q(rng.randrange(-400, 400), rng.randrange(1, 300)) for _ in range(5)]
            h = Q(rng.randrange(1, 900), rng.randrange(1, 900))
            e = Q(rng.choice([-1, 1]) * rng.randrange(1, 50), rng.choice([97, 101, 103, 107, 109, 113]))
            pts.append((x, e, h))
        x, e, h = pts.pop(0)
        tries += 1
        if tries > 12:
            raise SystemExit("no generic random chart found")
        try:
            n, bad = cmp_Q(obj, word, x, e, h)
        except (ValueError, ZeroDivisionError) as ex:
            rejected.append({"x": [str(v) for v in x], "h": str(h), "eps": str(e), "native_pipeline": f"{type(ex).__name__}: {str(ex)[:100]}"})
            continue
        ck["random_rational_chart_Q"].append({"x": [str(v) for v in x], "h": str(h), "eps": str(e), "entries": n, "unequal": bad})
        used.append((x, e, h))
    if rejected:
        ck["random_points_rejected_as_non_generic"] = rejected
    pts = used
    T["random_Q"] = time.perf_counter() - t
    # 2. paper1, two eps
    t = time.perf_counter()
    pc = [Q(v) for v in PAPER1]
    ck["paper1_Q"] = []
    for e in (Q(1, 7), Q(-3, 11)):
        n, bad = cmp_Q(obj, word, pc[1:], e, pc[0])
        ck["paper1_Q"].append({"eps": str(e), "entries": n, "unequal": bad})
    T["paper1_Q"] = time.perf_counter() - t
    # 3. archived exact 500 GeV map
    t = time.perf_counter()
    W = load_weights(probe.PORT / "weights.json.gz")
    chart = [Q(v) for v in W["chart"]]
    mdoc, den, mapent, rootlab, map_sha = PH.read_map(probe.PORT / f"map-{S.M}-500.json.gz", S.M)
    n, bad = eq_map(obj, chart, mapent[tuple(word)], den)
    ck["archived_500GeV_map_identity"] = {"entries": n, "unequal": bad, "map_sha256": map_sha, "h": str(chart[0])}
    T["archived_500"] = time.perf_counter() - t
    # 6. root radicands
    x = [Q(rng.randrange(-400, 400), rng.randrange(1, 300)) for _ in range(5)]
    hh = Q(rng.randrange(1, 900), rng.randrange(1, 900))
    rad = root_radicands(sector126_pinned.load(), [hh] + x)
    lam = S.FA.ev(S.FA.KIN[S.M][LAM][0], x)
    labs = {rootlab[r["row"]] for r in obj.rows if rootlab.get(r["row"])}
    ck["root_radicand_equals_lambda"] = {lab: rad[lab] == lam for lab in sorted(labs)}
    ck["rows_with_root"] = [r["row"] for r in obj.rows if rootlab.get(r["row"])]
    ck["lambda_exponent_in_root_rows"] = {r["row"]: r["den_exponents"].get(LAM, 0) for r in obj.rows if rootlab.get(r["row"])}
    # 7. mutations
    t = time.perf_counter()
    muts = {}
    def mutated(fn):
        d = copy.deepcopy(obj.doc)
        fn(d)
        return evalobj3.Obj(d)
    r0 = 0
    kname = next(f for f in obj.rows[r0]["den_exponents"] if not f.startswith("eps:"))
    ename = next(f for f in obj.rows[r0]["den_exponents"] if f.startswith("eps:"))
    def m_coef(d):
        d["rows"][r0]["terms"][-1][1] = str(int(d["rows"][r0]["terms"][-1][1]) + 1)
    def m_kexp(d):
        d["rows"][r0]["den_exponents"][kname] += 1
    def m_eexp(d):
        d["rows"][r0]["den_exponents"][ename] -= 1
    def m_sign(d):
        d["rows"][r0]["terms"][0][1] = str(-int(d["rows"][r0]["terms"][0][1]))
    x0, e0, h0 = pts[0]
    for name, fn in (("coefficient+1", m_coef), (f"kin_exponent+1[{kname}]", m_kexp), (f"eps_exponent-1[{ename}]", m_eexp),
                     ("sign_flip_first_term", m_sign)):
        mo = mutated(fn)
        _, b1 = cmp_Q(mo, word, x0, e0, h0)
        _, b3 = eq_map(mo, chart, mapent[tuple(word)], den)
        muts[name] = {"caught_by_random_Q": bool(b1), "caught_by_archived_500": bool(b3)}
    _, bh = eq_map(obj, chart, mapent[tuple(word)], den, h=Q(PAPER1[0]))
    h_dep = any(k[3] for r in obj.rows for k, _ in r["terms"])  # a3 = 2 pt.ptbar carries h
    if h_dep:
        muts["paper1_h_on_500GeV_chart"] = {"caught_by_archived_500": bool(bh), "rows_differing": len(bh)}
    else:
        ck["h_independent_word"] = {"object_has_no_a3_dependence": True, "paper1_h_on_500GeV_chart_rows_differing": len(bh),
                                    "consistent": not bh}
    ck["mutations"] = muts
    T["mutations"] = time.perf_counter() - t
    # 8. failure boundary: rational points on lambda = 0 and G = 0
    t = time.perf_counter()
    fails = {}
    t13, t23, t14, t24, h = Q(1, 3), Q(-2, 5), Q(-7, 4), Q(-3, 2), Q(1562500, 3003289)
    if S.M == 158:
        surf = ((LAM, (t13 + t23 - 2) ** 2 / 4), ("G3=(1-t13)(1-t23)-s", (1 - t13) * (1 - t23)), ("1-t23-s", 1 - t23))
    else:
        t13, t23, t14, t24 = t14, t24, t13, t23  # rational pair (t14, t24) gets the small values
        surf = ((LAM, (t14 + t24 - 2) ** 2 / 4), ("G3=(1-t14)(1-t24)-s", (1 - t14) * (1 - t24)), ("s+t24-1", 1 - t24))
    for name, sval in surf:
        xs = [sval, t13, t14, t23, t24]
        try:
            scalar(word, xs, Q(1, 7), h)
            pipe = "evaluated (no exception)"
        except Exception as ex:  # noqa: BLE001
            pipe = f"{type(ex).__name__}: {str(ex)[:120]}"
        rows_pole = [r["row"] for r in obj.rows if r["den_exponents"].get(name, 0)]
        kd0 = [r["row"] for r in obj.rows if obj.kin_den(r, xs) == 0]
        fails[name] = {"point": [str(v) for v in xs], "native_pipeline": pipe, "object_rows_with_factor": rows_pole,
                       "object_rows_with_vanishing_denominator": kd0}
    ck["failure_boundary"] = fails
    T["failure"] = time.perf_counter() - t
    # 5. original-variable expansion
    t = time.perf_counter()
    R, ex = expand_original(obj, word)
    cert_ents = {e[1]: e[3] for e in S.load_entries(word)[1]}
    hs = {(tuple(w), r): d for w, r, d in json.loads((S.OLD / f"out/den/hsurvey-{S.M}.json").read_text())["entries_h_degree"]}
    names = ("eps", "h", "s", "t13", "t14", "t23", "t24")
    deg_rep, deg_bad = {}, []
    for r, poly in ex.items():
        dg = {v: max((m[i] for m in poly.monoms()), default=0) for i, v in enumerate(names)}
        exp = {v: cert_ents[r][v] for v in names if v != "h"}
        exp["h"] = hs[(tuple(word), r)]
        deg_rep[r] = {"terms_original": len(poly.terms()), "degrees": dg, "certified": exp}
        if dg != exp:
            deg_bad.append(r)
    xq, eq, hq = pts[1]
    vals = dict(zip(names, [eq, hq] + [xq[0], xq[1], xq[2], xq[3], xq[4]]))
    got = obj.at_Q(eq, xq, hq)
    vbad = []
    for r in obj.rows:
        n = ex[r["row"]]
        v = Q(0)
        for m, c in n.terms():
            tt = Q(int(c))
            for i, k in enumerate(m):
                if k:
                    tt *= vals[names[i]] ** k
            v += tt
        kd = obj.kin_den(r, xq)
        dps = obj.eps_den_poly(r)
        dv = sum((c * eq ** j for j, c in enumerate(dps)), Q(0)) * kd
        if v / dv != got[(word, r["row"])]:
            vbad.append(r["row"])
    ck["original_variable_expansion"] = {"rows": deg_rep, "degree_mismatch_rows": deg_bad, "value_mismatch_rows": vbad,
                                         "terms_adapted": obj.doc["terms"],
                                         "terms_original": sum(v["terms_original"] for v in deg_rep.values())}
    T["expansion"] = time.perf_counter() - t
    # 4. alternate elimination order, mod an unused prime (batched; done last: patches Kinematics)
    t = time.perf_counter()
    import importlib
    import os
    os.environ["S126_XY_ORDER"] = "alternate"  # independent X/Y elimination order (as in the rank<=2 validate.py)
    import sector126_ibp
    import sector126_map
    import sector94_158_map
    for mod in (sector126_ibp, sector126_map, sector94_158_map):
        importlib.reload(mod)
    import vfield
    importlib.reload(vfield)
    probe._ST.clear()
    P = a.alt_prime
    prng = random.Random(P + sum(word))
    Z = np.array([[prng.randrange(2, P - 1) for _ in range(7)] for _ in range(a.alt_points)], dtype=np.int64)
    X, E, H = S.to_native(Z, P)
    rows, wl, vals_, good, _, _ = vfield.batch(S.M, X, E, P, plan=probe.INPUTS / f"plan-{S.M}-alternate.json.gz", words=[word], Hs=H)
    vfield.uninstall()
    os.environ.pop("S126_XY_ORDER")
    probe._ST.clear()
    ridx = {r: j for j, r in enumerate(rows)}
    nbad, ncmp = 0, 0
    for q in range(len(Z)):
        if not good[q]:
            continue
        xs = [int(v) for v in X[q]]
        got = obj.at_mod(int(E[q]), xs, int(H[q]), P)
        for (w, r), v in got.items():
            ncmp += 1
            nbad += int(v != int(vals_[0, ridx[r], q]))
        nbad += sum(1 for r in rows if r not in {rr for (_, rr) in got} and vals_[0, ridx[r], q])
    ck["alternate_elimination_mod_p"] = {"prime": P, "points": int(good.sum()), "comparisons": ncmp, "unequal": nbad,
                                         "plan": f"inputs/plan-{S.M}-alternate.json.gz (rank<=2 campaign, read-only)"}
    T["alternate"] = time.perf_counter() - t
    rep["seconds"] = T
    rep["total_seconds"] = time.perf_counter() - t0
    hard = (all(not c["unequal"] for c in ck["random_rational_chart_Q"]) and all(not c["unequal"] for c in ck["paper1_Q"])
            and not ck["archived_500GeV_map_identity"]["unequal"] and not ck["alternate_elimination_mod_p"]["unequal"]
            and all(ck["root_radicand_equals_lambda"].values())
            and all(all(v for k, v in m.items() if k.startswith("caught")) for m in muts.values())
            and not deg_bad and not vbad and ck.get("h_independent_word", {}).get("consistent", True))
    rep["all_hard_checks_passed"] = hard
    Path(a.out).write_text(json.dumps(rep, indent=1) + "\n")
    summ = {k: v for k, v in ck.items() if k not in ("original_variable_expansion",)}
    summ["expansion"] = {k: v for k, v in ck["original_variable_expansion"].items() if k != "rows"}
    print(json.dumps({"word": list(word), "passed": hard, "seconds": T}))
    if not hard:
        sys.exit("validation failed")


if __name__ == "__main__":
    main()
