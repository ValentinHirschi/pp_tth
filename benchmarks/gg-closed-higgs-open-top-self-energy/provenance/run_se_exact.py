"""Corrected Class-A run: the producer's run_se.py physics with the colour fixed at the source.

Derived from checks/native-campaign/gg-closed-higgs-92-open-top-20261209-ciLKga4D/scripts/run_se.py (sha256 347938bc...,
imported read-only for route surgery, open-line currents and self-energy series).  Changes, all explicit:
  * colour: exact Gaussian-rational coordinates of every route and parent tensor (Fierz reduction, colour_exact.py of the
    package) and the exact Gram matrix, carried as mp numbers; numpy lstsq / binary64 Gram are no longer used;
  * the Born-projected forms are kept colour-stripped (kappa_X = form with <B|G|c> := 1) and exported at --dps digits for
    X in {S, U, SpS, SmS} (physical) and {SpS, SmS} (closed-gluon Ward), with Born colour components and a_k, b_k;
  * events from the public benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json with an explicit input
    convention: --mom b64 (IEEE-754 values of the JSON numbers, as the producer) or dec (decimal JSON strings);
    --p5 json (pinned p5 in the Born, as the producer) or closure (p5 := p1 + p2 - p3 - p4 everywhere) or jsonfull
    (pinned p5 in the Born and, through P' = p1 + p2 - p5, in the closed loop and tree gluon: the reviewer's convention);
  * --dps sets the working precision before any evaluation; --n the closed-top Gauss-Legendre order.
Usage: python -B run_se_exact.py --point archived|authors1TeV|sqrt750 --mu2 mt2|VALUE [--mom b64|dec] [--p5 json|closure]
       [--n 40] [--dps 30] [--ref-top] [--colour exact|lstsq] --out FILE
"""
import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
PRODUCER = ROOT / "checks/native-campaign/gg-closed-higgs-92-open-top-20261209-ciLKga4D"
sys.path.insert(0, str(PRODUCER / "scripts"))
sys.path.insert(0, str(ROOT / "benchmarks/gg-closed-higgs-open-top-self-energy"))
import run_se  # noqa: E402  (producer, read-only)
import colour_exact as CE  # noqa: E402

rp, graphs_g, eg, atoms_g, kin = run_se.rp, run_se.graphs_g, run_se.eg, run_se.atoms_g, run_se.kin
mp = run_se.mp
np = run_se.np


def mpc_of(z):
    return mp.mpc(mp.mpf(z[0].numerator) / z[0].denominator, mp.mpf(z[1].numerator) / z[1].denominator)


def load_point(name, mom_conv, p5_conv):
    txt = (ROOT / "benchmarks/gg-single-heavy-gluon-ghost/fixtures/points.json").read_text()
    raw = json.loads(txt, parse_float=str)[name]
    flt = json.loads(txt)[name]
    if mom_conv == "b64":
        fm = [[Fraction(float(c)) for c in v] for v in raw["momenta_GeV"]]
        mt = Fraction(raw["mt"])
    else:
        fm = [[Fraction(c) for c in v] for v in raw["momenta_GeV"]]
        mt = Fraction(repr(float(Fraction(raw["mt"])))) if "/" in raw["mt"] and name == "authors1TeV" else Fraction(raw["mt"])
    assert [[float(c) for c in v] for v in fm] == flt["momenta_GeV"]
    if p5_conv == "closure":
        fm[4] = [fm[0][k] + fm[1][k] - fm[2][k] - fm[3][k] for k in range(4)]

    def md(a, b):
        return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]
    P = [a + b for a, b in zip(fm[2], fm[3])]
    if p5_conv == "jsonfull":  # closed loop and tree gluon from P' = p1 + p2 - p5(JSON), as the reviewer's blind predictions
        P = [fm[0][k] + fm[1][k] - fm[4][k] for k in range(4)]
    inv = {"s": 2 * md(fm[0], fm[1]), "K": md(P, P), "p1P": md(fm[0], P), "p2P": md(fm[1], P)}
    inv["h"] = inv["s"] + inv["K"] - 2 * inv["p1P"] - 2 * inv["p2P"]
    inv["R1"] = md([d - b for b, d in zip(fm[1], P)], [d - b for b, d in zip(fm[1], P)])
    inv["R2"] = md([d - a for a, d in zip(fm[0], P)], [d - a for a, d in zip(fm[0], P)])
    mpm = [[mp.mpf(c.numerator) / c.denominator for c in v] for v in fm]
    resid = [fm[0][k] + fm[1][k] - fm[2][k] - fm[3][k] - fm[4][k] for k in range(4)]
    return {"name": name, "momenta": mpm, "s": mp.mpf(inv["s"].numerator) / inv["s"].denominator, "mt_exact": mt,
            "inv": inv, "fm": fm, "p5_residual": [str(x) for x in resid],
            "p3sq_minus_mt2": str(md(fm[2], fm[2]) - mt * mt), "p4sq_minus_mt2": str(md(fm[3], fm[3]) - mt * mt),
            "p5sq": str(md(fm[4], fm[4])), "P_closed": [mp.mpf(c.numerator) / c.denominator for c in P]}


def run(a):
    t_all = time.perf_counter()
    mp.mp.dps = a.dps
    census = json.loads((PRODUCER / "results/census92.json").read_text())
    members = [r for r in census["routes"] if r["class"] == "A_open_top_self_energy_internal"]
    labelled = json.loads((ROOT / census["source"]).read_text())
    byid = {r["id"]: r for r in labelled["routes"]}
    point = load_point(a.point, a.mom, a.p5)
    inv = point["inv"]
    mt = point["mt_exact"]
    eg.configure(inv["s"], inv["K"], inv["p1P"], inv["p2P"])
    kin.MT = mp.mpf(mt.numerator) / mt.denominator
    mu2 = kin.MT ** 2 if a.mu2 == "mt2" else mp.mpf(a.mu2)
    m2 = kin.MT ** 2
    run_se._empty_loop_patch()
    # exact colour Gram, replacing rp.GRAM everywhere (Born sum included)
    Gx = CE.gram()
    GRAM = [[mpc_of(g) for g in row] for row in Gx]
    if a.colour == "exact":
        rp.GRAM = GRAM
    t0 = time.perf_counter()
    built = []
    for c in members:
        r = byid[c["id"]]
        pr, dressed, surg = run_se.collapse_se(r, c)
        b = graphs_g.build_graph(pr, mt)
        assert len(b["branches"]) == 1 and b["massive_loops"] in (["k1"], ["k2"])
        assert int(r["weight"].split("AutG(")[1].split(")")[0]) == b["symmetry_factor"] == 1
        assert ("InternalFermionLoopSign(-1)" in r["weight"]) == (b["loop_sign"] == -1)
        fac = CE.route_factors(r)
        cfull, res_full = CE.coordinates(fac)
        assert res_full == (0, 0)
        # parent colour: same route with the two self-energy vertices T^d T^d removed and their top legs merged
        pfac = CE.route_factors(pr)
        cpar, res_par = CE.coordinates(pfac)
        assert res_par == (0, 0)
        ratio = [cfull[x][0] * (cpar[x][0] != 0) for x in range(3)]
        assert all(cfull[x] == (cpar[x][0] * Fraction(4, 3), cpar[x][1] * Fraction(4, 3)) for x in range(3))
        # numerical cross-check against the producer's numpy tensor (diagnostic only)
        cf_np = run_se.colour_full(r)
        lst = rp.colour_coordinates(cf_np)[0]
        lst_par = rp.colour_coordinates(b["branches"][0]["colour"])[0]
        built.append({"census": c, "route": r, "parent_route": pr, "build": b, "surgery": surg,
                      "col_full": cfull, "col_parent": cpar, "col_full_lstsq": lst, "col_parent_lstsq": lst_par})
    t_build = time.perf_counter() - t0
    t0 = time.perf_counter()
    hels = kin.helicity_list()
    states = [rp.external_states(point, h, ref_top=a.ref_top) for h in hels]
    borns = [rp.k7eval.born_ordered(point, st) for st in states]
    pvec = {"p1": point["momenta"][0], "p2": point["momenta"][1],
            "P": point["P_closed"]}
    t_states = time.perf_counter() - t0

    def colvec(g, which):
        if a.colour == "exact":
            return [mpc_of(z) for z in g["col_" + which]]
        return [mp.mpc(z) for z in g["col_" + which + "_lstsq"]]
    GR = rp.GRAM if a.colour == "exact" else [[mp.mpc(z) for z in row] for row in rp.GRAM]

    def bc(ih, col):
        return sum(mp.conj(borns[ih][x]) * GR[x][y] * col[y] for x in range(3) for y in range(3))
    t0 = time.perf_counter()
    VARS = ("S", "U", "SpS", "SmS")
    forms, dressed_p2 = {}, {}
    for g in built:
        b = g["build"]
        nm = g["census"]["name"]
        closed_g = [x for x in g["census"]["closed_top_externals"] if x != "H"]
        ei = "e1" if closed_g == ["g1"] else "e2"
        br = b["branches"][0]
        for ih, st in enumerate(states):
            Jv, p2 = run_se.numeric_J_variants(point, st, b["open_line"])
            dressed_p2[nm] = p2
            for mode in ("phys", "ward_closed"):
                vecs = dict(pvec, e1=st["e1"], e2=st["e2"])
                if mode == "ward_closed":
                    vecs[ei] = pvec["p1"] if ei == "e1" else pvec["p2"]
                for var in VARS:
                    if mode == "ward_closed" and var in ("S", "U"):
                        continue
                    vecs["J"] = Jv[var]
                    c = br["const"]  # colour-stripped: <B|G|c> applied at assembly
                    acc = {}
                    for key, fc in br["expr"].terms.items():
                        atoms, prs = rp.split_key(key)
                        val = c
                        for u, v in prs:
                            val *= kin.mdot(vecs[u], vecs[v])
                        k2 = (atoms, str(fc))
                        if k2 not in acc:
                            acc[k2] = [fc, 0]
                        acc[k2][1] += val
                    forms[(nm, ih, mode, var)] = acc
    t_forms = time.perf_counter() - t0
    t0 = time.perf_counter()
    ev = atoms_g.HybridEvaluator(atoms_g.AtomEvaluator(mu2, n=a.n, lam=None, kmax=8),
                                 atoms_g.AtomEvaluatorNP(mu2, m=48, lam="auto", kmax=8, m4=64))
    aser = {}

    def expand(acc, norm):
        tot = {}
        for (atoms, _), (fc, w) in acc.items():
            cs = {k: mp.mpf(v.numerator) / v.denominator * w for k, v in rp.field_series(fc).items()}
            f = {0: mp.mpf(1)}
            for kind, key in atoms:
                assert kind == "~G"
                if (key, norm) not in aser:
                    aser[(key, norm)] = ev.atom_series(key, norm)
                f = rp.smul(f, aser[(key, norm)])
            tot = rp.sadd(tot, rp.smul(cs, f))
        return tot
    kap = {k + (tag,): expand(acc, norm) for k, acc in forms.items() for tag, norm in (("raw", False), ("exp", True))}
    routes = ev.which()
    assert all(v == "mp-plain" for v in routes.values()), routes
    t_atoms = time.perf_counter() - t0
    t0 = time.perf_counter()
    se = {}
    for nm, p2 in dressed_p2.items():
        key = mp.nstr(p2, 25)
        if key in se:
            continue
        assert abs(mp.im(p2)) < mp.mpf(10) ** (-a.dps + 10)
        for tag, norm in (("raw", False), ("exp", True)):
            an, bn, info = run_se.se_numeric(mp.re(p2), m2, mu2, norm)
            aa, ba, _ = run_se.se_analytic(mp.re(p2), m2, mu2, norm)
            se[(key, tag)] = {"num": (an, bn, info), "ana": (aa, ba)}
    t_se = time.perf_counter() - t0
    t0 = time.perf_counter()
    pre2 = 1j / (16 * mp.pi ** 2) ** 2
    pre1 = 1 / (16 * mp.pi ** 2)
    names = [g["census"]["name"] for g in built]
    G = {g["census"]["name"]: g for g in built}
    BC = {(nm, ih, w): bc(ih, colvec(G[nm], w)) for nm in names for ih in range(16) for w in ("full", "parent")}

    def two_loop(nm, ih, tag, mode="phys"):
        an, bn, _ = se[(mp.nstr(dressed_p2[nm], 25), tag)]["num"]
        FS, FM = kap[(nm, ih, mode, "SpS", tag)], kap[(nm, ih, mode, "SmS", tag)]
        tot = {}
        for k, v in an.items():
            tot = rp.sadd(tot, {kk + k: v * x for kk, x in FS.items()})
        for k, v in bn.items():
            tot = rp.sadd(tot, {kk + k: -v * x for kk, x in FM.items()})
        w = BC[(nm, ih, "full")]
        return {k: pre2 * w * v for k, v in tot.items() if -2 <= k <= 2}

    def two_loop_route2(nm, ih, tag):
        p2 = dressed_p2[nm]
        aa, ba = se[(mp.nstr(p2, 25), tag)]["ana"]
        X = {k: aa[k] * (p2 + m2) - 2 * m2 * ba[k] for k in (-1, 0)}
        cS = {k: 1j * X[k] / (p2 - m2) for k in (-1, 0)}
        cU = {k: 1j * (aa[k] - ba[k]) for k in (-1, 0)}
        tot = rp.sadd(rp.smul(cS, kap[(nm, ih, "phys", "S", tag)]), rp.smul(cU, kap[(nm, ih, "phys", "U", tag)]))
        w = BC[(nm, ih, "full")]
        return {k: pre2 * w * v for k, v in tot.items() if k <= 0}
    res = {(nm, tag, ih): two_loop(nm, ih, tag) for nm in names for tag in ("raw", "exp") for ih in range(16)}
    t_asm = time.perf_counter() - t0
    D = a.dps

    def s(x):
        return [mp.nstr(mp.re(x), D), mp.nstr(mp.im(x), D)]

    def sser(T, lo=-2, hi=1):
        return {str(k): s(T.get(k, 0)) for k in range(lo, hi + 1)}
    out = {"schema": "class-A-exact-colour-run-v1", "point": a.point, "mom": a.mom, "p5": a.p5, "colour": a.colour,
           "mu2": mp.nstr(mu2, D), "mu2_arg": a.mu2, "mt": str(mt), "n": a.n, "dps": a.dps, "ref_top": a.ref_top,
           "invariants": {k: str(v) for k, v in inv.items()}, "p5_residual": point["p5_residual"],
           "p3sq_minus_mt2": point["p3sq_minus_mt2"], "p4sq_minus_mt2": point["p4sq_minus_mt2"], "p5sq": point["p5sq"],
           "gram_exact": [[f"{g[0]}" for g in row] for row in Gx], "helicities": ["".join("+" if h > 0 else "-" for h in hh) for hh in hels],
           "born": [[s(z) for z in b] for b in borns], "graphs": {}, "subsets": {}, "se": {}, "checks": {}}
    for nm in names:
        g = G[nm]
        rec = {"id": g["census"]["id"], "closed_top_externals": g["census"]["closed_top_externals"],
               "dressed_flow": g["surgery"]["dressed_flow_momentum_p1p2p3p4"], "dressed_p2": mp.nstr(mp.re(dressed_p2[nm]), D),
               "open_line": g["build"]["open_line"], "colour_full_exact": [[str(z[0]), str(z[1])] for z in g["col_full"]],
               "colour_parent_exact": [[str(z[0]), str(z[1])] for z in g["col_parent"]],
               "colour_full_lstsq": [[repr(z.real), repr(z.imag)] for z in g["col_full_lstsq"]],
               "colour_parent_lstsq": [[repr(z.real), repr(z.imag)] for z in g["col_parent_lstsq"]],
               "bc_full": [s(BC[(nm, ih, "full")]) for ih in range(16)],
               "kappa": {f"{mode}|{var}|{tag}": [{str(k): s(v) for k, v in sorted(kap[(nm, ih, mode, var, tag)].items()) if k <= 3}
                                                  for ih in range(16)]
                         for mode in ("phys", "ward_closed") for var in VARS for tag in ("raw", "exp")
                         if (nm, 0, mode, var, tag) in kap}}
        for tag in ("raw", "exp"):
            rec[tag + "_helicity"] = [sser(res[(nm, tag, ih)]) for ih in range(16)]
            T = {}
            for ih in range(16):
                T = rp.sadd(T, res[(nm, tag, ih)])
            rec[tag] = sser(T)
        P = {}
        for ih in range(16):
            P = rp.sadd(P, {k: pre1 * BC[(nm, ih, "parent")] * v for k, v in kap[(nm, ih, "phys", "S", "raw")].items()})
        rec["parent_raw"] = sser(P, 0, 3)
        out["graphs"][nm] = rec
    groups = {"all8": names}
    for g in built:
        c = g["census"]
        groups.setdefault("closed_g1" if "g1" in c["closed_top_externals"] else "closed_g2", []).append(c["name"])
    for sub, mem in groups.items():
        r = {"graphs": mem}
        for tag in ("raw", "exp"):
            T = {}
            for nm in mem:
                for ih in range(16):
                    T = rp.sadd(T, res[(nm, tag, ih)])
            r[tag] = sser(T)
        out["subsets"][sub] = r
    for (key, tag), d in se.items():
        an, bn, info = d["num"]
        out["se"][f"{key}|{tag}"] = {"a": {str(k): mp.nstr(v, D) for k, v in an.items()}, "b": {str(k): mp.nstr(v, D) for k, v in bn.items()},
                                     "quad_error_max": mp.nstr(info["quad_error_max"], 5)}
    # internal checks (producer-equivalent)
    w = sc = 0
    for nm in names:
        for ih in range(16):
            for tag in ("raw", "exp"):
                r1, r2 = res[(nm, tag, ih)], two_loop_route2(nm, ih, tag)
                for k in (-1, 0):
                    w = max(w, abs(r1.get(k, 0) - r2.get(k, 0)))
                    sc = max(sc, abs(r1.get(k, 0)))
    out["checks"]["route1_vs_route2_rel"] = mp.nstr(w / sc, 5)
    pairs = {}
    for g in built:
        c = g["census"]
        pairs.setdefault((c["detail"]["dressed_top_momentum"], tuple(c["closed_top_externals"])), []).append(c["name"])
    wmax = wsc = 0
    for mem in pairs.values():
        for ih in range(16):
            tot = {}
            for nm in mem:
                tot = rp.sadd(tot, two_loop(nm, ih, "raw", "ward_closed"))
            phys = rp.sadd(res[(mem[0], "raw", ih)], res[(mem[1], "raw", ih)])
            wmax = max(wmax, max(abs(tot.get(k, 0)) for k in range(-1, 2)))
            wsc = max(wsc, max(abs(phys.get(k, 0)) for k in range(-1, 2)))
    out["checks"]["ward_pair_rel"] = mp.nstr(wmax / wsc, 5)
    bs = 0
    for bb in borns:
        bs += mp.re(sum(mp.conj(bb[x]) * rp.GRAM[x][y] * bb[y] for x in range(3) for y in range(3)))
    out["born_sum"] = mp.nstr(bs, D)
    out["timing_seconds"] = {"context_symbolic_parent_build_and_colour": t_build, "states_borns": t_states,
                             "forms": t_forms, "atoms_and_expansion": t_atoms, "self_energy": t_se, "assembly": t_asm,
                             "total": time.perf_counter() - t_all}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--point", default="archived")
    ap.add_argument("--mu2", default="mt2")
    ap.add_argument("--mom", default="b64", choices=("b64", "dec"))
    ap.add_argument("--p5", default="closure", choices=("json", "closure", "jsonfull"))
    ap.add_argument("--colour", default="exact", choices=("exact", "lstsq"))
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--dps", type=int, default=30)
    ap.add_argument("--ref-top", action="store_true")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = run(a)
    Path(a.out).write_text(json.dumps(out, indent=0))
    u = out["subsets"]["all8"]["raw"]
    print(a.point, a.mu2, a.mom, a.p5, a.colour, a.n, a.dps, "ref_top" if a.ref_top else "",
          {k: u[k][0][:24] for k in ("-1", "0", "1")}, out["checks"], f"{out['timing_seconds']['total']:.1f}s", flush=True)


if __name__ == "__main__":
    main()
