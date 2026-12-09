"""Evaluate 2 Re sum_{16 HV hel} sum_{SU(3)} B^* M for the 28 symbolic graphs (or the massless control).

M_graph = i/(16 pi^2)^2 * sum_terms colour.const.pairs . R(D,s,M) . G_atom(eps) . I2(s)
(massless control: R(D,s) . I2^2, identical to the k7q2 convention).  Every loop carries mu^{2eps}; 'exp'
multiplies every loop by e^{gamma_E eps}.  Route A = graph by graph; route B = Born-projected weights of all
graphs summed per (rational coefficient, atom) before one expansion.

Usage: python -B evaluate28.py --point archived|authors1TeV|le4|q5zr [--mu2 mt2|VALUE] [--symbolic FILE]
         [--control none|conj_all|conj_massive|mass1.01|swap_orientation_all|swap_orientation_one|drop_one|J_to_q|ref_top]
         [--out FILE]
"""
import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from files import load_json
import kin
import one_loop as k7eval
import atoms

ORD_LO, ORD_HI = -5, 2
NMAX = 9


def fraction_value(x):
    f = Fraction(x)
    return mp.mpf(f.numerator) / f.denominator


def exact_chart(p):
    """Physical CM branch with p3 transverse along +x and p4_y>0, from seven rational inputs."""
    mt,mh,s,y13,y23,y14,y24 = (fraction_value(p[k]) for k in ("mt","mh","s","y13","y23","y14","y24"))
    rs=mp.sqrt(s)
    e3,z3=(y13+y23)/(2*rs),(y23-y13)/(2*rs)
    e4,z4=(y14+y24)/(2*rs),(y24-y14)/(2*rs)
    tx,ty=mp.sqrt(y13*y23/s-mt**2),mp.sqrt(y14*y24/s-mt**2)
    p34=(mh**2-s+y13+y23+y14+y24-2*mt**2)/2
    cp=(e3*e4-z3*z4-p34)/(tx*ty)
    if abs(cp)>=1: raise ValueError("unphysical rational event")
    rows=[[rs/2,0,0,rs/2],[rs/2,0,0,-rs/2],[e3,tx,0,z3],[e4,ty*cp,ty*mp.sqrt(1-cp**2),z4]]
    rows.append([a+b-c-d for a,b,c,d in zip(*rows)])
    return rows


def load_point(name, coordinates="frozen"):
    path=Path(name)
    p=load_json(path) if path.is_file() else load_json(HERE/"fixtures/points.json")[name]
    mt,s=Fraction(p["mt"]),Fraction(p["s"])
    if coordinates=="chart" and "rational_inputs" in p:
        mom=exact_chart(p["rational_inputs"])
    elif coordinates=="decimal" or coordinates=="chart":
        mom=[[fraction_value(str(c)) for c in v] for v in p["momenta_GeV"]]
    else:
        mom=[[fraction_value(c) for c in v] for v in p["momenta_GeV"]]
    if len(mom)!=5 or any(len(v)!=4 for v in mom) or mt<=0 or s<=4*mt**2:
        raise ValueError("expected five four-vectors at s>4m_t^2")
    scale=fraction_value(s)
    if max(abs(2*kin.mdot(mom[0],mom[1])-scale),
           abs(kin.mdot(mom[2],mom[2])-fraction_value(mt)**2),
           abs(kin.mdot(mom[3],mom[3])-fraction_value(mt)**2),
           abs(kin.mdot(mom[4],mom[4])-fraction_value(p["mh"])**2))>scale*mp.mpf('1e-10'):
        raise ValueError("event invariants disagree with the supplied masses or s")
    if any(abs(v[j])>mp.mpf('1e-14')*mp.sqrt(scale) for v in mom[:2] for j in (1,2)) or mom[0][3]<=0 or mom[1][3]>=0:
        raise ValueError("the fixed physical polarizations require beams on +z and -z")
    if max(abs(a+b-c-d-e) for a,b,c,d,e in zip(*mom))>mp.mpf('1e-10')*mp.sqrt(scale):
        raise ValueError("event four-momentum conservation failed")
    return {"name":name,"momenta":mom,"s":scale,"s_exact":s,"mt_exact":mt}


def to_eps(pD):
    return k7eval.to_eps(pD)


def coeff_series(fc, s, M):
    def at(terms):
        out = {}
        for d, se, me, c in terms:
            out[d] = out.get(d, Fraction(0)) + Fraction(c) * s**se * M**me
        return {k: v for k, v in out.items() if v}
    num, den = to_eps(at(fc["num"])), to_eps(at(fc["den"]))
    k = next(i for i, c in enumerate(den) if c)
    d = den[k:] + [Fraction(0)] * NMAX
    n = num + [Fraction(0)] * (NMAX + k + 1)
    q = []
    for i in range(NMAX + k + 1):
        acc = n[i] - sum(q[j] * d[i - j] for j in range(max(0, i - len(d) + 1), i))
        q.append(acc / d[0])
    return {i - k: c for i, c in enumerate(q) if c and i - k <= ORD_HI + 3}


def smul(a, b, hi=ORD_HI):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= hi:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def sadd(a, b, scale=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + scale * v
    return out


def cplx(pair):
    re, im = Fraction(pair[0]), Fraction(pair[1])
    return mp.mpc(mp.mpf(re.numerator) / re.denominator, mp.mpf(im.numerator) / im.denominator)


def external_states(point, hel, ref_top=False):
    st = kin.external_states(point, hel)
    if ref_top:
        p1, p2, p3 = point["momenta"][0], point["momenta"][1], point["momenta"][2]
        for e, p in (("e1", p1), ("e2", p2)):
            c = kin.mdot(st[e], p3) / kin.mdot(p, p3)
            st[e] = [a - c * b for a, b in zip(st[e], p)]
    return st


def pair_values(point, st, gluon_at_top_vertex, cache, J_to_q=False):
    if gluon_at_top_vertex not in cache:
        p1, p2 = point["momenta"][0], point["momenta"][1]
        J = [a + b for a, b in zip(p1, p2)] if J_to_q else kin.top_current(point, st, gluon_at_top_vertex)
        vecs = {"e1": st["e1"], "e2": st["e2"], "p1": p1, "p2": p2, "J": J}
        cache[gluon_at_top_vertex] = {(a, b): kin.mdot(vecs[a], vecs[b]) for a in vecs for b in vecs}
    return cache[gluon_at_top_vertex]


def split_key(key):
    atom, pairs = None, []
    for a, b in key:
        if b == "~G":
            atom = a
        elif a == "~G":
            atom = b
        else:
            pairs.append((a, b))
    return atom, pairs


def run(sym, point_name, mu2_spec, control="none", lam=None, evidence=False):
    t_all = time.perf_counter()
    if control not in ("none","coordinates","ref_top","J_to_q","mass1.01","conj_massive","conj_all",
                       "swap_orientation_all","swap_orientation_one","drop_one"):
        raise ValueError("unknown control "+control)
    point = load_point(point_name, "chart" if control=="coordinates" else "frozen")
    massless = sym["conventions"]["massless_control"]
    kin.MT = mp.mpf(point["mt_exact"].numerator) / point["mt_exact"].denominator
    s_exact = point["s_exact"]
    Mfac = Fraction(101, 100) ** 2 if control == "mass1.01" else 1
    M_exact = point["mt_exact"] ** 2 * Mfac
    mu2 = (kin.MT**2) if mu2_spec == "mt2" else mp.mpf(mu2_spec)
    if mu2 <= 0: raise ValueError("mu squared must be positive")
    gram = [[cplx(z) for z in row] for row in sym["colour_gram"]]
    prefactor = 1j / (16 * mp.pi**2) ** 2
    hels = kin.helicity_list()
    t0 = time.perf_counter()
    states = [external_states(point, h, ref_top=(control == "ref_top")) for h in hels]
    borns = [k7eval.born_ordered(point, st) for st in states]
    caches = [{} for _ in hels]
    t_states = time.perf_counter() - t0
    graphs = [dict(g) for g in sym["graphs"]]
    if control in ("swap_orientation_all", "swap_orientation_one"):
        tri = [g for g in graphs if g["closed_top"] == "triangle"]
        for g in (tri if control == "swap_orientation_all" else tri[:1]):
            g["branches"] = [dict(b, colour=[b["colour"][1], b["colour"][0], b["colour"][2]]) for b in g["branches"]]
    if control == "drop_one":
        graphs = [g for g in graphs if g["name"] != next(x["name"] for x in graphs if not x["scaleless"])]
    # atom evaluator
    t0 = time.perf_counter()
    ev = None if massless else atoms.AtomEvaluator(point["s"], mp.mpf(M_exact.numerator) / M_exact.denominator, mu2,
                                                   lam=lam or atoms.LAM, conj_i0=control in ("conj_all", "conj_massive"))
    t_atom_init = time.perf_counter() - t0
    # Born-projected forms per graph and helicity: {atom: series}
    t0 = time.perf_counter()
    series_cache = {}
    forms = []
    for g in graphs:
        per_h = []
        for ih, st in enumerate(states):
            pv = pair_values(point, st, g["gluon_at_top_vertex"], caches[ih], J_to_q=(control == "J_to_q"))
            acc = {}
            for br in g["branches"]:
                col = [cplx(z) for z in br["colour"]]
                bc = sum(mp.conj(borns[ih][x]) * gram[x][y] * col[y] for x in range(3) for y in range(3))
                c = cplx(br["const"]) * bc
                for key, fc in br["expr"]:
                    atom, prs = split_key(key)
                    sk = json.dumps(fc, sort_keys=True)
                    if sk not in series_cache:
                        series_cache[sk] = coeff_series(fc, s_exact, M_exact)
                    val = c
                    for a, b in prs:
                        val *= pv[(a, b)]
                    acc[atom] = sadd(acc.get(atom, {}), {k: mp.mpf(v.numerator) / v.denominator * val
                                                        for k, v in series_cache[sk].items()}, )
            per_h.append(acc)
        forms.append(per_h)
    t_forms = time.perf_counter() - t0
    out = {"point": point_name, "s": str(s_exact), "mt": str(point["mt_exact"]), "M_used": str(M_exact),
           "mu2": mp.nstr(mu2, 20), "control": control, "massless_control": massless, "lam": str(lam or atoms.LAM),
           "graphs": {}, "subsets": {}, "timing": {}}
    t0 = time.perf_counter()
    atom_series = {}
    graph_projections = {}
    for tag, norm in (("raw", False), ("exp", True)):
        i2 = k7eval.i2_series(point["s"], mu2, norm)
        if control == "conj_all":
            i2 = {k: mp.conj(v) for k, v in i2.items()}
        rows = {}
        for g, per_h in zip(graphs, forms):
            hel = []
            for acc in per_h:
                tot = {}
                for atom, ser in acc.items():
                    if massless:
                        f = smul(i2, i2, ORD_HI + 3)
                    else:
                        if (atom, norm) not in atom_series:
                            atom_series[(atom, norm)] = ev.atom_series(atom, norm)
                        f = smul(atom_series[(atom, norm)], i2, ORD_HI + 3)
                    tot = sadd(tot, smul(ser, f))
                hel.append({k: prefactor * v for k, v in tot.items()})
            rows[g["name"]] = hel
        for g in graphs:
            hel = rows[g["name"]]
            T = {}
            for h in hel:
                T = sadd(T, h)
            rec = out["graphs"].setdefault(g["name"], {"id": g["id"], "subset": g["subset"], "closed_top": g["closed_top"],
                                                         "scaleless": g["scaleless"]})
            rec[tag] = ser_out(T)
            if tag == "raw":
                rec["helicity_raw"] = [ser_out(h) for h in hel]
        for sub, members in (("pure_gluon", [g for g in graphs if g["subset"] == "pure_gluon"]),
                             ("ghost", [g for g in graphs if g["subset"] == "ghost"]),
                             ("union28", graphs)):
            T, H = {}, [dict() for _ in hels]
            for g in members:
                for i, h in enumerate(rows[g["name"]]):
                    H[i] = sadd(H[i], h)
                    T = sadd(T, h)
            r = out["subsets"].setdefault(sub, {"graphs": len(members),
                                                "scale_present_graphs": sum(1 for g in members if not g["scaleless"])})
            graph_projections[sub,tag] = T
            r[tag] = ser_out(T)
            r[f"helicity_{tag}"] = {"".join("+" if x > 0 else "-" for x in h): ser_out(hs) for h, hs in zip(hels, H)}
    t_direct = 0.0
    if evidence:
        t_d = time.perf_counter()
        from direct import paired_projection
        if massless or control not in ("none", "ref_top"):
            raise ValueError("direct quadrature requires the unmodified massive kernels")
        out["direct"] = paired_projection(graphs, forms, ev, {a for a, norm in atom_series},
                                          k7eval.i2_series(point["s"], mu2, False), prefactor)
        from direct import production_variation
        M_mp = mp.mpf(M_exact.numerator) / M_exact.denominator
        alternates = [atoms.AtomEvaluator(point["s"], M_mp, mu2, lam=mp.mpf("0.7")),
                      atoms.AtomEvaluator(point["s"], M_mp, mu2, lam=lam or atoms.LAM, nodes=atoms._nodes(atoms.H_STEP / 2))]
        out["production_quadrature"] = production_variation(graphs, forms, ev, alternates, {a for a, norm in atom_series},
                                                            k7eval.i2_series(point["s"], mu2, False), prefactor)
        out["production_quadrature"]["alternatives"] = ["contour lambda 0.7", "tanh-sinh step H/2"]
        t_direct = time.perf_counter() - t_d
    t_assemble = time.perf_counter() - t0 - t_direct
    # route B: shared contraction, all graphs and helicities summed before expansion (raw)
    t0 = time.perf_counter()
    for sub in ("pure_gluon", "ghost", "union28"):
        weights = {}
        caches_b = [{} for _ in hels]
        for g in graphs:
            if sub != "union28" and g["subset"] != sub:
                continue
            for ih, st in enumerate(states):
                pv = pair_values(point, st, g["gluon_at_top_vertex"], caches_b[ih], J_to_q=(control == "J_to_q"))
                for br in g["branches"]:
                    col = [cplx(z) for z in br["colour"]]
                    bc = sum(mp.conj(borns[ih][x]) * gram[x][y] * col[y] for x in range(3) for y in range(3))
                    c = cplx(br["const"]) * bc
                    for key, fc in br["expr"]:
                        atom, prs = split_key(key)
                        val = c
                        for a, b in prs:
                            val *= pv[(a, b)]
                        k2 = (json.dumps(fc, sort_keys=True), atom)
                        weights[k2] = weights.get(k2, 0) + val
        merged = {}
        for tag, norm in (("raw", False), ("exp", True)):
            i2 = k7eval.i2_series(point["s"], mu2, norm)
            if control == "conj_all": i2 = {k: mp.conj(v) for k,v in i2.items()}
            tot = {}
            for (sk, atom), w in weights.items():
                coeff = coeff_series(json.loads(sk), s_exact, M_exact)
                cs = {k: fraction_value(v)*w for k,v in coeff.items()}
                factor = smul(i2,i2,ORD_HI+3) if massless else smul(atom_series[(atom,norm)],i2,ORD_HI+3)
                tot=sadd(tot,smul(cs,factor))
            tot={k:prefactor*v for k,v in tot.items()}
            delta=[tot.get(k,0)-graph_projections[sub,tag].get(k,0) for k in range(-4,1)]
            merged[tag]={"undoubled_complex":[[float(mp.re(tot.get(k,0))),float(mp.im(tot.get(k,0)))] for k in range(-4,1)],
                         "merged_minus_graphwise":[[float(mp.re(z)),float(mp.im(z))] for z in delta]}
        out["subsets"][sub]["merged"]={"distinct_coefficient_atom_keys":len(weights),**merged}
    t_routeB = time.perf_counter() - t0
    out["timing"] = {"states_borns": t_states, "atom_contour_init": t_atom_init, "born_projected_forms": t_forms,
                     "atoms_and_assembly_both_measures": t_assemble, "route_B_three_subsets": t_routeB,
                     "direct_simplex_and_error": t_direct, "distinct_atoms": len({a for (a, n) in atom_series}), "total": time.perf_counter() - t_all}
    bs = 0
    for b in borns:
        bs += mp.re(sum(mp.conj(b[x]) * gram[x][y] * b[y] for x in range(3) for y in range(3)))
    out["born_sum_GeV_minus2"] = mp.nstr(bs, 16)
    out["born_by_helicity"] = {"".join("+" if j>0 else "-" for j in h): float(mp.re(sum(mp.conj(b[x])*gram[x][y]*b[y] for x in range(3) for y in range(3)))) for h,b in zip(hels,borns)}
    return out


def ser_out(T):
    return {"two_re": {str(k): float(2 * mp.re(T.get(k, 0))) for k in range(ORD_LO, ORD_HI + 1)},
            "two_im": {str(k): float(2 * mp.im(T.get(k, 0))) for k in range(ORD_LO, ORD_HI + 1)},
            "complex": {str(k): [float(mp.re(T.get(k, 0))), float(mp.im(T.get(k, 0)))] for k in range(ORD_LO, ORD_HI + 1)},
            "two_re_20digits": {str(k): mp.nstr(2 * mp.re(T.get(k, 0)), 20) for k in range(ORD_LO, 1)}}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--symbolic", default=str(HERE / "fixtures/kernels.json.gz"))
    ap.add_argument("--point", default="archived")
    ap.add_argument("--mu2", default="mt2")
    ap.add_argument("--control", default="none")
    ap.add_argument("--evidence", action="store_true", help="independent two-dimensional simplex quadrature and propagated variations")
    ap.add_argument("--lam", default=None)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.perf_counter()
    sym = load_json(Path(a.symbolic))
    tl = time.perf_counter() - t0
    out = run(sym, a.point, a.mu2, a.control, mp.mpf(a.lam) if a.lam else None, a.evidence)
    out["timing"]["load_symbolic"] = tl
    out["symbolic"] = Path(a.symbolic).name
    with Path(a.out).open("x") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    u = out["subsets"]["union28"]["raw"]["two_re"]
    print(a.point, a.mu2, a.control, {k: u[k] for k in ("-4", "-3", "-2", "-1", "0")}, f"{out['timing']['total']:.1f}s")


if __name__ == "__main__":
    main()
