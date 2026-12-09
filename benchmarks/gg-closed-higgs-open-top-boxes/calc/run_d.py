"""Class D of the 92 closed-Higgs open-top routes: 24 open-line boxes (1t3g, 2t2g, 3t1g; 8 directed IDs each).

Bare gg n_h^1 n_l^0, 2<B|M2> = sum_h 2 B_h^* G M_h (16 helicities, ordered colour basis with Gram metric), GeV^-2.
M2 = pre2 x const x sum_sigma F_sigma(eps) J_box^sigma(eps),  pre2 = (i/16pi^2)^2 x (-i).
  F_sigma: closed-top current (producer engine, read-only; closed.py), Taylor eps^0..eps^3;
  J_box^sigma: open-line box current (boxes.py + pv.py), Laurent eps^-2..eps^0.
Both loops are independently integrable (no shared edge, single tree gluon q between them), so the product of the two
Laurent series is exact; orders <= 0 are complete.  eps^1 of the product would need J_box at eps^1 (scalar integrals at
O(eps), not provided by OneLOop) and is NOT reported.

Release changes (benchmarks/gg-closed-higgs-open-top-boxes): the numerator polynomial is extracted at the physical
probe radius --step (default m_t; 1.0 reproduces the original producer bit for bit) along --basis directions; scalar
integrals come from scalars.py; every graph also records the undoubled interference <B|M2> (the published pair is
[Re, Im] of 2<B|M2>, exactly twice it) and the run records sum_h B^+ G B.  Driven by cli.py (output-directory based).
"""
import argparse
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

import common
from common import rp, eg, kin, graphs_g
import boxes
import closed
import dirac
import pv

HELS = kin.helicity_list()
NS = (0, 2, 4, 6)


def cplx(x):
    return complex(mp.re(x), mp.im(x))


def colour_full(route):
    """Full two-loop route colour tensor C[A,B,i,j] (same construction as the class-A campaign's colour_full)."""
    legs = {v: [] for v in route["vertices"]}
    for e in route["edges"]:
        n = e["edge"]
        for v, sgn in ((str(e["source"]), -1), (str(e["target"]), 1)):
            flow = None
            if abs(e["pdg"]) == 6:
                flow = "out" if (sgn == -1) == (e["pdg"] > 0) else "in"
            legs[v].append(("t" if abs(e["pdg"]) == 6 else "g", f"c{n}", flow))
    ext = route["external_vertices"]
    legs[str(ext[0])].append(("g", "A", None))
    legs[str(ext[1])].append(("g", "B", None))
    legs[str(ext[2])].append(("t", "i", "out"))
    legs[str(ext[3])].append(("t", "j", "in"))
    fac = []
    for v, typ in route["vertices"].items():
        L = legs[v]
        if typ == "V_137":
            g = next(x for x in L if x[0] == "g")
            o = next(x for x in L if x[0] == "t" and x[2] == "out")
            i = next(x for x in L if x[0] == "t" and x[2] == "in")
            fac.append(("T", (g[1], o[1], i[1])))
        elif typ == "V_141":
            o = next(x for x in L if x[0] == "t" and x[2] == "out")
            i = next(x for x in L if x[0] == "t" and x[2] == "in")
            fac.append(("d", (o[1], i[1])))
        elif typ == "V_36":
            fac.append(("f", tuple(x[1] for x in L)))
        else:
            raise ValueError(typ)
    return graphs_g.colour_tensor(fac)


def spinor_rows_cols(C, pt):
    m = pt["momenta"]
    ub = [np.array([complex(x) for x in kin.bar(kin.u_spinor(m[2], kin.MT, h))]) for h in (1, -1)]
    vv = [np.array([complex(x) for x in kin.v_spinor(m[3], kin.MT, h)]) for h in (1, -1)]
    return np.array([C.ext_row(u) for u in ub]), np.array([C.ext_col(v) for v in vv]).T


def box_current(box, pt, mu2, ns=NS, rows_cols=None, return_poly=False, step=None, basis=None):
    """J^{sigma lambda}[h3, h4] Laurent (eps^-2..0), raw measure.  Returns (J [2,2,4,4,3], info)."""
    t0 = time.perf_counter()
    T = pv.tensor(box.props, 3, mu2)
    t_pv = time.perf_counter() - t0
    t0 = time.perf_counter()
    coefs = {}
    nev = 0
    for n in ns:
        C = dirac.Cliff(n)
        rows, cols = spinor_rows_cols(C, pt) if rows_cols is None else rows_cols(C)
        cc = boxes.contraction_coefficients(box, C, rows, cols, step=step, basis=basis)
        nev += cc.pop("n_evals")
        coefs[n] = cc
    t_num = time.perf_counter() - t0
    # polynomial in n through the points -> Taylor in eps (n = -2 eps), orders 0..2
    nn = np.array(ns, float)
    V = np.vander(nn, len(ns), increasing=True)
    Vi = np.linalg.inv(V)
    coef_eps, poly = {}, {}
    for name in coefs[ns[0]]:
        stack = np.array([coefs[n][name] for n in ns])                  # [nN, ...]
        c = np.tensordot(Vi, stack, axes=(1, 0))                          # c_p
        poly[name] = c
        tay = [c[0], -2 * c[1], 4 * c[2]] if len(ns) >= 3 else [c[0], -2 * c[1], 0 * c[0]]
        coef_eps[name] = np.moveaxis(np.array(tay), 0, -1)
    J = boxes.assemble(T, coef_eps)                                       # [2,2,4,4,3]
    info = {"seconds_pv": t_pv, "seconds_numerator": t_num, "numerator_evaluations": nev}
    if return_poly:
        info["poly"] = poly
        info["coefs"] = coefs
    return J, info


def contract_eps_j(J, ej):
    """J^{sigma lambda} eps_lambda (lower)."""
    el = np.array([complex(x) for x in ej]) * np.array([1, -1, -1, -1])
    return np.einsum("abslk,l->absk", J, el)


def taylor_mul(F, L, lo=-2, hi=0):
    """F: dict order->complex (Taylor, >=0) ; L: array [..., 3] Laurent -2..0 -> dict order->array."""
    out = {}
    for o in range(lo, hi + 1):
        acc = 0
        for a, fa in F.items():
            b = o - a
            if -2 <= b <= 0:
                acc = acc + fa * L[..., b + 2]
        out[o] = acc
    return out


def exp_factor(nloops):
    return [complex(x) for x in mp.taylor(lambda e: mp.exp(nloops * mp.euler * e), 0, 4)]


def run(a):
    tt = {}
    t_all = time.perf_counter()
    t0 = time.perf_counter()
    mem, byid = common.members()
    pt, P = common.point(a.point)
    inv = pt["inv"]
    eg.configure(inv["s"], inv["K"], inv["p1P"], inv["p2P"])
    mt = float(kin.MT)
    mu2 = float(kin.MT ** 2) if a.mu2 == "mt2" else float(a.mu2)
    pv.reset()
    pv.configure(math.sqrt(mu2))
    s_scale = float(2 * kin.mdot(pt["momenta"][0], pt["momenta"][1]))
    pv.set_snap([mt ** 2], s_scale)
    if a.tensor_lib != "pv":
        # independent cross-check only: COLLIER box tensors (COLI or DD) replace PV + OneLOop; normalisation
        # raw = Gamma(1+eps) * COLLIER (fixed by collier_tensor probe on double-pole scalar boxes)
        import collier_tensor as ct
        ct.init({"coli": 1, "dd": 2}[a.tensor_lib])
        ct.CONV["c2"] = math.pi ** 2 / 12
        pv.tensor = ct.tensor
    shift = None
    if a.shift:
        shift = {"p3": P["p3"], "p4": P["p4"], "p1": P["p1"], "p2": P["p2"], "p1+p3": P["p1"] + P["p3"]}[a.shift]
    graphs = []
    for c in mem:
        r = byid[c["id"]]
        bx = boxes.Box(r, P, mt, shift=shift)
        sur, b = closed.build(r, bx, pt["mt_exact"])
        col = colour_full(r)
        coords, resid = rp.colour_coordinates(col)
        graphs.append({"census": c, "route": r, "box": bx, "build": b, "colour": coords, "colour_resid": resid})
    tt["setup"] = time.perf_counter() - t0
    # ---- states, Borns
    t0 = time.perf_counter()
    states = [rp.external_states(pt, h, ref_top=a.ref_top) for h in HELS]
    borns = [rp.k7eval.born_ordered(pt, st) for st in states]
    born_sq = sum(complex(mp.conj(b[x])) * complex(rp.GRAM[x][y]) * complex(b[y]) for b in borns for x in range(3) for y in range(3))
    tt["states_borns"] = time.perf_counter() - t0
    # ---- closed-top currents (per graph, per g_i helicity), raw and exp
    t0 = time.perf_counter()
    cs = closed.ClosedSeries(mu2, n=a.n)
    Fc = {}
    checks_closed = {"ward_max": 0.0, "ward_scale": 0.0, "q_transverse_max": 0.0, "q_scale": 0.0, "neg_orders_max": 0.0}
    for g in graphs:
        nm = g["census"]["name"]
        i = 2 if g["box"].j == 1 else 1
        for hi in (1, -1):
            ih = next(k for k, h in enumerate(HELS) if h[i - 1] == hi)
            st = states[ih]
            for tag, norm in (("raw", False), ("exp", True)):
                F = closed.closed_current(g["build"], pt, st, cs, norm)
                Fc[(nm, hi, tag)] = [{k: cplx(v) for k, v in f.items()} for f in F]
                neg = max([abs(v) for f in F for k, v in f.items() if k < 0] + [0])
                checks_closed["neg_orders_max"] = max(checks_closed["neg_orders_max"], float(neg))
            if a.closed_checks:
                m = pt["momenta"]
                # Ward: eps_i -> p_i
                F = closed.closed_current(g["build"], pt, st, cs, False, ei_override={f"e{i}": m[i - 1]})
                checks_closed["ward_max"] = max(checks_closed["ward_max"], max(float(abs(v)) for f in F for k, v in f.items() if k <= 3))
                scale = max(abs(v) for f in Fc[(nm, hi, "raw")] for k, v in f.items() if k <= 3)
                checks_closed["ward_scale"] = max(checks_closed["ward_scale"], scale)
                # q-transversality: J = q
                qv = [float(x) for x in g["box"].q_in]
                Fq = closed.closed_current(g["build"], pt, st, cs, False, J_override=[mp.mpf(x) for x in qv])
                checks_closed["q_transverse_max"] = max(checks_closed["q_transverse_max"], max(float(abs(v)) for k, v in Fq[0].items() if k <= 3))
                qn = math.sqrt(abs(sum(x * x for x in qv)))
                checks_closed["q_scale"] = max(checks_closed["q_scale"], scale * qn)
    tt["closed_currents"] = time.perf_counter() - t0
    # ---- box currents
    t0 = time.perf_counter()
    Jb, binfo = {}, {}
    step = boxes.parse_step(a.step, mt)
    basis = boxes.probe_basis(a.basis, mt)
    for g in graphs:
        nm = g["census"]["name"]
        J, info = box_current(g["box"], pt, mu2, step=step, basis=basis)
        Jb[nm] = J
        binfo[nm] = info
    tt["box_currents"] = time.perf_counter() - t0
    # ---- assembly
    t0 = time.perf_counter()
    pre2 = 1j / (16 * math.pi ** 2) ** 2
    e1g = exp_factor(1)
    res = {}
    per_hel = {}
    decomp = {}
    undoubled = {}
    for g in graphs:
        nm = g["census"]["name"]
        bx = g["box"]
        i = 2 if bx.j == 1 else 1
        col = g["colour"]
        for tag in ("raw", "exp"):
            Jr = Jb[nm]
            if tag == "exp":
                Jr = pv.lt(Jr, np.array(e1g[:3]))
            tot = {o: 0j for o in (-2, -1, 0)}
            und = {o: 0j for o in (-2, -1, 0)}
            dec = {f"F{a}xJ{-a}": 0j for a in range(3)}
            hl = []
            for ih, h in enumerate(HELS):
                st = states[ih]
                Jj = contract_eps_j(Jr, st[f"e{bx.j}"])            # [h3, h4, sigma, 3]
                a3, a4 = (0 if h[2] == 1 else 1), (0 if h[3] == 1 else 1)
                Jh = Jj[a3, a4]                                    # [sigma, 3]
                F = Fc[(nm, h[i - 1], tag)]
                M = {o: 0j for o in (-2, -1, 0)}
                part = {f"F{a}xJ{-a}": 0j for a in range(3)}
                for sig in range(4):
                    prod = taylor_mul(F[sig], Jh[sig])
                    for o in M:
                        M[o] += prod[o]
                    for a_ in range(3):
                        part[f"F{a_}xJ{-a_}"] += F[sig].get(a_, 0) * Jh[sig][-a_ + 2]
                bc = sum(complex(mp.conj(borns[ih][x])) * complex(rp.GRAM[x][y]) * col[y] for x in range(3) for y in range(3))
                for kk in dec:
                    dec[kk] += 2 * pre2 * bc * part[kk]
                v = {o: 2 * pre2 * bc * M[o] for o in M}
                u = {o: pre2 * bc * M[o] for o in M}       # <B_h|M2_h>; v = 2u exactly (power-of-two scaling)
                hl.append(v)
                for o in tot:
                    tot[o] += v[o]
                    und[o] += u[o]
            res[(nm, tag)] = tot
            undoubled[(nm, tag)] = und
            per_hel[(nm, tag)] = hl
            decomp[(nm, tag)] = dec
    tt["assembly"] = time.perf_counter() - t0
    # ---- output
    out = {"point": a.point, "mu2": mu2, "mt": mt, "ref_top": a.ref_top, "shift": a.shift, "n_gl": a.n, "tensor_lib": a.tensor_lib,
           "step_GeV": step, "basis": a.basis, "scalars": common.scalars.backend().name,
           "orders": [-2, -1, 0], "graphs": {}, "subsets": {}, "checks": {}, "timing_seconds": tt,
           "born_sum_h_BdagGB": [born_sq.real, born_sq.imag],
           "convention": "graphs/subsets [x, y] = [Re, Im] of 2<B|M2> = 2 sum_h sum_xy conj(B_hx) G_xy M2_hy (16 helicities, "
                         "unaveraged); 'undoubled_<tag>' = <B|M2>; GeV^-2; raw = mu^{2eps} d^Dk/(i pi^{D/2}) per loop, "
                         "exp = e^{2 gamma_E eps} raw"}

    for g in graphs:
        nm = g["census"]["name"]
        bx = g["box"]
        rec = {"id": g["census"]["id"], "class": g["census"]["class"], "j_open_line_gluon": f"g{bx.j}",
               "closed_top_externals": g["census"]["closed_top_externals"], "box_content": bx.content,
               "q_attaches_box_at": bx.vtype[bx.q_vertex], "colour_coordinates_TaTb_TbTa_delta": [[c.real, c.imag] for c in g["colour"]],
               "colour_resid": g["colour_resid"], "box_const": [bx.const.real, bx.const.imag],
               "closed_const": [complex(g["build"]["branches"][0]["const"]).real, complex(g["build"]["branches"][0]["const"]).imag],
               "tree_gluon_q2": g["build"]["tree_gluon_q2"], "box_info": binfo[nm]}
        for tag in ("raw", "exp"):
            rec[tag] = {str(o): [res[(nm, tag)][o].real, res[(nm, tag)][o].imag] for o in (-2, -1, 0)}
            rec["helicity_" + tag] = [{str(o): [v[o].real, v[o].imag] for o in v} for v in per_hel[(nm, tag)]]
            rec["eps0_decomposition_" + tag] = {k: [v.real, v.imag] for k, v in decomp[(nm, tag)].items()}
            rec["undoubled_" + tag] = {str(o): [undoubled[(nm, tag)][o].real, undoubled[(nm, tag)][o].imag] for o in (-2, -1, 0)}
        # closed-top current inputs (positive orders multiply the box poles): |F_k| per order, both g_i helicities
        rec["closed_current_raw_hplus"] = {str(k): [[Fc[(nm, 1, "raw")][sg].get(k, 0).real, Fc[(nm, 1, "raw")][sg].get(k, 0).imag]
                                                    for sg in range(4)] for k in range(0, 4)}
        out["graphs"][nm] = rec
    groups = {"all24": [g["census"]["name"] for g in graphs]}
    for g in graphs:
        c = g["census"]
        groups.setdefault(c["class"], []).append(c["name"])
        groups.setdefault("open_g%d" % g["box"].j, []).append(c["name"])
        groups.setdefault(c["class"] + "|open_g%d" % g["box"].j, []).append(c["name"])
    for sub, memb in groups.items():
        r = {"graphs": memb}
        for tag in ("raw", "exp"):
            T = {o: sum(res[(nm, tag)][o] for nm in memb) for o in (-2, -1, 0)}
            r[tag] = {str(o): [T[o].real, T[o].imag] for o in T}
        out["subsets"][sub] = r
    out["checks"]["closed_current"] = checks_closed
    out["checks"]["pv_asymmetry"] = dict(pv._diag)
    out["checks"]["olo_calls"] = pv._state["calls"]
    out["checks"]["snapped_invariants"] = [[x, t] for x, t in pv.SNAP.log[:20]]
    out["checks"]["n_snapped"] = len(pv.SNAP.log)
    tt["total"] = time.perf_counter() - t_all
    import resource
    out["resources"] = {"ru_maxrss_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                        "process_cpu_seconds": time.process_time(), "threads": "single (OMP/OPENBLAS=1)"}
    return out
