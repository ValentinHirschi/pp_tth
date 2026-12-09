"""q qbar -> t tbar H: closed light-quark bubble on the time-like s-channel bridge gluon, sewn to the
one-loop QCD correction of the open g* -> t tbar H current (Higgs on the open top line).

Native route: each selected qq native two-loop graph is cut into blocks by routes.Graph (the
benchmarks/gg-factorized-top-current machinery).  The top block (one-loop open-top tensor, spinor
matrix x one open Lorentz index) and the light bubble block (closed massless trace, two open
indices) are evaluated by engine.Evaluator.block_series with the archived physical kernels.  The
incoming quark vertex is the tree vertex  vbar(p2) i gamma_nu T^a u(p1).  Tree gluon cuts carry
-i g/k^2.  The SU(3) tensor of every block is built from the route (routes.Graph.colour); the
graph value is weight * sum_h <B_h|C_G> * (-i) * amplitude_h, i.e. sum_{h,c} B^* M_G.

Oracle route (independent light side): M2 = Pi(s) * M1_current, with the analytic massless vacuum
polarization  Pi = T_F c(D) Gamma(eps)Gamma(1-eps)^2/Gamma(2-2eps) (-s-i0)^-eps (mu^2)^eps/(16 pi^2),
c(D) = -2(D-2)/(D-1), and the colour/spin projection of the eleven summed top tensors done with an
analytic octet colour factor (no route colour network).

Conventions: g_s = |g_Htt| = 1, i M = sum of diagrams, HV, Feynman gauge, +i0, raw measure
(i/16pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}) per loop; 'exp' multiplies by exp(2 gamma_E eps).  Unaveraged
sums over 16 helicities and explicit colours; GeV^-2; one massless flavour in the closed loop.
"""
import argparse
import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GG = ROOT / "benchmarks" / "gg-factorized-top-current"
sys.path.insert(0, str(GG))

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import engine  # noqa: E402
import kin  # noqa: E402
import oneloop as ol  # noqa: E402
import routes  # noqa: E402
from generate import PhysicalKernels, event, load_point  # noqa: E402
from inventory import read, require  # noqa: E402

from inventory import KIND  # noqa: E402  (shared dict; multi-flavour light vertices are registered at run time)
ORDERS = list(range(-4, 2))


# ------------------------------------------------------------------ portable top word (from words.py)
def top_word(r):
    E = {e["edge"]: e for e in r["edges"]}
    ext = dict(zip(("q", "qb", "t", "tbar", "H"), r["external_vertices"]))
    vk = {int(k): KIND[v] for k, v in r["vertices"].items()}
    inc = {}
    for e in r["edges"]:
        inc.setdefault(e["source"], []).append(e["edge"])
        inc.setdefault(e["target"], []).append(e["edge"])

    def loopdep(e):
        return E[e]["coeff"][0] != 0 or E[e]["coeff"][1] != 0

    def particle(e):
        return (E[e]["source"], E[e]["target"]) if E[e]["pdg"] > 0 else (E[e]["target"], E[e]["source"])

    into = {}
    for e in E:
        if abs(E[e]["pdg"]) == 6:
            into[particle(e)[1]] = e
    letters, toks, v = {}, [], ext["t"]
    while True:
        tk = []
        if ext["H"] == v:
            tk.append("H")
        for e in inc.get(v, []):
            if E[e]["pdg"] != 21:
                continue
            if not loopdep(e):
                tk.append("G")
            else:
                other = E[e]["target"] if E[e]["source"] == v else E[e]["source"]
                if vk[other] == "ggg":
                    tk.append("n")
                else:
                    if e not in letters:
                        letters[e] = "ab"[len(letters)]
                    tk.append(letters[e])
        toks.append("".join(tk))
        if v not in into:
            break
        e = into[v]
        toks.append("~" if loopdep(e) else "-")
        v = particle(e)[0]
    return "t" + "".join(toks) + "tb"


# ------------------------------------------------------------------ q qbar states and Born
def quark_states(pt, h):
    p1, p2 = pt["momenta"][:2]
    u = kin.u_spinor(p1, 0.0, h[0])
    vb = kin.bar(kin._vplus(p2, h[1], kin.helicity_2spinor(p2, -h[1])))
    Q_up = np.array([vb @ (1j * g) @ u for g in kin.GAM])               # vbar i gamma^mu u
    Q_low = np.array([vb @ (1j * kin.slash(e)) @ u for e in np.eye(4)])  # vbar i gamma_nu u
    return u, vb, Q_up, Q_low


# colour indices: [quark i, antiquark j, top k, antitop l];  incoming vertex vbar_j (T^a)_{j i} u_i
def octet():
    return np.einsum("aji,akl->ijkl", kin.TG, kin.TG)


class QQEvent:
    def __init__(self, pt, mu2, kc):
        self.pt, self.mu2 = pt, mu2
        self.ev = engine.Evaluator(pt, mu2, kc=kc)      # gg Born built there is unused
        q = pt["momenta"][0] + pt["momenta"][1]
        self.s = kin.mdot(q, q).real
        O = octet()
        self.hel = []
        for h in kin.HELICITIES:
            st = kin.states(pt, h)                      # top/antitop spinors (e1/e2 unused)
            u, vb, Qu, Ql = quark_states(pt, h)
            J0 = sum(kin.chain(pt, st, order) for order in (("H", "G"), ("G", "H")))
            A0 = -1j * kin.mdot(Qu, J0) * (-1j / self.s)   # B = -i * diagram, colour stripped
            self.hel.append({"h": h, "st": st, "Q_low": Ql, "Q_up": Qu, "A0": A0, "B": A0 * O})
        self.born_sum = sum(kin.cdot(x["B"], x["B"]).real for x in self.hel)


def external_sign(route):
    m = re.search(r"ExternalFermionOrderingSign\((-?\d+)\)", route["weight"])
    return int(m.group(1))


# The Born pairs q with qbar and t with tbar exactly as every selected graph does; the native
# external-ordering sign is a property of that pairing and is common to Born and loop graph.
BORN_EXTERNAL_SIGN = -1


def relative_weight(g):
    require(external_sign(g.route) == BORN_EXTERNAL_SIGN, f"{g.name}: external fermion ordering differs from the Born pairing")
    return g.weight / BORN_EXTERNAL_SIGN


def register_light_vertices(routes_list):
    """Derive the light-flavour q q g vertex names of a multi-flavour inventory from the routed edges."""
    import inventory
    found = {}
    for r in routes_list:
        E = {e["edge"]: e for e in r["edges"]}
        ext_pdg = {0: 1, 1: -1}  # external quark legs (edges 0, 1) are the d quark
        for v, name in r["vertices"].items():
            v = int(v)
            legs = [abs(e["pdg"]) for e in r["edges"] if v in (e["source"], e["target"])]
            legs += [1 for i, xv in enumerate(r["external_vertices"][:2]) if xv == v]
            if sorted(legs) in ([1, 1, 21], [2, 2, 21], [3, 3, 21], [4, 4, 21], [5, 5, 21]):
                fl = min(legs)
                require(found.setdefault(name, fl) == fl, f"vertex {name} used for two flavours")
    for name, fl in found.items():
        require(inventory.KIND.get(name, "qqg") == "qqg", f"{name} clashes with a non-light vertex")
        inventory.KIND[name] = "qqg"
    return found


def graph_value(qe, g, top_cache=None):
    """Native per-graph Laurent series of sum_{h,c} B^* M_G (one flavour in the closed loop)."""
    ev = qe.ev
    top = [b for b in g.blocks if b["mode"] == "string"]
    tr = [b for b in g.blocks if b["mode"] == "trace"]
    sc = [b for b in g.blocks if b["mode"] == "scalar"]
    require(len(top) == 1 and len(tr) == 1 and len(sc) == 1, f"{g.name}: unexpected block structure")
    top, tr, sc = top[0], tr[0], sc[0]
    require(sc["edges"] == [] and len(sc["opens"]) == 1, f"{g.name}: incoming vertex is not a bare qqg vertex")
    require(g.ext["g1"] == g.ext["g2"] == sc["vertices"][0], f"{g.name}: incoming quarks not at the cut vertex")
    t0 = time.perf_counter()
    top_ser, top_info = ev.block_series(g, top, {})
    bub_ser, bub_info = ev.block_series(g, tr, {})
    t_blocks = time.perf_counter() - t0
    cuts = {}
    for c in g.cut:
        Ec = g.E[c]
        k = sum(ci * p for ci, p in zip(Ec["coeff"][2:], g.mom[:4]))
        cuts[c] = -1j / kin.mdot(k, k)
    # SU(3): top block [c, k, l], bubble block [c1, c2], incoming T^a_{j i}
    Ct = g.colour(block=top)
    Cb = g.colour(block=tr)
    (ct, _), = top["opens"]
    (cq, _), = sc["opens"]
    ob = [c for c, _ in tr["opens"]]
    require(sorted(ob) == sorted([ct, cq]), f"{g.name}: bubble not between the cuts")
    if ob[0] != cq:
        Cb = Cb.T
    C = np.einsum("aji,ab,bkl->ijkl", kin.TG, Cb, Ct)
    total = ol.Ser.const(0.0)
    for x in qe.hel:
        st = x["st"]
        J = ol.Ser(np.einsum("i,k...ij,j->k...", st["ubar"], top_ser.c, st["v"]))
        amp = engine.contract_network([(top["opens"], J), (tr["opens"], bub_ser), (sc["opens"], ol.Ser.const(x["Q_low"]))], cuts)
        total = total + amp * (kin.cdot(x["B"], C) * relative_weight(g) * (-1j))
    # colour diagnostics: C = T_F kappa (T^a x T^a)
    kappa = np.einsum("cij,cji->", Ct, kin.TG) / 4
    tf = np.trace(Cb) / 8
    resid = float(np.max(abs(C - tf * kappa * octet())))
    return total, {"top_family": str(top_info.get("family")), "bubble_family": str(bub_info.get("family")),
                   "kappa": [kappa.real, kappa.imag], "T_F": [tf.real, tf.imag], "colour_residual": resid,
                   "block_seconds": t_blocks}, top_ser


def projections(ser, loops=2):
    exp = ser * ol.ser_exp(loops * float(mp.euler))
    return {"complex_raw": [[float(ser.coef(k).real), float(ser.coef(k).imag)] for k in ORDERS],
            "two_re_raw": [float(2 * ser.coef(k).real) for k in ORDERS],
            "two_im_raw": [float(2 * ser.coef(k).imag) for k in ORDERS],
            "two_re_exp": [float(2 * exp.coef(k).real) for k in ORDERS],
            "two_im_exp": [float(2 * exp.coef(k).imag) for k in ORDERS]}


# ------------------------------------------------------------------ independent light side
def pi_series(s, mu2, TF=0.5):
    """Analytic per-flavour massless vacuum polarization, Laurent series in eps (complex)."""
    with mp.workdps(40):
        def f(e):
            D = 4 - 2 * e
            B = mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e) * mp.power(s, -e) * mp.exp(1j * mp.pi * e)
            return TF * (-2 * (D - 2) / (D - 1)) * B * mp.power(mu2, e) / (16 * mp.pi ** 2)
        # Cauchy on a circle (pole of order one at eps=0)
        M, rho = 64, mp.mpf("0.25")
        pts = [rho * mp.expj(2 * mp.pi * q / M) for q in range(M)]
        vals = [f(e) for e in pts]
        coeffs = {}
        for k in range(ol.LO, ol.HI + 1):
            coeffs[k] = complex(sum(v * mp.expj(-2 * mp.pi * q * k / M) for q, v in enumerate(vals)) / M / rho ** k)
    return ol.Ser.from_coeffs(coeffs)


def one_loop_current(qe, tops):
    """sum_{h,c} B^* M1 for the eleven summed top tensors, analytic octet colour (Born colour sum 2)."""
    total = ol.Ser.const(0.0)
    per_word = {}
    for w, (kappa, ser) in tops.items():
        acc = ol.Ser.const(0.0)
        for x in qe.hel:
            st = x["st"]
            J1 = np.einsum("i,knij,j,n->k", st["ubar"], ser.c, st["v"], x["Q_up"])
            A1 = ol.Ser(J1) * (-1j / qe.s) * (-1j)            # colour-stripped, same phase as A0
            acc = acc + A1 * (2.0 * kappa * np.conj(x["A0"]))
        per_word[w] = acc
        total = total + acc
    return total, per_word


# ------------------------------------------------------------------ campaign chart check
def validate_point(pt):
    momenta=np.asarray(pt["momenta"],dtype=float)
    require(momenta.shape==(5,4) and np.all(np.isfinite(momenta)) and np.all(momenta[:,0]>0),
            "Expected five finite, positive-energy external momenta")
    mt,mh=pt["mt"],pt["mh"]
    require(np.isfinite(mt) and np.isfinite(mh) and min(mt,mh)>0, "Expected positive finite masses")
    ecm=max(momenta[0,0]+momenta[1,0],1.)
    require(np.max(np.abs(momenta[:2].sum(axis=0)-momenta[2:].sum(axis=0)))<3e-12*ecm,
            "External momenta do not conserve four-momentum")
    masses=(0.,0.,mt,mt,mh)
    require(max(abs(kin.mdot(v,v)-m*m) for v,m in zip(momenta,masses,strict=True))<3e-12*ecm**2,
            "External event is off shell")


def chart_check(pt):
    d = json.loads((ROOT / "reduction/fixtures/point-table-campaign.json").read_text())
    p1, p2, p3, p4, p5 = pt["momenta"]
    m2 = pt["mt"] ** 2
    vals = [pt["mh"] ** 2 / m2, kin.mdot(p1 + p2, p1 + p2) / m2, kin.mdot(p1 - p3, p1 - p3) / m2,
            kin.mdot(p1 - p4, p1 - p4) / m2, kin.mdot(p2 - p3, p2 - p3) / m2, kin.mdot(p2 - p4, p2 - p4) / m2]
    out = []
    for e in d["events"]:
        from fractions import Fraction
        ref = [float(Fraction(x)) for x in e["point"]["coordinates"]]
        out.append({"archive_index": e["archive_index"], "archive_id": e["archive_id"],
                    "max_rel_diff": max(abs(a - b) / abs(b) for a, b in zip(vals, ref))})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--point", default="archived")
    ap.add_argument("--kernels", type=Path, help="gg-factorized-top-current weights/kernels file for the event")
    ap.add_argument("--fresh", help="N_box,lambda: integrate the top-current kernels from scratch (lambda 'prod' = 1,8,8)")
    ap.add_argument("--box-u-max", type=float, default=3.0)
    ap.add_argument("--save-kernels", type=Path, help="write the freshly integrated kernels (gg weights-file layout)")
    ap.add_argument("--routes", type=Path, required=True, help="qq native inventory (one flavour or five)")
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--select", default="selected_one", choices=("selected_one", "selected_five"))
    ap.add_argument("--mu2", type=float, action="append", help="repeatable; default m_t^2 and 1")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    require(not a.out.exists(), "Use a fresh output path")
    T0, C0 = time.perf_counter(), time.process_time()
    pt = load_point(a.point)
    validate_point(pt)
    require((a.kernels is None) != (a.fresh is None), "give exactly one of --kernels / --fresh")
    if a.kernels is not None:
        W = read(a.kernels)
        require(W["event"] == event(pt), "Kernel event differs from the point")
        k = W["quadrature"]
        shared_kc = None
    else:
        n, lam = a.fresh.split(",")
        n, lam = int(n), (None if lam == "prod" else float(lam))
        k = {"N_box": n, "N_triangle": 64, "N_bubble": 80, "N_face": 64, "lambda": [1, 8, 8] if lam is None else [lam] * 3}
        if a.box_u_max != 3.0:
            k["box_u_max"] = a.box_u_max
        shared_kc = PhysicalKernels(n, lam, None, box_u_max=a.box_u_max)
        W = None
    R = {r["id"]: r for r in read(a.routes)["routes"]}
    light_vertices = register_light_vertices(R.values())
    census = read(a.census)
    sel = census[a.select]
    mu2s = a.mu2 or [pt["mt"] ** 2, 1.0]
    require(all(np.isfinite(mu) and mu > 0 for mu in mu2s), "Expected positive, finite squared scales in GeV^2")
    doc = {"schema": "qqbar-single-light-bridge-top-current/1", "event": event(pt), "quadrature": k,
           "kernels_sha256": hashlib.sha256(a.kernels.read_bytes()).hexdigest() if a.kernels else "fresh",
           "routes_sha256": hashlib.sha256(a.routes.read_bytes()).hexdigest(),
           "chart_check": chart_check(pt) if a.point == "archived" else None,
           "orders": ORDERS, "scales": {}, "light_vertex_names": light_vertices}
    t_prep = time.perf_counter() - T0
    for mu2 in mu2s:
        t1 = time.perf_counter()
        kc = shared_kc if shared_kc is not None else PhysicalKernels(k["N_box"], None, W["families"])
        qe = QQEvent(pt, mu2, kc)
        graphs, tops, total = {}, {}, ol.Ser.const(0.0)
        for row in sel:
            r = R[row["id"]]
            g = routes.Graph(r, pt["momenta"], pt["mt"])
            w = top_word(r)
            f, info, top_ser = graph_value(qe, g)
            top = [b for b in g.blocks if b["mode"] == "string"][0]
            kap = complex(*info["kappa"])
            if w not in tops:
                tops[w] = (kap, top_ser)
            else:
                require(np.max(abs(tops[w][1].c - top_ser.c)) == 0.0, "flavour copies give different top tensors")
            graphs[row["id"]] = {"name": r["name"], "word": w, "weight": r["weight"],
                                 "closed_flavour": [abs(f_["pdg"]) for f_ in r["fermions"] if not f_["external"]],
                                 **info, **projections(f)}
            total = total + f
        t_native = time.perf_counter() - t1
        # oracle: analytic Pi x M1 (the same top tensors, independent light side and colour)
        t2 = time.perf_counter()
        PI = pi_series(qe.s, mu2)
        M1, per_word = one_loop_current(qe, tops)
        nflav = len({tuple(gr["closed_flavour"]) for gr in graphs.values()})
        oracle = PI * M1 * nflav
        t_oracle = time.perf_counter() - t2
        # per-word oracle (graph-by-graph) and kernel-sum route equality
        diffs = {}
        for gid, gr in graphs.items():
            o = PI * per_word[gr["word"]]
            fr = np.array(gr["complex_raw"])
            oc = np.array([[o.coef(kk).real, o.coef(kk).imag] for kk in ORDERS])
            diffs[gid] = float(np.max(np.abs(fr - oc)) / max(1e-300, np.max(np.abs(oc))))
        doc["scales"][repr(mu2)] = {
            "mu2_GeV2": mu2, "born_colour_summed": qe.born_sum, "s_GeV2": qe.s,
            "graphs": graphs, "total_native": projections(total), "total_oracle_PixM1": projections(oracle),
            "one_loop_current_sum_BstarM1": projections(M1, loops=1),
            "one_loop_current_per_word": {w: projections(v, loops=1) for w, v in per_word.items()},
            "Pi_series": [[float(PI.coef(kk).real), float(PI.coef(kk).imag)] for kk in range(-1, 4)],
            "per_graph_native_minus_oracle_over_max": diffs,
            "closed_flavours": nflav,
            "seconds": {"native_graphwise": t_native, "oracle": t_oracle}}
        print(json.dumps({"mu2": mu2, "born": qe.born_sum, "native_2Re": projections(total)["two_re_raw"],
                          "oracle_2Re": projections(oracle)["two_re_raw"], "max_graph_diff": max(diffs.values()),
                          "native_s": t_native}), flush=True)
    if shared_kc is not None:
        doc["kernel_integration_seconds"] = {"wall": sum(shared_kc.native.timing.values()), "cpu": sum(shared_kc.native.cpu.values())}
        doc["kernel_families"] = len(shared_kc.families)
        if a.save_kernels:
            from inventory import write as w_
            require(not a.save_kernels.exists(), "fresh kernel path")
            w_(a.save_kernels, {"schema": "gg-top-current-weights-v1", "event": event(pt), "quadrature": k,
                                "scope": "qq-top-current-kernels-only", "families": shared_kc.families})
    doc["seconds"] = {"load_and_prepare": t_prep, "total_wall": time.perf_counter() - T0,
                      "total_cpu": time.process_time() - C0}
    from inventory import write
    write(a.out, doc)


if __name__ == "__main__":
    main()
