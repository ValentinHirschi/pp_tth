"""Assemble the physical 3 x 11 product, its fixed-sign Ward identity, and the MadLoop open-top projection."""
import argparse
import math
from pathlib import Path

import mpmath as mp
import numpy as np

import engine
import kin
import oneloop as ol
import routes
from generate import PhysicalKernels, event, load_point, projections
from inventory import read, require, select, write
from words import word


def dressed_colour(graph, top):
    """After integration the top colour tensor has exactly one adjoint and two fundamental indices."""
    C = graph.colour(block=top)
    kappa = np.einsum("cij,cji->", C, kin.TG)/4
    require(np.max(abs(C - kappa*kin.TG)) < 1e-12, "Unexpected open-current colour")
    return kappa


def light_current(ev, graph, top, kappa, polarizations=None):
    """Cut off the top block and keep all native tree-gluon propagators on the light side."""
    colour = 2*np.einsum("abij,cji->abc", graph.colour(), kin.TG)/kappa
    others = [b for b in graph.blocks if b is not top]
    cuts = {}
    for c in graph.cut:
        edge = graph.E[c]
        q = sum(ci*p for ci, p in zip(edge["coeff"][2:], graph.mom[:4]))
        cuts[c] = -1j/kin.mdot(q, q)
    vectors = {}
    for x in ev.hel:
        label = x["h"][:2]
        if label in vectors:
            continue
        pol = {"g1": x["st"]["e1"], "g2": x["st"]["e2"]} if polarizations is None else polarizations[label]
        light = [(b["opens"], ev.block_series(graph, b, pol)[0]) for b in others]
        vectors[label] = [engine.contract_network([(top["opens"], ol.Ser.const(axis))] + light, cuts)
                          for axis in np.eye(4)]
    return colour, vectors


def contract_grid(ev, graphs, tops, lights):
    rows = {}
    for (light_word, top_word), graph in graphs.items():
        kappa, tensor = tops[top_word]
        light_colour, light_vectors = lights[light_word]
        C = np.einsum("abc,cij->abij", light_colour, kappa*kin.TG)
        value = ol.Ser.const(0.)
        for x in ev.hel:
            J = np.einsum("i,knij,j->kn", x["st"]["ubar"], tensor.c, x["st"]["v"])
            L = light_vectors[x["h"][:2]]
            value = value + sum((ol.Ser(J[:,nu])*L[nu] for nu in range(4)), ol.Ser.const(0.)) * (
                kin.cdot(x["B"], C)*graph.weight*(-1j))
        rows[graph.id] = projections(value)
    return rows


def ward(ev, tops):
    """Predict q.J_bare = -i C_F d(eps) q.J_(S 1 S); the OS counterterm has the opposite insertion."""
    pt = ev.pt
    q = pt["momenta"][0] + pt["momenta"][1]
    m = pt["mt"]
    mct = np.array([sum(kin.mdot(q, kin.chain(pt, x["st"], order, inserts={0: lambda _: kin.ONE}))
                        for order in (("H", "G"), ("G", "H"))) for x in ev.hel])
    parts = {k: np.array([np.einsum("i,knij,j,n->k", x["st"]["ubar"], t.c, x["st"]["v"], q)
                          for x in ev.hel]) for k, (_,t) in tops.items()}
    ab = sum(a for k,a in parts.items() if "n" not in k)
    dressed = [tops[k][0]*a for k,a in parts.items()]
    full = sum(dressed)
    # d(e) = m/(16 pi^2) * (D-1)/(D-3) * Gamma(e) * (mu^2/m^2)^e.
    # Expand e*d, analytic at e=0. This fixes both the sign and the residue without a fit.
    with mp.workdps(45):
        coeffs = mp.taylor(lambda e: mp.mpf(m)/(16*mp.pi**2)*(3-2*e)/(1-2*e)*mp.gamma(1+e)*
                           mp.power(mp.mpf(ev.mu2)/(mp.mpf(m)**2), e), 0, 2)
    result = {}
    for k in (-1, 0, 1):
        i = k-ol.LO
        signed = -1j*float(coeffs[k+1])
        unit = signed*mct
        largest = max(np.max(abs(x[:, i])) for x in dressed)
        ab_scale = max(np.max(abs(a[:, i])) for word, a in parts.items() if "n" not in word)
        result[str(k)] = {
            "signed_bare_mass_insertion": [0., signed.imag],
            "largest_single_colour_dressed_abs": float(largest),
            "bare_plus_counterterm_over_largest": float(np.max(abs(full[:, i] - (4/3)*unit))/largest),
            "reversed_counterterm_over_largest": float(np.max(abs(full[:, i] + (4/3)*unit))/largest),
            "abelian_fixed_sign_over_largest_abelian": float(np.max(abs(ab[:, i] - unit))/ab_scale),
            "CA_remainder_over_largest": float(np.max(abs(full[:, i] - (4/3)*ab[:, i]))/largest)}
    return result


def quark_projection(ev, tops, axis="z"):
    """2 Re and 2 Im B*J for a single quark species, projected in the independently generated MadLoop convention."""
    pt = ev.pt
    from madloop_control import beam_momenta
    p1,p2 = map(np.asarray,beam_momenta(pt["momenta"],axis)[:2])
    q = p1+p2
    s = kin.mdot(q, q).real
    CFcolour = np.einsum("clk,cij->klij", kin.TG, kin.TG)
    pref = (-1j/s)*(-1j)
    top = sum(k*t.c for k,t in tops.values())
    # One loop in this projection. MadLoop extracts (4 pi)^eps/Gamma(1-eps), with mu_R=1 GeV.
    with mp.workdps(40):
        gamma = ol.Ser.from_coeffs(dict(enumerate(map(complex, mp.taylor(lambda e: mp.gamma(1-e), 0, 4)))))
    conv = gamma*ol.ser_exp(-math.log(ev.mu2))
    values = {}
    for x in ev.hel:
        h, st = x["h"], x["st"]
        u = kin.u_spinor(p1, 0., h[0])
        vb = kin.bar(kin._vplus(p2, h[1], kin.helicity_2spinor(p2, -h[1])))
        Q = np.array([vb @ (1j*g) @ u for g in kin.GAM])
        J0 = sum(kin.chain(pt, st, order) for order in (("H", "G"), ("G", "H")))
        B = kin.mdot(Q, J0)*pref*CFcolour
        born = np.vdot(B, B).real
        J1 = np.einsum("i,knij,j,n->k", st["ubar"], top, st["v"], Q)
        one = ol.Ser(J1*pref*np.vdot(B, CFcolour))*conv
        hel = "".join("+" if i == 1 else "-" for i in h)
        values[hel] = [float(born), *[[float(2*one.coef(k).real), float(2*one.coef(k).imag)] for k in (-2,-1,0)]]
    values["sum"] = [sum(row[0] for row in values.values()),
                     *[np.sum([r[k] for r in values.values()], axis=0).tolist() for k in range(1,4)]]
    return values


def run(pt, weights, basis, checks=False):
    k = weights["quadrature"]
    require(event(pt) == weights["event"], "Kernel event mismatch")
    require(weights["scope"] == "current", "Complete physical current required")
    kc = PhysicalKernels(k["N_box"], None, weights["families"])
    ev = engine.Evaluator(pt, weights["mu2_GeV2"], kc=kc, basis=basis)
    physical = {}
    R = routes.load_routes()
    for row in select():
        g = routes.Graph(R[row["id"]], pt["momenta"], pt["mt"])
        key = tuple(word(g.route).split(" x "))
        require(key not in physical, "Repeated light/top pair")
        physical[key] = g
    top_words = sorted({w for _,w in physical})
    light_words = sorted({w for w,_ in physical})
    require(len(top_words) == 11 and len(light_words) == 3, "Incomplete 3 x 11 current")
    tops = {}
    for w in top_words:
        g = physical["B", w]
        b, = [b for b in g.blocks if b["mode"] == "string"]
        tops[w] = dressed_colour(g, b), ev.block_series(g, b, {})[0]
    lights = {}
    for w in light_words:
        g = physical[w, top_words[0]]
        b, = [b for b in g.blocks if b["mode"] == "string"]
        lights[w] = light_current(ev, g, b, dressed_colour(g, b))
    result = {"event": weights["event"], "mu2_GeV2": ev.mu2, "basis": basis, "quadrature": k,
            "top_colour": {k: [v[0].real, v[0].imag] for k,v in tops.items()}, "graphs": contract_grid(ev, physical, tops, lights),
            "ward": ward(ev, tops), "quark_madloop_projection": quark_projection(ev, tops)}
    if checks:
        from ward_external import hard_ward, light_transversality
        result["external"] = {"hard_ward":hard_ward(ev,physical,tops),"light_transversality":light_transversality(ev,lights),
            "quark_axes":{axis:quark_projection(ev,tops,axis) for axis in ("x","y")}}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", required=True, help="archived, le4, q5zr, or a physical event JSON file")
    parser.add_argument("--kernels", type=Path, required=True)
    parser.add_argument("--basis", choices=("helicity", "helicity_ref_top", "linear"), default="helicity")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Use a fresh output path")
    write(args.out, run(load_point(args.point), read(args.kernels), args.basis))
