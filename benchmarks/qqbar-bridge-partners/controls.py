"""Falsification and invariance controls for the twelve s-channel light-bubble partners.

Oracle = the unmutated native graph values (runs/<event>-one.json).  A mutation is "detected" when the
relative change of the total (or of the targeted graph) exceeds 1e-6 at some order eps^-3..eps^0.

Native-level (partners.py machinery, archived event or as given, mu = m_t):
  N1 light string walked from the quark end (wrong spinor order)           must change D094/D030
  N2 ghost loop orientation reversed in the route (arrow flipped)          must NOT change D000 (invariance)
  N3 ghost colour vertex f -> -f                                           must change D000-D003
  N4 top current replaced by q_mu (longitudinal)                           every graph must vanish
  N5 bare incoming current Q -> Q + 3.7 q                                  Vq0 graphs must not change
Analytic-level (analytic.py factors, compared with the native totals):
  A0 unmutated analytic                                                    must agree
  A1 light-loop sign reversed         A2 wrong time-like branch (-s+i0)^-eps
  A3 ghost partners omitted           A4 gluon-bubble symmetry factor 1 instead of 1/2
  A5 four-dimensional rational prefactors (D -> 4, 3+2eps -> 3)
  A6 one-loop factors truncated at eps^0 before multiplying (drops Pi_-1 x X^(1) and X_-1 x Pi^(1) ...)
  A7 Abelian colour C_F instead of C_F - C_A/2      A8 g g g vertex sign reversed
  A9 Born-diagram assignment swapped (k <-> 1-k): graph check must fail, subgroup sums unchanged
  python -B controls.py --point archived|PATH --native runs/X-one.json --out runs/controls-X.json
"""
import argparse
import copy
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import partners as PN  # noqa: E402
import analytic as AN  # noqa: E402
from partners import QB, engine, kin, ol, read  # noqa: E402

ORD = list(range(-4, 1))


def series_of(gr):
    return np.array([complex(a, b) for a, b in zip(gr["two_re_raw"], gr["two_im_raw"])])[:len(ORD)]


def rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)[1:]) / np.max(np.abs(b)[1:]))


def native_controls(pt, mu2, R, ids):
    qe = QB.QQEvent(pt, mu2, engine.KernelCache())
    base = {}
    for gid in ids:
        g = PN.QQGraph(R[gid], pt["momenta"], pt["mt"])
        f, _ = PN.graph_value(qe, g)
        base[R[gid]["name"]] = (gid, f)
    out = {}

    def coeffs(f):
        return np.array([f.coef(k) for k in ORD])

    # N1: wrong walk direction of the light string
    orig = PN.QQGraph._fermion_string

    def walk_from_quark(self, blk, lv, dens):
        if not blk.get("light_string"):
            return orig(self, blk, lv, dens)
        fedges = [e for e in blk["edges"] if abs(self.E[e]["pdg"]) in PN.LIGHT]
        outof = {}
        for e in fedges:
            tail, head, s = self._particle(e)
            outof[tail] = e
        els, const, v = [], 1.0 + 0j, self.ext["g1"]   # wrong: start at the quark end
        while True:
            gl = [x for x in self.inc[v] if PN.is_gluon_edge(self, x)]
            els += [("M", 1j * kin.ONE), ("G", self.lab(gl[0], v))]
            if v == self.ext["g2"]:
                break
            e = outof[v]
            tail, head, s = self._particle(e)
            a, vv = self.ve(e, s, lv)
            const *= 1j
            els.append(("P", (a, vv), 0.0))
            dens.append((a, vv, 0.0))
            v = head
        return els, const

    PN.QQGraph._fermion_string = walk_from_quark
    try:
        for nm in ("D094", "D030"):
            gid, f0 = base[nm]
            f, _ = PN.graph_value(qe, PN.QQGraph(R[gid], pt["momenta"], pt["mt"]))
            out[f"N1_wrong_walk_{nm}"] = rel(coeffs(f), coeffs(f0))
    finally:
        PN.QQGraph._fermion_string = orig
    # N2: reversed ghost arrow (route-level), expected invariant
    for nm in ("D000", "D002"):
        gid, f0 = base[nm]
        r = copy.deepcopy(R[gid])
        for e in r["edges"]:
            if e["pdg"] == PN.GHOST:
                e["source"], e["target"] = e["target"], e["source"]
                e["coeff"] = [-c for c in e["coeff"]]
        f, _ = PN.graph_value(qe, PN.QQGraph(r, pt["momenta"], pt["mt"]))
        out[f"N2_reversed_ghost_arrow_{nm}_invariance"] = rel(coeffs(f), coeffs(f0))
    # N3: ghost colour sign
    gid, f0 = base["D000"]
    g = PN.QQGraph(R[gid], pt["momenta"], pt["mt"])
    f, _ = PN.graph_value(qe, g, colour_override=lambda gg: -gg.colour_qq())
    out["N3_ghost_colour_sign_D000"] = rel(coeffs(f), coeffs(f0))
    # N4: longitudinal top current; N5: Q + c q
    worst4, worst5 = 0.0, 0.0
    for nm, (gid, f0) in base.items():
        g = PN.QQGraph(R[gid], pt["momenta"], pt["mt"])

        def longit(kd, J, q):
            if kd == "T0":
                Jn = np.zeros_like(J)
                Jn[0 - ol.LO] = (q * np.array([1, -1, -1, -1])) * np.max(np.abs(J))
                return Jn
            return J
        f, _ = PN.graph_value(qe, g, current_override=longit)
        worst4 = max(worst4, float(np.max(np.abs(coeffs(f))[1:]) / np.max(np.abs(coeffs(f0))[1:])))
        if "Vq0" in [PN.block_kind(g, b) for b in g.blocks]:
            def shift(kd, J, q):
                if kd == "Vq0":
                    return J + 3.7 * (q * np.array([1, -1, -1, -1])) * np.max(np.abs(J)) / np.max(np.abs(q))
                return J
            f, _ = PN.graph_value(qe, g, current_override=shift)
            worst5 = max(worst5, rel(coeffs(f), coeffs(f0)))
    out["N4_longitudinal_top_current_over_physical"] = worst4
    out["N5_incoming_current_plus_c_q_rel_change"] = worst5
    return out


def analytic_controls(e, mu2, native):
    b0, b1, s = AN.born_overlaps(e)
    ov = (b0, b1)
    names = {v["name"]: k for k, v in native["graphs"].items()}

    def total(F, swap=False, trunc=False):
        tot = np.zeros(len(ORD), dtype=complex)
        per = {}
        for g, (key, k) in AN.GRAPHS.items():
            if trunc:
                pq = AN.laurent(F["pi_q"], -1, 0)
                x = AN.laurent(F[key], -2, 0)
                ser = {o: sum(pq[i] * x[o - i] for i in pq if (o - i) in x) for o in ORD}
            else:
                ser = AN.laurent(lambda z: F["pi_q"](z) * F[key](z), ORD[0], ORD[-1])
            kk = (1 - k) if (swap and key in ("F_A", "F_NA")) else k
            vals = np.array([complex(2 * ser[o] * mp.mpc(ov[kk].real, ov[kk].imag)) for o in ORD])
            per[g] = vals
            tot += vals
        return tot, per

    nat = series_of(native["total"])
    natg = {g: series_of(native["graphs"][names[g]]) for g in AN.GRAPHS}
    base = AN.factors(mp.mpf(s), mp.mpf(mu2))
    res = {}
    t0, p0 = total(base)
    res["A0_unmutated_vs_native"] = rel(t0, nat)
    res["A0_max_graph_vs_native"] = max(rel(p0[g], natg[g]) for g in AN.GRAPHS)

    def variant(**chg):
        F = dict(base)
        F.update(chg)
        return F
    CF, CA, TF = AN.CF, AN.CA, AN.TF

    def ms(z, branch=+1):
        return mp.power(s, -z) * mp.expj(branch * mp.pi * z) * mp.power(mu2, z) / (16 * mp.pi ** 2)

    def rG(z):
        return mp.gamma(1 + z) * mp.gamma(1 - z) ** 2 / mp.gamma(1 - 2 * z)
    res["A1_light_loop_sign"] = rel(total(variant(pi_q=lambda z: -base["pi_q"](z)))[0], nat)
    wB0 = lambda z: rG(z) / (z * (1 - 2 * z)) * ms(z, -1)
    wC0 = lambda z: rG(z) / z ** 2 * ms(z, -1)
    res["A2_wrong_timelike_branch"] = rel(total({
        "pi_q": lambda z: -TF * 2 * (2 - 2 * z) / (3 - 2 * z) * wB0(z),
        "pi_gl": lambda z: CA * (6 * (4 - 2 * z) - 5) / (4 * (3 - 2 * z)) * wB0(z),
        "pi_gh": lambda z: CA / (4 * (3 - 2 * z)) * wB0(z),
        "F_A": lambda z: (CF - CA / 2) * (-2 * wC0(z) - (3 + 2 * z) * wB0(z)),
        "F_NA": lambda z: -(CA / 2) * wB0(z)})[0], nat)
    res["A3_ghosts_omitted"] = rel(total(variant(pi_gh=lambda z: 0 * z))[0], nat)
    res["A4_gluon_symmetry_factor_1"] = rel(total(variant(pi_gl=lambda z: 2 * base["pi_gl"](z)))[0], nat)
    B0 = lambda z: rG(z) / (z * (1 - 2 * z)) * ms(z)
    C0 = lambda z: rG(z) / z ** 2 * ms(z)
    res["A5_four_dim_prefactors"] = rel(total({
        "pi_q": lambda z: -TF * 4 / 3 * B0(z), "pi_gl": lambda z: CA * 19 / 12 * B0(z),
        "pi_gh": lambda z: CA / 12 * B0(z), "F_A": lambda z: (CF - CA / 2) * (-2 * C0(z) - 3 * B0(z)),
        "F_NA": lambda z: -(CA / 2) * B0(z)})[0], nat)
    res["A6_one_loop_factors_truncated_at_eps0"] = rel(total(base, trunc=True)[0], nat)
    res["A7_abelian_colour_CF"] = rel(total(variant(F_A=lambda z: base["F_A"](z) * CF / (CF - CA / 2)))[0], nat)
    res["A8_ggg_vertex_sign"] = rel(total(variant(F_NA=lambda z: -base["F_NA"](z)))[0], nat)
    ts, ps = total(base, swap=True)
    res["A9_swapped_born_assignment_graph_check"] = max(rel(ps[g], natg[g]) for g in ("D094", "D030"))
    res["A9_swapped_born_assignment_sum_check"] = rel(ts, nat)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--point", default="archived")
    ap.add_argument("--routes", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--native", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    t0 = time.perf_counter()
    mp.mp.dps = 40
    pt = PN.load_point(a.point)
    R = {r["id"]: r for r in read(a.routes)["routes"]}
    QB.register_light_vertices(R.values())
    ids = read(a.census)["partners_one"]
    nat = read(a.native)
    mu2 = pt["mt"] ** 2
    sc = nat["scales"][repr(mu2)]
    ev = AN.load_events()["archived" if a.point == "archived" else "authors1tev"]
    res = {"point": a.point, "mu2": mu2, "native": native_controls(pt, mu2, R, ids), "analytic": analytic_controls(ev, mu2, sc)}
    # directed-ID integrity
    cen = read(a.census)
    five = [i for v in cen["partners_five_by_parent"].values() for (_, i, _) in v]
    res["ids"] = {"one_unique": len(set(ids)) == len(ids) == 12, "five_unique": len(set(five)) == len(five) == 60,
                  "five_flavours_per_parent": sorted({tuple(sorted(f for f, _, _ in v)) for v in cen["partners_five_by_parent"].values()})}
    n, an = res["native"], res["analytic"]
    res["verdicts"] = {
        "N1_wrong_walk_detected": min(n["N1_wrong_walk_D094"], n["N1_wrong_walk_D030"]) > 1e-6,
        "N2_ghost_arrow_invariant": max(n["N2_reversed_ghost_arrow_D000_invariance"], n["N2_reversed_ghost_arrow_D002_invariance"]) < 1e-12,
        "N3_ghost_colour_detected": n["N3_ghost_colour_sign_D000"] > 1e-6,
        "N4_longitudinal_vanishes": n["N4_longitudinal_top_current_over_physical"] < 1e-12,
        "N5_Q_plus_cq_invariant": n["N5_incoming_current_plus_c_q_rel_change"] < 1e-12,
        "A0_analytic_agrees": an["A0_unmutated_vs_native"] < 1e-9,
        **{k + "_detected": v > 1e-6 for k, v in an.items() if k[:2] in ("A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8") },
        "A9_graph_check_detects_swap": an["A9_swapped_born_assignment_graph_check"] > 1e-6,
        "A9_sum_blind_to_swap": an["A9_swapped_born_assignment_sum_check"] < 1e-9,
        "ids_ok": res["ids"]["one_unique"] and res["ids"]["five_unique"] and res["ids"]["five_flavours_per_parent"] == [(1, 2, 3, 4, 5)],
    }
    res["all_pass"] = all(res["verdicts"].values())
    res["seconds"] = time.perf_counter() - t0
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["native"], indent=0))
    print(json.dumps(res["analytic"], indent=0))
    print(json.dumps(res["verdicts"]), "ALL PASS" if res["all_pass"] else "FAILURES")


if __name__ == "__main__":
    main()
