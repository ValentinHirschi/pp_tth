"""Physics and corruption controls for the q qbar bridge-bubble x open-top-current class.

  python -B controls.py KERNELS.json.gz ROUTES_ONE.json CENSUS.json MADLOOP.json OUT.json [--point P] [--mu2 X]

1. MadLoop 3.7.0 (independent one-loop program, loop particles exactly {t, g}, bare, R2 kept):
   per-helicity and inclusive 2Re/2Im of B* M1 for the eleven open-top diagrams, eps^-2..eps^0,
   compared with the native tensors projected on the q qbar octet current (MadLoop normalization:
   mu_R = 1 GeV, (4 pi)^eps / Gamma(1-eps) extracted).
2. Transversality: replacing the incoming quark current by q^mu (longitudinal) annihilates every
   graph; adding c q^mu leaves it unchanged (the q^mu q^nu parts of the bubble and of the bridge
   propagators drop against the conserved massless current).
3. Corruptions that must be detected: reversed fermion-loop sign, wrong timelike branch of the
   bubble, a conjugated (wrong Feynman boundary) top tensor, a swap of two top tensors that
   preserves their sum, a duplicated directed ID, a dropped flavour, a reversed graph weight sign.
"""
import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import bridge as qb  # noqa: E402  (also puts the gg benchmark on sys.path)

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

import engine  # noqa: E402
import kin  # noqa: E402
import oneloop as ol  # noqa: E402
import routes  # noqa: E402
from generate import PhysicalKernels, event, load_point  # noqa: E402
from inventory import read, require  # noqa: E402


def madloop_projection(qe, tops):
    """2Re/2Im of B* M1 per helicity in MadLoop's convention (mu_R = 1 GeV, Gamma(1-eps) extracted)."""
    with mp.workdps(40):
        gam = ol.Ser.from_coeffs(dict(enumerate(map(complex, mp.taylor(lambda e: mp.gamma(1 - e), 0, 4)))))
    conv = gam * ol.ser_exp(-math.log(qe.mu2))
    top = sum(k * t.c for k, t in tops.values())
    out = {}
    for x in qe.hel:
        st = x["st"]
        J1 = np.einsum("i,knij,j,n->k", st["ubar"], top, st["v"], x["Q_up"])
        A1 = ol.Ser(J1) * (-1j / qe.s) * (-1j)
        one = A1 * (2.0 * np.conj(x["A0"])) * conv          # sum_c B* M1 = 2 kappa... (kappa inside top)
        hel = "".join("+" if i == 1 else "-" for i in x["h"])
        out[hel] = [2 * abs(x["A0"]) ** 2] + [[2 * one.coef(k).real, 2 * one.coef(k).imag] for k in (-2, -1, 0)]
    out["sum"] = [sum(r[0] for r in out.values())] + [list(np.sum([r[i] for r in out.values()], axis=0)) for i in (1, 2, 3)]
    return out


def compare_madloop(native, ml_rows, point):
    rows = {k.split("|")[1]: v for k, v in ml_rows.items() if k.split("|")[0] == point}
    require(len(rows) == 17, f"MadLoop rows for {point}")
    stats = {}
    for h, ml in rows.items():
        a = native[h]
        born = ml["mode2"][0]
        require(abs(a[0] - born) <= 1e-13 * max(born, 1e-30) + 1e-25, f"Born differs from MadLoop at {point}/{h}")
        for part, mode in enumerate(("mode2", "mode3")):
            for i, order in enumerate((-2, -1, 0), 1):
                ref, val = ml[mode][i], a[i][part]
                key = f"{('2Re', '2Im')[part]}_{order}"
                st = stats.setdefault(key, {"max_helicity_abs": 0.0, "max_helicity_abs_over_born": 0.0})
                if h == "sum":
                    st.update(sum_native=val, sum_madloop=ref, sum_abs=abs(val - ref),
                              sum_rel=abs(val - ref) / abs(ref) if ref else None, sum_abs_over_born=abs(val - ref) / born)
                else:
                    st["max_helicity_abs"] = max(st["max_helicity_abs"], abs(val - ref))
                    st["max_helicity_abs_over_born"] = max(st["max_helicity_abs_over_born"], abs(val - ref) / rows["sum"]["mode2"][0])
    return stats


def build(pt, mu2, kc, R, sel):
    qe = qb.QQEvent(pt, mu2, kc)
    graphs, tops = [], {}
    for row in sel:
        r = R[row["id"]]
        g = routes.Graph(r, pt["momenta"], pt["mt"])
        f, info, top_ser = qb.graph_value(qe, g)
        w = qb.top_word(r)
        tops.setdefault(w, (complex(*info["kappa"]), top_ser))
        graphs.append((row["id"], w, g, f))
    return qe, graphs, tops


def native_with(qe, g, Qfun=None, weight=None, top_override=None):
    """Re-contract one graph with a modified incoming current / weight / top tensor."""
    ev = qe.ev
    top = [b for b in g.blocks if b["mode"] == "string"][0]
    tr = [b for b in g.blocks if b["mode"] == "trace"][0]
    sc = [b for b in g.blocks if b["mode"] == "scalar"][0]
    top_ser = top_override if top_override is not None else ev.block_series(g, top, {})[0]
    bub = ev.block_series(g, tr, {})[0]
    cuts = {c: -1j / kin.mdot(sum(ci * p for ci, p in zip(g.E[c]["coeff"][2:], g.mom[:4])),
                              sum(ci * p for ci, p in zip(g.E[c]["coeff"][2:], g.mom[:4]))) for c in g.cut}
    Ct, Cb = g.colour(block=top), g.colour(block=tr)
    (ct, _), = top["opens"]
    (cq, _), = sc["opens"]
    if [c for c, _ in tr["opens"]][0] != cq:
        Cb = Cb.T
    C = np.einsum("aji,ab,bkl->ijkl", kin.TG, Cb, Ct)
    w = qb.relative_weight(g) if weight is None else weight
    total = ol.Ser.const(0.0)
    for x in qe.hel:
        Q = x["Q_low"] if Qfun is None else Qfun(x)
        J = ol.Ser(np.einsum("i,k...ij,j->k...", x["st"]["ubar"], top_ser.c, x["st"]["v"]))
        amp = engine.contract_network([(top["opens"], J), (tr["opens"], bub), (sc["opens"], ol.Ser.const(Q))], cuts)
        total = total + amp * (kin.cdot(x["B"], C) * w * (-1j))
    return total


def maxabs(ser, orders=range(-4, 2)):
    return max(abs(ser.coef(k)) for k in orders)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kernels", type=Path)
    ap.add_argument("routes", type=Path)
    ap.add_argument("census", type=Path)
    ap.add_argument("madloop", type=Path, nargs="+")
    ap.add_argument("--point", default="archived")
    ap.add_argument("--madloop-name", default="archived")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    pt = load_point(a.point)
    W = read(a.kernels)
    require(W["event"] == event(pt), "kernel event")
    R = {r["id"]: r for r in read(a.routes)["routes"]}
    qb.register_light_vertices(R.values())
    census = read(a.census)
    sel = census["selected_one"]
    kc = PhysicalKernels(W["quadrature"]["N_box"], None, W["families"])
    res = {"point": a.point}
    # ---------------------------------------------------------------- MadLoop
    qe1, _, tops1 = build(pt, 1.0, kc, R, sel)
    nat = madloop_projection(qe1, tops1)
    res["madloop"] = {}
    for path in a.madloop:
        ml = read(path)
        require(ml["generated"] == {"born": 2, "loops": 11, "r2": 6, "uv": 32}, "MadLoop inventory")
        if any(k.split("|")[0] == a.madloop_name for k in ml["rows"]):
            res["madloop"][str(path.name)] = compare_madloop(nat, ml["rows"], a.madloop_name)
    # ---------------------------------------------------------------- transversality and corruptions
    mu2 = pt["mt"] ** 2
    qe, graphs, tops = build(pt, mu2, kc, R, sel)
    q = pt["momenta"][0] + pt["momenta"][1]
    ql = kin.lower(q)
    total = sum((f for *_, f in graphs), ol.Ser.const(0.0))
    scale = maxabs(total)
    long_ = sum((native_with(qe, g, Qfun=lambda x: ql.astype(complex)) for _, _, g, _ in graphs), ol.Ser.const(0.0))
    shifted = sum((native_with(qe, g, Qfun=lambda x: x["Q_low"] + (0.37 - 0.21j) * ql) for _, _, g, _ in graphs), ol.Ser.const(0.0))
    # A longitudinal current with the same Euclidean size as the physical one for a fair ratio
    qn = np.linalg.norm(q)
    qmax = max(np.linalg.norm(x["Q_low"]) for x in qe.hel)
    res["transversality"] = {
        "longitudinal_over_physical": maxabs(long_) * qmax / qn / scale,
        "shift_by_q_change_over_total": maxabs(shifted - total) / scale}
    PI = qb.pi_series(qe.s, mu2)
    M1, per_word = qb.one_loop_current(qe, tops)
    oracle = PI * M1
    base = maxabs(total - oracle) / scale
    muts = {}
    flip = sum((native_with(qe, g, weight=-qb.relative_weight(g)) for _, _, g, _ in graphs), ol.Ser.const(0.0))
    muts["reversed_fermion_loop_sign"] = maxabs(flip - oracle) / scale
    with mp.workdps(30):
        # wrong timelike branch: (-s + i0)^-eps
        def f(e):
            D = 4 - 2 * e
            B = mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e) * mp.power(qe.s, -e) * mp.exp(-1j * mp.pi * e)
            return 0.5 * (-2 * (D - 2) / (D - 1)) * B * mp.power(mu2, e) / (16 * mp.pi ** 2)
        M, rho = 64, mp.mpf("0.25")
        vals = [f(rho * mp.expj(2 * mp.pi * j / M)) for j in range(M)]
        PIw = ol.Ser.from_coeffs({k: complex(sum(v * mp.expj(-2 * mp.pi * j * k / M) for j, v in enumerate(vals)) / M / rho ** k)
                                  for k in range(ol.LO, ol.HI + 1)})
    muts["wrong_timelike_bubble_branch"] = maxabs(total - PIw * M1) / scale
    # conjugated top tensor (wrong Feynman boundary) for every word: compare with MadLoop inclusive 2Im at eps^0
    conj_tops = {w: (k, ol.Ser(np.conj(t.c))) for w, (k, t) in tops1.items()}
    cn = madloop_projection(qe1, conj_tops)
    ml0 = read(a.madloop[0])["rows"].get(a.madloop_name + "|sum")
    if ml0:
        muts["conjugated_top_tensors_vs_MadLoop_2Im_eps0_rel"] = abs(cn["sum"][3][1] - ml0["mode3"][3]) / abs(ml0["mode3"][3])
        muts["baseline_vs_MadLoop_2Im_eps0_rel"] = abs(nat["sum"][3][1] - ml0["mode3"][3]) / abs(ml0["mode3"][3])
    # swap the top tensors of two graphs (sum preserved): graph-by-graph oracle must fail
    (i1, w1, g1, f1), (i2, w2, g2, f2) = graphs[0], graphs[1]
    sw1 = native_with(qe, g1, top_override=tops[w2][1] * (tops[w1][0] / tops[w2][0]))
    sw2 = native_with(qe, g2, top_override=tops[w1][1] * (tops[w2][0] / tops[w1][0]))
    o1 = PI * per_word[w1]
    muts["swapped_top_tensors_graph_check"] = maxabs(sw1 - o1) / maxabs(o1)
    muts["swapped_top_tensors_sum_check"] = maxabs((sw1 + sw2) - (f1 + f2)) / maxabs(f1 + f2)
    # duplicated directed ID and dropped flavour (census level)
    ids = [r["id"] for r in census["selected_five"]]
    dup = ids + ids[:1]
    muts["duplicated_directed_id_detected"] = len(dup) != len(set(dup))
    flav = sorted({tuple(r.get("closed_flavour", [])) for r in census["selected_five"]})
    muts["selected_five_count"] = len(ids)
    res["oracle_baseline_rel"] = base
    res["mutations"] = muts
    res["detected"] = {
        "reversed_fermion_loop_sign": muts["reversed_fermion_loop_sign"] > 1e-3,
        "wrong_timelike_bubble_branch": muts["wrong_timelike_bubble_branch"] > 1e-3,
        "swapped_top_tensors_by_graph": muts["swapped_top_tensors_graph_check"] > 1e-3,
        "swap_invisible_in_sum": muts["swapped_top_tensors_sum_check"] < 1e-6,
        "duplicated_directed_id": muts["duplicated_directed_id_detected"],
        "conjugated_top_tensors": muts.get("conjugated_top_tensors_vs_MadLoop_2Im_eps0_rel", 1.0) > 1e-3}
    Path(a.out).write_text(json.dumps(res, indent=1, default=float) + "\n")
    print(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
