"""q qbar -> t tbar H, n_l^1 n_h^0: the twelve one-particle-reducible partners of the s-channel light
bubble (per unit n_l), graph by graph on the native routes.

  D094, D102  incoming q qbar g vertex, one loop, Abelian      (chain Vq1-A  | Bq | T0)
  D030, D035  incoming q qbar g vertex, one loop, g g g        (chain Vq1-NA | Bq | T0)
  D012, D013, D015, D016  gluon bubble and light bubble on the s-channel gluon (both orders)
  D000, D001, D002, D003  ghost bubble and light bubble on the s-channel gluon (both orders)

Route ("native"): routes.Graph of benchmarks/gg-factorized-top-current cuts each native route at
its tree gluons; every block is evaluated by engine.Evaluator.block_series (HV numerator reduction,
exact massless Feynman-parameter kernels, eps-circle Laurent extraction).  This file adds (i) the
incoming light quark string with a loop (spinor chain vbar(p2) ... u(p1), walked against the
particle flow), (ii) chained cut networks, and (iii) its own SU(3) network for q qbar routes.
Lorentz rules are those of routes.py (Peskin-Schroeder, g_s = 1); the native weight carries the
closed-loop signs and 1/AutG.  The graph value is weight * sum_h <B_h|C_G> * (-i) * amplitude_h,
i.e. sum_{h,c} B^* M_G, with B the q qbar octet Born of qq_bridge.QQEvent.

  python -B partners.py --routes ONE_OR_FIVE.json --census census/census-partners.json \
      [--point archived|PATH] [--five] --out runs/X.json
"""
import argparse
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GG = ROOT / "benchmarks" / "gg-factorized-top-current"
PRIOR = HERE  # vendored qq_bridge.py (frozen copy of the eleven-graph producer module; see provenance.json)
sys.path.insert(0, str(GG))
sys.path.insert(0, str(PRIOR))

import numpy as np  # noqa: E402

import engine  # noqa: E402
import kin  # noqa: E402
import oneloop as ol  # noqa: E402
import routes  # noqa: E402
from generate import event, load_point  # noqa: E402
from inventory import LIGHT, read, require  # noqa: E402
import qq_bridge as QB  # noqa: E402  (QQEvent, quark_states, octet, register_light_vertices, projections)

GHOST = routes.GHOST
ORDERS = QB.ORDERS


def is_gluon_edge(g, x):
    return not isinstance(x, tuple) and g.E[x]["pdg"] == 21


class QQGraph(routes.Graph):
    """routes.Graph for q qbar routes: ext 'g1' is the incoming quark, 'g2' the incoming antiquark."""

    def __init__(self, route, momenta, mt):
        super().__init__(route, momenta, mt)
        for b in self.blocks:
            b["light_string"] = False
            if "g1" in b["exts"]:
                require("g2" in b["exts"], f"{self.name}: q and qbar in different blocks")
                if b["edges"]:
                    b["mode"] = "string"
                    b["light_string"] = True
                else:
                    b["mode"] = "bare"

    def _fermion_string(self, blk, lv, dens):
        if not blk.get("light_string"):
            return super()._fermion_string(blk, lv, dens)
        fedges = [e for e in blk["edges"] if abs(self.E[e]["pdg"]) in LIGHT]
        into = {}
        for e in fedges:
            tail, head, s = self._particle(e)
            require(head not in into, "branching light line")
            into[head] = e
        els, const = [], 1.0 + 0j

        def vertex_factor(v):
            require(self.vk[v] == "qqg", f"{self.name}: light-line vertex {v} is {self.vk[v]}")
            gl = [x for x in self.inc[v] if is_gluon_edge(self, x)]
            require(len(gl) == 1, f"{self.name}: vertex {v} gluons {gl}")
            return [("M", 1j * kin.ONE), ("G", self.lab(gl[0], v))]

        # vbar(p2) [vertex at qbar] S ... S [vertex at q] u(p1): start where the particle line leaves
        v = self.ext["g2"]
        seen = 0
        while True:
            els += vertex_factor(v)
            if v == self.ext["g1"]:
                break
            e = into[v]
            tail, head, s = self._particle(e)
            a, vv = self.ve(e, s, lv)
            const *= 1j
            els.append(("P", (a, vv), 0.0))
            dens.append((a, vv, 0.0))
            v = tail
            seen += 1
            require(seen <= len(fedges), "light walk did not reach the quark leg")
        require(seen == len(fedges), "light string misses an edge")
        return els, const

    def colour_qq(self):
        """SU(3) tensor C[i, j, k, l] (q, qbar, t, tbar) of the whole graph from the route."""
        letters = iter("abcdefghmnopqrsuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
        L = {e["edge"]: next(letters) for e in self.route["edges"]}
        ext = {"g1": "i", "g2": "j", "t": "k", "tbar": "l"}
        ops, subs = [], []
        for v, k in self.vk.items():
            items = self.inc[v]
            if k in ("ttg", "qqg", "ttH"):
                out_ = in_ = None
                ferm = []
                for x in items:
                    if isinstance(x, tuple):
                        if x[1] in ("g1", "tbar"):
                            in_ = ext[x[1]]          # particle flows into the vertex
                            ferm.append(x)
                        elif x[1] in ("g2", "t"):
                            out_ = ext[x[1]]         # particle flows out of the vertex
                            ferm.append(x)
                    elif abs(self.E[x]["pdg"]) == 6 or abs(self.E[x]["pdg"]) in LIGHT:
                        tail, head, s = self._particle(x)
                        if tail == v:
                            out_ = L[x]
                        else:
                            in_ = L[x]
                        ferm.append(x)
                require(len(ferm) == 2 and out_ and in_, f"{self.name}: fermion legs at {v}")
                if k == "ttH":
                    ops.append(np.eye(3, dtype=complex))
                    subs.append(out_ + in_)
                else:
                    gl = [x for x in items if is_gluon_edge(self, x)]
                    require(len(gl) == 1, f"{self.name}: gluon at {v}")
                    ops.append(kin.TG)
                    subs.append(L[gl[0]] + out_ + in_)
            elif k == "ggg":
                legs = [x for x in items if is_gluon_edge(self, x)]
                require(len(legs) == 3, "ggg legs")
                ops.append(kin.FABC.astype(complex))
                subs.append("".join(L[x] for x in legs))
            elif k == "ghost":
                gh = [x for x in items if not isinstance(x, tuple) and self.E[x]["pdg"] == GHOST]
                gl = [x for x in items if is_gluon_edge(self, x)]
                out = [x for x in gh if self.E[x]["source"] == v][0]
                inn = [x for x in gh if self.E[x]["target"] == v][0]
                ops.append(kin.FABC.astype(complex))
                subs.append(L[out] + L[gl[0]] + L[inn])
            else:
                raise NotImplementedError(k)
        return np.einsum(",".join(subs) + "->ijkl", *ops, optimize=True)


def block_kind(g, b):
    if b["mode"] == "bare":
        return "Vq0"
    if b.get("light_string"):
        return "Vq1-NA" if any(g.vk[v] == "ggg" for v in b["vertices"]) else "Vq1-A"
    if "t" in b["exts"]:
        return "T0" if b["loopvar"] is None else "T1"
    pd = {abs(g.E[e]["pdg"]) for e in b["edges"]}
    if pd <= LIGHT:
        return "Bq"
    if pd == {21}:
        return "Bg"
    if pd == {GHOST}:
        return "Bgh"
    return "B?"


def graph_value(qe, g, keep_blocks=None, current_override=None, colour_override=None):
    """current_override(kind, J, q) may replace an external current (controls only)."""
    ev = qe.ev
    kinds = {id(b): block_kind(g, b) for b in g.blocks}
    t0 = time.perf_counter()
    sers, infos = {}, {}
    for b in g.blocks:
        if b["mode"] == "bare":
            continue
        ser, info = ev.block_series(g, b, {})
        sers[id(b)] = ser
        infos[kinds[id(b)]] = str(info.get("family"))
        if keep_blocks is not None:
            keep_blocks.setdefault(kinds[id(b)], []).append((b, ser))
    t_blocks = time.perf_counter() - t0
    cuts = {}
    for c in g.cut:
        k = sum(ci * p for ci, p in zip(g.E[c]["coeff"][2:], g.mom[:4]))
        cuts[c] = -1j / kin.mdot(k, k)
    C = g.colour_qq() if colour_override is None else colour_override(g)
    O = QB.octet()
    qv = np.asarray(qe.pt["momenta"][0] + qe.pt["momenta"][1], dtype=complex)
    ov = (lambda kd, J: J) if current_override is None else (lambda kd, J: current_override(kd, J, qv))
    total = ol.Ser.const(0.0)
    for x in qe.hel:
        u, vb, Qu, Ql = QB.quark_states(qe.pt, x["h"])
        st = x["st"]
        net = []
        for b in g.blocks:
            kd = kinds[id(b)]
            if kd == "Vq0":
                net.append((b["opens"], ol.Ser.const(ov("Vq0", Ql))))
            elif kd.startswith("Vq1"):
                net.append((b["opens"], ol.Ser(np.einsum("i,k...ij,j->k...", vb, sers[id(b)].c, u))))
            elif kd in ("T0", "T1"):
                net.append((b["opens"], ol.Ser(ov(kd, np.einsum("i,k...ij,j->k...", st["ubar"], sers[id(b)].c, st["v"])))))
            else:
                net.append((b["opens"], sers[id(b)]))
        amp = engine.contract_network(net, cuts)
        total = total + amp * (kin.cdot(x["B"], C) * QB.relative_weight(g) * (-1j))
    kappa = complex(np.einsum("ijkl,ijkl->", np.conj(O), C) / np.einsum("ijkl,ijkl->", np.conj(O), O))
    resid = float(np.max(np.abs(C - kappa * O)))
    return total, {"blocks": [kinds[id(b)] for b in g.blocks], "families": infos,
                   "colour_over_octet": [kappa.real, kappa.imag], "colour_residual": resid,
                   "block_seconds": t_blocks}


def bubble_decomposition(pt, keep, graphs):
    """Fit each bubble block (lower indices) as A g_{mu nu} + B q_mu q_nu order by order, report the
    fit residual and q^mu Pi_{mu nu}; combine gluon and ghost with their graph-level colour x weight."""
    q = np.asarray(pt["momenta"][0] + pt["momenta"][1], dtype=float)
    G = np.diag([1.0, -1, -1, -1])
    ql = G @ q
    basis = np.stack([G.ravel(), np.outer(ql, ql).ravel()], axis=1).astype(complex)
    out = {}
    for kd in ("Bq", "Bg", "Bgh"):
        if kd not in keep:
            continue
        b, ser = keep[kd][0]
        A, B, res, qpi = {}, {}, 0.0, 0.0
        gnorm = float(np.max(np.abs(ser.c)[: 3 - ol.LO]))   # largest coefficient through eps^2
        for i, k in enumerate(range(ol.LO, ol.HI + 1)):
            P = ser.c[i]
            if not np.any(P):
                continue
            sol, *_ = np.linalg.lstsq(basis, P.ravel(), rcond=None)
            A[k], B[k] = complex(sol[0]), complex(sol[1])
            if k > 2:
                continue
            res = max(res, float(np.max(np.abs(basis @ sol - P.ravel())) / gnorm))
            qpi = max(qpi, float(np.max(np.abs(np.einsum("m,mn->n", q, P))) / (gnorm * np.max(np.abs(q)))))
        out[kd] = {"A": {str(k): [v.real, v.imag] for k, v in A.items()},
                   "B": {str(k): [v.real, v.imag] for k, v in B.items()},
                   "fit_residual_rel_through_eps2": res, "q_Pi_rel_through_eps2": qpi}
    # physical gluon + ghost combination: graph colour (over octet) x native weight, same chain order
    if "Bg" in out and "Bgh" in out:
        def factor(kind):
            for gid, gr in graphs.items():
                if gr["blocks"] == ["Vq0"] + [kind] + ["Bq", "T0"] or kind in gr["blocks"]:
                    return complex(*gr["colour_over_octet"]) * routes.weight_value(gr["weight"]), gr["name"]
        fg, ng = factor("Bg")
        fh, nh = factor("Bgh")
        s = float(q @ G @ q)
        worst = 0.0
        scale = max(abs(fg * complex(*v)) for kk, v in out["Bg"]["A"].items() if int(kk) <= 2)
        for k in out["Bg"]["A"]:
            if int(k) > 2:
                continue
            Ag, Bg = complex(*out["Bg"]["A"][k]), complex(*out["Bg"]["B"][k])
            Ah, Bh = complex(*out["Bgh"]["A"].get(k, [0, 0])), complex(*out["Bgh"]["B"].get(k, [0, 0]))
            At, Bt = fg * Ag + fh * Ah, fg * Bg + fh * Bh
            worst = max(worst, abs(At + Bt * s) / scale)
        out["gluon_plus_ghost"] = {"factors": {ng: [fg.real, fg.imag], nh: [fh.real, fh.imag]},
                                   "max_|A+Bs|_over_max|A|_through_eps2": worst}
    return out


def born_diagram_index(g):
    """0: Higgs next to t (order H,G), 1: Higgs next to tbar (order G,H)."""
    return 0 if g.ext["H"] == g.ext["t"] else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--point", default="archived")
    ap.add_argument("--routes", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--five", action="store_true", help="evaluate the 60 five-flavour copies")
    ap.add_argument("--mu2", type=float, action="append")
    ap.add_argument("--transversality", action="store_true", help="also record q_mu Pi^{mu nu} of bubble blocks")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    require(not a.out.exists(), "fresh output path")
    T0, C0 = time.perf_counter(), time.process_time()
    pt = load_point(a.point)
    R = {r["id"]: r for r in read(a.routes)["routes"]}
    lv = QB.register_light_vertices(R.values())
    cen = read(a.census)
    if a.five:
        ids = [i for v in cen["partners_five_by_parent"].values() for (_, i, _) in v]
    else:
        ids = list(cen["partners_one"])
    require(len(ids) == (60 if a.five else 12), "selection size")
    mu2s = a.mu2 or [pt["mt"] ** 2, 1.0]
    doc = {"schema": "qqbar-bridge-partners-native/1", "event": event(pt),
           "routes_sha256": hashlib.sha256(gzip.open(a.routes).read() if a.routes.suffix == ".gz" else a.routes.read_bytes()).hexdigest(),
           "census_sha256": hashlib.sha256(a.census.read_bytes()).hexdigest(),
           "light_vertex_names": lv, "orders": ORDERS, "scales": {}}
    for mu2 in mu2s:
        t1 = time.perf_counter()
        qe = QB.QQEvent(pt, mu2, engine.KernelCache())
        graphs, total = {}, ol.Ser.const(0.0)
        keep = {} if a.transversality else None
        for gid in ids:
            r = R[gid]
            g = QQGraph(r, pt["momenta"], pt["mt"])
            f, info = graph_value(qe, g, keep)
            graphs[gid] = {"name": r["name"], "weight": r["weight"], "born_diagram": born_diagram_index(g),
                           "closed_flavours": sorted(abs(x["pdg"]) for x in r["fermions"] if not x["external"]),
                           **info, **QB.projections(f)}
            total = total + f
        # per-Born-diagram overlaps sum_{h,c} B^* B_k (k = H-next-to-t, H-next-to-tbar)
        ov = [0j, 0j]
        for x in qe.hel:
            u, vb, Qu, Ql = QB.quark_states(pt, x["h"])
            for k, order in enumerate((("H", "G"), ("G", "H"))):
                Jk = kin.chain(pt, x["st"], order)
                Ak = -1j * kin.mdot(Qu, Jk) * (-1j / qe.s)
                ov[k] += np.conj(x["A0"]) * Ak * 2.0
        sc = {"mu2_GeV2": mu2, "s_GeV2": qe.s, "born_colour_summed": qe.born_sum,
              "born_overlap_per_diagram": [[z.real, z.imag] for z in ov],
              "graphs": graphs, "total": QB.projections(total),
              "seconds": {"graphwise_wall": time.perf_counter() - t1}}
        if keep is not None:
            sc["bubble_blocks"] = bubble_decomposition(pt, keep, graphs)
        doc["scales"][repr(mu2)] = sc
        print(json.dumps({"mu2": mu2, "born": qe.born_sum, "2Re": sc["total"]["two_re_raw"],
                          "2Im": sc["total"]["two_im_raw"], "s": sc["seconds"]}), flush=True)
    doc["seconds"] = {"total_wall": time.perf_counter() - T0, "total_cpu": time.process_time() - C0}
    from inventory import write
    write(a.out, doc)


if __name__ == "__main__":
    main()
