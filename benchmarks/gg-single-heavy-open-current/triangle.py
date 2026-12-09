"""Independent massive closed-top triangle vectors versus the native closed-vertex vectors (per helicity pair,
component and Laurent order). Shares only the native momentum routing / fermion flow and the external states."""

import argparse
import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import native as hc

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "gg-factorized-top-current")
)

import kin
from independent_vertex import Triangle, mdot


def closed_setup(g, pt):
    (blk,) = [b for b in g.blocks if b["mode"] == "trace"]
    lv = blk["loopvar"]
    fedges = [e for e in blk["edges"] if abs(g.E[e]["pdg"]) == 6]
    into = {}
    mom = {}
    for e in fedges:
        _, head, sgn = g._particle(e)
        a, v = g.ve(e, sgn, lv)
        into[head] = e
        mom[e] = (a, np.real(v))
    a0 = {mom[e][0] for e in fedges}
    assert len(a0) == 1 and abs(next(iter(a0))) == 1
    a0 = next(iter(a0))
    # trace order: start at min vertex, Gamma_v S(into v) Gamma_tail ...
    v = min(blk["vertices"])
    seq_v, seq_p = [], []
    for _ in range(3):
        seq_v.append(v)
        e = into[v]
        seq_p.append(e)
        v = g._particle(e)[0]
    assert v == seq_v[0]
    rs = [a0 * mom[e][1] for e in seq_p]  # p = a0 k + v = a0 (k + a0 v)
    # what attaches at each vertex
    att = {}
    for vv in seq_v:
        names = [n for n, x in g.ext.items() if x == vv]
        cuts = [c for (c, x) in blk["opens"] if x == vv]
        att[vv] = names[0] if names else ("cut", cuts[0])
    return blk, seq_v, seq_p, rs, att


def run(point, mu2, native_path, N, lam):
    pt = hc.physical_point(point)
    with gzip.open(native_path, "rt") as reader:
        nat = json.load(reader)
    selected, _, _ = hc.select()
    p = np.array(pt["momenta"], float)
    q = p[0] + p[1]
    s = mdot(q, q)
    out = {}
    for word in ("T(g1 G g2)", "T(g1 g2 G)"):
        route = min(
            (m["route"] for m in selected if m["word"].startswith(word + " x ")),
            key=lambda r: hc.heavy_word(r),
        )
        g = hc.HeavyGraph(route, pt["momenta"], pt["mt"])
        _, seq_v, _, rs, att = closed_setup(g, pt)
        # propagator pair carrying s
        pair = [
            (i, j)
            for i in range(3)
            for j in range(i + 1, 3)
            if abs(mdot(rs[i] - rs[j], rs[i] - rs[j]) - s) < 1e-6 * s
        ]
        assert len(pair) == 1
        tri = Triangle(rs, pt["mt"], pair[0], s)
        t0 = time.perf_counter()
        res = {}
        for h in kin.HELICITIES:
            lab = f"{h[0]:+d}{h[1]:+d}"
            if lab in res:
                continue
            st = kin.states(pt, h, "helicity")
            comps = []
            for nu in range(4):
                u = np.zeros(4)
                u[nu] = 1
                vecs = []
                for vv in seq_v:
                    a = att[vv]
                    vecs.append(
                        np.asarray(st["e1"])
                        if a == "g1"
                        else np.asarray(st["e2"])
                        if a == "g2"
                        else u
                    )
                comps.append(
                    tri.evaluate(
                        vecs, (list(range(3)), list(range(3))), mu2, N=N, lam=lam
                    )
                )
            res[lab] = comps
        dt = time.perf_counter() - t0
        # native: L[nu] = (-i/s) g_nunu V^nu
        gd = [1, -1, -1, -1]
        worst, scale = {}, {}
        nv = nat["closed_vertex_vectors"][word]["vectors"]
        for lab, comps in res.items():
            for nu in range(4):
                Ln = {int(k): complex(*v) for k, v in nv[lab][nu].items()}
                for n in (-1, 0, 1, 2):
                    native_V = Ln.get(n, 0) * gd[nu] * s / (-1j)
                    d = abs(native_V - comps[nu][n])
                    worst[n] = max(worst.get(n, 0), d)
                    scale[n] = max(scale.get(n, 0), abs(comps[nu][n]))
        out[word] = {
            "graph_used": route["name"],
            "trace_vertex_attachments": [str(att[v]) for v in seq_v],
            "max_abs_native_minus_independent": worst,
            "largest_independent": scale,
            "relative": {n: worst[n] / scale[n] if scale[n] else None for n in worst},
            "seconds": dt,
            "independent": {
                lab: [{str(n): [c[n].real, c[n].imag] for n in c} for c in comps]
                for lab, comps in res.items()
            },
        }
        print(word, json.dumps(out[word]["relative"]), out[word]["seconds"], flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--point", default="archived")
    ap.add_argument("--mu2", type=float)
    ap.add_argument("--native", required=True)
    ap.add_argument("--N", type=int, default=160)
    ap.add_argument("--lam", type=float, default=0.6)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    pt = hc.physical_point(a.point)
    res = run(a.point, a.mu2 or pt["mt"] ** 2, a.native, a.N, a.lam)
    a.out.write_text(json.dumps({"N": a.N, "lam": a.lam, "words": res}))
