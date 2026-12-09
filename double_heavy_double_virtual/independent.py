"""Independent physical-current reconstruction at the two fixed events.

The gluon bare check independently builds the 38 graphs whose closed-H
parent is not a box. At finite UV order the six box parents enter only
at epsilon^0, where masked MadLoop data supply an external comparison.
"""

import argparse
import csv
import json
import math
import sys
from itertools import product
from pathlib import Path

from check import EVENTS, FIX, ROOT, load, vacuum
from reconstruct import (
    POWERS,
    SCHEMES,
    G,
    add,
    conjugate,
    inner,
    mul,
    near,
    prod,
    require,
    sc,
    sums,
    z_h,
)
from vertex_pv import Vertex, dot, scale, sub, tree
from vertex_pv import add as plus

sys.path.insert(0, str(ROOT / "benchmarks/renormalization/gg-heavy-mass-insertion"))
import independent_currents as wave

CLASSES = ("open_H", "Compton(R1)", "Compton(R2)", "Triangle(S)", "Triangle(R1)", "Triangle(R2)")


def spectrum(arr):
    return {i - 1: x for i, x in enumerate(arr)}


def csv_rows(name):
    with (ROOT / name).open() as src:
        return {(r["point"], r["helicity"]): r for r in csv.DictReader(src)}


def group(d):
    return {k: [float(v.real), float(v.imag)] for k, v in d.items()}


def quark_current(row, col):
    return tuple(wave.bil(row, wave.gamma_act(mu, col)) for mu in range(4))


def qq_event(e, ps, pk, fm, fp, mt, mu2):
    p1, p2, pt, ptb, h = e["momenta_GeV"]
    Q = plus(p1, p2)
    K = plus(pt, ptb)
    s = dot(Q, Q)
    u = dot(K, K)
    z = z_h(mt, mu2)
    uq = [wave.ubar_from_u(a) for a in wave.build_massive_spinors(p1, 0)[0]]
    vbar = [wave.ubar_from_u(a) for a in wave.build_massive_spinors(p2, 0)[1]]
    trows = wave.build_massive_spinors(pt, mt)[0]
    tcols = wave.build_massive_spinors(ptb, mt)[1]
    result = sums()
    max_residual = 0.0
    for i, j, l, r in product(range(2), repeat=4):
        jlight = quark_current(vbar[j], uq[i])
        jtop = quark_current(trows[l], tcols[r])
        hl = wave.prop_apply_row(trows[l], plus(pt, h), mt)
        hr = wave.prop_apply(scale(-1, plus(ptb, h)), mt, tcols[r])
        born = dot(jlight, plus(quark_current(hl, tcols[r]), quark_current(trows[l], hr))) / s
        tri = add(mul(dot(jlight, jtop) / (s * u), fm), mul(-dot(jlight, K) * dot(Q, jtop) / (s * u), fp))
        for scheme, hs, hk in [(SCHEMES[0], ps, pk), (SCHEMES[1], add(ps, z), add(pk, z))]:
            m1 = add(mul(born, hs), tri)
            m2 = add(mul(born, prod(hs, hs)), prod(add(hs, hk), tri))
            for pw in POWERS:
                ib = 4 * born.conjugate() * m2[pw]
                sq = 2 * prod(conjugate(m1), m1)[pw]
                result[scheme]["interference_2M0M2"][pw] += ib
                result[scheme]["square_M1"][pw] += sq
                result[scheme]["sum"][pw] += ib + sq
    for scheme in SCHEMES:
        for term, ss in result[scheme].items():
            native = sc(e["qqbar"]["spin_colour_sum"][scheme][term], -2, 0)
            for p, got in ss.items():
                near(got, native[p], f"independent quark {scheme} {term} {p}", 1e-10, 3e-18)
                max_residual = max(max_residual, abs(got - native[p]))
    return {
        "maximum_absolute_complex_difference": max_residual,
        "finite_components": {s: group({k: v[0] for k, v in result[s].items()}) for s in SCHEMES},
    }


def gg_event(e, ps, pk, pr, open_w, fm, fp, fv, mt, mu2, boxes, colours):
    p1, p2, pt, ptb, higgs = e["momenta_GeV"]
    Q = plus(p1, p2)
    K = plus(pt, ptb)
    u = dot(K, K)
    beam = (p1, p2)
    z = z_h(mt, mu2)
    t = [dot(sub(higgs, p), sub(higgs, p)) for p in beam]
    dim = [scale(1 / mt, v) for v in (p1, p2, pt, ptb, higgs)]
    kd = scale(1 / mt, K)
    qd = scale(1 / mt, Q)
    pol = [
        [
            sub(pol, scale(dot(pol, beam[1 - a]) / dot(p, beam[1 - a]), p))
            for pol in wave.build_gluon_pols(p)
        ]
        for a, p in enumerate(beam)
    ]
    ts = wave.build_massive_spinors(pt, mt)[0]
    vs = wave.build_massive_spinors(ptb, mt)[1]
    ext_kin = [(scale(-1, qd), dim[0], dim[1])]
    ext_kin.extend((sub(dim[a], dim[4]), dim[1 - a], scale(-1, kd)) for a in range(2))
    pv = [Vertex(k[1], plus(k[1], k[2])) for k in ext_kin]
    ratios = {}
    ward = 0.0
    local = 0.0
    for i, j in product(range(2), repeat=2):
        trees = []
        verts = []
        for mu in range(4):
            v = tuple(float(k == mu) for k in range(4))
            a = sub(v, scale(dot(v, qd) / dot(qd, qd), qd))
            ext = (a, pol[0][i], pol[1][j])
            trees.append(tree(ext_kin[0], ext))
            verts.append(pv[0].evaluate(ext, mu2, mt))
        nr = sum(abs(v) ** 2 for v in trees)
        ratios[i, j] = {
            k: (
                sum(t.conjugate() * vv[k] for t, vv in zip(trees, verts, strict=True)) / nr
                if nr > 1e-24
                else 0j
            )
            for k in (-1, 0)
        }
    cls = {k: {q: 0j for q in (-1, 0)} for k in CLASSES}
    uv = {k: 0j for k in CLASSES}
    sq = 0.0
    sq_hel_dev = 0.0
    for i, j, l, r in product(range(2), repeat=4):
        ext = (pol[0][i], pol[1][j], ts[l], vs[r])
        waves = ext[:2]
        born, op, compton, gs, jtop = wave.eval_tree_and_currents(
            e["momenta_GeV"], mt, e["higgs_mass_GeV"], ext, mt
        )
        B = (*born, 0j)

        def oct(v, born_row=B):
            return 2 * inner(born_row, (v, -v, 0j))

        parents = {"open_H": mul(oct(op), open_w)}
        bare = {"open_H": prod(ps, parents["open_H"])}
        for a in (0, 1):
            comp = f"Compton(R{a + 1})"
            triangle = f"Triangle(R{a + 1})"
            sign = 1 - 2 * a
            parents[comp] = mul(2 * inner(B, (*compton[a], 0j)), fv[a])
            bare[comp] = prod(pr[a], parents[comp])
            radial = sub(higgs, beam[a])
            trans = scale(
                1 / mt**2,
                sub(scale(dot(waves[a], radial), beam[a]), scale(dot(beam[a], radial), waves[a])),
            )
            cur = scale(1 / mt, jtop)
            extv = (trans, waves[1 - a], cur)
            factor = sign * mt**3 / (t[a] * u)
            tv = tree(ext_kin[a + 1], extv)
            proper = pv[a + 1].evaluate(extv, mu2, mt)
            parents[triangle] = mul(oct(factor * tv), fv[a])
            proper_ser = {q: oct(factor * x) for q, x in proper.items()}
            bare[triangle] = add(prod(add(pk, pr[a]), parents[triangle]), prod(fv[a], proper_ser))
            longitudinal = pv[a + 1].evaluate((trans, dim[1 - a], cur), mu2, mt)
            for q in (-1, 0):
                expected = dot(trans, cur) * (u * pk[q] - t[a] * pr[a][q]) / mt**2
                ward = max(ward, abs(longitudinal[q] - expected) / max(abs(expected), 1e-14))
            local = max(local, abs(proper[-1] - tv * z[-1]) / max(abs(tv * z[-1]), 1e-14))
        tri_s = add(mul(oct(dot(gs, jtop) / u), fm), mul(oct(-dot(gs, K) * dot(Q, jtop) / u), fp))
        parents["Triangle(S)"] = tri_s
        bare["Triangle(S)"] = prod(add(pk, ps, ratios[i, j]), tri_s)
        for name in CLASSES:
            for power in (-1, 0):
                cls[name][power] += bare[name][power]
            uv[name] += bare[name][0] + prod(z, parents[name])[0]
        label = "".join("+" if x else "-" for x in (i, j, l, r))
        ref = colours[e["event"], label]
        # Colour-symmetric and -antisymmetric ordered channels are orthogonal.
        # Charge conjugation of the closed H+3g loop selects the commutator.
        sym = (born[0] + born[1]) / 2
        anti = (born[0] - born[1]) / 2
        sym_g = sum(G[a][b] for a in (0, 1) for b in (0, 1))
        anti_g = sum((-1) ** (a + b) * G[a][b] for a in (0, 1) for b in (0, 1))

        def external(prefix, row=ref):
            return complex(float(row[prefix + "_re"]), float(row[prefix + "_im"]))

        require(min(abs(sym), abs(anti)) > 1e-16, "singular scalar interference inversion")
        ms = external("finite_closed_symmetric") / (2 * sym_g * sym.conjugate())
        ma = (external("finite_open_higgs") + external("finite_closed_antisymmetric")) / (
            2 * anti_g * anti.conjugate()
        )
        value = sym_g * abs(ms) ** 2 + anti_g * abs(ma) ** 2
        sq += value
        h = e["gg"]["helicities"][8 * i + 4 * j + 2 * l + r]
        native = [sc(v, 0, 1)[0] for v in h["M1_ordered"]]
        sq_hel_dev = max(sq_hel_dev, abs(value - inner(native, native)))
    near(ward, 0, "longitudinal three-gluon Ward identity", 0, 3e-9)
    near(local, 0, "local UV residue", 0, 3e-10)
    g = e["gg"]
    refc = {v["class"]: sc(v["interference_2M0M2"], -2, 0) for v in g["checks"]["assembly"]["classes"]}
    ref0 = sc(g["spin_colour_sum"]["bare"]["interference_2M0M2"], -2, 0)
    refc["open_H"] = {q: ref0[q] - sum(v[q] for v in refc.values()) for q in (-1, 0)}
    rel = {}
    absolute = {}
    for name, ss in cls.items():
        rel[name] = {}
        absolute[name] = {}
        for q, v in ss.items():
            near(v, refc[name][q], f"independent gluon {name} {q}", 2e-9, 1e-18)
            rel[name][q] = abs(v - refc[name][q]) / abs(refc[name][q])
            absolute[name][q] = abs(v - refc[name][q])
    bx = boxes[e["event"], "sum"]
    box0 = complex(float(bx["box_re_0"]), float(bx["box_im_0"]))
    # (P_K+z)[−1]=0, so the box parent through epsilon^0 suffices here.
    near(pk[-1] + z[-1], 0, "decoupled box pole", 0, 1e-16)
    uv["Box"] = (pk[0] + z[0]) * box0
    ib = sum(uv.values())
    native = sc(g["spin_colour_sum"]["uv_renormalized"]["interference_2M0M2"], -2, 0)[0]
    nsq = sc(g["spin_colour_sum"]["uv_renormalized"]["square_M1"], -2, 0)[0]
    near(ib, native, "MadLoop boxes plus direct currents, UV finite", 2e-8, 3e-17)
    near(sq, nsq, "MadLoop finite square", 2e-8, 3e-17)
    return {
        "bare_independent_classes_eps_minus1_0": {k: group(v) for k, v in cls.items()},
        "bare_class_absolute_differences": absolute,
        "bare_class_relative_differences": rel,
        "uv_finite_by_class": group(uv),
        "uv_finite": group({"interference": ib, "square": sq, "sum": ib + sq}),
        "uv_minus_native": group(
            {"interference": ib - native, "square": sq - nsq, "sum": ib + sq - native - nsq}
        ),
        "ward_max_relative": ward,
        "local_vertex_pole_relative": local,
        "madloop_square_max_abs_per_helicity": sq_hel_dev,
    }


def calculate(data):
    boxes = csv_rows("benchmarks/oracle/two_loop_gg/closed_higgs_boxes.csv")
    colours = csv_rows("benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv")
    out = {}
    for e in data["events"]:
        mt = e["top_mass_GeV"]
        mu2 = e["mu_squared_GeV2"]
        p = e["momenta_GeV"]
        Q = plus(p[0], p[1])
        K = plus(p[2], p[3])
        s = dot(Q, Q)
        u = dot(K, K)
        h = dot(p[4], p[4])
        t = [dot(sub(p[4], pa), sub(p[4], pa)) for pa in p[:2]]
        vs = [vacuum(x / mt**2, math.log(mu2 / mt**2)) for x in (s, u, *t)]
        fm, fp = [spectrum(v) for v in wave.eval_Hgsgs_triangle(s, u, h, mu2, mt, n=220)]
        fv = [spectrum(wave.eval_Hgg_triangle_FV(x, h, mu2, mt, n=56)) for x in t]
        w = spectrum(wave.eval_open_H_weight(s, mu2, mt, n=280)[0])
        q = qq_event(e, *vs[:2], fm, fp, mt, mu2)
        g = gg_event(e, *vs[:2], vs[2:], w, fm, fp, fv, mt, mu2, boxes, colours)
        out[e["event"]] = {"qqbar": q, "gg": g}
    require(set(out) == set(EVENTS), "independent event coverage")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", type=Path, default=FIX, help="compare against a fresh native export")
    ap.add_argument("--report", type=Path)
    args = ap.parse_args()
    result = calculate(load(args.check))
    if args.report:
        args.report.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    for nm, r in result.items():
        print(
            f"{nm}: independent qqbar bare/UV complex difference {r['qqbar']['maximum_absolute_complex_difference']:.3e}, "
            f"gg UV finite real sum difference {r['gg']['uv_minus_native']['sum'][0]:+.3e} GeV^-2"
        )


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, TypeError, IndexError, ZeroDivisionError) as exc:
        sys.exit(f"independent reconstruction failed: {exc}")
