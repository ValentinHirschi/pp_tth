"""Evaluate selected factorised pure-gauge graphs at one event / scale / reference / quadrature.

python -B run_graphs.py --event archived|1TeV --mu2 X --basis helicity|helicity_ref_top --class C [--class C2]
       [--ids id1,id2] [--N 44] [--lam L] [--absorb-alt] --out OUT.json
Checkpoints after every graph (the output is rewritten; a rerun with --resume skips finished ids).

Release copy. Changes from the producer's file (sha256 d966e1a7e4861efeb9cc6beebe257ac753d5e663e8b0f3ef6676e237106e062f):
public inputs are read from this repository by relative path instead of a private archived copy, and the census is
read from ../fixtures/census.json (the output of census.py, regenerated and compared by ../verify.py).
"""
import argparse
import gzip
import json
import time
from pathlib import Path

import numpy as np

import pgengine as pe

HERE = Path(__file__).resolve().parents[1]
B = Path(__file__).resolve().parents[2]


def load_event(name):
    if name == "archived":
        return pe.kin.load_point()
    pts = json.load(open(B / "gg-single-heavy-gluon-ghost" / "fixtures" / "points.json"))
    p = pts["authors1TeV"]
    from fractions import Fraction
    mt, mh = float(Fraction(p["mt"])), float(Fraction(p["mh"]))
    return pe.kin.custom_point(p["momenta_GeV"], mt, mh, "authors1TeV")


def save_kernels(kc, path):
    import gzip as gz
    doc = {}
    for key, fk in kc.fams.items():
        doc[repr(key)] = {"A": np.asarray(fk.A).tolist(), "A_phys_scale": fk.scale, "n": fk.n,
                          "lam": fk.lam, "N": fk.N, "kmax": fk.kmax,
                          "cache": {str(a): [np.real(ser.c).tolist(), np.imag(ser.c).tolist()] for a, ser in fk.cache.items()}}
    with gz.open(path, "wt") as f:
        json.dump(doc, f)


def load_kernels(kc, path):
    import ast
    import gzip as gz
    doc = json.load(gz.open(path, "rt"))
    for k, e in doc.items():
        key = ast.literal_eval(k)
        fk = pe.engine.sectors.FamilyKernels.__new__(pe.engine.sectors.FamilyKernels)
        fk.A, fk.scale, fk.n, fk.lam, fk.N, fk.kmax = np.asarray(e["A"]), e["A_phys_scale"], e["n"], e["lam"], e["N"], e["kmax"]
        fk.meta = {}
        fk.cache = {int(a): pe.ol.Ser(np.asarray(v[0]) + 1j * np.asarray(v[1])) for a, v in e["cache"].items()}
        kc.fams[key] = fk


def absorb_choice(row, alt=False):
    """For graphs whose loops share a vertex: the massless bubble(s) with numerator rank <= 1."""
    if row["topology"] != "figure-eight":
        return None
    shared = set(row["shared_vertices"])
    cands = []
    for L in row["loops"]:
        if L["top_props"] or L["n_prop"] != 2:
            continue
        lin = [k for v, k in zip(L["vertices"], L["vertex_kinds"]) if False]  # placeholder, checked in PGGraph
        cands.append(L)
    assert cands, row["name"]
    # prefer the bubble with the momentum-dependent vertex (rank 1) unless alt
    cands.sort(key=lambda L: (-sum(1 for k in L["vertex_kinds"] if k in ("ggg", "ghost")), L["edges"]))
    if alt:
        assert len(cands) == 2, row["name"]
        return cands[1]["edges"]
    return cands[0]["edges"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--event", default="archived")
    ap.add_argument("--configs", default="mt:helicity", help="comma list of MU2:BASIS, MU2 = mt or a number in GeV^2")
    ap.add_argument("--class", dest="classes", action="append", default=[])
    ap.add_argument("--ids", default="")
    ap.add_argument("--N", type=int, default=44)
    ap.add_argument("--lam", type=float)
    ap.add_argument("--absorb-alt", action="store_true")
    ap.add_argument("--force-absorb", action="store_true", help="absorb the rank<=1 bubble even without a shared vertex (control)")
    ap.add_argument("--save-kernels")
    ap.add_argument("--load-kernels")
    ap.add_argument("--massless-rho", type=float, help="variation: eps-contour radius of the exact massless kernels (default 0.3)")
    ap.add_argument("--massless-M", type=int, help="variation: eps-contour points (default 64)")
    ap.add_argument("--ndim", help="variation: 'NB,NT' quadrature orders of massive bubble and triangle kernels (production 80,64)")
    ap.add_argument("--nface", type=int, help="variation: numeric box-face quadrature order (production 64)")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--out", required=True, help="output stem; one file per config: STEM-<mu>-<basis>.json")
    a = ap.parse_args()
    census = json.load(open(HERE / "fixtures" / "census.json"))["rows"]
    rows = {r["id"]: r for r in census}
    R = {r["id"]: r for r in json.load(gzip.open(B / "gg-factorized-top-current" / "fixtures" / "native-five.json.gz"))["routes"]}
    sel = [r for r in census if r["class"] in a.classes]
    if a.ids:
        sel += [rows[i] for i in a.ids.split(",") if rows[i] not in sel]
    if a.massless_rho or a.massless_M:
        import functools
        orig = pe.engine.massless_block_series
        pe.engine.massless_block_series = functools.partial(orig, rho=a.massless_rho or 0.3, M=a.massless_M or 64)
    if a.ndim:
        nb, nt = map(int, a.ndim.split(","))
        pe.engine.sectors.FamilyKernels.NDIM = {2: nb, 3: nt}
    pt = load_event(a.event)
    kc = pe.engine.KernelCache(N=a.N, lam=a.lam, Nface=a.nface or 64)
    if a.load_kernels:
        load_kernels(kc, a.load_kernels)
    configs = []
    for c in a.configs.split(","):
        m, basis = c.split(":")
        mu2 = pt["mt"] ** 2 if m == "mt" else float(m)
        ev = pe.PGEvaluator(pt, mu2, kc=kc, basis=basis)
        out = Path(f"{a.out}-{m}-{basis}.json")
        doc = {"event": {"name": pt["name"], "mt_GeV": pt["mt"], "mh_GeV": pt["mh"],
                         "momenta_GeV": np.asarray(pt["momenta"]).tolist()},
               "mu2_GeV2": mu2, "basis": basis,
               "quadrature": {"N_box": a.N, "N_triangle": pe.engine.sectors.FamilyKernels.NDIM[3], "N_bubble": pe.engine.sectors.FamilyKernels.NDIM[2], "N_face": a.nface or 64,
                              "lambda": [1, 8, 8] if a.lam is None else [a.lam] * 3},
               "born_sum": float(ev.born_sum), "graphs": {}, "timing": {},
               "massless_contour": {"rho": a.massless_rho or 0.3, "M": a.massless_M or 64}}
        if a.resume and out.exists():
            doc = json.load(open(out))
        configs.append((ev, out, doc))
    t0, c0 = time.perf_counter(), time.process_time()
    for r in sel:
        ab = absorb_choice(r, a.absorb_alt)
        if a.force_absorb:
            L = [L for L in r["loops"] if not L["top_props"] and L["n_prop"] == 2
                 and sum(1 for k in L["vertex_kinds"] if k in ("ggg", "ghost")) <= 1]
            ab = L[0]["edges"]
        for ev, out, doc in configs:
            if r["id"] in doc["graphs"]:
                continue
            ta, ca = time.perf_counter(), time.process_time()
            f = pe.evaluate(ev, R[r["id"]], pt, absorb=ab)
            rec = pe.projections(f)
            rec.update({"name": r["name"], "class": r["class"], "absorbed_edges": ab,
                        "wall_s": time.perf_counter() - ta, "cpu_s": time.process_time() - ca})
            doc["graphs"][r["id"]] = rec
            doc["timing"] = {"wall_s_this_run": time.perf_counter() - t0, "cpu_s_this_run": time.process_time() - c0,
                             "kernel_wall_s": sum(kc.timing.values()), "kernel_cpu_s": sum(kc.cpu.values()),
                             "kernel_families": len(kc.fams), "kernels_loaded": a.load_kernels is not None}
            json.dump(doc, open(out, "w"), indent=0)
            print(out.name, r["name"], r["id"][:8], f"{rec['wall_s']:.1f}s", rec["raw_2Re"][2:], flush=True)
        if a.save_kernels:
            save_kernels(kc, a.save_kernels)


if __name__ == "__main__":
    main()
