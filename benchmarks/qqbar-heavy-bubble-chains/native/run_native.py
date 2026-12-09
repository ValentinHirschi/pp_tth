"""Native cross-check (route C) of the 23 heavy chains with the public block drivers.  NOT used for any central value.

  class a: benchmarks/qqbar-bridge-top-current/bridge.graph_value; the one-loop top currents come from the stored
           public kernels, the massive top bubble is integrated fresh by sectors.py (quadrature N = 80, public default)
  class b: benchmarks/qqbar-bridge-partners/partners.graph_value; the massive top bubble is integrated fresh

Both need heavy_blocks.py (closed top-only block -> 'trace').  With --causal the fresh kernels use the corrected
logarithm of causal_log.py; without it they use the public sectors.py unchanged.

  python -B native/run_native.py {a|b} {archived|authors} [--causal] --out OUT.json
Needs numpy, sympy, mpmath (the public engine's dependencies).  Writes undoubled sum_{h,c} B^* M_G, raw, eps^-4..eps^1.
"""
import argparse
import gzip
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
ROOT = PKG.parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("part", choices=["a", "b"])
ap.add_argument("event", choices=["archived", "authors"])
ap.add_argument("--causal", action="store_true")
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
assert not a.out.exists(), "fresh output path"

sys.path.insert(0, str(ROOT / "benchmarks/gg-factorized-top-current"))
sys.path.insert(0, str(ROOT / ("benchmarks/qqbar-bridge-top-current" if a.part == "a" else "benchmarks/qqbar-bridge-partners")))
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import engine  # noqa: E402
import heavy_blocks  # noqa: E402
import sectors  # noqa: E402
from generate import load_point  # noqa: E402

heavy_blocks.apply()
if a.causal:
    import causal_log  # noqa: E402
    causal_log.apply()

T0, C0 = time.perf_counter(), time.process_time()
fx = json.loads(gzip.open(PKG / "fixtures/routes-single-heavy.json.gz").read())
R = {r["id"]: r for r in fx["routes"]}
pv = json.loads(gzip.open(PKG / "fixtures/producer-values.json.gz").read())
ids = sorted(g for g, row in pv["events"]["archived"]["scales"]["mu_mt"]["graphs"].items() if row["class"] == a.part)
assert len(ids) == (11 if a.part == "a" else 12)


def pairs(ser, lo=-4, hi=1):
    return [[float(ser.coef(k).real), float(ser.coef(k).imag)] for k in range(lo, hi + 1)]


doc = {"schema": "qqbar-heavy-bubble-chains/native/1", "part": a.part, "event": a.event, "causal_log": a.causal,
       "fresh_bubble_quadrature_N": sectors.FamilyKernels.NDIM[2], "orders": list(range(-4, 2)),
       "units": "undoubled sum_{h,c} B^* M_G, raw measure, GeV^-2", "scales": {}}
if a.part == "a":
    import bridge as BR
    from generate import PhysicalKernels
    from inventory import read
    if a.event == "archived":
        pt = load_point("archived")
        kern = ROOT / "benchmarks/gg-factorized-top-current/fixtures/archived-weights.json.gz"
    else:
        pt = load_point(str(ROOT / "benchmarks/qqbar-bridge-top-current/fixtures/authors-point.json"))
        kern = ROOT / "benchmarks/qqbar-bridge-top-current/fixtures/authors-kernels.json.gz"
    BR.validate_point(pt)
    W = read(kern)
    BR.register_light_vertices(R.values())

    class Fallback(PhysicalKernels):
        """stored public kernels; families absent from them (the massive bubble) are integrated fresh"""
        def __init__(self, n, saved):
            super().__init__(n, None, saved)
            self.fresh = PhysicalKernels(n, None, None)
            self.fresh_names = set()

        def get(self, fam, power):
            from generate import family_name
            key, perm = engine.family_key(fam)
            name = family_name(key)
            if name in self.families:
                return super().get(fam, power)
            self.fresh_names.add(name)
            return self.fresh.get(fam, power)

    kc = Fallback(W["quadrature"]["N_box"], W["families"])
    import routes
    for mu2 in (pt["mt"] ** 2, 1.0):
        t1 = time.perf_counter()
        qe = BR.QQEvent(pt, mu2, kc)
        graphs = {}
        for gid in ids:
            g = routes.Graph(R[gid], pt["momenta"], pt["mt"])
            f, info, _ = BR.graph_value(qe, g)
            graphs[gid] = {"name": R[gid]["name"], "complex_raw": pairs(f)}
        doc["scales"][repr(mu2)] = {"mu2_GeV2": mu2, "s_GeV2": qe.s, "graphs": graphs, "wall_s": time.perf_counter() - t1}
    doc["fresh_families"] = sorted(kc.fresh_names)
else:
    import partners as PA
    import qq_bridge as QB
    pt = load_point("archived" if a.event == "archived" else str(ROOT / "benchmarks/qqbar-bridge-partners/fixtures/authors1tev-point.json"))
    QB.register_light_vertices(R.values())
    for mu2 in (pt["mt"] ** 2, 1.0):
        t1 = time.perf_counter()
        qe = QB.QQEvent(pt, mu2, engine.KernelCache())
        graphs = {}
        for gid in ids:
            g = PA.QQGraph(R[gid], pt["momenta"], pt["mt"])
            f, info = PA.graph_value(qe, g)
            graphs[gid] = {"name": R[gid]["name"], "born_diagram": PA.born_diagram_index(g),
                           "complex_raw": pairs(f)}
        doc["scales"][repr(mu2)] = {"mu2_GeV2": mu2, "s_GeV2": qe.s, "graphs": graphs, "wall_s": time.perf_counter() - t1}
doc["heavy_blocks_relabelled"] = heavy_blocks.COUNT["relabelled"]
if a.causal:
    doc["causal_log_nodes_re_negative_im_nonnegative"] = causal_log.FLIPPED["nodes_re_negative_im_nonnegative"]
doc["seconds"] = {"wall": time.perf_counter() - T0, "cpu": time.process_time() - C0}
a.out.write_text(json.dumps(doc, indent=1) + "\n")
print(json.dumps({k: doc[k] for k in ("part", "event", "causal_log", "heavy_blocks_relabelled", "seconds")}))
