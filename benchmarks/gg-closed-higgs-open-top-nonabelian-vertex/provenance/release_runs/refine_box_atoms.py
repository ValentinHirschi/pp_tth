"""Focused near-threshold refinement of the closed-top BOX atoms (N = 4, complex-deformed families) of class C.

Reads the producer's frozen atom cache (read only), recomputes ONLY the N = 4 complex-deformed atoms with the producer's
own read-only evaluator atoms_g.AtomEvaluatorNP (same lam='auto' rule, same composite Gauss-Legendre, kmax = 8) at a
finer box rule m4, and writes a new cache in which every other atom is copied verbatim.  run_c.py --atom-cache-in
<new cache> (no --cache-*-only flag) then rebuilds the product with every atom from that cache.

Usage: python -B refine_box_atoms.py --cache-in FILE --m4 M --out FILE
"""
import argparse
import json
import resource
import sys
import time
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "checks/native-campaign/gg-single-heavy-closed-higgs-gauge-bridge-20261209/scripts"))
import atoms_g  # noqa: E402  (producer engine, read only)

mp.mp.dps = 30


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-in", required=True)
    ap.add_argument("--m4", type=int, required=True)
    ap.add_argument("--m", type=int, default=48)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.perf_counter()
    cd = json.loads(Path(a.cache_in).read_text())
    mu2 = mp.mpf(cd["mu2"])
    ev = atoms_g.AtomEvaluatorNP(mu2, m=a.m, lam="auto", kmax=8, m4=a.m4)
    out = dict(cd)
    out["atoms"] = []
    nref = 0
    for ent in cd["atoms"]:
        if ent["key"].startswith("4|") and ent["route"] == "complex128-deformed":
            ser = ev.atom_series(ent["key"], ent["norm"])
            ent = dict(ent, series={str(o): [mp.nstr(mp.re(v), 30), mp.nstr(mp.im(v), 30)] for o, v in ser.items()},
                       refined_m4=a.m4)
            nref += 1
        out["atoms"].append(ent)
    out["box_refinement"] = {"m4": a.m4, "m": a.m, "refined_atoms": nref, "choices": ev.choice,
                             "seconds": time.perf_counter() - t0,
                             "peak_rss_MiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024}
    Path(a.out).write_text(json.dumps(out))
    print("refined", nref, "atoms at m4 =", a.m4, f"{out['box_refinement']['seconds']:.0f}s",
          f"{out['box_refinement']['peak_rss_MiB']:.0f}MiB", json.dumps(ev.choice)[:600], flush=True)


if __name__ == "__main__":
    main()
