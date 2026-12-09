"""Shared setup of every calculator entry point: the engine tree, the 24 members, the events, the scalar backend.

Call setup(out_dir, scalars, ext, ledgers) once, before importing boxes/closed/pv users.  It
  * lays out and imports the closed-top engine from public files (engine.py), byte-checked;
  * re-derives the 24 class-D routes from the public census with the public Class-A classifier
    (benchmarks/gg-closed-higgs-open-top-self-energy/census_classA.py) and requires the same set as the producer's
    census92 records shipped in fixtures/census24.json (whose order is the producer's iteration/summation order);
  * selects the scalar-integral backend (scalars.py).
"""
import json
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

import engine
import scalars

PKG = Path(__file__).resolve().parents[1]
REPO = PKG.parents[1]
CLASSES = ("D_box_1t3g", "D_box_2t2g", "D_box_3t1g")
G = {}


def setup(out_dir, scalars_mode="table", ext=None, ledgers=()):
    if G:
        return G
    G["tree"] = engine.prepare(out_dir)
    import run_point as rp  # noqa: E402  (public 52-release engine, byte-pinned)
    import graphs_g  # noqa: E402
    import engine_g as eg  # noqa: E402
    import atoms_g  # noqa: E402
    G.update(rp=rp, graphs_g=graphs_g, eg=eg, atoms_g=atoms_g, kin=rp.kin)
    globals().update(rp=rp, graphs_g=graphs_g, eg=eg, atoms_g=atoms_g, kin=rp.kin)   # `from common import kin` etc.
    if scalars_mode == "table":
        scalars.use(scalars.Table(ledgers))
    elif scalars_mode == "record":
        scalars.use(scalars.Recorder(ext))
    elif scalars_mode == "live":
        scalars.use(scalars.Live(ext))
    else:
        raise ValueError(scalars_mode)
    return G


def members():
    """(census records in producer order, labelled routes by id)."""
    c24 = json.loads((PKG / "fixtures/census24.json").read_text())["routes"]
    sys.path.insert(0, str(REPO / "benchmarks/gg-closed-higgs-open-top-self-energy"))
    import census_classA as CA  # noqa: E402  (public Class-A release)
    sel = CA.select()
    mine = sorted(i for k in CLASSES for i in sel["partition"][k])
    if mine != sorted(r["id"] for r in c24) or len(set(mine)) != 24:
        raise SystemExit("public re-selection of the 24 class-D routes differs from the producer's census24")
    for k in CLASSES:
        if sorted(sel["partition"][k]) != sorted(r["id"] for r in c24 if r["class"] == k):
            raise SystemExit(f"class membership differs: {k}")
    labelled = json.loads((Path(G["tree"]) / "checks/two-loop-gg-full-labelled.json").read_text())
    byid = {r["id"]: r for r in labelled["routes"]}
    return c24, byid


def point(name):
    rp, kin = G["rp"], G["kin"]
    pt = rp.load_point(name)
    mt = pt["mt_exact"]
    kin.MT = mp.mpf(mt.numerator) / mt.denominator
    P = {f"p{i + 1}": np.array([float(c) for c in pt["momenta"][i]]) for i in range(5)}
    return pt, P
