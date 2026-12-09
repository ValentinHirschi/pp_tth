"""Native evaluation of the 33 one-closed-top factorised gg -> ttH graphs (massive top vacuum polarisation or
massive three-gluon triangle on the incoming s-channel vertex) x (one-loop open g* -> ttH top current).

Two routes on shared scalar kernels:
  * graphwise:  engine.Evaluator.graph for every directed native ID (complete network per graph);
  * cartesian:  three closed-top vertex vectors and eleven open-top tensors computed once, contracted per pair.
By default all physical kernels are integrated from scratch. Optional banks reuse kernels validated against
the physical family matrix, event, masses and quadrature. Conventions are those of
benchmarks/gg-factorized-top-current (raw: (i/16pi^2) mu^{2eps} d^Dk/(i pi^{D/2}) per loop; exp: x e^{2 gamma_E eps}).
"""

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LIGHTDIR = ROOT / "benchmarks" / "gg-factorized-top-current"
sys.path.insert(0, str(LIGHTDIR))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import engine
import kin
import routes
from generate import (
    decode_series,
    encode_series,
    event,
    family_name,
    load_point,
    matrix,
    projections,
    same_matrix,
)
from inventory import read, require, write
from physical_current import contract_grid, dressed_colour, light_current

HERE = Path(__file__).resolve().parent

from census import heavy_word as select_word
from census import select
from spin import spin_packet


class HeavyGraph(routes.Graph):
    """routes.Graph with the closed top trace treated as a Dirac trace of mass closed_mass."""

    def __init__(self, route, momenta, mt, closed_mass=None):
        self.closed_mass = mt if closed_mass is None else closed_mass
        super().__init__(route, momenta, mt)

    def _blocks(self):
        super()._blocks()
        for b in self.blocks:
            if b["mode"] == "scalar" and any(
                abs(self.E[e]["pdg"]) == 6 for e in b["edges"]
            ):
                b["mode"] = "trace"
        require(
            sum(b["mode"] == "string" for b in self.blocks) == 1, "one open top string"
        )
        require(
            sum(b["mode"] == "trace" for b in self.blocks) == 1, "one closed top trace"
        )

    def _fermion_string(self, blk, lv, dens):
        if blk["mode"] != "trace":
            return super()._fermion_string(blk, lv, dens)
        saved = self.mt
        self.mt = self.closed_mass
        try:
            return super()._fermion_string(blk, lv, dens)
        finally:
            self.mt = saved


class HybridKernels:
    """Reuse a saved bank family when its dimensionful matrix matches; otherwise integrate and record it."""

    def __init__(self, n, lam, saved=None, box_u_max=3.0):
        self.native = engine.KernelCache(N=n, lam=lam, box_u_max=box_u_max)
        self.saved = saved or {}
        self.families = {}
        self.decoded = {}
        self.reused, self.fresh = set(), set()
        self.fresh_seconds = {}

    def get(self, fam, power):
        key, perm = engine.family_key(fam)
        name = family_name(key)
        A = matrix(fam, perm)
        s = self.saved.get(name)
        if s is not None and str(power) in s["powers"]:
            require(
                same_matrix(A, np.asarray(s["A_GeV2"])),
                "Saved bank bucket has different physical masses/invariants",
            )
            if (name, power) not in self.decoded:
                self.decoded[name, power] = decode_series(s["powers"][str(power)])
            self.reused.add((name, power))
            return self.decoded[name, power], perm, key
        entry = self.families.setdefault(name, {"A_GeV2": A.tolist(), "powers": {}})
        require(
            same_matrix(A, np.asarray(entry["A_GeV2"])),
            "Fresh bucket has inequivalent physical masses",
        )
        t0 = time.perf_counter()
        ser, _, _ = self.native.get(fam, power)
        self.fresh_seconds[f"{name}|{power}"] = (
            self.fresh_seconds.get(f"{name}|{power}", 0.0) + time.perf_counter() - t0
        )
        entry["powers"].setdefault(str(power), encode_series(ser))
        self.fresh.add((name, power))
        return ser, perm, key


def heavy_word(route):
    return select_word(route)[0]


def physical_point(point):
    if point == "authors":
        source = read(
            ROOT / "double_heavy_double_virtual" / "fixtures" / "fixed_events.json.gz"
        )
        one = next(e for e in source["events"] if e["event"] == "authors")
        return kin.custom_point(
            one["momenta_GeV"],
            one["top_mass_GeV"],
            one["higgs_mass_GeV"],
            "authors-1TeV",
        )
    return load_point(point)


def run(
    point,
    mu2,
    N,
    lam,
    basis,
    bank,
    closed_mass_factor=1.0,
    graphwise=True,
    saved_fresh=None,
):
    t0, c0 = time.perf_counter(), time.process_time()
    require(
        N > 0 and (lam is None or math.isfinite(lam) and lam > 0),
        "invalid integration order or contour",
    )
    require(mu2 is None or math.isfinite(mu2) and mu2 > 0, "invalid scale")
    require(
        math.isfinite(closed_mass_factor) and closed_mass_factor >= 0,
        "invalid closed mass",
    )
    pt = physical_point(point)
    selected, _, _ = select()
    saved = {}
    if bank is not None:
        b = read(bank)
        require(b["event"] == event(pt), "Bank event differs")
        require(
            b["quadrature"]["N_box"] == N
            and b["quadrature"]["lambda"] == ([1, 8, 8] if lam is None else [lam] * 3),
            "Bank quadrature differs",
        )
        require(
            b["quadrature"].get("box_u_max", 3.0) == 3.0
            and all(
                b["quadrature"][key] == val
                for key, val in (("N_triangle", 64), ("N_bubble", 80), ("N_face", 64))
            ),
            "different open bank integration grid or box range",
        )
        saved.update(b["families"])
    if saved_fresh is not None:
        f = read(saved_fresh)
        require(
            f["event"] == event(pt) and f["quadrature"] == {"N_box": N, "lambda": lam},
            "fresh bank mismatch",
        )
        require(
            f["closed_mass_GeV"] == pt["mt"] * closed_mass_factor,
            "saved closed mass differs",
        )
        saved.update(f["fresh_families"])
    kc = HybridKernels(N, lam, saved)
    ev = engine.Evaluator(pt, mu2 or pt["mt"] ** 2, kc=kc, basis=basis)
    mclosed = pt["mt"] * closed_mass_factor
    graphs = {}
    for member in selected:
        r = member["route"]
        g = HeavyGraph(r, pt["momenta"], pt["mt"], closed_mass=mclosed)
        graphs[r["id"]] = (heavy_word(r), g)
    t_prep = time.perf_counter()
    out = {
        "schema": "single-heavy-factorised-top-current-v1",
        "event": event(pt),
        "mu2_GeV2": ev.mu2,
        "basis": basis,
        "quadrature": {"N_box": N, "lambda": lam},
        "closed_mass_GeV": mclosed,
        "born": float(ev.born_sum),
        "graphwise": {},
        "cartesian": {},
    }
    timing = {"prepare_states_and_routes_wall": t_prep - t0}
    per_graph = {}
    if graphwise:
        for gid, (w, g) in sorted(graphs.items(), key=lambda x: x[1][0]):
            before_fresh = set(kc.fresh)
            graph_wall, graph_cpu = time.perf_counter(), time.process_time()
            f, info = ev.graph(g)
            per_graph[gid] = {
                "wall": time.perf_counter() - graph_wall,
                "process_cpu": time.process_time() - graph_cpu,
                "new_family_powers": len(kc.fresh - before_fresh),
            }
            out["graphwise"][gid] = {
                "word": w,
                **projections(f),
                "families": {
                    "top": str(info["top"]["family"]),
                    "others": [str(o["family"]) for o in info.get("others", [])],
                },
            }
            print("graph", g.name, w, flush=True)
    t_gw = time.perf_counter()
    timing["graphwise_wall"] = t_gw - t_prep
    timing["per_graph_in_evaluation_order"] = per_graph
    # Cartesian: compute 11 top tensors and 3 closed vertex vectors once
    physical = {tuple(w.split(" x ")): g for w, g in graphs.values()}
    require(len(physical) == 33, "33 distinct (closed, top) words")
    top_words = sorted({t for _, t in physical})
    closed_words = sorted({c for c, _ in physical})
    require(len(top_words) == 11 and len(closed_words) == 3, "3 x 11")
    t1 = time.perf_counter()
    tops = {}
    for w in top_words:
        g = physical["B", w]
        (b,) = [b for b in g.blocks if b["mode"] == "string"]
        tops[w] = dressed_colour(g, b), ev.block_series(g, b, {})[0]
    t2 = time.perf_counter()
    lights = {}
    for w in closed_words:
        g = physical[w, top_words[0]]
        (b,) = [b for b in g.blocks if b["mode"] == "string"]
        lights[w] = light_current(ev, g, b, dressed_colour(g, b))
    t3 = time.perf_counter()
    rows = contract_grid(ev, {k: g for k, g in physical.items()}, tops, lights)
    t4 = time.perf_counter()
    out["spin_packet"] = spin_packet(ev, physical, tops, lights)
    t5 = time.perf_counter()
    out["cartesian"] = {
        g.id: {"word": " x ".join(k), **rows[g.id]} for k, g in physical.items()
    }
    # Distinct kernels: closed vertex vectors (per external gluon helicity pair) and top tensors, stored for replay
    out["closed_vertex_vectors"] = {
        w: {
            "colour": np.stack((c.real, c.imag), -1).tolist(),
            "vectors": {
                f"{lab[0]:+d}{lab[1]:+d}": [encode_series(s) for s in vec]
                for lab, vec in v.items()
            },
        }
        for w, (c, v) in lights.items()
    }
    out["top_tensors"] = {
        w: {"kappa": [complex(k).real, complex(k).imag], "series": encode_series(t)}
        for w, (k, t) in tops.items()
    }
    timing.update(
        {
            "cartesian_top_tensors_wall": t2 - t1,
            "cartesian_closed_vectors_wall": t3 - t2,
            "cartesian_contraction_wall": t4 - t3,
            "spin_packet_wall": t5 - t4,
            "total_wall": t5 - t0,
            "total_cpu": time.process_time() - c0,
            "fresh_kernel_integration_wall": kc.fresh_seconds,
            "engine_numerators_wall": ev.timing.get("numerators", 0.0),
            "engine_kernels_and_series_wall": ev.timing.get("kernels_and_series", 0.0),
        }
    )
    out["timing_seconds"] = timing
    out["kernels"] = {
        "reused_from_bank": sorted(f"{n}|{p}" for n, p in kc.reused),
        "fresh": sorted(f"{n}|{p}" for n, p in kc.fresh),
    }
    out["fresh_families"] = kc.families
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--point", default="archived")
    ap.add_argument("--mu2", type=float)
    ap.add_argument("--N", type=int, default=44)
    ap.add_argument("--lam", type=float)
    ap.add_argument(
        "--basis",
        default="helicity",
        choices=("helicity", "helicity_ref_top", "linear"),
    )
    ap.add_argument(
        "--bank",
        type=Path,
        help="published light-benchmark weights file (open-top kernel bank)",
    )
    ap.add_argument(
        "--fresh-bank",
        type=Path,
        help="prior output of this script containing fresh family kernels for the same event, mass and quadrature",
    )
    ap.add_argument(
        "--closed-mass-factor",
        type=float,
        default=1.0,
        help="control: closed-loop mass / m_t (0 -> light)",
    )
    ap.add_argument("--no-graphwise", action="store_true")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    require(not a.out.exists(), "fresh output path required")
    doc = run(
        a.point,
        a.mu2,
        a.N,
        a.lam,
        a.basis,
        a.bank,
        a.closed_mass_factor,
        not a.no_graphwise,
        a.fresh_bank,
    )
    write(a.out, doc)
    print(json.dumps(doc["timing_seconds"]), flush=True)
    print(json.dumps(doc["kernels"]), flush=True)
