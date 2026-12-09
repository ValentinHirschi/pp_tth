"""Generate graphwise projections, uncontracted Born weights and physical kernels from the native routes."""
import argparse
import json
import time
from pathlib import Path

import mpmath as mp
import numpy as np

import engine
import kin
import oneloop as ol
import routes
from group_projection import GroupEvaluator
from inventory import FIXTURES, read, require, select, write
from words import word


def encode_series(series):
    # First axis is epsilon, second (when present) is the degree-three simplex monomial.
    return {str(k): np.stack((a.real, a.imag), axis=-1).tolist()
            for k in range(ol.LO, ol.HI + 1) if np.any(a := series.coef(k))}


def decode_series(values):
    coeffs = {}
    for k, pair in values.items():
        a = np.asarray(pair)
        coeffs[int(k)] = a[..., 0] + 1j*a[..., 1]
    return ol.Ser.from_coeffs(coeffs, shape=next(iter(coeffs.values())).shape)


def load_point(name):
    if name == "archived":
        return kin.load_point()
    point = read(FIXTURES / f"{name}-point.json" if name in ("le4", "q5zr") else Path(name))
    return kin.custom_point(point["momenta_GeV"], point["mt_GeV"], point["mh_GeV"], point["name"])


def event(pt):
    return {"name": pt["name"], "mt_GeV": pt["mt"], "mh_GeV": pt["mh"], "momenta_GeV": np.asarray(pt["momenta"]).tolist()}


def matrix(fam, perm):
    return np.asarray(fam.A, float)[np.ix_(perm, perm)]


def same_matrix(a, b):
    scale = max(1., np.max(np.abs(a)))
    return np.max(np.abs(a - b)) < 5e-13*scale


def family_name(key):
    # A rounded routing signature locates the bucket. The dimensionful matrix is checked inside it.
    return json.dumps([[x if x else 0. for x in row] for row in key], separators=(",", ":"))


class PhysicalKernels:
    """Save each canonical dimensionful family once; optionally load the quadrature from a prior run."""

    def __init__(self, n, lam, saved=None, box_u_max=3.0):
        self.native = engine.KernelCache(N=n, lam=lam, box_u_max=box_u_max)
        self.saved = saved
        self.families = {} if saved is None else saved
        self.decoded = {}

    def get(self, fam, power):
        key, perm = engine.family_key(fam)
        name = family_name(key)
        A = matrix(fam, perm)
        if name not in self.families:
            require(self.saved is None, "Requested integral family is absent from supplied kernels")
            self.families[name] = {"A_GeV2": A.tolist(), "powers": {}}
        entry = self.families[name]
        require(same_matrix(A, np.asarray(entry["A_GeV2"])), "Canonical bucket contains inequivalent physical masses or invariants")
        if self.saved is None:
            ser, _, _ = self.native.get(fam, power)
            if str(power) not in entry["powers"]:
                entry["powers"][str(power)] = encode_series(ser)
        else:
            if (name, power) not in self.decoded:
                self.decoded[name, power] = decode_series(entry["powers"][str(power)])
            ser = self.decoded[name, power]
        return ser, perm, key


def projections(ser):
    exp = ser * ol.ser_exp(2*float(mp.euler))
    return {"complex_raw": [[float(ser.coef(k).real), float(ser.coef(k).imag)] for k in range(-4, 2)],
            "raw": [float(2*ser.coef(k).real) for k in range(-4, 2)],
            "exp": [float(2*exp.coef(k).real) for k in range(-4, 2)]}


def generate(point, mu2, n, lam, basis, scope, saved, box_u_max=3.0):
    t0, c0 = time.perf_counter(), time.process_time()
    pt = load_point(point)
    parameters = {"N_box": n, "N_triangle": 64, "N_bubble": 80, "N_face": 64,
                  "lambda": [1, 8, 8] if lam is None else [lam]*3}
    if box_u_max != 3.0:
        parameters["box_u_max"] = box_u_max
    if saved is not None:
        require(saved["event"] == event(pt) and saved["quadrature"] == parameters, "Saved kernel event or quadrature differs")
    kc = PhysicalKernels(n, lam, saved and saved["families"], box_u_max=box_u_max)
    ev = GroupEvaluator(pt, mu2 or pt["mt"]**2, kc=kc, basis=basis)
    native_routes = routes.load_routes()
    selected = [r for r in select() if scope == "current" or (scope == "new") == r["new"]]
    doc = {"schema": "gg-top-current-weights-v1", "event": event(pt), "basis": basis, "mu2_GeV2": ev.mu2,
           "quadrature": parameters, "orders": list(range(-4, 2)), "born": float(ev.born_sum), "scope": scope,
           "prefactors": {}, "graphs": {}, "families": kc.families}
    # Sorting by the historical graph-evaluation order makes regeneration directly comparable.
    selected.sort(key=lambda r: (r["top_lines"] + (2 if r["light"] == "bubble" else 3), r["name"]))
    graphs = [(r, routes.Graph(native_routes[r["id"]], pt["momenta"], pt["mt"])) for r in selected]
    for row, graph in graphs:
        f, _ = ev.graph(graph)
        doc["graphs"][row["id"]] = {"word": word(graph.route), "graphwise": projections(f)}
        print("graph", row["name"], flush=True)
    t_a, c_a = time.perf_counter(), time.process_time()
    for row, graph in graphs:
        key, fam, weights = ev.omega(graph)
        record = doc["graphs"][row["id"]]
        record["family"] = family_name(key)
        record["weights"] = {}
        for (j, p), om in sorted(weights.items()):
            pref, a = engine.prefactor(fam.n, j)
            tag = f"{fam.n},{j},{p}"
            doc["prefactors"][tag] = {"power": a, "series": encode_series(pref * ol.ser_npow(p))}
            record["weights"][tag] = encode_series(om)
    t_b, c_b = time.perf_counter(), time.process_time()
    doc["timing_seconds"] = {
        "graphwise_including_kernels_wall": t_a-t0, "graphwise_including_kernels_cpu": c_a-c0,
        "second_route_prepare_weights_wall": t_b-t_a, "second_route_prepare_weights_cpu": c_b-c_a,
        "kernel_lookup_and_integration_wall": sum(kc.native.timing.values()),
        "kernel_lookup_and_integration_cpu": sum(kc.native.cpu.values()),
        "prepare_total_wall": t_b-t0, "prepare_total_cpu": c_b-c0, "used_prepared_kernels": saved is not None}
    return doc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", default="archived", help="archived, le4, q5zr, or a physical event JSON file")
    parser.add_argument("--mu2", type=float)
    parser.add_argument("--N", type=int, default=44)
    parser.add_argument("--lam", type=float)
    parser.add_argument("--box-u-max", type=float, default=3.0, help="Tanh-sinh range for box interiors, with h=u_max/N; faces retain their production grid")
    parser.add_argument("--basis", choices=("helicity", "helicity_ref_top", "linear"), default="helicity")
    parser.add_argument("--scope", choices=("new", "current", "shared"), default="current")
    parser.add_argument("--reuse-kernels", type=Path, help="A weights file for exactly this event and quadrature")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    require(args.N > 0 and (args.mu2 is None or args.mu2 > 0), "Positive quadrature order and scale required")
    require(args.lam is None or (np.isfinite(args.lam) and args.lam > 0), "Positive Feynman contour deformation required")
    require(np.isfinite(args.box_u_max) and args.box_u_max>0, "Positive finite tanh-sinh range required")
    require(not args.out.exists(), "Use a fresh output path")
    doc = generate(args.point, args.mu2, args.N, args.lam, args.basis, args.scope,
                   read(args.reuse_kernels) if args.reuse_kernels else None, args.box_u_max)
    write(args.out, doc)
    print(json.dumps(doc["timing_seconds"]), flush=True)


if __name__ == "__main__":
    main()
