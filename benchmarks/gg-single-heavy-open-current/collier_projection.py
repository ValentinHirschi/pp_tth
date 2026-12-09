"""External one-loop tensor oracle for each of the eleven open currents and sixteen helicities."""

import argparse
import itertools
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LIGHT = HERE.parent / "gg-factorized-top-current"
sys.path.insert(0, str(LIGHT))
import collier_currents as collier
import review_dirac as d
from generate import event, load_point
from inventory import read, require, write


def point(key):
    if key == "authors":
        rows = read(
            HERE.parents[1]
            / "double_heavy_double_virtual/fixtures/fixed_events.json.gz"
        )["events"]
        one = next(row for row in rows if row["event"] == key)
        return {
            "name": "authors-1TeV",
            "mt_GeV": one["top_mass_GeV"],
            "mh_GeV": one["higgs_mass_GeV"],
            "momenta_GeV": one["momenta_GeV"],
        }
    return event(load_point(key))


def calculate(pt):
    p1, p2, p3, p4, p5 = map(np.asarray, pt["momenta_GeV"])
    mt = pt["mt_GeV"]
    q = p1 + p2
    s = float(d.mdot(q, q))
    mu2 = mt**2
    top = collier.build_all11_collier(p3, p4, p5, mt, mu2)
    require(len(top) == 11, "COLLIER open word count")
    rows = {}
    for h in itertools.product((-1, 1), repeat=4):
        h1, h2, h3, h4 = h
        lab = "".join("+" if i > 0 else "-" for i in h)
        ub = d.dbar(d.u_dirac(p3, mt, h3))
        v = d.v_dirac(p4, mt, h4)
        L = d.mdot(d.eps_trans(p1, h1), d.eps_trans(p2, h2)) * (p1 - p2)
        born = d.born_gg_colour(p1, p2, p3, p4, p5, mt, *h)
        colours = [np.vdot(born, basis) * (-1 / s) for basis in (d.COL_F, d.COL_D)]
        rows[lab] = {"born": float(np.vdot(born, born).real), "open": {}}
        for word, J in top.items():
            scalar = [np.dot(L, np.einsum("i,mij,j->m", ub, J[k], v)) for k in (-1, 0)]
            rows[lab]["open"][word] = {
                label: [[float((c * x).real), float((c * x).imag)] for x in scalar]
                for label, c in zip(("f", "d"), colours)
            }
    _, W = d.analytic_light_factors(s, mu2)
    return {
        "point": pt,
        "mu2_GeV2": mu2,
        "helicities": rows,
        "analytic_light_W": {
            str(k): [float(W[k].real), float(W[k].imag)] for k in (0, 1, 2)
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--wrapper",
        type=Path,
        required=True,
        help="Library built from the light benchmark's collier_wrap.f90 against COLLIER 1.2.9",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "fresh COLLIER output required")
    start, cpu = time.perf_counter(), time.process_time()
    collier.initialize(args.wrapper.resolve())
    collier.verify_collier_conventions()
    points = {key: point(key) for key in ("archived", "authors", "le4", "q5zr")}
    points["holdout"] = read(HERE / "fixtures/holdout-680.json")
    write(args.out, {key: calculate(pt) for key, pt in points.items()})
    print(
        f"Five events, eleven currents, sixteen helicities, orders -1 and 0. {time.perf_counter() - start:.4f} s wall, {time.process_time() - cpu:.4f} s CPU."
    )
