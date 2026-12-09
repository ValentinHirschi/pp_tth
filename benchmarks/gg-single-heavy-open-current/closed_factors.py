"""Independent on-shell heavy bubble and two oriented triangle factors for the open current."""

import argparse
import math
import sys
import time
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "gg-factorized-top-current")
)

import kin
import native
import numpy as np
from independent_vertex import P_heavy, Triangle, mdot
from inventory import require, write
from projection import T1, T2, B
from triangle import closed_setup


def encode(z):
    return [float(z.real), float(z.imag)]


def calculate(point, selected, N=200, lam=0.6):
    pt = native.physical_point(point)
    p1, p2 = pt["momenta"][:2]
    mu2 = pt["mt"] ** 2
    s = float(mdot(p1 + p2, p1 + p2))
    states = kin.states(pt, (-1, -1, -1, -1), "helicity")
    L = mdot(states["e1"], states["e2"]) * (p1 - p2)
    require(abs(L[3]) > 0, "transverse Born three-gluon projection")
    field = {"g1": states["e1"], "g2": states["e2"]}
    axis = np.array([0.0, 0.0, 0.0, 1.0])
    P = P_heavy(s, pt["mt"] ** 2, mu2, orders=(-1, 0, 1, 2))
    forms = {}
    for orientation in (T1, T2):
        route = next(
            r["route"] for r in selected if r["word"].startswith(orientation + " x ")
        )
        graph = native.HeavyGraph(route, pt["momenta"], pt["mt"])
        _, vertices, _, shifts, attachments = closed_setup(graph, pt)
        pairs = [
            (i, j)
            for i in range(3)
            for j in range(i + 1, 3)
            if abs(mdot(shifts[i] - shifts[j], shifts[i] - shifts[j]) - s) < 1e-8 * s
        ]
        require(len(pairs) == 1, "triangle timelike cut")
        tensor = Triangle(shifts, pt["mt"], pairs[0], s)
        vectors = [field.get(attachments[v], axis) for v in vertices]
        values = tensor.evaluate(
            vectors, (list(range(3)), list(range(3))), mu2, N=N, lam=lam
        )
        # Two traces carry (d ∓ if)/4 in the directed native order.
        sign = -1 if orientation == T1 else 1
        forms[orientation] = {k: sign * 0.5j * v / L[3] for k, v in values.items()}
    require(
        max(abs(forms[T1][k] - forms[T2][k]) for k in P) < 2e-13,
        "triangle orientation reversal",
    )
    T = {k: (forms[T1][k] + forms[T2][k]) / 2 for k in P}
    W = {k: P[k] + T[k] for k in P}
    beta = math.sqrt(1 - 4 * pt["mt"] ** 2 / s)
    cut = -8 / (32 * math.pi**2) * math.pi * (beta / 4 - beta**3 / 12)
    require(
        abs(P[0].imag - cut) < 1e-14 and abs(W[-1]) < 5e-15,
        "bubble discontinuity or summed closed pole",
    )
    return {
        "s_GeV2": s,
        "mt_GeV": pt["mt"],
        "mu2_GeV2": mu2,
        "bubble_cut_im": cut,
        "factors": {
            w: {str(k): encode(z) for k, z in values.items()}
            for w, values in ((B, P), (T1, forms[T1]), (T2, forms[T2]), ("sum", W))
        },
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--N", default=200, type=int)
    ap.add_argument("--lam", default=0.6, type=float)
    a = ap.parse_args()
    require(not a.out.exists(), "fresh output required")
    selected, _, _ = native.select()
    inputs = {
        "500": "archived",
        "1000": "authors",
        "640": "le4",
        "700": "q5zr",
        "680": str(Path(__file__).parent / "fixtures/holdout-680.json"),
    }
    t, c = time.perf_counter(), time.process_time()
    write(
        a.out,
        {k: calculate(point, selected, a.N, a.lam) for k, point in inputs.items()},
    )
    print(
        f"Five heavy form factors, two orientations. {time.perf_counter() - t:.3f} s wall, {time.process_time() - c:.3f} s process CPU."
    )
