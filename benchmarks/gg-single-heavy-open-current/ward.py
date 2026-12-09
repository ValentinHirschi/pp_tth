"""External-gluon Ward replacements on the three massive-vertex orientations at one native event."""

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(
    0, str(Path(__file__).resolve().parent.parent / "gg-factorized-top-current")
)

import kin
import native
import numpy as np
import oneloop as ol
from generate import decode_series
from inventory import read, require, write
from physical_current import dressed_colour, light_current


def hard_ward(ev, graphs, tops):
    """Retain absolute norms even when one triplet's own bubble has an exact zero."""
    cases = {}
    for leg in (1, 2):
        for mode in ("helicity", "helicity_ref_top", "time_like"):
            polarizations = {}
            for x in ev.hel:
                state = kin.states(
                    ev.pt, x["h"], "helicity" if mode == "time_like" else mode
                )
                other = (
                    np.array([1.0, 0.0, 0.0, 0.0])
                    if mode == "time_like"
                    else state[f"e{3 - leg}"]
                )
                polarizations[x["h"][:2]] = {
                    f"g{leg}": ev.pt["momenta"][leg - 1].astype(complex),
                    f"g{3 - leg}": other,
                }
            lights = {}
            for (closed, _), graph in graphs.items():
                if closed not in lights:
                    (top,) = [b for b in graph.blocks if b["mode"] == "string"]
                    lights[closed] = light_current(
                        ev, graph, top, dressed_colour(graph, top), polarizations
                    )
            rows = {}
            for word, (kappa, tensor) in tops.items():
                residual, bubble = np.zeros(3), np.zeros(3)
                colours = {
                    closed: np.einsum("abc,cij->abij", c, kappa * kin.TG)
                    * graphs[closed, word].weight
                    * (-1j)
                    for closed, (c, _) in lights.items()
                }
                for x in ev.hel:
                    current = np.einsum(
                        "i,knij,j->kn", x["st"]["ubar"], tensor.c, x["st"]["v"]
                    )
                    contractions = {}
                    for closed, (_, vs) in lights.items():
                        vector = vs[x["h"][:2]]
                        result = sum(
                            (ol.Ser(current[:, mu]) * v for mu, v in enumerate(vector)),
                            ol.Ser.const(0.0),
                        )
                        contractions[closed] = np.asarray(
                            [result.coef(k) * colours[closed] for k in (-2, -1, 0)]
                        )
                    residual += np.sum(
                        abs(sum(contractions.values())) ** 2, axis=(1, 2, 3, 4)
                    )
                    bubble += np.sum(abs(contractions["B"]) ** 2, axis=(1, 2, 3, 4))
                residual, bubble = np.sqrt(residual), np.sqrt(bubble)
                rows[word] = {
                    "triplet_norm": residual.tolist(),
                    "bubble_norm": bubble.tolist(),
                    "ratio": [
                        float(v / b) if b else None for v, b in zip(residual, bubble)
                    ],
                }
            cases[f"leg{leg}_{mode}"] = rows
    return cases


def evaluate(file, point):
    r = read(file)
    pt = native.physical_point(point)
    require(
        r["closed_mass_GeV"] == pt["mt"] and r["event"] == native.event(pt),
        "Ward event or closed mass",
    )
    quadrature = r["quadrature"]
    kernels = native.HybridKernels(
        quadrature["N_box"], quadrature["lambda"], r["fresh_families"]
    )
    ev = native.engine.Evaluator(pt, r["mu2_GeV2"], kc=kernels)
    selected, _, _ = native.select()
    graphs = {
        tuple(m["word"].split(" x ")): native.HeavyGraph(
            m["route"], pt["momenta"], pt["mt"]
        )
        for m in selected
    }
    tops = {
        w: (complex(*t["kappa"]), decode_series(t["series"]))
        for w, t in r["top_tensors"].items()
    }
    return hard_ward(ev, graphs, tops)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", required=True)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "fresh output required")
    start = time.perf_counter()
    write(args.out, evaluate(args.native, args.point))
    print(
        f"Two external Ward replacements, 11 triplets and both physical references. {time.perf_counter() - start:.3f} s wall."
    )
