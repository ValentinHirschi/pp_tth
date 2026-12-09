"""Cold route: native graph -> D-dim projected integrand -> exact Laporta IBP at rational D -> Thiele
reconstruction in D (verified at 3 fresh D points) -> exact rational coefficients of Gamma-function masters.

  python -B derive.py OUT.json [workers<=2] [D096,D097,...]

Ported from the producer's run_graphs.py; differences: exact Gaussian-rational colour and prefactor,
at most 2 single-threaded workers, both the package integrand hash (exact colour) and the producer-
compatible hash (binary64 colour) are recorded so that the two derivations can be compared.
"""
import hashlib
import json
import os
import sys
import time
from multiprocessing import Pool

from common import load_one, routes_by_name, require_pins, file_sha, HERE, write_json
import compute
import graphs

CLASS = ["D032", "D034", "D037", "D039", "D096", "D097", "D104", "D105"]
CONTROLS = ["D030", "D035", "D094", "D102", "D098", "D106"]
ORDER = ["D096", "D097", "D104", "D105", "D032", "D034", "D037", "D039", "D098", "D106", "D030", "D035", "D094", "D102"]
SOURCES = ("algebra.py", "graphs.py", "colour.py", "ibp.py", "compute.py", "derive.py", "common.py")


def integrand_key(b, producer_compatible=False):
    num = sorted((list(m), str(v)) for m, v in b["num"].items())
    col = ([b["colour_float"].real, b["colour_float"].imag] if producer_compatible else b["colour"].to_json())
    return hashlib.sha256(json.dumps([num, [sorted(d.items()) for d in b["dens"]], b["i_pow"], b["real"], col]).encode()).hexdigest()


def one(name):
    t0 = time.perf_counter()
    R = routes_by_name(load_one())
    r = R[name]
    tb = time.perf_counter()
    b = graphs.build(r)
    t_build = time.perf_counter() - tb
    gc = compute.graph_coefficients(r, name)
    fam = gc["family"]
    return {
        "name": name, "id": r["id"], "weight": r["weight"],
        "colour": b["colour"].to_json(), "colour_text": b["colour"].text(),
        "colour_binary64_gellmann": [b["colour_float"].real, b["colour_float"].imag],
        "i_pow": b["i_pow"], "loop_sign": b["real"],
        "prefactor": gc["prefactor"].to_json(), "prefactor_text": gc["prefactor"].text(),
        "integrand_sha256": integrand_key(b), "integrand_sha256_producer_compatible": integrand_key(b, True),
        "numerator_terms": len(b["num"]),
        "family": {"props": [sorted(p.items()) for p in fam.props], "isps": fam.isps},
        "masters": {",".join(map(str, nu)): {"P": [str(c) for c in rf.P], "Q": [str(c) for c in rf.Q]}
                    for nu, rf in gc["coeffs"].items()},
        "points": gc["points"],
        "per_point": gc["per_point"],
        "seconds": {"build": t_build, "reconstruction": gc["seconds"], "total": time.perf_counter() - t0},
    }


TIMING_KEYS = ("per_point", "seconds")


def split_timings(out):
    """separate run timings (per_point stats, seconds, wall_seconds, workers) from the exact data"""
    data = {k: v for k, v in out.items() if k not in ("wall_seconds", "workers", "graphs")}
    data["graphs"] = {}
    tim = {"wall_seconds": out.get("wall_seconds"), "workers": out.get("workers"), "graphs": {}}
    for n in sorted(out["graphs"], key=ORDER.index):
        g = out["graphs"][n]
        data["graphs"][n] = {k: v for k, v in g.items() if k not in TIMING_KEYS}
        tim["graphs"][n] = {k: g[k] for k in TIMING_KEYS if k in g}
    return data, tim


def main():
    require_pins()
    outp = sys.argv[1]
    workers = min(2, int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    names = sys.argv[3].split(",") if len(sys.argv) > 3 else ORDER
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    t0 = time.perf_counter()
    with Pool(workers) as p:
        res = p.map(one, names, chunksize=1)
    out = {"schema": "qqbar-incoming-nonabelian-coeffs/1",
           "source_sha256": {f: file_sha(HERE / f) for f in SOURCES},
           "workers": workers, "wall_seconds": time.perf_counter() - t0,
           "graphs": {r["name"]: r for r in res}}
    data, timings = split_timings(out)
    write_json(outp, data, timings)
    for r in res:
        print(r["name"], r["colour_text"], r["points"], "%.1fs" % r["seconds"]["total"], list(r["masters"]), flush=True)


if __name__ == "__main__":
    main()
