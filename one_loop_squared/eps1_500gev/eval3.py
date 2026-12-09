"""Independent one-loop scalar masters through eps^3 on the physical sheet (archived 500 GeV binary64 chart).

Uses the public Feynman-parameter evaluator one_loop_squared/physical_box_pentagon/secdec1l.py of 806e96a
(the campaign used a byte-identical copy, src/secdec1l_806e96a.py, SHA-256 02a26f60...), with its module-level Laurent window extended from
eps^-2..eps^2 to eps^-2..eps^3 (P_HI = 3). Nothing else of the evaluator is changed: exact rational sector
decomposition, contour deformation of all variables with the sampled Im F <= 0 check, nested endpoint
subtraction, adaptive Genz-Malik cubature after the double-exponential map, Gamma(N-D/2) series.

Jobs (one process each, single-threaded):
  python -B src/eval3.py direct KEY [--lam 2] [--budget 2e6] [--tol 1e-9] [--D0 4|6] [--tag T]
  python -B src/eval3.py pinch KEY I [...]     (N-1 point integral with line I removed, D0=4)
  python -B src/eval3.py d6 KEY [...]          (same integral in D = 6 - 2 eps)
  python -B src/eval3.py assemble KEY [--tag T] (recurrence from the stored pinch/d6 records)
Records: results/raw/<KEY>-<kind>[-I]-<tag>.json with every Laurent coefficient eps^-2..eps^3, adaptive error
sums, evaluation counts, wall/CPU time, host load and source digests.
"""
import argparse
import hashlib
import json
import math
import os
import resource
import sys
import time
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
CAMP = paths.workdir()
sys.path.insert(0, str(paths.SECDEC_DIR))
import secdec1l as sd  # noqa: E402

sd.P_HI = 3                      # Laurent window eps^-2..eps^3 (the only change)
# Driver identity captured at process start. The campaign hashed __file__ when the record was written, so 24
# records produced by the pre-edit driver (edited 2026-12-09T10:54:51Z mid-run) carry the post-edit hash; those
# historical records are kept unchanged. New records store the start hash; a differing write-time hash is
# stored next to it as evidence that the file changed while the process ran.
DRIVER_SHA256_AT_START = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
POWERS = list(range(-2, 4))
RAW = CAMP / "results/raw"
DEFS = CAMP / "results/definitions.json"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def geometry(u, point):
    import defs
    return defs.geometry({"masses": u["masses"], "intervals": u["intervals"]}, point)


def integral(key, D0=4, pinch=None):
    d = json.loads(DEFS.read_text())
    u = d["unique"][key]
    m2, pairs = geometry(u, d["point"])
    I = sd.OneLoop(m2, pairs, key, 4)
    if pinch is not None:
        I = I.pinch(pinch, D0)
    elif D0 != 4:
        I = I.shifted(D0)
    return I, u


def series_json(out):
    return {str(p): [repr(out[p].real), repr(out[p].imag)] for p in POWERS}


def run(kind, key, idx, lam, budget, tol, tag, D0=4):
    I, u = integral(key, D0=(6 if kind == "d6" else D0), pinch=(idx if kind == "pinch" else None))
    import defs
    if kind == "pinch":   # stored under the pinched integral's own canonical key, shared by every parent
        label = f"{defs.key_hash(defs.canonical(I.m2, I.pairs))}-direct-{tag}"
    else:
        label = f"{key}-{kind}-{tag}"
    RAW.mkdir(parents=True, exist_ok=True)
    path = RAW / f"{label}.json"
    t0, c0 = time.time(), time.process_time()
    load0 = os.getloadavg()[0]
    out, info = I.laurent_adaptive(lam=lam, tol_abs=tol, max_evals=int(budget), korobov_p="de")
    rec = {"label": label, "kind": kind, "key": key, "pinch": idx, "N": I.N, "D0": I.D0,
           "masses2": [str(x) for x in I.m2], "pairs": {f"{a},{b}": str(v) for (a, b), v in I.pairs.items()},
           "method": {"algorithm": "secdec1l adaptive Genz-Malik/DE, eps-expanded", "lam": lam, "budget": int(budget),
                      "tol_abs": tol, "P_HI": sd.P_HI},
           "laurent": series_json(out), "err_sum": info["err_sum"], "evals": info["evals"],
           "sectors": info["sectors"], "wall_s": time.time() - t0, "cpu_s": time.process_time() - c0,
           "maxrss_kb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
           "load_start": load0, "load_end": os.getloadavg()[0],
           "utc_end": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "evaluator_sha256": sha(paths.SECDEC_DIR / "secdec1l.py"), "driver_sha256": DRIVER_SHA256_AT_START,
           "driver_hash_scope": "at process start",
           "definitions_sha256": sha(DEFS)}
    if sha(__file__) != DRIVER_SHA256_AT_START:
        rec["driver_sha256_at_write_differs"] = sha(__file__)
    if kind in ("pinch", "d6"):
        b, B = sd.OneLoop(*geometry(u, json.loads(DEFS.read_text())["point"]), key, 4).recurrence_b()
        rec["b"] = [str(x) for x in b]
        rec["B"] = str(B)
    tmp = path.with_suffix(".part")
    tmp.write_text(json.dumps(rec, indent=1) + "\n")
    tmp.rename(path)
    print(label, {p: out[p] for p in POWERS}, f"{rec['wall_s']:.0f}s", flush=True)
    return rec


def load_series(rec):
    return {int(p): complex(float(a), float(b)) for p, (a, b) in rec["laurent"].items()}


def assemble(key, tag, ptag="a"):
    """I_N^D = -1/2 sum_i b_i I_{N-1,i}^D + 1/2 ((N-5) + 2 eps) B I_N^{D+2}, D = 4 - 2 eps (analytic constants)."""
    d = json.loads(DEFS.read_text())
    u = d["unique"][key]
    N = u["lines"]
    import defs
    I = sd.OneLoop(*geometry(u, d["point"]), key, 4)
    b, B = I.recurrence_b()
    pin = []
    for i in range(N):
        P = I.pinch(i)
        ck = defs.key_hash(defs.canonical(P.m2, P.pairs))
        pin.append(json.loads((RAW / f"{ck}-direct-{ptag}.json").read_text()) if b[i] != 0 else
                   {"label": None, "laurent": {str(p): ["0", "0"] for p in POWERS}, "evals": 0, "err_sum": 0.0,
                    "wall_s": 0.0, "cpu_s": 0.0})
    hi = json.loads((RAW / f"{key}-d6-{tag}.json").read_text())
    vals = [load_series(r) for r in pin]
    v6 = load_series(hi)
    out = {}
    for p in POWERS:
        a = -0.5 * sum(float(bi) * v[p] for bi, v in zip(b, vals))
        s = (N - 5) * v6[p] + 2 * v6.get(p - 1, 0j) if p - 1 >= -2 else (N - 5) * v6[p]
        out[p] = a + 0.5 * float(B) * s
    rec = {"label": f"{key}-recurrence-{tag}", "kind": "recurrence", "key": key, "N": N, "b": [str(x) for x in b],
           "B": str(B), "laurent": series_json(out), "parts": {r["label"]: sha(RAW / f"{r['label']}.json") for r in pin + [hi] if r["label"]},
           "pinch_tag": ptag,
           "evals": sum(r["evals"] for r in pin + [hi]), "err_sum_weighted": sum(0.5 * abs(float(bi)) * r["err_sum"] for bi, r in zip(b, pin))
           + 0.5 * abs(float(B)) * (abs(N - 5) + 2) * hi["err_sum"],
           "wall_s_max_part": max(r["wall_s"] for r in pin + [hi]), "cpu_s": sum(r["cpu_s"] for r in pin + [hi])}
    rec["label"] = f"{key}-recurrence-{tag}{'' if ptag == 'a' else '-p' + ptag}"
    (RAW / f"{rec['label']}.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(rec["label"], out)
    return rec


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=("direct", "pinch", "d6", "assemble"))
    ap.add_argument("key")
    ap.add_argument("idx", nargs="?", type=int)
    ap.add_argument("--lam", type=float, default=2.0)
    ap.add_argument("--budget", type=float, default=2e6)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--tag", default="a")
    ap.add_argument("--ptag", default="a")
    a = ap.parse_args()
    if a.kind == "assemble":
        assemble(a.key, a.tag, a.ptag)
    else:
        run(a.kind, a.key, a.idx, a.lam, a.budget, a.tol, a.tag)
