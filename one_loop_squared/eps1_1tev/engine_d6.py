"""Independent (zero-secdec1l) D = 6 - 2 eps boxes and pentagons at the authors 1 TeV EXACT chart, via the reusable
high-dimension-shift engine of the 500 GeV seven-pentagon refinement (read-only import, sha256 pinned in
pins/indep_dimshift_engine.sha256). Three configurations as in that refinement (A: m_pow 2, eta0 1.2, series;
B: m_pow 3, eta0 1.5, series; C: m_pow 3, eta0 2.0, Cauchy DFT r = 0.08). Reads NO campaign integration record
and NO AMFlow value. Empirical spread only; no 500 GeV calibration is imported.
  python -B src/engine_d6.py [boxes|pentagons|all] -> results/engine_d6.json (frozen with sha256 in the output)"""
import hashlib, json, math, sys, time, resource, os
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
ENGD = HERE
PIN = paths.ENGINE_SHA256
assert hashlib.sha256((ENGD / "indep_dimshift_engine.py").read_bytes()).hexdigest() == PIN, "engine changed"
sys.path.insert(0, str(ENGD))
import indep_dimshift_engine as ENG  # noqa: E402
DRIVER_SHA = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()   # hashed at process entry
sys.path.insert(0, str(HERE))
import defs  # noqa: E402

CFG = {"A": dict(mp=2, eta0=1.2, ngl={3: 48, 4: 40, 5: 28}, mode="series"),
       "B": dict(mp=3, eta0=1.5, ngl={3: 64, 4: 48, 5: 32}, mode="series"),
       "C": dict(mp=3, eta0=2.0, ngl={3: 72, 4: 56, 5: 36}, mode="cauchy")}


def run(which):
    d = json.loads((CAMP / "results/definitions.json").read_text())
    r_c, M_c = 0.08, 24
    eps_c = r_c * np.exp(2j * math.pi * (np.arange(M_c) + 0.5) / M_c)
    caches = {k: {} for k in CFG}
    out = {}
    for key, u in sorted(d["unique"].items(), key=lambda kv: (kv[1]["lines"], min(kv[1]["columns"]["gg"]))):
        n = u["lines"]
        if n < 4 or (which == "boxes" and n != 4) or (which == "pentagons" and n != 5):
            continue
        m2, pairs = defs.geometry(u, d["point"])
        assert ENG.key_hash_from_geom(m2, pairs) == key, key
        t0, c0 = time.time(), time.process_time()
        vals = {}
        for c, cf in CFG.items():
            if cf["mode"] == "series":
                v = ENG.eval_I_ND_shift_series(m2, pairs, 6, cf["mp"], 6, cf["ngl"], eta0=cf["eta0"], cache=caches[c])
                vals[c] = {p: complex(v[p + 1]) for p in range(-1, 5)}
            else:
                raw = ENG.eval_I_ND_shift_cauchy(m2, pairs, 6, cf["mp"], eps_c, cf["ngl"], eta0=cf["eta0"], cache=caches[c])
                vals[c] = {p: complex(np.mean(raw * eps_c ** (-p))) for p in range(-1, 5)}
        out[key] = {"lines": n, "gg_columns": u["columns"]["gg"], "orders": {
            str(p): {c: [vals[c][p].real, vals[c][p].imag] for c in CFG} | {
                "spread_BC": abs(vals["B"][p] - vals["C"][p]), "spread_AB": abs(vals["A"][p] - vals["B"][p])}
            for p in range(-1, 5)}, "uv_pole_max": max(abs(vals[c][-1]) for c in CFG),
            "wall_s": time.time() - t0, "cpu_s": time.process_time() - c0}
        print(key, n, u["columns"]["gg"], f"uv {out[key]['uv_pole_max']:.1e}",
              " ".join(f"e{p}:{out[key]['orders'][str(p)]['spread_BC']:.1e}" for p in range(0, 4)), f"{out[key]['wall_s']:.0f}s", flush=True)
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.time()
    res = run(which)
    doc = {"schema": "private.one-loop-square-authors-positive.engine-d6/1", "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "engine_sha256": PIN, "driver_sha256_at_entry": DRIVER_SHA, "configs": {k: {kk: (vv if kk != "ngl" else {str(a): b for a, b in vv.items()}) for kk, vv in v.items()} for k, v in CFG.items()},
           "results": res, "wall_s": time.time() - t0, "maxrss_kb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
           "load": os.getloadavg()}
    p = CAMP / f"results/engine_d6_{which}.json"
    p.write_text(json.dumps(doc, indent=1) + "\n")
    print("wrote", p, hashlib.sha256(p.read_bytes()).hexdigest(), f"{doc['wall_s']:.0f}s")
