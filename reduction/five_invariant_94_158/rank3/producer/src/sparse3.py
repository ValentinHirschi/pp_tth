"""Factor-adapted lower-set reconstruction of numerator-rank-3 words of native mask 158.

Structure used (all derived/certified before interpolation):
  * denominators: the certified per-entry factor exponents of cert-158 (whole sector,
    rank-3 entries included) -- D_{w,r} = D_eps(eps) * D_kin(s, t13, t23);
  * variable separation / crossing: ptbar enters the 158 integrand only through the
    numerators d7 and k.ptbar, i.e. through the three invariants
        a1 = 2 p1.ptbar = 1 - t14,   a2 = 2 p2.ptbar = 1 - t24,
        a3 = 2 pt.ptbar = h + 2 - s - t13 - t14 - t23 - t24,
    and ptbar^2 = 1.  In adapted coordinates z = (eps, a1, a2, a3, s, t13, t23) the
    numerator N = b * D is a polynomial whose (a1, a2, a3) total degree is bounded by
    the ptbar rank of the word (measured, not assumed, see `degrees`), while h, t14, t24
    remain recoverable exactly: t14 = 1 - a1, t24 = 1 - a2, h = a3 + s + t13 + t23 - a1 - a2.
  * degrees: per entry, measured on univariate lines in adapted coordinates (single
    coordinates, rational total, a total, kinematic total, two joint lines with eps).
N is then interpolated on the LOWER SET union_e {k : per-axis and all total-degree bounds of
entry e} of a random tensor grid, instead of the full tensor grid.  Every coefficient outside
an entry's own set must vanish, and the result must reproduce fresh probes at random
off-grid points (holdouts), else exit 1.

subcommands (python -B sparse3.py ...):
  degrees  WID OUT.json [--prime P]
  recon    WID DEG.json PRIME OUTDIR [--workers W] [--chunk C] [--seed S] [--drop AXIS]
WID = word id 'w' + '_'.join(word) with m for minus, e.g. w0_1_2_1_2_0_m1_1_0_0_m2.
"""

import argparse
import gzip
import json
import random
import resource
import sys
import time
import zlib
from multiprocessing import get_context
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
OLD = CAMP.parent / "five-invariant-s94-158-1ghWpD0n"
sys.path.insert(0, str(OLD / "src"))
sys.path.insert(0, str(HERE))
import factors as FA  # noqa: E402
from cert import newton_np  # noqa: E402
from lowerset import LowerSet, lower_set_from_constraints  # noqa: E402

import os
M = int(os.environ.get("RANK3_MASK", "158"))
# 158: ptbar enters via d7, k.ptbar -> a1 = 2 p1.ptbar = 1-t14, a2 = 2 p2.ptbar = 1-t24; rational s, t13, t23
#  94: pt    enters via d8, k.pt    -> a1 = 2 p1.pt    = 1-t13, a2 = 2 p2.pt    = 1-t23; rational s, t14, t24
# both: a3 = 2 pt.ptbar = h + 2 - s - t13 - t14 - t23 - t24
AX = ("eps", "a1", "a2", "a3", "s", "t13", "t23") if M == 158 else ("eps", "a1", "a2", "a3", "s", "t14", "t24")
A_AX = (1, 2, 3)
R_AX = (4, 5, 6)
COORD_MAP = {158: {"a1": "1 - t14", "a2": "1 - t24", "a3": "h + 2 - s - t13 - t14 - t23 - t24",
                   "inverse": "t14 = 1 - a1, t24 = 1 - a2, h = a3 + s + t13 + t23 - a1 - a2"},
             94: {"a1": "1 - t13", "a2": "1 - t23", "a3": "h + 2 - s - t13 - t14 - t23 - t24",
                  "inverse": "t13 = 1 - a1, t23 = 1 - a2, h = a3 + s + t14 + t24 - a1 - a2"}}


def wid(word):
    return "w" + "_".join(str(x).replace("-", "m") for x in word)


def word_of(w):
    return tuple(int(x.replace("m", "-")) for x in w[1:].split("_"))


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, file=sys.stderr, flush=True)


def to_native(Z, P):
    """Z (n,7) adapted residues -> X (n,5) = (s,t13,t14,t23,t24), E, H residues."""
    Z = np.asarray(Z, dtype=np.int64) % P
    if M == 158:
        e, a1, a2, a3, s, t13, t23 = Z.T
        t14 = (1 - a1) % P
        t24 = (1 - a2) % P
        h = (a3 + s + t13 + t23 - a1 - a2) % P
    else:
        e, a1, a2, a3, s, t14, t24 = Z.T
        t13 = (1 - a1) % P
        t23 = (1 - a2) % P
        h = (a3 + s + t14 + t24 - a1 - a2) % P
    X = np.stack([s, t13, t14, t23, t24], axis=1)
    return X, e, h


def _chunk(args):
    X, E, P, words, HS = args
    import vfield
    rows, wl, vals, good, roots, tim = vfield.batch(M, X, E, P, words=words, Hs=HS)
    return rows, wl, vals, good


def probe_adapted(words, Z, P, workers=8, chunk=2000):
    X, E, H = to_native(Z, P)
    n = len(E)
    jobs = [(X[i:i + chunk], E[i:i + chunk], P, list(words), H[i:i + chunk]) for i in range(0, n, chunk)]
    if workers <= 1 or len(jobs) == 1:
        res = [_chunk(j) for j in jobs]
    else:
        with get_context("fork").Pool(min(workers, len(jobs))) as pool:
            res = pool.map(_chunk, jobs, chunksize=1)
    rows, wl = res[0][0], res[0][1]
    vals = np.concatenate([r[2] for r in res], axis=2)
    good = np.concatenate([r[3] for r in res])
    return rows, wl, vals, good


_CERT = {}


def load_entries(word):
    if M not in _CERT:  # parse the certified whole-sector file once per process
        _CERT[M] = json.loads(gzip.decompress((OLD / f"out/cert/cert-{M}.json.gz").read_bytes()))
    cert = _CERT[M]
    ents = [e for e in cert["entries"] if tuple(e[0]) == tuple(word)]
    return cert["factor_names"], ents


def den_values(names, ents, Z, P):
    """(n_entries, n) per-entry denominators D_e at adapted points Z."""
    X, E, H = to_native(Z, P)
    kin = FA.KIN[M]
    fval = {}
    for nm in names:
        if nm.startswith("eps:"):
            aa, bb = map(int, nm[4:-1].split("+"))
            fval[nm] = (aa + bb * E) % P
        else:
            fval[nm] = FA.ev_np(kin[nm][0], X, P)
    D = np.ones((len(ents), len(E)), dtype=np.int64)
    for i, e in enumerate(ents):
        for nm in names:
            for _ in range(e[2][nm]):
                D[i] = D[i] * fval[nm] % P
    return D


def sample_N(word, names, ents, Z, P, workers=8, chunk=2000):
    rows, wl, vals, good = probe_adapted([word], Z, P, workers, chunk)
    ridx = {r: j for j, r in enumerate(rows)}
    V = np.stack([vals[0, ridx[e[1]]] for e in ents])
    D = den_values(names, ents, Z, P)
    return V * D % P, good, rows


# ------------------------------------------------------------------ degrees in adapted coordinates
def cmd_degrees(a):
    word = word_of(a.wid)
    names, ents = load_entries(word)
    P = a.prime
    rng = random.Random(zlib.crc32(a.wid.encode()) + P)
    z0 = np.array([rng.randrange(2, P - 1) for _ in AX], dtype=np.int64)
    lines = {}
    for j, v in enumerate(AX):
        d = np.zeros(7, dtype=np.int64)
        d[j] = 1
        lines[v] = d
    def rnd(ax):
        d = np.zeros(7, dtype=np.int64)
        for j in ax:
            d[j] = rng.randrange(1, P)
        return d
    lines["rat"] = rnd(R_AX)
    lines["a"] = rnd(A_AX)
    lines["kin"] = rnd(A_AX + R_AX)
    lines["joint1"] = rnd(range(7))
    lines["joint2"] = rnd(range(7))
    n = a.npts
    ts = np.arange(1, n + 1, dtype=np.int64)
    allZ = np.concatenate([(z0[None, :] + ts[:, None] * d[None, :]) % P for d in lines.values()])
    t0 = time.perf_counter()
    N, good, rows = sample_N(word, names, ents, allZ, P, a.workers)
    tp = time.perf_counter() - t0
    if not good.all():
        raise SystemExit("non-generic line point; change prime")
    out = {"wid": a.wid, "word": list(word), "prime": P, "points_per_line": n, "probe_points": int(len(allZ)),
           "probe_seconds": tp, "entries": []}
    degs = {}
    for li, key in enumerate(lines):
        Y = N[:, li * n:(li + 1) * n]
        C = newton_np(ts.tolist(), Y, P)
        for i in range(len(ents)):
            nz = np.nonzero(C[i])[0]
            dg = int(nz[-1]) if len(nz) else -1
            if dg > n - 6:
                raise SystemExit(f"line {key}: degree {dg} too close to {n} points")
            degs.setdefault(i, {})[key] = dg
    for i, e in enumerate(ents):
        out["entries"].append({"row": e[1], "degrees_adapted": degs[i], "cert_degrees_original": e[3]})
    mx = {k: max(d[k] for d in degs.values()) for k in lines}
    out["max_degrees_adapted"] = mx
    ok = all(d["joint1"] == d["joint2"] for d in degs.values())
    out["joint_lines_agree"] = ok
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "entries"}))


def entry_constraints(dg):
    """Per-entry lower set constraints from adapted-coordinate degrees."""
    box = [dg[v] for v in AX]
    groups = [(R_AX, dg["rat"]), (A_AX, dg["a"]), (A_AX + R_AX, dg["kin"]), (tuple(range(7)), dg["joint1"])]
    return box, groups


def build_lowerset(degdoc, drop=None):
    Ks = []
    cons = []
    for e in degdoc["entries"]:
        dg = dict(e["degrees_adapted"])
        if drop:  # deliberately under-estimated bound (negative control)
            dg[drop] = max(0, dg[drop] - 1)
        if min(dg.values()) < 0:
            cons.append(None)
            continue
        box, groups = entry_constraints(dg)
        cons.append((box, groups))
        Ks.append(lower_set_from_constraints(box, groups))
    K = unique_rows(np.concatenate(Ks))
    return K, cons


def unique_rows(K):
    """== np.unique(K, axis=0) for exponent rows (entries < 64), via packed int64 keys (same lexicographic order)."""
    K = np.asarray(K, dtype=np.int64)
    d = K.shape[1]
    w = 64 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    u = np.unique(K @ w)
    return np.stack([(u // w[j]) % 64 for j in range(d)], axis=1)


def in_entry_set(K, con):
    box, groups = con
    ok = (K <= np.array(box)[None, :]).all(axis=1)
    for g, b in groups:
        ok &= K[:, list(g)].sum(axis=1) <= b
    return ok


def cmd_recon(a):
    word = word_of(a.wid)
    names, ents = load_entries(word)
    P = a.prime
    deg = json.loads(Path(a.deg).read_text())
    t0 = time.perf_counter()
    K, cons = build_lowerset(deg, a.drop)
    rng = random.Random(a.seed * 1000003 + P)
    maxk = K.max(axis=0)
    nodes = []
    for j in range(7):
        s = set()
        while len(s) < maxk[j] + 1:
            s.add(rng.randrange(2, P - 1))
        nodes.append(sorted(s))
    L = LowerSet(K, nodes, P)
    Zg = L.points()
    tset = time.perf_counter() - t0
    # holdout points (random, off-grid)
    Zh = np.array([[rng.randrange(2, P - 1) for _ in range(7)] for _ in range(a.holdouts)], dtype=np.int64)
    t1 = time.perf_counter()
    N, good, rows = sample_N(word, names, ents, np.concatenate([Zg, Zh]), P, a.workers, a.chunk)
    tprobe = time.perf_counter() - t1
    if not good.all():
        raise SystemExit(f"{(~good).sum()} non-generic points; change --seed")
    Ng, Nh = N[:, :L.n], N[:, L.n:]
    t2 = time.perf_counter()
    C = L.interpolate(Ng)
    tint = time.perf_counter() - t2
    t3 = time.perf_counter()
    viol = 0
    for i, con in enumerate(cons):
        if con is None:
            viol += int((C[i] != 0).sum())
            continue
        viol += int(((C[i] != 0) & ~in_entry_set(K, con)).sum())
    pred = L.evaluate(C, Zh)
    hold_bad = int((pred != Nh).sum())
    # degree attainment per entry (no over-estimate)
    notatt = 0
    for i, con in enumerate(cons):
        if con is None:
            continue
        nz = C[i] != 0
        dg = deg["entries"][i]["degrees_adapted"]
        for j, v in enumerate(AX):
            notatt += int(K[nz, j].max() != (max(0, dg[v] - 1) if a.drop == v else dg[v]))
    tchk = time.perf_counter() - t3
    tensor = int(np.prod(maxk + 1))
    od = Path(a.outdir)
    od.mkdir(parents=True, exist_ok=True)
    nzc = [(i, np.nonzero(C[i])[0]) for i in range(len(ents))]
    np.savez_compressed(od / f"{a.wid}-{P}.npz", K=K.astype(np.int8), nodes=np.array(nodes, dtype=object),
                        ent=np.concatenate([np.full(len(ix), i, dtype=np.int32) for i, ix in nzc]),
                        exp=np.concatenate([K[ix] for _, ix in nzc]).astype(np.int8),
                        res=np.concatenate([C[i, ix] for i, ix in nzc]))
    meta = {"wid": a.wid, "word": list(word), "prime": P, "seed": a.seed, "axes": list(AX),
            "rows": [e[1] for e in ents], "lower_set_points": int(L.n), "tensor_box_points": tensor,
            "holdout_points": a.holdouts, "probe_points_total": int(L.n + a.holdouts),
            "nonzero_coefficients": int(sum(len(ix) for _, ix in nzc)),
            "outside_entry_set_nonzero": viol, "holdout_mismatches": hold_bad, "degrees_not_attained": notatt,
            "drop_control": a.drop,
            "seconds": {"setup": tset, "probes": tprobe, "interpolation": tint, "checks": tchk},
            "maxrss_MB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
            "maxrss_children_MB": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024,
            "workers": a.workers, "chunk": a.chunk}
    (od / f"{a.wid}-{P}.json").write_text(json.dumps(meta) + "\n")
    print(json.dumps(meta))
    if viol or hold_bad or notatt:
        sys.exit("consistency check failed")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    d = sp.add_parser("degrees")
    d.add_argument("wid")
    d.add_argument("out")
    d.add_argument("--prime", type=int, default=2147482873)
    d.add_argument("--npts", type=int, default=48)
    d.add_argument("--workers", type=int, default=8)
    r = sp.add_parser("recon")
    r.add_argument("wid")
    r.add_argument("deg")
    r.add_argument("prime", type=int)
    r.add_argument("outdir")
    r.add_argument("--workers", type=int, default=8)
    r.add_argument("--chunk", type=int, default=2000)
    r.add_argument("--seed", type=int, default=0)
    r.add_argument("--holdouts", type=int, default=40)
    r.add_argument("--drop", default=None)
    a = ap.parse_args()
    {"degrees": cmd_degrees, "recon": cmd_recon}[a.cmd](a)


if __name__ == "__main__":
    main()
