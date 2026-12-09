"""Dense finite-field reconstruction of symbolic-h numerators on a tensor grid.

Each entry is multiplied by its sampled denominator factors and interpolated
using successive inverse Vandermonde transforms. One surplus node is used for
epsilon, h and each of the three rational axes. Polynomial axes use their
measured degree plus one nodes. Check both attainment and violations of every
measured coordinate and total degree. The rational, polynomial, kinematic and
joint totals exclude h, which was measured separately.
"""

import argparse
import json
import random
import sys
import time
from multiprocessing import get_context
from pathlib import Path

import numpy as np

import factors as FA
from shared import VARS, features, read_json, structure_path


def _chunk(args):
    mask, X, E, P, words, HS, fixed = args
    import vfield

    rows, wl, vals, good, _, _ = vfield.batch(mask, X, E, P, words=words, Hs=HS, fixed=fixed)
    return rows, wl, vals, good


def vandermonde_inverse(nodes, P):
    """Exact inverse of V_ij = x_i^j mod P (n x n), Python ints."""
    n = len(nodes)
    A = [[pow(x, j, P) for j in range(n)] + [int(i == k) for k in range(n)] for i, x in enumerate(nodes)]
    for c in range(n):
        r = next(i for i in range(c, n) if A[i][c])
        A[c], A[r] = A[r], A[c]
        inv = pow(A[c][c], -1, P)
        A[c] = [v * inv % P for v in A[c]]
        for i in range(n):
            if i != c and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % P for x, y in zip(A[i], A[c])]
    return np.array([row[n:] for row in A], dtype=np.int64)


def interp_axis(V, axis, nodes, P, chunk=8192):
    """Monomial coefficients along one axis, C = Vinv . values, exact int64 mod P.

    Processed in cache-sized row chunks with reused buffers: large numpy temporaries
    are mmapped per operation and page-fault-bound on a contended kernel."""
    Vi = vandermonde_inverse(nodes, P)
    ViT = np.ascontiguousarray(Vi.T)  # (j, k)
    V = np.moveaxis(V, axis, -1)
    sh = V.shape
    V2 = np.ascontiguousarray(V).reshape(-1, sh[-1])
    for i in range(0, V2.shape[0], chunk):
        X = V2[i : i + chunk]
        T = X[:, :, None] * ViT[None, :, :]
        np.remainder(T, P, out=T)
        X[:] = T.sum(axis=1) % P
    return np.moveaxis(V2.reshape(sh), -1, axis)


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, file=sys.stderr, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mask", type=int)
    ap.add_argument("rank", type=int, choices=(1, 2))
    ap.add_argument("--fixed", type=Path, required=True)
    ap.add_argument("--structure", type=Path)
    ap.add_argument("prime", type=int)
    ap.add_argument("outdir")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--chunk", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    P = a.prime
    cert = read_json(a.structure or structure_path(a.mask))
    ents = [e for e in cert["entries"] if features(e[0], a.mask)[2] <= a.rank]
    rvars = FA.RATIONAL_VARS[a.mask]
    pvars = FA.POLY_VARS[a.mask]

    def deg(v):
        return max(e[3][v] for e in ents)

    axes = [("eps", deg("eps") + 2), ("h", deg("h") + 2)]
    axes += [(v, deg(v) + 1) for v in pvars] + [(v, deg(v) + 2) for v in rvars]
    rng = random.Random(a.seed * 1000003 + P + a.mask)
    nodes = {}
    for v, n in axes:
        s = set()
        while len(s) < n:
            s.add(rng.randrange(2, P - 1))
        nodes[v] = sorted(s)
    shape = [n for _, n in axes]
    npts = int(np.prod(shape))
    grids = np.meshgrid(*[np.array(nodes[v], dtype=np.int64) for v, _ in axes], indexing="ij")
    flatg = {v: g.reshape(-1) for (v, _), g in zip(axes, grids)}
    X = np.zeros((npts, 5), dtype=np.int64)
    for v in VARS:
        if v in flatg:
            X[:, VARS.index(v)] = flatg[v]
    E = flatg["eps"]
    HS = flatg.get("h")
    words = sorted({tuple(e[0]) for e in ents})
    t0 = time.perf_counter()
    jobs = [
        (a.mask, X[i : i + a.chunk], E[i : i + a.chunk], P, words, HS[i : i + a.chunk], a.fixed)
        for i in range(0, npts, a.chunk)
    ]
    with get_context("fork").Pool(a.workers) as pool:
        res = pool.map(_chunk, jobs, chunksize=1)
    t1 = time.perf_counter()
    log(f"probes done: {npts} points in {t1 - t0:.1f} s")
    rows, wl = res[0][0], res[0][1]
    good = np.concatenate([r[3] for r in res])
    if not good.all():
        raise SystemExit(f"{(~good).sum()} non-generic grid points; change --seed")
    widx = {w: i for i, w in enumerate(wl)}
    ridx = {r: j for j, r in enumerate(rows)}
    sel = [(widx[tuple(e[0])], ridx[e[1]]) for e in ents]
    V = np.concatenate([r[2][[i for i, _ in sel], [j for _, j in sel], :] for r in res], axis=1)
    del res
    # multiply by per-entry denominators: group entries by exponent signature, one pass in total
    kin = FA.KIN[a.mask]
    names = cert["factor_names"]
    fval = {}
    for nm in names:
        if nm.startswith("eps:"):
            aa, bb = map(int, nm[4:-1].split("+"))
            fval[nm] = (aa + bb * E) % P
        else:
            fval[nm] = FA.ev_np(kin[nm][0], X, P)
    sig = {}
    for i, e in enumerate(ents):
        sig.setdefault(tuple(e[2].get(nm, 0) for nm in names), []).append(i)
    for key, idx in sig.items():
        D = np.ones(npts, dtype=np.int64)
        for nm, k in zip(names, key):
            for _ in range(k):
                D = D * fval[nm] % P
        for i in idx:  # row-wise in place (no large temporaries)
            np.multiply(V[i], D, out=V[i])
            np.remainder(V[i], P, out=V[i])
    log(f"denominators applied ({len(sig)} exponent signatures)")
    t2 = time.perf_counter()
    V = V.reshape([len(ents)] + shape)
    for ax, (v, _) in enumerate(axes):
        V = interp_axis(V, ax + 1, nodes[v], P)
        log(f"interpolated axis {v}")
    t3 = time.perf_counter()
    # consistency checks
    K = np.indices(shape).reshape(len(shape), -1)  # exponent vectors
    names_ax = [v for v, _ in axes]
    ke = K[0]
    kp = K[[names_ax.index(v) for v in pvars]].sum(0)
    kr = K[[names_ax.index(v) for v in rvars]].sum(0)
    kvar = {v: K[i] for i, (v, _) in enumerate(axes)}
    viol, notattained = 0, 0
    C = V.reshape(len(ents), -1)
    out_ent, out_exp, out_res = [], [], []
    for i, e in enumerate(ents):
        dg = e[3]
        nzm = C[i] != 0
        allowed = (
            (ke <= dg["eps"])
            & (kp <= dg["poly"])
            & (kr <= dg["rat"])
            & (kp + kr <= dg["kin"])
            & (ke + kp + kr <= dg["joint1"])
        )
        for v in list(pvars) + list(rvars) + ["h"]:
            allowed &= kvar[v] <= dg[v]
        viol += int((nzm & ~allowed).sum())
        if nzm.any():
            att = [
                int(ke[nzm].max()) == dg["eps"],
                int(kp[nzm].max()) == dg["poly"],
                int(kr[nzm].max()) == dg["rat"],
                int((kp + kr)[nzm].max()) == dg["kin"],
                int((ke + kp + kr)[nzm].max()) == dg["joint1"],
            ]
            att += [int(kvar[v][nzm].max()) == dg[v] for v in list(pvars) + list(rvars) + ["h"]]
            notattained += sum(1 for x in att if not x)
        idx = np.nonzero(nzm)[0]
        out_ent.append(np.full(len(idx), i, dtype=np.int32))
        out_exp.append(K[:, idx].T.astype(np.int8))
        out_res.append(C[i, idx])
    if viol or notattained:
        sys.exit("degree consistency check failed")
    t4 = time.perf_counter()
    od = Path(a.outdir)
    od.mkdir(parents=True, exist_ok=True)
    meta = {
        "mask": a.mask,
        "prime": P,
        "seed": a.seed,
        "h_variable": True,
        "axes": [v for v, _ in axes],
        "shape": shape,
        "grid_points": npts,
        "entries": len(ents),
        "words": len(words),
        "entry_keys": [[list(e[0]), e[1]] for e in ents],
        "nonzero_coefficients": int(sum(len(x) for x in out_res)),
        "dense_tensor_coefficients": int(len(ents) * npts),
        "degree_bound_violations": viol,
        "degree_bounds_not_attained": notattained,
        "seconds": {"probes": t1 - t0, "denominators": t2 - t1, "interpolation": t3 - t2, "checks": t4 - t3},
        "workers": a.workers,
        "chunk": a.chunk,
    }
    np.savez_compressed(
        od / f"res-{a.mask}-{P}.npz",
        ent=np.concatenate(out_ent),
        exp=np.concatenate(out_exp),
        res=np.concatenate(out_res),
    )
    (od / f"res-{a.mask}-{P}.json").write_text(json.dumps(meta) + "\n")
    print(json.dumps({k: v for k, v in meta.items() if k != "entry_keys"}))


if __name__ == "__main__":
    main()
