"""Stage 2c: reconstruct the unknown irreducible denominator factors as explicit
polynomials in the three rational invariants (mask 94: s,t14,t24; mask 158: s,t13,t23).

For B random base points (other variables random, polynomial variables random) the
LCM denominator along the first rational variable u is obtained from a random
combination of all coefficients (batched evaluator, p < 2^31), the matched named
factors are divided out, and the remainder is split by multiplicity (squarefree
decomposition).  Each multiplicity group W_m(u) (monic) is matched with an ansatz
sum c_ijk u^i v^j w^k (i<=du, j,k<=dv) by a homogeneous linear system across the
base points; the 1-dimensional nullspace gives the factor up to normalisation.

usage: python -B factorfit.py MASK OUT.json [--bases B] [--npts N]
"""

import argparse
import json
import random
import time
from pathlib import Path

import numpy as np

import ff
import vfield

RAT = {94: (0, 2, 4), 158: (0, 1, 3)}  # indices of the rational variables in (s,t13,t14,t23,t24)


def named(mask, P):
    """Matched named factors, as functions of the 5-vector (ints mod P)."""
    h = vfield.probe.H
    hv = h.numerator * pow(h.denominator, -1, P) % P
    if mask == 94:
        a, b = 2, 4
    else:
        a, b = 1, 3
    return {
        "s": lambda x: x[0],
        "G=(1-ta)(1-tb)-s": lambda x: (1 - x[a]) * (1 - x[b]) - x[0],
        "s+ta+tb-1": lambda x: x[0] + x[a] + x[b] - 1,
        "s+ta+tb-2": lambda x: x[0] + x[a] + x[b] - 2,
        "lam=(ta+tb-2)^2-4s": lambda x: (x[a] + x[b] - 2) ** 2 - 4 * x[0],
        "tb": lambda x: x[b],
        "1-tb": lambda x: 1 - x[b],
        "ta": lambda x: x[a],
        "1-ta": lambda x: 1 - x[a],
        "s-h": lambda x: x[0] - hv,
        "s+ta+tb-2-h": lambda x: x[0] + x[a] + x[b] - 2 - hv,
    }


def sqf_groups(f, P):
    """Squarefree decomposition by multiplicity: {m: monic poly}."""
    from sympy.polys.domains import ZZ
    from sympy.polys.galoistools import gf_sqf_list

    _, lst = gf_sqf_list(list(reversed(f)), P, ZZ)
    return {int(m): [int(c) for c in reversed(g)] for g, m in lst}


def nullspace_mod(A, P):
    A = [row[:] for row in A]
    n = len(A[0])
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(A)) if A[i][c]), None)
        if k is None:
            continue
        A[r], A[k] = A[k], A[r]
        inv = pow(A[r][c], -1, P)
        A[r] = [v * inv % P for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % P for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fc] % P
        basis.append(v)
    return basis


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mask", type=int)
    ap.add_argument("out")
    ap.add_argument("--fixed", required=True, type=Path)
    ap.add_argument("--bases", type=int, default=48)
    ap.add_argument("--npts", type=int, default=110)
    ap.add_argument("--prime", type=int, default=2147483647)
    ap.add_argument("--deg", type=int, default=3)
    a = ap.parse_args()
    P = a.prime
    rng = random.Random(99 + a.mask)
    iu, iv, iw = RAT[a.mask]
    bases = [[rng.randrange(1, P) for _ in range(5)] for _ in range(a.bases)]
    us = [rng.randrange(1, P) for _ in range(a.npts)]
    e0 = rng.randrange(1, P)
    X = []
    for b in bases:
        for u in us:
            x = list(b)
            x[iu] = u
            X.append(x)
    t0 = time.perf_counter()
    _, _, vals, good, _, _ = vfield.batch(a.mask, np.array(X), np.full(len(X), e0), P, fixed=a.fixed)
    t1 = time.perf_counter()
    if not good.all():
        raise SystemExit(f"{(~good).sum()} bad points")
    nw, nr, _ = vals.shape
    coef = np.array([rng.randrange(1, P) for _ in range(nw * nr)], dtype=object).reshape(nw, nr)
    flat = vals.reshape(nw * nr, -1).astype(object)
    comb = (coef.reshape(-1, 1) * flat).sum(axis=0) % P
    nm = named(a.mask, P)
    groups = []  # per base: {m: monic poly in u}
    named_mult = {}
    for bi, b in enumerate(bases):
        ys = [int(v) for v in comb[bi * a.npts : (bi + 1) * a.npts]]
        nd = ff.ratrec(us, ys, P, check=6)
        if nd is None:
            raise SystemExit("LCM along u not closed; increase --npts")
        L = nd[1]
        L = [c * pow(L[-1], -1, P) % P for c in L]
        for name, fn in nm.items():
            pts = list(range(1, 6))
            vv = []
            for t in pts:
                x = list(b)
                x[iu] = t
                vv.append(fn(x) % P)
            rp = ff.newton(pts, vv, P)
            if len(rp) <= 1:
                continue
            rp = [c * pow(rp[-1], -1, P) % P for c in rp]
            k = 0
            while True:
                q, r = ff.pdivmod(L, rp, P)
                if r:
                    break
                L, k = q, k + 1
            named_mult.setdefault(name, set()).add(k)
        groups.append(sqf_groups(L, P) if len(L) > 1 else {})
    mults = sorted({m for g in groups for m in g})
    result = {
        "mask": a.mask,
        "prime": P,
        "bases": a.bases,
        "npts": a.npts,
        "probe_seconds": t1 - t0,
        "named_multiplicity_along_u": {k: sorted(v) for k, v in named_mult.items()},
        "unknown": {},
    }
    for m in mults:
        degs = {len(g[m]) - 1 for g in groups if m in g}
        if len(degs) != 1 or sum(1 for g in groups if m in g) != len(groups):
            result["unknown"][m] = {"inconsistent_degrees": sorted(degs)}
            continue
        du = degs.pop()
        entry = None
        for DV, DW in sorted(
            [(i, j) for i in range(a.deg + 1) for j in range(a.deg + 1)], key=lambda t: (t[0] + t[1], t)
        ):
            mons = [(i, j, k) for i in range(du + 1) for j in range(DV + 1) for k in range(DW + 1)]
            A = []
            for g, b in zip(groups, bases):
                W = g[m]
                v, w = b[iv], b[iw]
                top = {(j, k): pow(v, j, P) * pow(w, k, P) % P for j in range(DV + 1) for k in range(DW + 1)}
                for i in range(du):
                    row = [0] * len(mons)
                    for idx, (ii, j, k) in enumerate(mons):
                        if ii == i:
                            row[idx] = (row[idx] + top[j, k]) % P
                        if ii == du:
                            row[idx] = (row[idx] - W[i] * top[j, k]) % P
                    A.append(row)
            ns = nullspace_mod(A, P)
            if len(ns) != 1:
                continue
            entry = {
                "deg_u": du,
                "deg_v": DV,
                "deg_w": DW,
                "nullspace_dim": 1,
                "equations": len(A),
                "unknowns": len(mons),
            }
            vec = ns[0]
            nz = [(mons[i], c) for i, c in enumerate(vec) if c]
            best = None
            for _, c0 in nz:
                inv = pow(c0, -1, P)
                rat = [(mon, ff.ratnum(c * inv % P, P)) for mon, c in nz]
                if all(r is not None and abs(r.numerator) < 10**6 and r.denominator < 10**6 for _, r in rat):
                    best = rat
                    break
            entry["terms_u_v_w"] = (
                [[list(mon), str(r)] for mon, r in best] if best else [[list(mon), c] for mon, c in nz]
            )
            entry["rational"] = best is not None
            break
        if entry is None:
            entry = {"deg_u": du, "unresolved": True}
        result["unknown"][m] = entry
    Path(a.out).write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
