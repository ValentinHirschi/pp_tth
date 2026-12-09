"""Test the denominator ansatz on finite-field lines for each observed entry and measure
support (variable dependence, exponents, degrees), before any interpolation.

Directions (batched evaluator, p < 2^31):
  joint1, joint2 : random lines moving eps and all five invariants at once
  kin            : random line in all five invariants, eps fixed
  rat            : random line in the three rational invariants only
  poly           : random line in the two polynomial invariants only
  s,t13,t14,t23,t24,eps : coordinate lines
For each direction and every entry, N_full(t) = b(t) * D_eps(t)^E * prod_f f(t)^E_f
(LCM exponents) is interpolated on n-6 points and must reproduce 6 further points
(=> the derived factors with LCM exponents clear every denominator on that line).
Per-entry exponents e_f = E_f - max{j : f^j | N_full} and the per-entry numerator
degree are then read off.  On the joint lines every factor restricts to a distinct
polynomial, so per-entry exponents are determined on each line and checked for agreement.

usage: python -B cert.py MASK OUT.json [--prime P] [--seed S]
"""

import argparse
import gzip
import json
import random
import time
from pathlib import Path

import numpy as np

import factors as FA
import ff
import vfield
from shared import VARS


# ------------------------------------------------------------------ vectorised poly tools (p < 2^31)
def newton_np(ts, Y, p):
    """Y: (m, n) values at ts (n points). Returns (m, n) ascending monomial coefficients."""
    n = len(ts)
    ts = [int(t) % p for t in ts]
    dd = Y.copy() % p
    coef = np.zeros_like(Y)
    coef[:, 0] = dd[:, 0]
    cur = dd
    for k in range(1, n):
        inv = np.array([pow((ts[i + k] - ts[i]) % p, -1, p) for i in range(n - k)], dtype=np.int64)
        cur = (cur[:, 1:] - cur[:, :-1]) % p * inv % p
        coef[:, k] = cur[:, 0]
    # Newton -> monomial: poly = sum_k coef_k prod_{i<k} (t - ts_i), Horner from the top
    out = np.zeros_like(Y)
    for k in range(n - 1, -1, -1):
        # out = out * (t - ts_k) + coef_k
        sh = np.zeros_like(out)
        sh[:, 1:] = out[:, :-1]
        out = (sh - out * ts[k] + coef[:, k : k + 1] * (np.arange(n) == 0)) % p
    return out


def horner_np(C, t, p):
    acc = np.zeros(C.shape[0], dtype=np.int64)
    for k in range(C.shape[1] - 1, -1, -1):
        acc = (acc * t + C[:, k]) % p
    return acc


def divide_np(C, f, p):
    """Divide every row of C (ascending) by monic f (ascending). Returns (Q, remainder_is_zero mask)."""
    m, n = C.shape
    d = len(f) - 1
    R = C.copy()
    Qc = np.zeros((m, max(1, n - d)), dtype=np.int64)
    for k in range(n - 1, d - 1, -1):
        c = R[:, k].copy()
        Qc[:, k - d] = c
        for i in range(d + 1):
            R[:, k - d + i] = (R[:, k - d + i] - c * f[i]) % p
    ok = ~R[:, :d].any(axis=1)
    return Qc, ok


def restrict_poly(fn, n_deg, p):
    """fn: t -> value mod p; returns ascending coefficients of the degree<=n_deg polynomial."""
    ts = list(range(1, n_deg + 2))
    Y = np.array([[fn(t) % p for t in ts]], dtype=np.int64)
    C = newton_np(ts, Y, p)[0]
    nz = np.nonzero(C)[0]
    return [int(c) for c in C[: nz[-1] + 1]] if len(nz) else []


def monic(f, p):
    inv = pow(f[-1], -1, p)
    return [c * inv % p for c in f]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mask", type=int)
    ap.add_argument("out")
    ap.add_argument("--fixed", required=True, type=Path)
    ap.add_argument("--prime", type=int, default=2147483629)
    ap.add_argument("--seed", type=int, default=31)
    ap.add_argument("--njoint", type=int, default=200)
    ap.add_argument("--ncoord", type=int, default=100)
    a = ap.parse_args()
    P = a.prime
    rng = random.Random(a.seed * 7 + a.mask)
    rv = [VARS.index(v) for v in FA.RATIONAL_VARS[a.mask]]
    pv = [VARS.index(v) for v in FA.POLY_VARS[a.mask]]
    x0 = [rng.randrange(1, P) for _ in range(5)]
    e0 = rng.randrange(1, P)
    R = lambda: rng.randrange(1, P)
    dirs = {
        "joint1": ([R() for _ in range(5)], R(), a.njoint),
        "joint2": ([R() for _ in range(5)], R(), a.njoint),
        "kin": ([R() for _ in range(5)], 0, a.njoint),
        "rat": ([R() if i in rv else 0 for i in range(5)], 0, a.ncoord),
        "poly": ([R() if i in pv else 0 for i in range(5)], 0, a.ncoord),
    }
    for i, v in enumerate(VARS):
        dirs[v] = ([int(j == i) for j in range(5)], 0, a.ncoord)
    dirs["eps"] = ([0] * 5, 1, a.ncoord)
    X, E, slices, tsd = [], [], {}, {}
    for k, (d, de, n) in dirs.items():
        ts = [R() for _ in range(n)]
        tsd[k] = ts
        start = len(E)
        for t in ts:
            X.append([(xi + t * di) % P for xi, di in zip(x0, d)])
            E.append((e0 + t * de) % P)
        slices[k] = (start, len(E))
    t0 = time.perf_counter()
    rows, wl, vals, good, _, _ = vfield.batch(
        a.mask, np.array(X, dtype=np.int64), np.array(E, dtype=np.int64), P, fixed=a.fixed
    )
    t1 = time.perf_counter()
    if not good.all():
        raise SystemExit(f"{(~good).sum()} non-generic points")
    nw, nr, _ = vals.shape
    flat = vals.reshape(nw * nr, -1)
    nonzero = flat.any(axis=1)
    keys = [(w, r) for w in wl for r in rows]
    kin = FA.KIN[a.mask]
    epsf = FA.load_eps(a.mask, a.fixed)
    fac_names = list(kin) + [f"eps:{aa}+{bb}e" for (aa, bb), _ in epsf]
    report, per_entry = {}, {}
    for k, (d, de, n) in dirs.items():
        lo, hi = slices[k]
        ts = tsd[k]
        Y = flat[:, lo:hi]
        # restricted factors along the line
        fl = []
        for name, (poly, E_) in kin.items():
            f = restrict_poly(
                lambda t, poly=poly, d=d: FA.ev(poly, [(xi + t * di) % P for xi, di in zip(x0, d)], P), 4, P
            )
            fl.append((name, f, E_))
        for (aa, bb), E_ in epsf:
            f = restrict_poly(lambda t, aa=aa, bb=bb, de=de: (aa + bb * ((e0 + t * de) % P)) % P, 1, P)
            fl.append((f"eps:{aa}+{bb}e", f, E_))
        Dfull = [1]
        for name, f, E_ in fl:
            for _ in range(E_):
                if len(f) > 1:
                    Dfull = ff.pmul(Dfull, f, P)
        Dv = np.array([sum(c * pow(t, i, P) for i, c in enumerate(Dfull)) % P for t in ts], dtype=np.int64)
        N = Y * Dv % P
        nfit = n - 6
        C = newton_np(ts[:nfit], N[:, :nfit], P)
        ok = np.ones(len(keys), dtype=bool)
        for j in range(nfit, n):
            ok &= horner_np(C, ts[j] % P, P) == N[:, j]
        deg_full = np.array([(np.nonzero(c)[0][-1] if c.any() else -1) for c in C])
        # per-entry exponents
        expo = {}
        Cw = C.copy()
        for name, f, E_ in fl:
            if len(f) <= 1:
                expo[name] = None  # factor constant along this line
                continue
            fm = monic(f, P)
            jcount = np.zeros(len(keys), dtype=np.int64)
            cur = Cw
            for j in range(E_):
                Qc, okd = divide_np(cur, fm, P)
                Qc = np.pad(Qc, ((0, 0), (0, cur.shape[1] - Qc.shape[1])))
                okd &= jcount == j
                jcount += okd
                cur = np.where(okd[:, None], Qc, cur)
            Cw = cur
            expo[name] = E_ - jcount
        deg_num = np.array([(np.nonzero(c)[0][-1] if c.any() else -1) for c in Cw])
        report[k] = {
            "points": n,
            "entries_cleared_by_LCM_ansatz": int((ok & nonzero).sum()),
            "nonzero_entries": int(nonzero.sum()),
            "lcm_den_degree_on_line": len(Dfull) - 1,
            "max_entry_numerator_degree": int(deg_num[nonzero].max()),
            "max_full_degree": int(deg_full[nonzero].max()),
            "lcm_exponent_attained": {
                nm: (None if v is None else int(v[nonzero].max())) for nm, v in expo.items()
            },
            "constant_entries": int(((deg_num == 0) & nonzero).sum()),
        }
        per_entry[k] = {"deg_num": deg_num, "expo": expo, "ok": ok}
        print(k, json.dumps(report[k]), flush=True)
    # cross-line agreement of per-entry exponents on the two joint lines
    agree = all(
        np.array_equal(per_entry["joint1"]["expo"][nm], per_entry["joint2"]["expo"][nm]) for nm in fac_names
    )
    # assemble per-entry table
    table = []
    for i, (w, r) in enumerate(keys):
        if not nonzero[i]:
            continue
        ex = {nm: int(per_entry["joint1"]["expo"][nm][i]) for nm in fac_names}
        degs = {k: int(per_entry[k]["deg_num"][i]) for k in dirs}
        table.append([list(w), r, ex, degs])
    allok = all(bool(per_entry[k]["ok"][nonzero].all()) for k in dirs)
    doc = {
        "mask": a.mask,
        "prime": P,
        "seed": a.seed,
        "x0": x0,
        "eps0": e0,
        "factor_names": fac_names,
        "kin_lcm": {k: v[1] for k, v in kin.items()},
        "eps_lcm": [[list(f), m] for f, m in epsf],
        "rational_vars": FA.RATIONAL_VARS[a.mask],
        "poly_vars": FA.POLY_VARS[a.mask],
        "all_entries_cleared_on_all_lines": allok,
        "joint_line_exponents_agree": agree,
        "probe_points": len(E),
        "probe_seconds": t1 - t0,
        "directions": report,
        "entries": table,
    }
    if not allok or not agree:
        raise ValueError("denominator clearing or joint-line agreement failed")
    Path(a.out).write_bytes(gzip.compress(json.dumps(doc).encode(), mtime=0))
    print(
        json.dumps(
            {
                "mask": a.mask,
                "all_cleared": allok,
                "joint_exponents_agree": agree,
                "entries": len(table),
                "probe_seconds": t1 - t0,
            }
        )
    )


if __name__ == "__main__":
    main()
