"""Lift sparse per-prime residues by CRT and Wang reconstruction. Verify every
coefficient and its support on disjoint primes before writing the rational object."""

import argparse
import gzip
import hashlib
import json
import time
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

import numpy as np

import factors as FA
import ff
from shared import VARS, read_json, structure_path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mask", type=int)
    ap.add_argument("resdir")
    ap.add_argument("out")
    ap.add_argument("--holdout", type=int, default=2)
    ap.add_argument("--structure", type=Path)
    a = ap.parse_args()
    t0 = time.perf_counter()
    metas = sorted(
        (json.loads(p.read_text()) for p in Path(a.resdir).glob(f"res-{a.mask}-*.json")),
        key=lambda m: -m["prime"],
    )
    if not 0 < a.holdout < len(metas):
        raise SystemExit("need both fitting and holdout primes")
    keys = metas[0]["entry_keys"]
    axes = metas[0]["axes"]
    for m in metas:
        if (
            m["entry_keys"] != keys
            or m["axes"] != axes
            or not m["h_variable"]
            or m["degree_bound_violations"]
            or m["degree_bounds_not_attained"]
        ):
            raise SystemExit("primes cover different entries/axes")
    primes = [m["prime"] for m in metas]
    fit, hold = primes[: -a.holdout], primes[-a.holdout :]
    data = {}
    for m in metas:
        z = np.load(Path(a.resdir) / f"res-{a.mask}-{m['prime']}.npz")
        for e, ex, r in zip(z["ent"].tolist(), map(tuple, z["exp"].tolist()), z["res"].tolist()):
            data.setdefault((e, ex), {})[m["prime"]] = r
    t1 = time.perf_counter()
    M = 1
    for p in fit:
        M *= p
    coeffs, failed, holdout_bad, support_mismatch = {}, 0, 0, 0
    for key, rp in data.items():
        if len(rp) != len(primes):
            support_mismatch += 1
        x, _ = ff.crt([rp.get(p, 0) for p in fit], fit)
        q = ff.ratnum(x, M)
        if q is None:
            failed += 1
            continue
        for p in hold:
            if (q.numerator - q.denominator * rp.get(p, 0)) % p:
                holdout_bad += 1
                break
        if q:
            coeffs[key] = q
    t2 = time.perf_counter()
    if failed or holdout_bad or support_mismatch:
        raise ValueError("incomplete CRT lift or inconsistent holdout/support")
    full = ("eps", "h", *VARS)
    cert = read_json(a.structure or structure_path(a.mask))
    cmap = {(tuple(e[0]), e[1]): e for e in cert["entries"]}
    per = {}
    for (e, ex), q in coeffs.items():
        exf = [0] * len(full)
        for ai, v in enumerate(axes):
            exf[full.index(v)] = ex[ai]
        per.setdefault(e, []).append((tuple(exf), q))
    entries, bits = [], 0
    for i, (w, r) in enumerate(keys):
        terms = sorted(per.get(i, []))
        if not terms:
            raise SystemExit(f"entry {w},{r} lifted to zero")
        sc = lcm(*(q.denominator for _, q in terms))
        ints = [(ex, q.numerator * (sc // q.denominator)) for ex, q in terms]
        g = gcd(*(c for _, c in ints))
        ints = [(ex, c // g) for ex, c in ints]
        sc = Fraction(sc, g)
        if sc.denominator != 1:
            # keep scale integer: multiply numerator instead
            ints = [(ex, c * sc.denominator) for ex, c in ints]
            sc = Fraction(sc.numerator, 1)
        bits = max(bits, sc.numerator.bit_length(), *(abs(c).bit_length() for _, c in ints))
        ce = cmap[(tuple(w), r)]
        entries.append(
            [
                w,
                r,
                {k: v for k, v in ce[2].items() if v},
                str(sc.numerator),
                [[*ex, str(c)] for ex, c in ints],
            ]
        )
    doc = {
        "schema": "ttH-five-invariant-s94-158-block-v1",
        "mask": a.mask,
        "h": "variable",
        "variables": list(full),
        "rational_variables": list(FA.RATIONAL_VARS[a.mask]),
        "polynomial_variables": list(FA.POLY_VARS[a.mask]),
        "convention": (
            "word = sum_r b_r T1[r]/root_r (literal published T1 rows, root labels as in the 500 GeV map); "
            "b_r = (sum_terms c * prod_v v^k_v over 'variables') / (scale * prod_f f^k), "
            "f over the named kinematic factors and eps factors 'eps:a+be' = (a + b*eps)"
        ),
        "kinematic_factors": {
            k: [[list(mon), c] for mon, c in v[0].items()] for k, v in FA.KIN[a.mask].items()
        },
        "primes_fit": fit,
        "primes_holdout": hold,
        "entries_count": len(entries),
        "terms": sum(len(e[4]) for e in entries),
        "max_integer_bits": bits,
        "entries": entries,
    }
    raw = json.dumps(doc, separators=(",", ":")).encode() + b"\n"
    Path(a.out).write_bytes(gzip.compress(raw, 6, mtime=0))
    rep = {
        "mask": a.mask,
        "primes_fit": len(fit),
        "primes_holdout": len(hold),
        "coefficients_in": len(data),
        "nonzero_lifted": len(coeffs),
        "wang_failures": failed,
        "holdout_mismatches": holdout_bad,
        "support_mismatch_across_primes": support_mismatch,
        "entries": len(entries),
        "terms": doc["terms"],
        "max_integer_bits": bits,
        "logical_sha256": hashlib.sha256(raw).hexdigest(),
        "seconds": {"load": t1 - t0, "crt_wang": t2 - t1, "write": time.perf_counter() - t2},
    }
    Path(a.out).with_suffix(".receipt.json").write_text(json.dumps(rep, indent=1) + "\n")
    print(json.dumps(rep))


if __name__ == "__main__":
    main()
