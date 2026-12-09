"""Batched lift3 for many words: per word CRT + Wang lift (lift3.lift, unchanged), then ONE shared
set of fresh probes per held-out prime for all words (group3.sample_group), compared with the
lifted objects reduced mod p (vectorised).  Writes OUTDIR/<wid>.json.gz in the lift3 format.
usage: python -B lift_many.py RESDIR OUTDIR [--hold P1,P2] [--holdpoints N] [--workers W] WID...
"""
import argparse, gzip, json, random, sys, time
from math import gcd, lcm
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import lift3, group3
import sparse3 as S


def build_doc(w, names, ents, coeffs, used, verify_p):
    rows, maxbits = [], 0
    for i, e in enumerate(ents):
        terms = sorted((k, c) for (ii, k), c in coeffs.items() if ii == i)
        sc = lcm(1, *(c.denominator for _, c in terms))
        ints = [(list(k), int(c * sc)) for k, c in terms]
        g = gcd(sc, *(v for _, v in ints)) if ints else 1
        ints = [(k, v // g) for k, v in ints]
        sc //= g
        maxbits = max([maxbits, sc.bit_length()] + [abs(v).bit_length() for _, v in ints])
        rows.append({"row": e[1], "den_exponents": {nm: e[2][nm] for nm in names if e[2][nm]},
                     "scale": str(sc), "terms": [[k, str(v)] for k, v in ints]})
    word = S.word_of(w)
    return {"schema": f"ttH-rank3-{S.M}-word-object-v1", "mask": S.M, "word": list(word), "wid": w,
            "coordinates": list(S.AX),
            "coordinate_map": S.COORD_MAP[S.M],
            "meaning": "word = sum_r b_r T1[r]/root_r with b_r = N_r/(scale_r*D_r)",
            "kinematic_factor_polynomials": {nm: [[list(k), v] for k, v in S.FA.KIN[S.M][nm][0].items()]
                                             for nm in names if not nm.startswith("eps:")},
            "fit_primes": used, "lift_verified_on_prime": verify_p, "terms": sum(len(r["terms"]) for r in rows),
            "max_integer_bits": maxbits, "rows": rows}


def eval_mod(row, Z, P):
    if not row["terms"]:
        return np.zeros(len(Z), dtype=np.int64)
    K = np.array([k for k, _ in row["terms"]], dtype=np.int64)
    c = np.array([int(v) % P for _, v in row["terms"]], dtype=np.int64)
    acc = np.zeros(len(Z), dtype=np.int64)
    for q in range(len(Z)):
        mon = np.ones(len(K), dtype=np.int64)
        for j in range(7):
            mx = int(K[:, j].max())
            pw = [1]
            for _ in range(mx):
                pw.append(pw[-1] * int(Z[q, j]) % P)
            mon = mon * np.array(pw, dtype=np.int64)[K[:, j]] % P
        acc[q] = int((mon * c % P).sum() % P)
    return acc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("resdir"); ap.add_argument("outdir"); ap.add_argument("wids", nargs="+")
    ap.add_argument("--hold", default="2147482819,2147482817")
    ap.add_argument("--holdpoints", type=int, default=40)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    od = Path(a.outdir); od.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    docs, allents, words = {}, [], []
    fails = []
    for w in a.wids:
        names, ents = S.load_entries(S.word_of(w))
        try:
            coeffs, used, vp = lift3.lift(lift3.load_res(a.resdir, w))
        except SystemExit as ex:
            fails.append((w, str(ex))); continue
        docs[w] = build_doc(w, names, ents, coeffs, used, vp)
        allents += ents; words.append(S.word_of(w))
    tl = time.perf_counter() - t0
    th = time.perf_counter()
    hold = {}
    for P in [int(x) for x in a.hold.split(",") if x]:
        rng = random.Random(P + 4242)
        Z = np.array([[rng.randrange(2, P - 1) for _ in range(7)] for _ in range(a.holdpoints)], dtype=np.int64)
        N, good = group3.sample_group(words, names, allents, Z, P, a.workers, 1000)
        i = 0; bad = 0
        for w in docs:
            for r in docs[w]["rows"]:
                v = eval_mod(r, Z, P)
                ref = N[i] * (int(r["scale"]) % P) % P
                nb = int(((v != ref) & good).sum())
                docs[w].setdefault("holdout_primes", {})[str(P)] = docs[w].get("holdout_primes", {}).get(str(P), {"points": int(good.sum()), "mismatches": 0})
                docs[w]["holdout_primes"][str(P)]["mismatches"] += nb
                bad += nb; i += 1
        hold[P] = bad
    for w, d in docs.items():
        d["seconds"] = {"lift_all_words": tl, "holdout_primes_all_words": time.perf_counter() - th}
        (od / f"{w}.json.gz").write_bytes(gzip.compress(json.dumps(d, separators=(",", ":")).encode(), mtime=0))
    out = {"words_lifted": len(docs), "lift_failures": fails, "holdout_mismatches": {str(k): v for k, v in hold.items()},
           "terms": sum(d["terms"] for d in docs.values()), "max_integer_bits": max([d["max_integer_bits"] for d in docs.values()] or [0]),
           "max_fit_primes": max([len(d["fit_primes"]) for d in docs.values()] or [0]),
           "seconds": {"lift": tl, "holdout": time.perf_counter() - th}}
    print(json.dumps(out))
    if fails or any(hold.values()):
        sys.exit(1)


if __name__ == "__main__":
    main()
