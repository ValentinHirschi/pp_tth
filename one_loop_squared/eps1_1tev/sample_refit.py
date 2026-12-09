"""Refit of the authors' eight finite-regulator samples per gg master (no campaign values used; safe pre-freeze).
c_-2..c_0 fixed to the released conditioned values (their errors propagated); c1..cK (K = 3..7) by least squares
in mpmath (80 digits) on the column-scaled Vandermonde. Reports per master and K: c1..c3, roundoff propagation
sum_k |A+_pk| e_k, condition number, truncation |c_p(K) - c_p(K+1)|, and the resulting reach per order.
  python -B src/sample_refit.py -> results/sample_refit.json"""
import gzip, json, sys
from fractions import Fraction
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.append(paths.mpmath_path())
import mpmath as mp  # noqa: E402
mp.mp.dps = 80
SNAP = paths.ROOT


def amf(ch="gg"):
    fx = json.loads(gzip.decompress((SNAP / f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz").read_bytes()))
    return [{c["power"]: (mp.mpc(c["re"], c["im"]), mp.mpf(c["absolute_error"])) for c in r["coefficients"]} for r in fx["master_rows"]], fx


def samples(ch="gg"):
    d = json.loads((CAMP / f"results/weights/published_samples_{ch}.json").read_text())
    regs = [mp.mpf(Fraction(r).numerator) / Fraction(r).denominator for r in d["regulators"]]
    S = [[(mp.mpc(x[0], x[1]), mp.mpf(x[2])) for x in row] for row in d["samples_by_regulator"]]
    return regs, S, d


def refit(regs, ys, errs, K):
    scale = sum(regs) / len(regs)
    A = mp.matrix(len(regs), K)
    for k, e in enumerate(regs):
        for p in range(1, K + 1):
            A[k, p - 1] = (e / scale) ** p
    Pinv = mp.inverse(A.T * A) * A.T
    c = [sum(Pinv[p, k] * ys[k] for k in range(len(regs))) / scale ** (p + 1) for p in range(K)]
    rnd = [sum(abs(Pinv[p, k]) * errs[k] for k in range(len(regs))) / scale ** (p + 1) for p in range(K)]
    sv = mp.svd_r(A, compute_uv=False)
    return c, rnd, float(max(sv) / min(sv))


def run(columns=None):
    regs, S, d = samples()
    A, fx = amf()
    out = {}
    for j, row in enumerate(fx["master_rows"]):
        if len(row["key"]["masses"]) < 3 or (columns is not None and j not in columns):
            continue
        lower = {q: A[j][q] for q in (-2, -1, 0)}
        ys = [S[k][j][0] - sum(lower[q][0] * regs[k] ** q for q in lower) for k in range(len(regs))]
        errs = [S[k][j][1] + sum(lower[q][1] * abs(regs[k] ** q) for q in lower) for k in range(len(regs))]
        fits = {K: refit(regs, ys, errs, K) for K in range(3, 8)}
        reach = {}
        for p in (1, 2, 3):
            cand = [(fits[K][1][p - 1] + abs(fits[K][0][p - 1] - fits[K + 1][0][p - 1]), K) for K in range(max(3, p), 7)]
            cand.append((fits[7][1][p - 1], 7))     # K = 7: 8 samples, 7 unknowns; truncation c8 eps^8 << sample error
            r, K = min(cand)
            reach[p] = {"value": [float(fits[K][0][p - 1].real), float(fits[K][0][p - 1].imag)], "reach": float(r), "K": K,
                        "roundoff": float(fits[K][1][p - 1]), "fixture_value": [float(A[j][p][0].real), float(A[j][p][0].imag)],
                        "fixture_error": float(A[j][p][1]), "refit_minus_fixture": float(abs(fits[K][0][p - 1] - A[j][p][0]))}
        lead = min(q for q in (-2, -1, 0) if abs(A[j][q][0]) > 0) if any(abs(A[j][q][0]) > 0 for q in (-2, -1, 0)) else 1
        trunc = {f"{K}->{K + 1}": [float(abs(fits[K][0][p - 1] - fits[K + 1][0][p - 1])) for p in (1, 2, 3)] for K in range(3, 7)}
        out[j] = {"lines": len(row["key"]["masses"]), "reach": reach, "leading_power": lead,
                  "lower_orders_cofitted_from_same_samples": lead < 0 and float(A[j][-2][1] + A[j][-1][1]) > 0,
                  "empirical_truncation_c1_c3": trunc,
                  "by_K": {K: {"c": [[float(z.real), float(z.imag)] for z in fits[K][0][:4]], "roundoff": [float(x) for x in fits[K][1][:4]],
                               "cond": fits[K][2]} for K in fits},
                  "c4_K7": [float(fits[7][0][3].real), float(fits[7][0][3].imag)], "max_sample_error": float(max(errs))}
    return out, d


if __name__ == "__main__":
    import time
    t = time.time()
    out, d = run()
    doc = {"schema": "private.one-loop-square-authors-positive.sample-refit/1", "regulators": d["regulators"],
           "masters": out, "seconds": time.time() - t}
    (CAMP / "results/sample_refit.json").write_text(json.dumps(doc, indent=1) + "\n")
    for j, v in out.items():
        r = v["reach"]
        print(j, v["lines"], " ".join(f"e{p}: reach {r[p]['reach']:.1e} K{r[p]['K']} fixerr {r[p]['fixture_error']:.1e} dfix {r[p]['refit_minus_fixture']:.1e}" for p in (1, 2, 3)),
              f"cond7 {v['by_K'][7]['cond']:.1e}")
    print("seconds", doc["seconds"])
