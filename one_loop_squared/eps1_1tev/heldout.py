"""Held-out comparison of the FROZEN independent masters with the authors' AMFlow data at 1 TeV (run only after
src/freeze.py; refuses otherwise).

A. Coefficient level: |mine - AMFlow conditioned| / (sigma_mine + sigma_AMFlow) for eps^-2..eps^3, per master and
   order (triangles: monitored before freeze; boxes/pentagons: blind). This is the 1 TeV calibration of the frozen
   5x two-representation error model, including eps^3 where the authors' cubic coefficient is precise.
B. Finite-regulator level (src/sample_refit.py on the authors' eight samples per gg master, unit mass, raw measure):
   the authors' eps^3 equals the K = 7 refit (eight-point interpolation); its stated error (input roundoff + 2 x
   leave-one-out) is the reach. Empirical truncation = last informative |c3(K) - c3(K+1)| (beyond it the refit is
   exact interpolation when lower orders are co-fitted from the same samples). Pull of my frozen c3 against the
   authors' c3; direct finite-eps residual R_k = I(eps_k) - [AMFlow c_-2..0 + mine c1..c3 + refit c4 eps^4].
  python -B src/heldout.py -> results/heldout.json
"""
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
sys.path.insert(0, str(HERE))
mp.mp.dps = 80
if not (CAMP / "results/freeze.json").exists():
    sys.exit("refused: masters not frozen (src/freeze.py)")
FZ = json.loads((CAMP / "results/freeze.json").read_text())
import hashlib  # noqa: E402
assert hashlib.sha256((CAMP / "results/masters_eps3.json").read_bytes()).hexdigest() == FZ["masters_eps3_sha256"], "frozen file changed"
SNAP = paths.ROOT
M3 = json.loads((CAMP / "results/masters_eps3.json").read_text())
D = json.loads((CAMP / "results/definitions.json").read_text())


def amf(ch):
    fx = json.loads(gzip.decompress((SNAP / f"one_loop_squared/fixtures/squared_masters_{ch}_1tev.json.gz").read_bytes()))
    return [{c["power"]: (mp.mpc(c["re"], c["im"]), mp.mpf(c["absolute_error"])) for c in r["coefficients"]} for r in fx["master_rows"]]


def part_a():
    A = amf("gg")
    rows = []
    for j, rec in M3["channels"]["gg"].items():
        j = int(j)
        for q in range(-2, 4):
            z = complex(*rec["all_orders_primary"][str(q)])
            a, e = A[j][q]
            d = abs(mp.mpc(z) - a)
            rows.append({"column": j, "lines": rec["lines"], "power": q, "abs_diff": float(d), "sigma_mine": rec["sigma"][str(q)],
                         "sigma_amflow": float(e), "ratio": float(d / (rec["sigma"][str(q)] + e)),
                         "amflow_tighter": bool(e < rec["sigma"][str(q)]), "blind": rec["lines"] > 3})
    summ = {}
    for q in range(-2, 4):
        for blind in (True, False):
            sel = [r for r in rows if r["power"] == q and r["blind"] == blind]
            tight = [r for r in sel if r["amflow_tighter"]]
            summ[f"{q}/{'blind_boxes_pentagons' if blind else 'monitored_triangles'}"] = {
                "n": len(sel), "max_ratio": max(r["ratio"] for r in sel), "n_ratio_gt_1": sum(r["ratio"] > 1 for r in sel),
                "n_amflow_tighter_than_mine": len(tight),
                "max_diff_over_sigma_mine_where_amflow_tighter": max((r["abs_diff"] / r["sigma_mine"] for r in tight), default=None),
                "worst": sorted(sel, key=lambda r: -r["ratio"])[:3]}
    return rows, summ


def part_b():
    """Finite-regulator level, using src/sample_refit.py (authors' samples only)."""
    import sample_refit as SR
    regs, S, d = SR.samples()
    A, _ = SR.amf()
    ref, _ = SR.run()
    out = {}
    for j, rec in M3["channels"]["gg"].items():
        j = int(j)
        r = ref[j]
        mine = {q: mp.mpc(*rec["all_orders_primary"][str(q)]) for q in (1, 2, 3)}
        fix3, efix3 = A[j][3]
        # empirical truncation of the eps^3 refit: last informative K -> K+1 change (exact interpolation beyond it
        # when lower orders are co-fitted from the same samples)
        tr = r["empirical_truncation_c1_c3"]
        informative = [tr[k][2] for k in ("6->7", "5->6", "4->5") if tr[k][2] > 1e-40]
        emp = informative[0] if informative else None
        d3 = abs(mine[3] - fix3)
        # B1 direct finite-eps residual: R_k = I(eps_k) - [AMFlow c_-2..0 + mine c1..c3 + K=7 refit c4..c7]
        c47 = [mp.mpc(*z) for z in r["by_K"][7]["c"][3:4]]
        res = []
        for k, e in enumerate(regs):
            pred = sum(A[j][q][0] * e ** q for q in (-2, -1, 0)) + sum(mine[q] * e ** q for q in mine) + c47[0] * e ** 4
            R = abs(S[k][j][0] - pred)
            allow = sum(rec["sigma"][str(q)] * e ** q for q in (1, 2, 3)) + S[k][j][1] + sum(A[j][q][1] * abs(e ** q) for q in (-2, -1, 0)) \
                + (emp or 0) * e ** 3
            res.append((float(R), float(allow)))
        out[str(j)] = {"lines": rec["lines"], "leading_power": r["leading_power"],
                       "lower_orders_cofitted": r["lower_orders_cofitted_from_same_samples"],
                       "mine_c3": [float(mine[3].real), float(mine[3].imag)], "sigma_mine_c3": rec["sigma"]["3"],
                       "authors_c3": [float(fix3.real), float(fix3.imag)], "authors_c3_error": float(efix3),
                       "empirical_truncation_c3": emp, "condition_numbers_K3_K7": [r["by_K"][3]["cond"], r["by_K"][7]["cond"]],
                       "abs_diff_c3": float(d3), "pull_vs_authors_error": float(d3 / (rec["sigma"]["3"] + efix3)),
                       "authors_resolves_better_than_mine": bool(efix3 < rec["sigma"]["3"]),
                       "diff_over_sigma_mine": float(d3 / rec["sigma"]["3"]),
                       "finite_eps_residual_max": max(x[0] for x in res), "finite_eps_residual_over_allowance": max(x[0] / x[1] for x in res)}
    return out, {"regulators": d["regulators"], "n_masters": len(out)}


def main():
    rows, summ = part_a()
    b, meta = part_b()
    sharp = {j: v for j, v in b.items() if v["authors_resolves_better_than_mine"]}
    out = {"schema": "private.one-loop-square-authors-positive.heldout/1", "frozen": FZ["frozen_utc"],
           "masters_eps3_sha256": FZ["masters_eps3_sha256"], "A_coefficients_summary": summ, "A_rows": rows,
           "B_finite_regulator": b, "B_meta": meta,
           "B_summary": {"max_pull_c3_vs_authors_error": max(v["pull_vs_authors_error"] for v in b.values()),
                         "n_pull_gt_1": sum(v["pull_vs_authors_error"] > 1 for v in b.values()),
                         "n_masters_authors_c3_sharper_than_mine": len(sharp),
                         "max_diff_over_sigma_mine_where_authors_sharper": max((v["diff_over_sigma_mine"] for v in sharp.values()), default=None),
                         "blind_max_diff_over_sigma_mine_where_authors_sharper": max((v["diff_over_sigma_mine"] for v in sharp.values() if v["lines"] > 3), default=None),
                         "max_finite_eps_residual_over_allowance": max(v["finite_eps_residual_over_allowance"] for v in b.values()),
                         "authors_c3_error_range": [min(v["authors_c3_error"] for v in b.values()), max(v["authors_c3_error"] for v in b.values())],
                         "n_lower_orders_cofitted": sum(v["lower_orders_cofitted"] for v in b.values())}}
    (CAMP / "results/heldout.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    for k, v in summ.items():
        print(k, {x: y for x, y in v.items() if x != "worst"})
    print(json.dumps(out["B_summary"], default=str, indent=1))


if __name__ == "__main__":
    main()
