"""Release acceptance test with the converged error model (review finding ERR-1), stdlib only.

Error scopes of a direct value (per chart, row, weight), all |variant - reference run|:
  quadrature        level 6 vs level 5 at theta = 0.7                       (inherited variant)
  cauchy            r = 0.09/40 vs r = 0.15/48                              (inherited variant; on the
                    dotted rows 40/42/44 it is dominated by the r^-7 complex128 roundoff
                    amplification of the smaller circle, ~2e-12, so it is a conservative upper bound,
                    not the r = 0.15 aliasing)
  roundoff          clongdouble vs complex128                               (inherited variant)
  contour           max over theta in {0.35, 1.15} of |theta, level 6 - theta 0.7, level 6|
                    (receipts/rescope.json; converged quadrature, so a genuine contour spread)
The inherited theta = 0.35/1.15 level-5 spread is reported as a DIAGNOSTIC only: at level 5 the
theta = 0.35 run is under-converged near u* = 1/(1+v45) (rows 41-44) and is not a contour error.

Tolerance (inherited rule, revised scopes): 5 * (sum of scopes + reference error) + 2e-15*max(1,|ref|).
References: D0937 s4/s0 transports, published s1-s4 benchmarks, e951f88 native bank, compiled qd,
and the independent review's zero-rotation 1D polylog values (rows 41-44, all charts) and blind fresh
freeze (rows 39-44; 39/40 by 2D exact-series with the reviewer's own modelled error).
Controls: every inherited and fresh control, the new rescope controls (row 43 v34, row 44 mTsq,
row 41 v15 at fresh), and unit-row interchanges 39<->41, 39<->43, 41<->43; discrete controls need
>= 1e3 x tol, 1e-6 kinematic shifts need > 1 x tol.

Usage: python -B revised_check.py [--out receipts/revised_check.json]   (exit 0 = pass)
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check as C  # noqa: E402
import cross_check as X  # noqa: E402
import kinematics as K  # noqa: E402

RESCOPE = HERE / "receipts/rescope.json"
REV = HERE / "review"
FIXTURES = {
    "blind_fresh_freeze.json": "d128e9eb29fa4696f3a075d206922f8ee6c697392301bb75952a587666c64f14",
    "independent_reference_41_44_all_charts.json": "466a0ed29e8c8e4079ac4011e621746d2c33379f3a083e89bb9692706fef40d6",
}
ROWS = C.ROWS
INHERITED_SCOPES = ("quadrature_level6", "circle_r0.09_n40", "clongdouble")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load():
    direct = json.loads(C.DEFAULT_DIRECT.read_bytes())
    fresh = json.loads(X.FRESH.read_bytes())
    resc = json.loads(RESCOPE.read_bytes())
    main, var, diag = {}, {}, {}
    for doc in (direct, fresh):
        for r in doc["rows"]:
            k = (r["point"], r["row"])
            if r["tag"] == "main":
                main[k] = r
            else:
                var.setdefault(k, {})[r["tag"]] = r
    for r in resc["rows"]:
        var[(r["point"], r["row"])][r["tag"]] = r
    return direct, fresh, resc, main, var


def scopes(main, var, k, n):
    v = var[k]
    c = lambda r: C.cplx(r["coefficients"][n])  # noqa: E731
    m, l6 = c(main[k]), c(v["quadrature_level6"])
    per = dict(
        quadrature=abs(l6 - m),
        cauchy=abs(c(v["circle_r0.09_n40"]) - m),
        roundoff=abs(c(v["clongdouble"]) - m),
        contour=max(abs(c(v["theta_0.35_level6"]) - l6), abs(c(v["theta_1.15_level6"]) - l6)),
    )
    diag = max(abs(c(v["theta_0.35"]) - m), abs(c(v["theta_1.15"]) - m))
    old = sum(abs(c(v[t]) - m) for t in INHERITED_SCOPES) + diag
    return per, sum(per.values()), diag, old


def references(direct):
    refs = {}
    for p in K.BANKS:
        rows, _ = C.bank_rows(p)
        for row in ROWS:
            refs[(p, row, "s4_transport")] = (rows[row]["s4"], rows[row]["s4_err"])
            refs[(p, row, "s0_transport")] = (rows[row]["s0"], rows[row]["s0_err"])
    for n in range(1, 5):
        pub = K.published_rows(n)
        for row in ROWS:
            refs[(f"s{n}", row, "published_benchmark")] = (pub[row], [1e-26 * max(1.0, abs(x)) for x in pub[row]])
    for p in X.BANK:
        b, _ = X.bank(p)
        cm = X.compiled(p)
        for row in ROWS:
            refs[(p, row, "native_planar_e951f88")] = b[row]
            refs[(p, row, "compiled_qd")] = cm[row]
    ind = json.loads((REV / "independent_reference_41_44_all_charts.json").read_bytes())
    for r in ind["results"]:
        vals = [complex(float(a), float(b)) for a, b in r["coefficients_str"][:5]]
        refs[(r["point"], r["row"], "review_1d_polylog")] = (vals, r["modelled_error"][:5])
    bl = json.loads((REV / "blind_fresh_freeze.json").read_bytes())
    for row, r in bl["rows"].items():
        vals = [complex(float(a), float(b)) for a, b in r["coefficients_str"][:5]]
        refs[("fresh_500.774_GeV", int(row), "review_blind_fresh")] = (vals, r["modelled_error"][:5])
    return refs


def run(out=None):
    fails = []
    direct, fresh, resc, main, var = load()
    rep = dict(schema="ttH-t1-39-44-revised-check-v1", rule=__doc__.split("\n\n")[2].strip(), inputs={}, rows=[], controls=[], calibration=[], failures=fails)
    for name, d in FIXTURES.items():
        if sha(REV / name) != d:
            fails.append(f"review fixture {name} changed")
    if resc["source_receipts"] != {"direct.json": C.DIRECT_SHA256, "fresh_direct.json": open(X.FROZEN).read().split()[0]}:
        fails.append("rescope receipt built from other direct receipts")
    rep["inputs"] = {p.name: sha(p) for p in (RESCOPE, REV / "blind_fresh_freeze.json", REV / "independent_reference_41_44_all_charts.json")}
    refs = references(direct)
    worst = {}
    for (p, row, src), (vals, errs) in sorted(refs.items()):
        k = (p, row)
        if k not in main:
            continue
        for n in range(5):
            per, tot, diag, old = scopes(main, var, k, n)
            d = C.cplx(main[k]["coefficients"][n])
            diff = abs(d - vals[n])
            tol = C.SAFETY * (tot + errs[n]) + C.REL_FLOOR * max(1.0, abs(vals[n]))
            v = C.verdict(diff, tol)
            rep["rows"].append(dict(point=p, row=row, reference=src, weight=n, diff=diff, tol=tol, ratio=v["ratio"], ok=v["ok"], scopes=per, diagnostic_level5_theta_spread=diag))
            worst[(p, src)] = max(worst.get((p, src), 0.0), v["ratio"])
            if not v["ok"]:
                fails.append(f"{p} row {row} w{n} vs {src}: {diff:.2e} > {tol:.2e}")
    # calibration: measured spreads vs true central discrepancy (truth: compiled qd at the three charts,
    # review 1D polylog at s1-s4 for rows 41-44, published benchmarks for rows 39/40 at s1/s4)
    for (p, row) in sorted(main):
        truth = refs.get((p, row, "compiled_qd")) or refs.get((p, row, "review_1d_polylog")) or refs.get((p, row, "published_benchmark"))
        tsrc = "compiled_qd" if (p, row, "compiled_qd") in refs else ("review_1d_polylog" if (p, row, "review_1d_polylog") in refs else "published_benchmark")
        e = dict(point=p, row=row, truth=tsrc, true_discrepancy=0.0, revised_budget=0.0, inherited_budget=0.0, diagnostic_level5_theta_spread=0.0)
        for n in range(5):
            per, tot, diag, old = scopes(main, var, (p, row), n)
            e["true_discrepancy"] = max(e["true_discrepancy"], abs(C.cplx(main[(p, row)]["coefficients"][n]) - truth[0][n]))
            e["revised_budget"] = max(e["revised_budget"], tot)
            e["inherited_budget"] = max(e["inherited_budget"], old)
            e["diagnostic_level5_theta_spread"] = max(e["diagnostic_level5_theta_spread"], diag)
            for s, x in per.items():
                e[f"max_{s}"] = max(e.get(f"max_{s}", 0.0), x)
        e["true_over_revised"] = e["true_discrepancy"] / e["revised_budget"]
        e["true_over_inherited"] = e["true_discrepancy"] / e["inherited_budget"]
        rep["calibration"].append(e)

    # controls against the revised tolerance (reference: s4 transport, or e951f88 at fresh)
    def ref_of(p, row):
        return refs[(p, row, "native_planar_e951f88" if p == "fresh_500.774_GeV" else "s4_transport")]

    def control(name, p, row, series, ref_row=None, need=C.CONTROL_MIN):
        rr = ref_row or row
        vals, errs = ref_of(p, rr)
        w = 0.0
        for n in range(5):
            _, tot, _, _ = scopes(main, var, (p, rr), n)
            tol = C.SAFETY * (tot + errs[n]) + C.REL_FLOOR * max(1.0, abs(vals[n]))
            w = max(w, abs(series[n] - vals[n]) / tol)
        ok = w >= need if need > 1 else w > need
        rep["controls"].append(dict(name=name, point=p, row=row, compared_with_row=rr, max_ratio=w, required_ratio=need, detected=ok))
        if not ok:
            fails.append(f"control {name} {p} row {row} not detected ({w:.2e})")

    ctrl = {}
    for doc in (direct, fresh, resc):
        for r in doc["controls"]:
            ctrl[(r["point"], r["row"], r["tag"])] = r
    for p in (*K.BANKS, "fresh_500.774_GeV"):
        for row in ROWS:
            d = [C.cplx(x) for x in main[(p, row)]["coefficients"][:5]]
            control("other_lip_theta_-0.7", p, row, [C.cplx(x) for x in ctrl[(p, row, "control_other_lip_theta_-0.7")]["coefficients"][:5]])
            control("exp(2 eps gamma_E) normalization", p, row, C.series_mul(d, C.exp_series(2 * C.GAMMA_E, 5), 5))
            control("root on the other sheet" if row in C.UNIT_ROWS else "Euclidean-sign propagators (extra (-1) for the dot)", p, row, [-x for x in d])
        for a, b in ((42, 44), (44, 42), (40, 44), (40, 42), (39, 41), (41, 39), (39, 43), (43, 39), (41, 43), (43, 41)):
            control(f"row interchange: direct {a} as T1 {b}", p, a, [C.cplx(x) for x in main[(p, a)]["coefficients"][:5]], ref_row=b)
        for (p2, row, tag), r in sorted(ctrl.items()):
            if p2 == p and "times_1+1e-6" in tag:
                control(tag.removeprefix("control_"), p, row, [C.cplx(x) for x in r["coefficients"][:5]], need=1.0)
    # weight 5 (eps^5): no external reference exists (transports, benchmarks and compiled stop at 4);
    # informational comparison with the review's independent values only, not an acceptance test
    w5 = {}
    ind = json.loads((REV / "independent_reference_41_44_all_charts.json").read_bytes())["results"]
    bl = json.loads((REV / "blind_fresh_freeze.json").read_bytes())["rows"]
    pairs = [((r["point"], r["row"]), r["coefficients_str"][5]) for r in ind] + [(("fresh_500.774_GeV", int(k)), r["coefficients_str"][5]) for k, r in bl.items()]
    for (p, row), (x, y) in pairs:
        if (p, row) in main:
            per5 = scopes(main, var, (p, row), 5)
            w5[f"{p} row {row}"] = dict(abs_diff=abs(C.cplx(main[(p, row)]["coefficients"][5]) - complex(float(x), float(y))), revised_budget=per5[1])
    rep["weight5_informational"] = w5
    rep["worst_ratio"] = {f"{p} vs {s}": x for (p, s), x in sorted(worst.items())}
    rep["controls_detected"] = f"{sum(c['detected'] for c in rep['controls'])}/{len(rep['controls'])}"
    kin = [c for c in rep["controls"] if c["required_ratio"] == 1.0]
    rep["kinematic_controls"] = {f"{c['name']} {c['point']} row {c['row']}": round(c["max_ratio"], 3) for c in kin}
    rep["weakest_discrete_control"] = min(c["max_ratio"] for c in rep["controls"] if c["required_ratio"] > 1)
    rep["passed"] = not fails
    if out:
        out.write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=None)
    rep = run(ap.parse_args().out)
    for k, x in rep["worst_ratio"].items():
        print(f"  worst |diff|/tol {k}: {x:.3g}")
    print(f"  controls detected {rep['controls_detected']}; weakest discrete {rep['weakest_discrete_control']:.3g}")
    for k, x in rep["kinematic_controls"].items():
        print(f"    {k}: {x:.4g}")
    if rep["failures"]:
        print("FAILURES:", *rep["failures"], sep="\n  ")
        sys.exit(1)
    print("revised acceptance test passed")


if __name__ == "__main__":
    main()
