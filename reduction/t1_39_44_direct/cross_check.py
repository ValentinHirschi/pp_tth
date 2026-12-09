"""Post-freeze cross-checks of the direct T1 rows 39-44 (stdlib only).

Inputs (all public, SHA-256 recorded in the report):
  * receipts/direct.json        inherited frozen direct receipt (archived 500 GeV, paper1, s1-s4)
  * receipts/fresh_direct.json  new direct receipt at the fresh 500.774 GeV chart,
                                whose SHA-256 must equal receipts/FROZEN_FRESH.sha256
  * benchmarks/oracle/native_planar/bank-{archived,fresh,paper1}.json.gz  (e951f88;
    native DE transport of the 2024 s0 boundary, checked by s4/s1 routes)
  * receipts/compiled_rows.json (compiled PentagonFunctions++ qd, own boundary; see compiled_rows.py)

Checks, with the tolerance rule of check.py
(|direct-ref| <= 5*(sum of direct scopes + reference error) + 2e-15*max(1,|ref|)):
  A. fresh chart: rows 39-44 x weights 0-4 vs the e951f88 fresh bank and vs compiled;
     native sector-87/213/151 words (unit, K-dotted) eps^-4..1 vs row/insertion of the bank;
     controls that must fail by >= 1e3 (other lip, other sheet / Euclidean dot sign,
     exp(2 eps gamma_E), row interchange 42<->44, 40<->44, 40<->42);
  B. inherited charts (archived, paper1): the frozen receipt vs the e951f88 banks and compiled
     (additional comparators to the s4/s0 D0937 transports already checked by check.py).

Usage: python -B cross_check.py [--out receipts/cross_check.json]   (exit 0 = pass)
"""

from __future__ import annotations

import argparse
import cmath
import gzip
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import check as C  # noqa: E402  (stdlib only; reuse of the inherited rule and helpers)

FRESH = HERE / "receipts/fresh_direct.json"
FROZEN = HERE / "receipts/FROZEN_FRESH.sha256"
COMPILED = HERE / "receipts/compiled_rows.json"
BANK = {p: ROOT / f"benchmarks/oracle/native_planar/bank-{k}.json.gz" for p, k in (("500_GeV", "archived"), ("fresh_500.774_GeV", "fresh"), ("fixed_mass_paper1", "paper1"))}
COMPILED_REL_ERR = 1e-24  # compiled qd vs native transports agree to ~1e-25 scaled (compiled_tth/README.md)
ROWS = C.ROWS


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def bank(point):
    raw = BANK[point].read_bytes()
    d = json.loads(gzip.decompress(raw))
    by = {r["label"]: r for r in d["labels"]}
    out = {}
    for row in ROWS:
        ws = by[f"T1[{row}]"]["weights"]
        if [w["weight"] for w in ws] != list(range(5)):
            raise ValueError("bank row lacks weights 0-4")
        out[row] = ([complex(float(w["re"]), float(w["im"])) for w in ws], [float(w["abs_error"]) for w in ws])
    return out, d["chart_v12_v23_v34_v45_v15_mt2_q2"]


def compiled(point):
    d = json.loads(COMPILED.read_bytes())["points"][point]["rows"]
    out = {}
    for row in ROWS:
        vals = [complex(float(a), float(b)) for a, b in d[str(row)]]
        out[row] = (vals, [COMPILED_REL_ERR * max(1.0, abs(x)) for x in vals])
    return out


def compare_rows(rep, fails, point, main, var, scopes, refs):
    worst = {}
    for src, table in refs.items():
        for row in ROWS:
            vals, errs = table[row]
            m = main[(point, row)]
            for n in range(5):
                per, tot = C.budget(m, var[(point, row)], scopes, n)
                d = C.cplx(m["coefficients"][n])
                diff = abs(d - vals[n])
                tol = C.SAFETY * (tot + errs[n]) + C.REL_FLOOR * max(1.0, abs(vals[n]))
                v = C.verdict(diff, tol)
                rep["rows"].append(dict(point=point, row=row, reference=src, weight=n, direct=[d.real, d.imag], ref=[vals[n].real, vals[n].imag], direct_scopes=per, reference_error=errs[n], **v))
                worst[(point, row, src)] = max(worst.get((point, row, src), 0.0), v["ratio"])
                if not v["ok"]:
                    fails.append(f"{point} row {row} w{n} vs {src}: diff {diff:.2e} > tol {tol:.2e}")
    return worst


def native_identity(rep, fails, doc, point, ref, src):
    v = {k: Q(x) for k, x in doc["points"][point]["paper"].items()}
    natmain = {(r["sector"], r["f"]): r for r in doc["native"] if r["point"] == point and r["tag"] == "main"}
    natvar = {(r["sector"], r["f"]): r for r in doc["native"] if r["point"] == point and r["tag"] != "main"}
    for (sector, f), r in sorted(natmain.items()):
        row = C.NATIVE_ROWS[sector][f]
        vals, errs = ref[row]
        if row in C.UNIT_ROWS:
            rad = {39: v["v12"] ** 2 - 4 * v["mTsq"] * v["qsq"], 41: (v["qsq"] + v["v23"] - v["v45"]) ** 2 - 4 * v["mTsq"] * v["v45"], 43: (v["qsq"] + v["v12"] - v["v45"]) ** 2 - 4 * v["mTsq"] * v["v45"]}[row]
            c = cmath.sqrt(complex(float(rad)))
            inv = [2.0**k for k in range(5)]
        else:
            c = float({40: (v["qsq"] + v["v12"]) * v["v15"], 42: v["v15"] * v["v45"], 44: v["v34"] * v["v45"]}[row])
            inv = [1.0, 0, 0, 0, 0]
        q = C.series_mul(vals, inv, 5)
        qe = C.series_mul(errs, [abs(x) for x in inv], 5)
        derived = [0j] + [x / c for x in q]
        derr = [0.0] + [x / abs(c) for x in qe]
        for i, order in enumerate(r["laurent_orders"]):
            d = C.cplx(r["laurent"][i])
            quad = abs(d - C.cplx(natvar[(sector, f)]["laurent"][i]))
            diff = abs(d - derived[i])
            tol = C.SAFETY * (quad + derr[i]) + C.REL_FLOOR * max(1.0, abs(derived[i])) * 10 ** max(0, order + 4)
            vv = C.verdict(diff, tol)
            rep["native"].append(dict(point=point, sector=sector, f=f, row=row, reference=src, order=order, native=[d.real, d.imag], from_row=[derived[i].real, derived[i].imag], quad_scope=quad, **vv))
            if not vv["ok"]:
                fails.append(f"native {sector} f={f} eps^{order} {point} vs row {row} {src}: diff {diff:.2e} > tol {tol:.2e}")


def controls(rep, fails, doc, point, main, var, scopes, ref, src):
    def control(name, row, series, ref_row=None, need=C.CONTROL_MIN):
        vals, errs = ref[ref_row or row]
        m = main[(point, ref_row or row)]
        worst = 0.0
        for n in range(5):
            _, tot = C.budget(m, var[(point, ref_row or row)], scopes, n)
            tol = C.SAFETY * (tot + errs[n]) + C.REL_FLOOR * max(1.0, abs(vals[n]))
            worst = max(worst, abs(series[n] - vals[n]) / tol)
        ok = worst >= need
        rep["controls"].append(dict(name=name, point=point, row=row, compared_with_row=ref_row or row, reference=src, max_ratio=worst, required_ratio=need, detected=ok))
        if not ok:
            fails.append(f"control {name} {point} row {row} not detected ({worst:.2e})")

    ctrl = {(r["row"], r["tag"]): r for r in doc["controls"] if r["point"] == point}
    for row in ROWS:
        d = [C.cplx(x) for x in main[(point, row)]["coefficients"][:5]]
        control("other_lip_theta_-0.7", row, [C.cplx(x) for x in ctrl[(row, "control_other_lip_theta_-0.7")]["coefficients"][:5]])
        control("exp(2 eps gamma_E) normalization", row, C.series_mul(d, C.exp_series(2 * C.GAMMA_E, 5), 5))
        control("root on the other sheet" if row in C.UNIT_ROWS else "Euclidean-sign propagators (extra (-1) for the dot)", row, [-x for x in d])
    for a, b in ((42, 44), (44, 42), (40, 44), (40, 42)):
        control(f"row interchange: direct {a} as T1 {b}", a, [C.cplx(x) for x in main[(point, a)]["coefficients"][:5]], ref_row=b)


def run(out_path=None):
    fails = []
    rep = dict(schema="ttH-t1-39-44-cross-check-v1", rule="as check.py; compiled reference error = 1e-24*max(1,|ref|)", rows=[], native=[], controls=[], inputs={})
    fresh_raw = FRESH.read_bytes()
    frozen = FROZEN.read_text().split()[0]
    rep["fresh_receipt"] = dict(sha256=hashlib.sha256(fresh_raw).hexdigest(), frozen_line=FROZEN.read_text().strip())
    if rep["fresh_receipt"]["sha256"] != frozen:
        fails.append("fresh receipt differs from its frozen SHA-256")
    inh_raw = C.DEFAULT_DIRECT.read_bytes()
    if hashlib.sha256(inh_raw).hexdigest() != C.DIRECT_SHA256:
        fails.append("inherited direct receipt differs from its pinned SHA-256")
    rep["inputs"] = {str(p.relative_to(ROOT)): sha(p) for p in (*BANK.values(), COMPILED, FRESH, C.DEFAULT_DIRECT)}
    worst = {}
    for doc, points in ((json.loads(fresh_raw), ("fresh_500.774_GeV",)), (json.loads(inh_raw), ("500_GeV", "fixed_mass_paper1"))):
        main, var = C.direct_tables(doc)
        scopes = doc["scopes"]
        for p in points:
            b, bchart = bank(p)
            if [Q(x) for x in bchart] != [Q(doc["points"][p]["paper"][k]) for k in ("v12", "v23", "v34", "v45", "v15", "mTsq", "qsq")]:
                fails.append(f"{p}: e951f88 bank chart differs from the direct chart")
            refs = {"native_planar_e951f88": b, "compiled_qd": compiled(p)}
            worst.update(compare_rows(rep, fails, p, main, var, scopes, refs))
            if p == "fresh_500.774_GeV":
                native_identity(rep, fails, doc, p, b, "native_planar_e951f88")
                controls(rep, fails, doc, p, main, var, scopes, b, "native_planar_e951f88")
                lips = [r["lip"] for r in doc["rows"] if r["tag"] == "main"]
                rep["fresh_lip_check"] = dict(rows_checked=len(lips), max_abs_arg=max(x["max_abs_arg"] for x in lips), min_modulus_over_term_sum=min(x["min_modulus_over_term_sum"] for x in lips))
                rep["fresh_skipped"] = doc["skipped"]
                if doc["skipped"]:
                    fails.append("fresh rows skipped")
    rep["worst_ratio"] = {f"{p} row {r} vs {s}": x for (p, r, s), x in sorted(worst.items())}
    rep["max_abs_diff"] = {}
    for e in rep["rows"]:
        k = f"{e['point']} vs {e['reference']}"
        rep["max_abs_diff"][k] = max(rep["max_abs_diff"].get(k, 0.0), e["diff"])
    rep["native_worst_ratio"] = max(x["ratio"] for x in rep["native"])
    rep["controls_detected"] = f"{sum(c['detected'] for c in rep['controls'])}/{len(rep['controls'])}"
    rep["controls_weakest_ratio"] = min(c["max_ratio"] for c in rep["controls"])
    rep["failures"] = fails
    rep["passed"] = not fails
    if out_path:
        out_path.write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=None)
    rep = run(ap.parse_args().out)
    for k, x in rep["max_abs_diff"].items():
        w = max(v for kk, v in rep["worst_ratio"].items() if kk.startswith(k.split(" vs ")[0]) and kk.endswith(k.split(" vs ")[1]))
        print(f"  {k}: max |diff| {x:.2e}, worst ratio {w:.3g}")
    print(f"  fresh native identity entries {len(rep['native'])}, worst ratio {rep['native_worst_ratio']:.3g}")
    print(f"  fresh controls detected {rep['controls_detected']}, weakest ratio {rep['controls_weakest_ratio']:.3g}")
    if rep["failures"]:
        print("FAILURES:", *rep["failures"], sep="\n  ")
        sys.exit(1)
    print("cross-checks passed")


if __name__ == "__main__":
    main()
