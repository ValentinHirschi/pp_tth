"""Stdlib-only checker and portable regression for the direct T1-row campaign.

Reads the frozen direct receipt (receipts/direct.json, produced before any T1
number was looked at), the two repo T1 banks (s4 and s0 transports at the
500 GeV and fixed-mass paper1 charts) and the published 30-digit benchmarks
of anc/T1/benchmarks/s1..s4.m as pinned in published_pins.json (validated
against the full ancillary files when they are present), and checks:

  1. direct rows 39-44, weights 0-4, against every reference, with separate
     error scopes (quadrature truncation, Cauchy truncation, contour, roundoff
     on the direct side; transport error and |s4-s0| on the T1 side);
  2. native sector-87/213/151 words (unit and K-doubled), Laurent eps^-4..1,
     against row/insertion from both transports (native<->paper identity);
  3. negative controls that must FAIL: other lip, other root sheet,
     Euclidean-sign dotted propagator, exp(2 eps gamma_E), 1e-6 kinematic
     perturbations, row interchange 42<->44 and 40<->44 at a fixed event;
  4. the pinned published inputs: digests and, if the full ancillary files are
     available, equality with them; the literal published insertions of rows
     39-44 equal the forms used here; the default direct receipt has the
     pinned SHA-256.

Usage:  python -B check.py [--direct receipts/direct.json] [--out receipts/compare.json]
                           [--ancillary DIR]
Exit status 0 only if every positive check passes and every control fails.
"""

from __future__ import annotations

import argparse
import cmath
import hashlib
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import kinematics as K  # noqa: E402  (stdlib only)
import pins  # noqa: E402  (stdlib only)

ROWS = (39, 40, 41, 42, 43, 44)
UNIT_ROWS = (39, 41, 43)
NATIVE_ROWS = {87: (41, 42), 213: (39, 40), 151: (43, 44)}
GAMMA_E = 0.57721566490153286061
SAFETY = 5.0  # pass if |diff| <= SAFETY*(direct budget + reference error) + floor
REL_FLOOR = 2e-15  # binary64 floor relative to max(1, |reference|)
CONTROL_MIN = 1e3  # a control must exceed its tolerance by this factor
# SHA-256 of the frozen direct receipt (produced before any T1 value was read)
DIRECT_SHA256 = "633c38cd0e84e4bbb05f35d36e464a577f1120d5ba820be9617b05ae3c3d27a7"
DEFAULT_DIRECT = HERE / "receipts/direct.json"


def cplx(p):
    return complex(p[0], p[1])


def bank_rows(point):
    b = json.loads(K.BANKS[point].read_bytes())
    canon = {r["published_row"]: r["coefficients"] for r in b["canonical"]}
    out = {}
    for row in ROWS:
        co = canon[row]
        if [x["weight"] for x in co] != list(range(5)):
            raise ValueError("bank row lacks weights 0-4")
        out[row] = dict(
            s4=[complex(float(x["re"]), float(x["im"])) for x in co],
            s4_err=[float(x["primary_error"]) for x in co],
            s0=[complex(float(x["alternate_re"]), float(x["alternate_im"])) for x in co],
            s0_err=[float(x["alternate_error"]) for x in co],
        )
    return out, hashlib.sha256(K.BANKS[point].read_bytes()).hexdigest()


def series_mul(a, b, n):
    return [sum(a[i] * b[k - i] for i in range(k + 1) if i < len(a) and k - i < len(b)) for k in range(n)]


def exp_series(c, n):
    """Taylor coefficients of exp(c*eps)."""
    return [c**k / math.factorial(k) for k in range(n)]


def direct_tables(doc):
    main, var = {}, {}
    for r in doc["rows"]:
        key = (r["point"], r["row"])
        if r["tag"] == "main":
            main[key] = r
        else:
            var.setdefault(key, {})[r["tag"]] = r
    return main, var


def budget(main, variants, scopes, n):
    """Per-scope |variant - main| (max within a scope) and their sum."""
    per = {}
    c0 = cplx(main["coefficients"][n])
    for tag, r in variants.items():
        s = scopes[tag]
        per[s] = max(per.get(s, 0.0), abs(cplx(r["coefficients"][n]) - c0))
    return per, sum(per.values())


def verdict(diff, tol):
    return dict(diff=diff, tol=tol, ratio=diff / tol if tol else math.inf, ok=diff <= tol)


def run(direct_path, out_path, ancillary=None):
    raw = direct_path.read_bytes()
    doc = json.loads(raw)
    if doc["schema"] != "ttH-t1-box-direct-v1":
        raise ValueError("unknown direct receipt")
    scopes = doc["scopes"]
    main, var = direct_tables(doc)
    report = dict(
        schema="ttH-t1-box-compare-v1",
        direct_receipt=dict(path=str(direct_path.name), sha256=hashlib.sha256(raw).hexdigest()),
        rule=f"pass: |direct-ref| <= {SAFETY}*(sum of direct scopes + reference error) + {REL_FLOOR}*max(1,|ref|); discrete controls (lip, root sheet, propagator sign, gamma_E, row interchange) must exceed that tolerance by {CONTROL_MIN:g}; 1e-6 kinematic perturbations must be resolved (ratio > 1)",
        rows=[],
        native=[],
        controls=[],
        transport_spread=[],
    )
    failures = []

    # 0. pinned inputs
    digest = report["direct_receipt"]["sha256"]
    report["direct_receipt"]["pinned_sha256"] = DIRECT_SHA256
    report["direct_receipt"]["is_pinned_receipt"] = digest == DIRECT_SHA256
    if direct_path.resolve() == DEFAULT_DIRECT.resolve() and digest != DIRECT_SHA256:
        failures.append(f"default direct receipt sha256 {digest} != pinned {DIRECT_SHA256}")
    pin_doc = pins.load()
    val = pins.validate_if_available(ancillary)
    report["published_pins"] = dict(path=pins.PINS.name, sha256=pins.sha(pins.PINS), source=pin_doc["source"], validation=val)
    if val["ok"] is False:
        failures.extend(f"pins: {x}" for x in val["problems"])
    lit = []
    for p in K.BANKS:
        v = K.bank_chart(p)[0]
        for e in (0.1 + 0.05j, -0.07 + 0.11j):
            for row in ROWS:
                top, ins = pins.literal_insertion(row, v, e)
                f = {k: float(x) for k, x in v.items()}
                if row in UNIT_ROWS:
                    rad = {39: f["v12"] ** 2 - 4 * f["mTsq"] * f["qsq"], 41: (f["qsq"] + f["v23"] - f["v45"]) ** 2 - 4 * f["mTsq"] * f["v45"], 43: (f["qsq"] + f["v12"] - f["v45"]) ** 2 - 4 * f["mTsq"] * f["v45"]}[row]
                    want = {top: (1 - 2 * e) * e**3 * cmath.sqrt(complex(rad))}
                else:
                    c = {40: (f["qsq"] + f["v12"]) * f["v15"], 42: f["v15"] * f["v45"], 44: f["v34"] * f["v45"]}[row]
                    want = {tuple(x + (j == 4) for j, x in enumerate(top)): e**3 * c}
                d = max(abs(ins.get(k, 0) - want.get(k, 0)) / max(1e-300, abs(want.get(k, 1))) for k in set(ins) | set(want))
                lit.append(d)
                if d > 1e-12:
                    failures.append(f"literal insertion of row {row} differs from the form used ({d:.2e})")
    report["literal_insertion_check"] = dict(rows=list(ROWS), comparisons=len(lit), max_rel_diff=max(lit))

    refs = {}
    for p in K.BANKS:
        rows, sha = bank_rows(p)
        report.setdefault("bank_sha256", {})[p] = sha
        for row in ROWS:
            refs[(p, row, "s4_transport")] = (rows[row]["s4"], rows[row]["s4_err"])
            refs[(p, row, "s0_transport")] = (rows[row]["s0"], rows[row]["s0_err"])
            for n in range(5):
                report["transport_spread"].append(dict(point=p, row=row, weight=n, abs_s4_minus_s0=abs(rows[row]["s4"][n] - rows[row]["s0"][n]), s4_err=rows[row]["s4_err"][n], s0_err=rows[row]["s0_err"][n]))
    for n_pt in range(1, 5):
        pub = K.published_rows(n_pt)
        for row in ROWS:
            vals = pub[row]
            refs[(f"s{n_pt}", row, "published_benchmark")] = (vals, [1e-26 * max(1.0, abs(x)) for x in vals])

    # 1. rows
    worst = {}
    report["not_evaluated"] = doc.get("skipped", [])
    for (p, row, src), (vals, errs) in sorted(refs.items(), key=lambda x: (x[0][0], x[0][1], x[0][2])):
        if (p, row) not in main:
            if not any(s["point"] == p and s["row"] == row for s in report["not_evaluated"]):
                failures.append(f"row {row} at {p} neither evaluated nor recorded as skipped")
            continue
        m = main[(p, row)]
        for n in range(5):
            per, tot = budget(m, var[(p, row)], scopes, n)
            d = cplx(m["coefficients"][n])
            diff = abs(d - vals[n])
            tol = SAFETY * (tot + errs[n]) + REL_FLOOR * max(1.0, abs(vals[n]))
            v = verdict(diff, tol)
            entry = dict(point=p, row=row, reference=src, weight=n, direct=[d.real, d.imag], ref=[vals[n].real, vals[n].imag], direct_scopes=per, reference_error=errs[n], **v)
            report["rows"].append(entry)
            k = (row, src)
            worst[k] = max(worst.get(k, 0.0), v["ratio"])
            if not v["ok"]:
                failures.append(f"row {row} w{n} {p} vs {src}: diff {diff:.2e} > tol {tol:.2e}")

    # 2. native identity: native Laurent eps^-4..1 vs row/insertion
    pts = doc["points"]
    natmain = {(r["point"], r["sector"], r["f"]): r for r in doc["native"] if r["tag"] == "main"}
    natvar = {(r["point"], r["sector"], r["f"]): r for r in doc["native"] if r["tag"] != "main"}
    for (p, sector, f), r in sorted(natmain.items()):
        row = NATIVE_ROWS[sector][f]
        v = {k: Q(x) for k, x in pts[p]["paper"].items()}
        for src in ("s4_transport", "s0_transport"):
            vals, errs = refs[(p, row, src)]
            # insertion = eps^3 * c * (1-2eps)^(unit) ; row/insertion Laurent eps^-3..1
            if row in UNIT_ROWS:
                rad = {39: v["v12"] ** 2 - 4 * v["mTsq"] * v["qsq"], 41: (v["qsq"] + v["v23"] - v["v45"]) ** 2 - 4 * v["mTsq"] * v["v45"], 43: (v["qsq"] + v["v12"] - v["v45"]) ** 2 - 4 * v["mTsq"] * v["v45"]}[row]
                c = cmath.sqrt(complex(float(rad)))
                inv = [2.0**k for k in range(5)]
            else:
                c = float({40: (v["qsq"] + v["v12"]) * v["v15"], 42: v["v15"] * v["v45"], 44: v["v34"] * v["v45"]}[row])
                inv = [1.0, 0, 0, 0, 0]
            q = series_mul(vals, inv, 5)
            qe = series_mul(errs, [abs(x) for x in inv], 5)
            derived = [0j] + [x / c for x in q]  # orders -4..1  (eps^-4 slot is zero)
            derr = [0.0] + [x / abs(c) for x in qe]
            for i, order in enumerate(r["laurent_orders"]):
                d = cplx(r["laurent"][i])
                quad = abs(d - cplx(natvar[(p, sector, f)]["laurent"][i]))
                diff = abs(d - derived[i])
                tol = SAFETY * (quad + derr[i]) + REL_FLOOR * max(1.0, abs(derived[i])) * 10 ** max(0, order + 4)
                vv = verdict(diff, tol)
                report["native"].append(dict(point=p, sector=sector, f=f, row=row, reference=src, order=order, native=[d.real, d.imag], from_row=[derived[i].real, derived[i].imag], quad_scope=quad, **vv))
                if not vv["ok"]:
                    failures.append(f"native {sector} f={f} eps^{order} {p} vs row {row} {src}: diff {diff:.2e} > tol {tol:.2e}")

    # 3. controls (must fail clearly)
    def control(name, p, row, series, src="s4_transport", ref_row=None, need=CONTROL_MIN):
        vals, errs = refs[(p, ref_row or row, src)]
        m = main[(p, ref_row or row)]
        worst_ratio = 0.0
        for n in range(5):
            _, tot = budget(m, var[(p, ref_row or row)], scopes, n)
            tol = SAFETY * (tot + errs[n]) + REL_FLOOR * max(1.0, abs(vals[n]))
            worst_ratio = max(worst_ratio, abs(series[n] - vals[n]) / tol)
        ok = worst_ratio >= need
        report["controls"].append(dict(name=name, point=p, row=row, compared_with_row=ref_row or row, reference=src, max_ratio=worst_ratio, required_ratio=need, detected=ok))
        if not ok:
            failures.append(f"control {name} {p} row {row} not detected (max ratio {worst_ratio:.2e})")

    ctrl = {(r["point"], r["row"], r["tag"]): r for r in doc["controls"]}
    for p in K.BANKS:
        for row in ROWS:
            d = [cplx(x) for x in main[(p, row)]["coefficients"][:5]]
            control("other_lip_theta_-0.7", p, row, [cplx(x) for x in ctrl[(p, row, "control_other_lip_theta_-0.7")]["coefficients"][:5]])
            control("exp(2 eps gamma_E) normalization", p, row, series_mul(d, exp_series(2 * GAMMA_E, 5), 5))
            if row in UNIT_ROWS:
                control("root on the other sheet", p, row, [-x for x in d])
            else:
                control("Euclidean-sign propagators (extra (-1) for the dot)", p, row, [-x for x in d])
        for (p2, row, tag), r in ctrl.items():
            if p2 == p and "times_1+1e-6" in tag:
                # a 1e-6 kinematic shift must be resolved (ratio > 1); the ratio is the sensitivity
                control(tag.removeprefix("control_"), p, row, [cplx(x) for x in r["coefficients"][:5]], need=1.0)
        for a, b in ((42, 44), (44, 42), (40, 44), (40, 42)):
            control(f"row interchange: direct {a} as T1 {b}", p, a, [cplx(x) for x in main[(p, a)]["coefficients"][:5]], ref_row=b)

    # timing summary
    tim = {}
    for r in doc["rows"]:
        t = tim.setdefault(r["tag"], dict(jobs=0, setup=0.0, lip_check=0.0, quadrature=0.0))
        t["jobs"] += 1
        for k in ("setup", "lip_check", "quadrature"):
            t[k] += r["seconds"][k]
    per_point = {}
    for r in doc["rows"]:
        if r["tag"] == "main":
            per_point[r["point"]] = per_point.get(r["point"], 0.0) + r["seconds"]["setup"] + r["seconds"]["quadrature"]
    nat_t = sum(r["seconds"]["setup"] + r["seconds"]["quadrature"] for r in doc["native"])
    report["timing_cpu_seconds_by_variant"] = tim
    report["timing_main_six_rows_per_point_cpu_seconds"] = per_point
    report["timing_native_cpu_seconds"] = nat_t
    report["timing_direct_campaign"] = doc["timing"]
    report["worst_ratio_by_row_and_reference"] = {f"{r} {s}": x for (r, s), x in sorted(worst.items())}
    lips = [r["lip"] for r in doc["rows"] if r["tag"] == "main"]
    report["lip_check"] = dict(rows_checked=len(lips), max_abs_arg=max(x["max_abs_arg"] for x in lips), min_modulus_over_term_sum=min(x["min_modulus_over_term_sum"] for x in lips))
    report["failures"] = failures
    report["passed"] = not failures
    out = json.dumps(report, indent=1, sort_keys=True) + "\n"
    if out_path:
        out_path.write_text(out)
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--direct", type=Path, default=DEFAULT_DIRECT)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--ancillary", type=Path, default=None, help="full anc/ directory to validate the pins against (default: the repo location, if present)")
    args = ap.parse_args()
    rep = run(args.direct, args.out, args.ancillary)
    print("direct receipt sha256", rep["direct_receipt"]["sha256"], "(pinned)" if rep["direct_receipt"]["is_pinned_receipt"] else "(not the pinned receipt)")
    v = rep["published_pins"]["validation"]
    print("published pins", rep["published_pins"]["sha256"][:12], "validated against full ancillary files" if v["ok"] else ("NOT VALID" if v["ok"] is False else "used as pinned (full ancillary files absent)"))
    print("literal insertions rows 39-44:", rep["literal_insertion_check"]["comparisons"], "comparisons, max rel diff", f"{rep['literal_insertion_check']['max_rel_diff']:.1e}")
    for k, x in rep["worst_ratio_by_row_and_reference"].items():
        print(f"  worst |diff|/tol  row {k}: {x:.3g}")
    nat = max((x["ratio"] for x in rep["native"]), default=0)
    print(f"  native identity entries {len(rep['native'])}, worst ratio {nat:.3g}")
    det = sum(c["detected"] for c in rep["controls"])
    print(f"  controls detected {det}/{len(rep['controls'])}, weakest ratio {min(c['max_ratio'] for c in rep['controls']):.3g}")
    print("  lip check", rep["lip_check"])
    if rep["failures"]:
        print("FAILURES:")
        for f in rep["failures"]:
            print("  ", f)
        sys.exit(1)
    print("all checks passed")


if __name__ == "__main__":
    main()
