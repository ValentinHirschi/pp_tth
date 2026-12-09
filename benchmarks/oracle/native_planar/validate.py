"""Recompute every native check of the released planar bank, then compare it with the separate compiled #213 packet.

Native checks use only native-routes.tar.gz and the three frozen tables. The exact basis count also reads the
authors' compact substitution rules. The compiled PentagonFunctions++ v5.0.1 values are opened only in the
final, separately reported section."""

import argparse
import gzip
import hashlib
import json
import random
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "compiled_tth")]
import refreeze
import differential
import comparison as compiled
from points import Q, points

mp = compiled.mp
mp.mp.dps = 60
FAMILIES = {"T1": 111, "T2": 19, "ZT2": 19}
ROOTS = {"T1": 13, "T2": 8, "ZT2": 8}
# Rows transported natively before this bank (D0409 + D0937 at 500 GeV; D0937 at paper1), filled in main().
OLD = {}
PRIMARY = {"T1": "T1_E_s0via1", "T2": "T2_E_s0via1", "ZT2": "ZT2_E_s0via1"}
CHECKS = [
    ("T1 s4 vs s0-via-s1", "T1", "T1_E_s4", "T1_E_s0via1"),
    ("T1 s1 vs s0-via-s1", "T1", "T1_E_s1", "T1_E_s0via1"),
    ("T2 s4 vs s0-via-s1", "T2", "T2_E_s4", "T2_E_s0via1"),
    ("ZT2 s4 (2026 row-19 import) vs s0-via-s1", "ZT2", "ZT2_E_s4import", "ZT2_E_s0via1"),
    ("ZT2 s1 vs s0-via-s1", "ZT2", "ZT2_E_s1", "ZT2_E_s0via1"),
    ("crossing ZT2(E) s0 vs T2(EZ) s0", "ZT2", "T2_EZ_s0via1", "ZT2_E_s0via1"),
    ("crossing ZT2(E) s4 vs T2(EZ) s4", "ZT2", "T2_EZ_s4", "ZT2_E_s4import"),
    ("crossing ZT2(E) s0 vs T2(EZ) s4", "ZT2", "T2_EZ_s4", "ZT2_E_s0via1"),
    ("crossing ZT2(E) s4 vs T2(EZ) s0", "ZT2", "T2_EZ_s0via1", "ZT2_E_s4import"),
]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def e(x, n=3):
    return mp.nstr(mp.mpf(x), n)


def cells(run):
    out = {}
    for item in run["masters"]:
        for c in item["coefficients"]:
            out[item["row"], c["weight"]] = (mp.mpc(c["re"], c["im"]), mp.mpf(c["abs_error"]))
    return out


def group_of(event, family, row):
    if (family, row) in OLD.get(event, ()):
        return "earlier native rows"
    return {"T1": "new T1 rows", "T2": "T2 rows", "ZT2": "direct ZT2 rows"}[family]


class Worst:
    def __init__(self):
        self.n = self.over = 0
        self.scaled = self.ratio = mp.mpf(0)
        self.at = self.rat = None

    def add(self, label, a, b, err):
        d = abs(a - b)
        s = d / max(1, abs(b))
        r = d / err if err > 0 else (mp.mpf(0) if d == 0 else mp.inf)
        self.n += 1
        self.over += r > 1
        if s >= self.scaled:
            self.scaled, self.at = s, label
        if r >= self.ratio:
            self.ratio, self.rat = r, label

    def report(self):
        return {"entries": self.n, "max_scaled": e(self.scaled), "at": self.at,
                "max_difference_over_error": e(self.ratio), "ratio_at": self.rat, "exceedances": self.over}


def grouped(event, family_filter, pairs):
    """pairs: iterable of (family, row, weight, a, b, err). Returns overall and per-row-group reports."""
    total, groups = Worst(), {}
    for fam, row, w, a, b, err in pairs:
        label = f"{fam}[{row}] w{w}"
        total.add(label, a, b, err)
        groups.setdefault(group_of(event, fam, row), Worst()).add(label, a, b, err)
    return total.report() | {"by_row_group": {k: v.report() for k, v in sorted(groups.items())}}


def native_event(event, runs, bank):
    r = {k[len(event) + 1:-5]: v for k, v in runs.items() if k.startswith(event + "/")}
    out = {}
    labels = bank["labels"]
    classes = {}
    digits = []
    for lab in labels:
        for w in lab["weights"]:
            classes[w["class"]] = classes.get(w["class"], 0) + 1
            if w["retained_relative_digits"] is not None:
                digits.append(w["retained_relative_digits"])
    require(len(labels) == 149 and sum(classes.values()) == 745, "Incomplete bank")
    out["coverage"] = {"labels": {f: sum(l["family"] == f for l in labels) for f in FAMILIES}, "coefficients": 745,
                       "classes": classes, "min_retained_relative_digits_nonzero": min(digits),
                       "largest_zero_within_error": e(max(abs(mp.mpc(w["re"], w["im"])) for l in labels for w in l["weights"]
                                                         if w["class"] == "zero_within_error")),
                       "smallest_nonzero": e(min(abs(mp.mpc(w["re"], w["im"])) for l in labels for w in l["weights"]
                                                 if w["class"] == "nonzero"))}
    sheets = {}
    for name, run in sorted(r.items()):
        require(run["all_destination_sheets_verified"] is True, f"{event}/{name}: unverified sheet")
        require(all(s == "Principal" for _, s in run["destination_root_sheets"]), f"{event}/{name}: non-principal sheet")
        require(len(run["registered_roots"]) == ROOTS[run["family"]], f"{event}/{name}: root registry")
        require(len(run["masters"]) == run["rank"] == FAMILIES[run["family"]], f"{event}/{name}: rank")
        legs = run["seconds"]["legs"]
        sheets[name] = {"principal_destination_roots": len(run["destination_root_sheets"]),
                        "legs": [[g["leg"], g["threshold_height"], g["charts"], g["verified_digits"]] for g in legs],
                        "verified_digits": run["verified_digits"], "working_decimal_precision": run["options"]["working_decimal_precision"],
                        "boundary": run["lineage"]}
    out["routes_sheets_and_precision"] = sheets
    checks = {}
    for title, fam, test, ref in CHECKS:
        if test not in r or ref not in r:
            continue
        a, b = cells(r[test]), cells(r[ref])
        checks[title] = grouped(event, fam, ((fam, row, w, a[row, w][0], b[row, w][0], a[row, w][1] + b[row, w][1])
                                             for (row, w) in sorted(b)))
        require(checks[title]["exceedances"] == 0, f"{event}: {title} exceeds the combined native error")
    out["native_route_and_crossing_checks"] = checks
    frozen = {(l["family"], l["row"]): l for l in labels}
    z19 = frozen["ZT2", 19]
    out["ZT2_19"] = {"lineage": z19["lineage"], "primary_boundary": r["ZT2_E_s0via1"]["lineage"],
                     "weights": [{k: w[k] for k in ("weight", "re", "im", "abs_error", "class",
                                                    "s4_route_difference_over_combined_error",
                                                    "s1_route_difference_over_combined_error",
                                                    "crossed_T2_EZ_difference_over_combined_error")} for w in z19["weights"]]}
    return out


def old_overlap(event, runs, banks):
    if event not in banks:
        return {"rows": 0, "note": "no earlier native transport exists at this event"}
    prim = {f: cells(runs[f"{event}/{PRIMARY[f]}.json"]) for f in FAMILIES}
    out = {"rows": len(banks[event]), "families": sorted({f for f, _ in banks[event]})}
    for side, title in ((0, "earlier s4 transport vs new primary"), (1, "earlier s0 transport vs new primary")):
        out[title] = grouped(event, None, ((f, j, w, prim[f][j, w][0], v[side], v[2 + side] + prim[f][j, w][1])
                                           for (f, j), coeffs in sorted(banks[event].items()) for w, v in enumerate(coeffs)))
        require(out[title]["exceedances"] == 0, f"{event}: earlier native overlap exceeds its errors")
    return out


def finite_signatures(bank):
    """Classes of weight-0..4 vectors equal (or opposite, if signed) within twice the combined errors."""
    V = [(l["label"], [(mp.mpc(w["re"], w["im"]), mp.mpf(w["abs_error"])) for w in l["weights"]]) for l in bank["labels"]]
    out = {}
    for signed in (True, False):
        rep, rel = {}, []
        for i, (a, u) in enumerate(V):
            if a in rep:
                continue
            rep[a] = a
            for b, v in V[i + 1:]:
                if b in rep:
                    continue
                for sgn in ((1, -1) if signed else (1,)):
                    if all(abs(x - sgn * y) <= 2 * (ex + ey) + mp.mpf("1e-40") for (x, ex), (y, ey) in zip(u, v)):
                        rep[b] = a
                        rel.append(f"{b} = {'+' if sgn > 0 else '-'}{a}")
                        break
        out["signed" if signed else "unsigned"] = {"classes": len(set(rep.values())), "relations": rel}
    return out


def exact_rule_classes():
    """Signed identities of the authors' substitution rules, evaluated at generic values of all 211 functions."""
    rules = compiled.gz(HERE.parent / "compiled_tth" / "public-basis.json.gz")["two_loop_rules"]
    names = sorted({m for fam in rules.values() for rs in fam.values() for x in rs for m in re.findall(r"F\[\s*\d+\s*,\s*\d+\s*\]", x)})
    gen = random.Random(20261209)
    values = {re.sub(r"F\[\s*(\d+)\s*,\s*(\d+)\s*\]", r"F\1_\2", n): mp.mpc(gen.random() + 0.5, gen.random() - 0.5) for n in names}
    vec = {f"{f}[{j}]": [compiled.paper.expression(x, values) for x in rs] for f, fam in rules.items() for j, rs in fam.items()}
    order = [f"{f}[{j}]" for f, n in FAMILIES.items() for j in range(1, n + 1)]
    zero = [k for k in order if all(abs(z) == 0 for z in vec[k])]
    rep, aliases = {}, []
    for i, a in enumerate(order):
        if a in rep or a in zero:
            continue
        rep[a] = a
        for b in order[i + 1:]:
            if b in rep or b in zero:
                continue
            for sgn in (1, -1):
                if all(abs(x - sgn * y) < mp.mpf(10) ** -45 for x, y in zip(vec[a], vec[b])):
                    rep[b] = a
                    aliases.append(f"{b} = {'+' if sgn > 0 else '-'}{a}")
                    break
    cross = [x for x in aliases if x.split(" = ")[0].split("[")[0] != x.split(" = ")[1].lstrip("+-").split("[")[0]]
    return {"functions_in_rules": len(names), "labels": len(order), "identically_zero_through_weight_4": zero,
            "nonzero_classes": len(set(rep.values())), "signed_aliases": aliases, "cross_family_signed_aliases": len(cross),
            "same_family_aliases": len(aliases) - len(cross),
            "negative_aliases": [x for x in aliases if "= -" in x]}


def weight_five(event, runs):
    eq = compiled.gz(HERE / "weight-five-equations.json.gz")
    d = differential.evaluate(eq, runs, event)
    vals = {row: [mp.mpc(*map(mp.mpf, d[c][row]["d_weight5"])) for c in ("v12", "v23")] for row in d["v12"]}
    gaps = [abs(vals[a][0] - vals[b][0]) for a in vals for b in vals if a < b]
    return {"first_nonzero_derivatives": d, "min_pairwise_v12_derivative_separation": e(min(gaps)), "distinct_rows": len(vals)}


def scale_law(run_x, run_2x, lam=2):
    """c_k(lam x) = sum_j (-2 ln lam)^j / j! c_{k-j}(x) for raw two-loop masters in mu^2 = 1 units."""
    a, b = cells(run_x), cells(run_2x)
    L = -2 * mp.log(lam)
    w = Worst()
    for row in range(1, run_x["rank"] + 1):
        for k in range(5):
            pred = sum(L ** j / mp.factorial(j) * a[row, k - j][0] for j in range(k + 1))
            err = sum(abs(L) ** j / mp.factorial(j) * a[row, k - j][1] for j in range(k + 1)) + b[row, k][1]
            w.add(f"{run_x['family']}[{row}] w{k}", b[row, k][0], pred, err)
    rep = w.report()
    require(rep["exceedances"] == 0, "Scale law fails")
    return rep


def controls(runs):
    a = {k.split("/", 1)[1][:-5]: v for k, v in runs.items() if k.startswith("archived/")}
    out = {"scale_lambda_2_T2_from_s4": scale_law(a["T2_E_s4"], a["T2_E2_s4"]),
           "scale_lambda_2_ZT2_from_s0": scale_law(a["ZT2_E_s0via1"], a["ZT2_E2_s0via1"])}
    d20, d12, ref = cells(a["T2_E_s4_d20"]), cells(a["T2_E_s4"]), cells(a["T2_E_s0via1"])
    out["T2_s4_20_digit_request"] = {
        "same_route_shift_vs_12_digits": grouped("archived", "T2", (("T2", r, w, d20[r, w][0], d12[r, w][0], d20[r, w][1] + d12[r, w][1]) for r, w in sorted(d12))),
        "vs_s0_via_s1": grouped("archived", "T2", (("T2", r, w, d20[r, w][0], ref[r, w][0], d20[r, w][1] + ref[r, w][1]) for r, w in sorted(ref))),
        "verified_digits": [a["T2_E_s4"]["verified_digits"], a["T2_E_s4_d20"]["verified_digits"]]}
    w4, w1 = a["T1_E_s4_w4_r2"], a["T1_E_s4"]
    out["T1_four_workers_two_repeats_bitwise"] = w4["masters"] == w1["masters"]
    require(out["T1_four_workers_two_repeats_bitwise"], "Threaded result differs")
    return out


def compiled_section(event, bank, runs):
    """Run only after all native checks: the frozen #213 compiled v5.0.1 packet at the same exact chart."""
    packet = compiled.gz(HERE.parent / "compiled_tth" / "compiled-values.json.gz")
    basis = compiled.gz(HERE.parent / "compiled_tth" / "public-basis.json.gz")
    P = points()
    require([Q(x) for x in bank["chart_v12_v23_v34_v45_v15_mt2_q2"]] == P[event]["chart"], "Compiled packet uses another chart")
    out = {}
    for prec in ("qd", "dd"):
        run = f"{event}.{prec}.32"
        if run not in packet:
            continue
        rec = packet[run]
        sc = compiled.projected(rec, basis, P[rec["point"]]["scale"])
        rep = grouped(event, None, ((l["family"], l["row"], w["weight"], mp.mpc(w["re"], w["im"]), sc[l["family"], l["row"]][w["weight"]],
                                     mp.mpf(w["abs_error"])) for l in bank["labels"] for w in l["weights"]))
        rep["working_precision"] = rec["precision"]
        out[run] = rep
    require(out[f"{event}.qd.32"]["exceedances"] == 0, f"{event}: compiled quad-double outside the native error")
    if event == "archived":
        # Precision diagnosis: the same s4 boundary with a 20-digit request (the 12-digit T2/ZT2 floor is ODE truncation).
        rec = packet["archived.qd.32"]
        sc = compiled.projected(rec, basis, P[rec["point"]]["scale"])
        for name in ("T2_E_s4", "T2_E_s4_d20"):
            c = cells(runs[f"archived/{name}.json"])
            out[f"{name} route vs archived.qd.32"] = grouped(event, "T2", (("T2", r, w, c[r, w][0], sc["T2", r][w], c[r, w][1]) for r, w in sorted(c)))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs", type=Path, help="validate an independent run directory (EVENT/NAME.json) instead of the released routes")
    p.add_argument("--check", action="store_true", help="require results.json exactly (with --runs: identical counts, classes, sheets and passing checks)")
    p.add_argument("--output", type=Path, help="write the results here")
    args = p.parse_args()
    t0 = time.perf_counter()
    events = json.loads((HERE / "events.json").read_bytes())
    runs = {k: json.loads(v) for k, v in refreeze.read_routes().items()}
    if args.runs:
        for ev in events:
            for f in (args.runs / ev).glob("*.json"):
                runs[f"{ev}/{f.name}"] = json.loads(f.read_bytes())
    banks = {ev: json.loads(gzip.decompress((HERE / f"bank-{ev}.json.gz").read_bytes())) for ev in events}
    old = compiled.transport(points())
    OLD.update({ev: set(old.get(ev, {})) for ev in events})
    out = {"native": {}, "basis_count": {}, "compiled_213_after_freeze": {}}
    for ev in events:
        n = native_event(ev, runs, banks[ev])
        n["earlier_native_overlap"] = old_overlap(ev, runs, old)
        n["finite_weight_signatures"] = finite_signatures(banks[ev])
        n["weight_five_rows"] = weight_five(ev, runs)
        out["native"][ev] = n
    exact = exact_rule_classes()
    sig = {ev: out["native"][ev]["finite_weight_signatures"]["signed"]["classes"] for ev in events}
    w5 = {ev: out["native"][ev]["weight_five_rows"]["distinct_rows"] for ev in events}
    require(len(set(sig.values())) == 1 and len(set(w5.values())) == 1, "Event-dependent class count")
    z = len(exact["identically_zero_through_weight_4"])
    out["basis_count"] = {
        "labels": 149,
        "exact_signed_rule_aliases": len(exact["signed_aliases"]),
        "true_basis_directions": exact["nonzero_classes"] + w5["archived"],
        "finite_weight_signed_signatures": sig["archived"],
        "finite_weight_unsigned_signatures": out["native"]["archived"]["finite_weight_signatures"]["unsigned"]["classes"],
        "explanation": (f"{exact['nonzero_classes']} distinct nonzero rule vectors plus {z} rows (T1[98,108,110]) whose rules vanish "
                        "through weight 4 but whose first weight-5 derivatives differ at every event: "
                        f"{exact['nonzero_classes']} + {w5['archived']} true masters. A weight-0..4 comparison merges the {z} rows into one "
                        f"zero signature, giving {sig['archived']}; ignoring signs splits T1[2] = -ZT2[3], giving "
                        f"{out['native']['archived']['finite_weight_signatures']['unsigned']['classes']}."),
        "exact_rules": exact,
    }
    require(out["basis_count"]["true_basis_directions"] == 127 and sig["archived"] == 125, "Basis count changed")
    out["archived_controls"] = controls(runs)
    native_s = time.perf_counter() - t0
    for ev in events:
        out["compiled_213_after_freeze"][ev] = compiled_section(ev, banks[ev], runs)
    out["validation_wall_s"] = {"native_and_basis": native_s, "compiled_comparison": time.perf_counter() - t0 - native_s}
    text = json.dumps(out, indent=1) + "\n"
    if args.check:
        ref = json.loads((HERE / "results.json").read_bytes())
        ref.pop("validation_wall_s")
        mine = json.loads(text)
        mine.pop("validation_wall_s")
        if args.runs:
            # Independent runs may differ in the last printed digits; the counts, classes, sheets and passes must not.
            for key in ("basis_count",):
                require(mine[key] == ref[key], f"{key} differs from results.json")
            for ev in mine["native"]:
                for key in ("coverage", "routes_sheets_and_precision"):
                    require(mine["native"][ev][key] == ref["native"][ev][key], f"{ev}: {key} differs from results.json")
        else:
            require(mine == ref, "Validation results differ from results.json")
    if args.output:
        args.output.write_text(text)
    print(json.dumps({"basis_count": {k: v for k, v in out["basis_count"].items() if k != "exact_rules"},
                      "validation_wall_s": out["validation_wall_s"], "checked": bool(args.check)}, indent=1))


if __name__ == "__main__":
    main()
