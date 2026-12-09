"""Build results.json from the receipts (stdlib only, deterministic).

  python -B summarize.py            # writes results.json
  python -B summarize.py --check    # exit 0 iff results.json is byte-identical to a rebuild
"""

from __future__ import annotations

import argparse
import collections
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE / "receipts"
OUT = HERE / "results.json"
ROWS = range(39, 45)
NATIVE = {39: 213, 40: 213, 41: 87, 42: 87, 43: 151, 44: 151}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fmt(x):
    return float(f"{x:.3e}")


def build():
    direct = json.loads((R / "direct.json").read_bytes())
    fresh = json.loads((R / "fresh_direct.json").read_bytes())
    comp = json.loads((R / "compare.json").read_bytes())
    cross = json.loads((R / "cross_check.json").read_bytes())
    routing = json.loads((R / "routing.json").read_bytes())
    revised = json.loads((R / "revised_check.json").read_bytes())
    resc = json.loads((R / "rescope.json").read_bytes())

    def values(doc, point):
        return {str(r["row"]): [[c[0], c[1]] for c in r["coefficients"][:5]] for r in doc["rows"] if r["point"] == point and r["tag"] == "main"}

    agg = collections.defaultdict(lambda: dict(entries=0, max_abs_diff=0.0, worst_ratio=0.0, scopes=collections.defaultdict(float)))
    for e in comp["rows"] + cross["rows"]:
        a = agg[(e["point"], e["reference"], e["row"])]
        a["entries"] += 1
        a["max_abs_diff"] = max(a["max_abs_diff"], e["diff"])
        a["worst_ratio"] = max(a["worst_ratio"], e["ratio"])
        for s, x in e["direct_scopes"].items():
            a["scopes"][s] = max(a["scopes"][s], x)
    comparisons = collections.defaultdict(dict)
    for (p, ref, row), a in sorted(agg.items()):
        comparisons[p].setdefault(ref, {})[str(row)] = dict(entries=a["entries"], max_abs_diff=fmt(a["max_abs_diff"]), worst_ratio_to_tol=round(a["worst_ratio"], 4), direct_scopes_max={k: fmt(v) for k, v in sorted(a["scopes"].items())})

    def count(point_refs):
        return sum(a["entries"] for (p, ref, _), a in agg.items() if (p, ref) in point_refs)

    phys = [("500_GeV", "s4_transport"), ("fixed_mass_paper1", "s4_transport")]
    t = collections.defaultdict(float)
    for r in direct["rows"]:
        t[r["tag"]] += sum(r["seconds"].values())
    mains = [r for r in direct["rows"] if r["tag"] == "main"]
    per_point = collections.defaultdict(float)
    for r in mains:
        per_point[r["point"]] += r["seconds"]["setup"] + r["seconds"]["quadrature"]
    fmains = [r for r in fresh["rows"] if r["tag"] == "main"]
    return dict(
        schema="ttH-t1-39-44-direct-results-v1",
        scope="T1 rows 39/40 (native sector 213), 41/42 (native 87), 43/44 (native 151); raw canonical rows, weights 0..4 = eps^0..eps^4, d^dl/(i pi^(d/2)) per loop, mt^2 = mu^2 = 1, no exp(eps gamma_E)",
        receipts={p.name: sha(p) for p in sorted(R.iterdir()) if p.is_file()},
        values=dict(
            inherited_500_GeV=values(direct, "500_GeV"),
            inherited_fixed_mass_paper1=values(direct, "fixed_mass_paper1"),
            new_fresh_500_774_GeV=values(fresh, "fresh_500.774_GeV"),
        ),
        coverage=dict(
            physics_charts_inherited=dict(
                note="6 rows x 5 weights x 2 charts = 60 direct values, each compared with BOTH T1 boundary transports of the D0937 banks",
                s4_transport_entries=count(set(phys)),
                s0_transport_entries=count({("500_GeV", "s0_transport"), ("fixed_mass_paper1", "s0_transport")}),
                e951f88_native_planar_entries=count({("500_GeV", "native_planar_e951f88"), ("fixed_mass_paper1", "native_planar_e951f88")}),
                compiled_qd_entries=count({("500_GeV", "compiled_qd"), ("fixed_mass_paper1", "compiled_qd")}),
            ),
            published_benchmarks=dict(
                entries=count({(f"s{n}", "published_benchmark") for n in range(1, 5)}),
                evaluated={f"s{n}": sorted({r for (p, ref, r) in agg if p == f"s{n}" and ref == "published_benchmark"}) for n in range(1, 5)},
                skipped=[dict(point=s["point"], row=s["row"], qsq_over_mTsq=s["qsq_over_mTsq"], reason=s["reason"]) for s in direct["skipped"]],
            ),
            native_words=dict(inherited_entries=len(comp["native"]), fresh_entries=len(cross["native"]), inherited_worst_ratio=fmt(max(x["ratio"] for x in comp["native"])), fresh_worst_ratio=fmt(cross["native_worst_ratio"])),
            fresh_new=dict(entries_vs_e951f88=count({("fresh_500.774_GeV", "native_planar_e951f88")}), entries_vs_compiled=count({("fresh_500.774_GeV", "compiled_qd")}), frozen=cross["fresh_receipt"]["frozen_line"]),
        ),
        comparisons=comparisons,
        controls=dict(
            inherited=dict(detected=f"{sum(c['detected'] for c in comp['controls'])}/{len(comp['controls'])}", weakest_discrete=fmt(min(c["max_ratio"] for c in comp["controls"] if c["required_ratio"] > 1)), kinematic_1e_6=dict(min=fmt(min(c["max_ratio"] for c in comp["controls"] if c["required_ratio"] == 1)), max=fmt(max(c["max_ratio"] for c in comp["controls"] if c["required_ratio"] == 1)))),
            fresh=dict(detected=cross["controls_detected"], weakest=fmt(cross["controls_weakest_ratio"])),
            routing={c: f"{sum(x['detected'] for x in e['controls'])}/{len(e['controls'])}" for c, e in routing["charts"].items()},
        ),
        routing=dict(passed=routing["passed"], matches={c: [(m["native_sector"], m["rows"]) for m in e["matches"]] for c, e in routing["charts"].items()}, roots={c: {k: dict(radicand=x["radicand_float"], sheet=x["sheet"]) for k, x in e["roots"].items()} for c, e in routing["charts"].items()}),
        lip_check=dict(inherited=comp["lip_check"], fresh=cross["fresh_lip_check"]),
        release_acceptance=dict(
            test="revised_check.py: inherited rule (5 x (sum of scopes + reference error) + 2e-15 floor) with the converged contour scope (theta 0.35/1.15 at level 6); the inherited level-5 theta spread is a diagnostic only",
            entries=len(revised["rows"]),
            worst_ratio=revised["worst_ratio"],
            controls_detected=revised["controls_detected"],
            weakest_discrete_control=fmt(revised["weakest_discrete_control"]),
            kinematic_controls=revised["kinematic_controls"],
            calibration=[dict(point=e["point"], row=e["row"], truth=e["truth"], true_discrepancy=fmt(e["true_discrepancy"]), revised_budget=fmt(e["revised_budget"]), inherited_budget=fmt(e["inherited_budget"]), diagnostic_level5_theta_spread=fmt(e["diagnostic_level5_theta_spread"]), true_over_revised=round(e["true_over_revised"], 3)) for e in revised["calibration"]],
            weight5_informational=dict(note="no external reference beyond weight 4; compared only with the review's independent values", max_abs_diff=fmt(max(v["abs_diff"] for v in revised["weight5_informational"].values())), entries=len(revised["weight5_informational"])),
        ),
        timing_cpu_seconds=dict(
            note="CPU seconds from the receipts' per-job timers on a shared login node (load 300-460 on 384 cores); one BLAS thread per worker",
            setup_box_and_sectors_per_row_point_max=fmt(max(r["seconds"]["setup"] for r in mains)),
            lip_check_per_row_point_mean=fmt(sum(r["seconds"]["lip_check"] for r in mains) / len(mains)),
            main_six_rows_per_point=dict({k: round(v, 2) for k, v in sorted(per_point.items())}, fresh_500_774_GeV=round(sum(r["seconds"]["setup"] + r["seconds"]["quadrature"] for r in fmains), 2)),
            inherited_campaign_by_tag={k: round(v, 1) for k, v in sorted(t.items())},
            inherited_native_words=round(sum(r["seconds"]["setup"] + r["seconds"]["quadrature"] for r in direct["native"]), 1),
            inherited_controls=round(sum(sum(r["seconds"].values()) for r in direct["controls"]), 1),
            inherited_campaign_wall=dict(original_8_workers=round(direct["timing"]["pool_wall"], 1)),
            rescope_level6_contour=dict(wall_4_workers=round(resc["timing"]["pool_wall"], 1), children_user_cpu=resc["timing"]["children_user_cpu"], jobs=len(resc["rows"]) + len(resc["controls"])),
            fresh_campaign=dict(wall_4_workers=round(fresh["timing"]["pool_wall"], 1), children_user_cpu=fresh["timing"]["children_user_cpu"], rows_all_variants=round(sum(sum(r["seconds"].values()) for r in fresh["rows"]), 1), native_words=round(sum(sum(r["seconds"].values()) for r in fresh["native"]), 1)),
        ),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    raw = json.dumps(build(), indent=1, sort_keys=True) + "\n"
    if a.check:
        ok = OUT.read_text() == raw
        print("results.json", "byte-identical to rebuild" if ok else "DIFFERS from rebuild")
        sys.exit(0 if ok else 1)
    OUT.write_text(raw)
    print("wrote", OUT.name, hashlib.sha256(raw.encode()).hexdigest())


if __name__ == "__main__":
    main()
