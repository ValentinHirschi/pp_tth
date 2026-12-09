"""Final tables: S[1] by channel/scheme/flavour, the <M_i|M_j> pairs, signed helicity values, helicity-level
wrong-sheet test, costs and pins.  python -B src/summarize.py -> results/summary.json
"""
import glob
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.insert(0, str(HERE))
import square as S  # noqa: E402
import assemble_square as A  # noqa: E402
import replay_squared as rs  # noqa: E402


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def central_masters(ch, independent=True):
    m, _ = S.released_masters(ch)
    e3 = A.load_eps3(CAMP / "results/masters_eps3.json", ch)
    m = S.add_positive(ch, m, e3)
    if independent:
        doc = json.loads((CAMP / "results/masters_eps3.json").read_text())["channels"][ch]
        for j, rec in doc.items():
            for q in (1, 2):
                m[int(j)][q] = (complex(*rec["all_orders_primary"][str(q)]), rec["sigma"][str(q)])
    return m


def amps(ch, independent, conj=False):
    d, W, born, mins, hels = S.load_weights(ch)
    e3 = A.load_eps3(CAMP / "results/masters_eps3.json", ch)
    m = central_masters(ch, independent)
    if conj:
        for j in e3:
            v, e = m[j][3]
            m[j][3] = (v.conjugate(), e)
    mu2 = float(S.fixture(ch)["doc"]["kinematics"]["mu_squared"])      # baseline mu = m_t
    Mb = S.bare_amplitude(W, m, d["top_mass"], mu2, last=3)
    Mr = S.renormalize(ch, Mb, born, mins, d["top_mass"], mu2)
    return {"bare": {p: v for p, v in Mb.items() if p >= -2}, "renormalized": {p: v for p, v in Mr.items() if p >= -2}}, hels


def per_hel(ch, M):
    G = rs.gram(ch)
    return np.array([sum((np.conj(M[i][h]) @ G @ M[1 - i][h]) for i in range(-2, 4) if 1 - i in M).real
                     for h in range(16)])


def main():
    ind = json.loads((CAMP / "results/control_runs/independent.json").read_text())
    hyb = json.loads((CAMP / "results/control_runs/hybrid.json").read_text())
    ctrl = json.loads((CAMP / "results/controls.json").read_text())
    out = {"S1": {}, "pairs": {}, "helicity": {}, "helicity_wrong_sheet": {}}
    for ch in ("qqbar", "gg"):
        Ma, hels = amps(ch, True)
        Mc, _ = amps(ch, True, conj=True)
        for s in ("bare", "renormalized"):
            oi, oh = ind["channels"][ch]["results"][s], hyb["channels"][ch]["results"][s]
            key = f"{ch}/{s}"
            out["S1"][key] = {
                "independent_positive": {p: oi[f"{p}/1"] for p in ("total", "nl0", "nl1", "nl2")},
                "independent_positive_error_linear": oi["error_linear_worst_case"],
                "independent_positive_error_by_master_power": oi["error_by_power"],
                "hybrid_release_inputs": {p: oh[f"{p}/1"] for p in ("total", "nl0", "nl1", "nl2")},
                "hybrid_release_inputs_error_linear": oh["error_linear_worst_case"],
                "hybrid_error_by_master_power": oh["error_by_power"],
                "decomposition_independent": {k: v for k, v in oi["decomposition"].items() if k != "V"},
                "flavour_closure": oi["flavour_closure/1"], "imaginary_part": oi["total_imag/1"]}
            G = rs.gram(ch)
            M = Ma[s]
            out["pairs"][key] = {f"2Re<M_{i}|M_{1 - i}>": float(2 * np.einsum("hc,cd,hd->", np.conj(M[i]), G, M[1 - i]).real)
                                 for i in (-2, -1, 0)}
            ph = per_hel(ch, M)
            out["helicity"][key] = {"".join("+" if x > 0 else "-" for x in h): float(v) for h, v in zip(hels, ph)}
            pc = per_hel(ch, Mc[s])
            out["helicity_wrong_sheet"][key] = {"max_abs_helicity_shift": float(np.max(np.abs(pc - ph))),
                                                "spin_sum_shift": float(np.sum(pc - ph)),
                                                "max_shift_over_spin_summed_error": float(np.max(np.abs(pc - ph)) / oi["error_linear_worst_case"]),
                                                "per_helicity_sigma_h_test": "results/closure.json (conj_M3_one_helicity_min_max_over_sigma_h)"}
    raws = [json.loads(Path(f).read_text()) for f in sorted(glob.glob(str(CAMP / "results/raw/*.json")))]
    used = set(json.loads((CAMP / "results/masters_eps3.json").read_text())["records_sha256"])
    prod = [r for r in raws if "wall_s" in r and "smoke" not in r["label"]]
    def stats(rs_):
        return {"records": len(rs_), "integrand_evaluations": int(sum(r["evals"] for r in rs_)),
                "cpu_s_total": sum(r["cpu_s"] for r in rs_), "wall_s_sum": sum(r["wall_s"] for r in rs_),
                "wall_s_max": max(r["wall_s"] for r in rs_) if rs_ else 0.0,
                "wall_s_range_by_kind": {f"{k}-N{n}": [round(min(r["wall_s"] for r in rs_ if (r["kind"], r["N"]) == (k, n)), 1),
                                                       round(max(r["wall_s"] for r in rs_ if (r["kind"], r["N"]) == (k, n)), 1)]
                                         for k, n in sorted({(r["kind"], r["N"]) for r in rs_})}}
    out["costs"] = {"production_records": stats(prod), "records_used_in_frozen_masters": stats([r for r in prod if r["label"] in used]),
                    "excluded_non_production": sorted(r["label"] for r in raws if "smoke" in r["label"]),
                    "host_load_range": [min(r["load_start"] for r in prod), max(r["load_end"] for r in prod)],
                    "maxrss_kb_max": max(r["maxrss_kb"] for r in prod)}
    out["controls_digest"] = {"mu_law_bare_S1": ctrl["mu_law_bare_S1"], "hybrid_minus_independent": ctrl["hybrid_minus_independent"]}
    out["pins"] = {p: paths.sha_or_absent(CAMP / p) for p in (
        "results/weights/weights_gg_L5.json", "results/weights/weights_qqbar_L5.json",
        "results/weights-light/weights_gg_L5_subset.json", "results/weights-light/weights_qqbar_L5_subset.json",
        "results/masters_eps3.json", "results/elementary.json", "results/definitions.json", "results/controls.json",
        "src/secdec1l_da81c79.py", "src/eval3.py", "src/collect.py", "src/square.py", "src/assemble_square.py",
        "src/elementary.py", "src/defs.py", "src/controls.py", "exporter/src/main.rs", "cargo-bin/release/weights-authors")}
    (CAMP / "results/summary.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    for k, v in out["S1"].items():
        print(k, {p: f"{x:.10e}" for p, x in v["independent_positive"].items()}, f"+- {v['independent_positive_error_linear']:.2e}",
              "| hybrid", f"{v['hybrid_release_inputs']['total']:.10e} +- {v['hybrid_release_inputs_error_linear']:.2e}")
        print("   pairs", {a: f"{b:.6e}" for a, b in out["pairs"][k].items()}, "wrong-sheet hel", out["helicity_wrong_sheet"][k])
    print(json.dumps(out["costs"]))


if __name__ == "__main__":
    main()
