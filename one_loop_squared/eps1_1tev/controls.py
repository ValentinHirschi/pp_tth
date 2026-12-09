"""Negative/positive controls on S[1]; every shift is quoted in units of the variant's own linear error.

  python -B src/controls.py -> results/controls.json
"""
import contextlib
import io
import json
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.insert(0, str(HERE))
import assemble_square as A  # noqa: E402

SCR = CAMP / "results/control_runs"
LD = ["--light-dir", str(CAMP / "results/weights-light")]


def run(name, extra):
    SCR.mkdir(parents=True, exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
        return A.main(LD + extra + ["--out", str(SCR / f"{name}.json")])


def S1(rep, ch, s, piece="total"):
    return rep["channels"][ch]["results"][s][f"{piece}/1"]


def main():
    base = {"hybrid": run("hybrid", []), "independent": run("independent", ["--independent-positive"]),
            "amflow_cubic": run("amflow_cubic", ["--amflow-eps3"])}
    controls = {
        "wrong_sheet_conjugate_eps3": ["--conjugate-eps3"],
        "secondary_representation_eps3": ["--variant", "secondary"],
        "drop_tadpole_bubble_eps4": ["--drop-eps4"],
        "swap_eps3_gg70_gg71": ["--swap-eps3", "gg:70:71"],
        "swap_eps3_qq31_qq32": ["--swap-eps3", "qqbar:31:32"],
        "swap_eps3_gg44_gg41": ["--swap-eps3", "gg:44:41"],
        "perturb_gg70_eps3_by_1e-3": ["--perturb", "gg:70:3:1e-3:0"],
        "perturb_qq31_eps3_by_1e-3": ["--perturb", "qqbar:31:3:1e-3:0"],
        "perturb_gg44_eps2_by_1e-6": ["--perturb", "gg:44:2:1e-6:0"],
        "perturb_gg12_eps4_by_1e-6": ["--perturb", "gg:12:4:1e-6:0"],
    }
    out = {"base": {}, "controls": {}}
    for v, rep in base.items():
        out["base"][v] = {ch: {s: {"S1": S1(rep, ch, s), "err": rep["channels"][ch]["results"][s]["error_linear_worst_case"]}
                               for s in ("bare", "renormalized")} for ch in ("qqbar", "gg")}
    for name, args in controls.items():
        for v in ("hybrid", "independent"):
            extra = args + (["--independent-positive"] if v == "independent" else [])
            rep = run(f"{name}-{v}", extra)
            row = {}
            for ch in ("qqbar", "gg"):
                for s in ("bare", "renormalized"):
                    b = out["base"][v][ch][s]
                    d = S1(rep, ch, s) - b["S1"]
                    row[f"{ch}/{s}"] = {"shift": d, "shift_over_error": d / b["err"]}
            out["controls"][f"{name}/{v}"] = row
    # mu law for the bare square: S_n(mu^2) = sum_k (2 ln mu^2)^k / k! S_{n-k}(1)
    # baseline mu^2 = m_t^2 = 30625; control at mu^2 = 1 GeV^2:  S_n(30625) = sum_k (2 ln 30625)^k / k! S_{n-k}(1)
    rep_1 = run("mu2_1GeV2", ["--mu2", "1.0", "--independent-positive"])
    law = {}
    L2 = 2 * math.log(30625.0)
    for ch in ("qqbar", "gg"):
        r1 = rep_1["channels"][ch]["results"]["bare"]
        r2 = base["independent"]["channels"][ch]["results"]["bare"]
        pred = sum(L2 ** k / math.factorial(k) * r1[f"total/{1 - k}"] for k in range(0, 6))
        law[ch] = {"S1_mu_mt": r2["total/1"], "predicted_from_mu2_1": pred, "rel_diff": (r2["total/1"] - pred) / abs(pred),
                   "S1_mu2_1GeV2": r1["total/1"], "S1_mu2_1GeV2_error": r1["error_linear_worst_case"]}
    out["mu_law_bare_S1"] = law
    # hybrid vs independent (shared OneLOop eps<=0 and weights; distinct eps^1, eps^2 sources)
    out["amflow_cubic_minus_independent"] = {
        f"{ch}/{s}": {"diff": out["base"]["amflow_cubic"][ch][s]["S1"] - out["base"]["independent"][ch][s]["S1"],
                      "amflow_cubic_error": out["base"]["amflow_cubic"][ch][s]["err"],
                      "independent_error": out["base"]["independent"][ch][s]["err"],
                      "over_combined_error": (out["base"]["amflow_cubic"][ch][s]["S1"] - out["base"]["independent"][ch][s]["S1"])
                      / (out["base"]["amflow_cubic"][ch][s]["err"] + out["base"]["independent"][ch][s]["err"])}
        for ch in ("qqbar", "gg") for s in ("bare", "renormalized")}
    out["hybrid_minus_independent"] = {
        f"{ch}/{s}": {"diff": out["base"]["hybrid"][ch][s]["S1"] - out["base"]["independent"][ch][s]["S1"],
                      "over_hybrid_error": (out["base"]["hybrid"][ch][s]["S1"] - out["base"]["independent"][ch][s]["S1"])
                      / out["base"]["hybrid"][ch][s]["err"]}
        for ch in ("qqbar", "gg") for s in ("bare", "renormalized")}
    (CAMP / "results/controls.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    for k, v in out["controls"].items():
        print(k, {c: f"{x['shift_over_error']:.3g}" for c, x in v.items()})
    print(json.dumps(out["mu_law_bare_S1"], default=float))
    print(json.dumps(out["hybrid_minus_independent"], default=float))
    print(json.dumps(out["amflow_cubic_minus_independent"], default=float))


if __name__ == "__main__":
    main()
