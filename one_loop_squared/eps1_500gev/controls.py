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
import paths  # noqa: E402
CAMP = paths.workdir()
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
    base = {"hybrid": run("hybrid", []), "independent": run("independent", ["--independent-positive"])}
    controls = {
        "wrong_sheet_conjugate_eps3": ["--conjugate-eps3"],
        "secondary_representation_eps3": ["--variant", "secondary"],
        "drop_tadpole_bubble_eps4": ["--drop-eps4"],
        "swap_eps3_gg70_gg71": ["--swap-eps3", "gg:70:71"],
        "swap_eps3_qq31_qq32": ["--swap-eps3", "qqbar:31:32"],
        "swap_eps3_gg44_gg41": ["--swap-eps3", "gg:44:41"],
        "perturb_gg70_eps3_by_1e-3": ["--perturb", "gg:70:3:1e-3:0"],
        "perturb_qq31_eps3_by_1e-3": ["--perturb", "qqbar:31:3:1e-3:0"],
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
    rep_mt = run("mu_mt", ["--mu2", str(173.3 ** 2), "--independent-positive"])
    law = {}
    L2 = 2 * math.log(173.3 ** 2)
    for ch in ("qqbar", "gg"):
        r1 = base["independent"]["channels"][ch]["results"]["bare"]
        r2 = rep_mt["channels"][ch]["results"]["bare"]
        pred = sum(L2 ** k / math.factorial(k) * r1[f"total/{1 - k}"] for k in range(0, 6))
        law[ch] = {"S1_mu_mt": r2["total/1"], "predicted": pred, "rel_diff": (r2["total/1"] - pred) / abs(pred)}
    out["mu_law_bare_S1"] = law
    # hybrid vs independent (shared OneLOop eps<=0 and weights; distinct eps^1, eps^2 sources)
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


if __name__ == "__main__":
    main()
