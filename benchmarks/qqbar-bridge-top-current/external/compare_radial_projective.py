"""Independent per-diagram check of the one-loop open-top current through eps^1.

The published C_F T_F n_l top-line release integrated each abelian one-loop top-line graph (gluon
power 1) with two codes of its own (radial R, projective P) on an eps circle, at the archived event
(evt0).  Their raw circle values are archived in checks/native-campaign/qqbar-topline-nl-release.
Here the Laurent coefficients are rebuilt with the release's own functions and compared, diagram by
diagram, with this campaign's native gg-factorized-top-current tensors projected onto the q qbar
octet current (C_F part = kinematics x C_F).  The three non-abelian ('n') top words have no
counterpart in that release.
  python -B compare_radial_projective.py RAW_TOPLINE_DIRECTORY RUN.json.gz OUT.json
"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "benchmarks" / "qqbar_topline_nl"))
sys.path.insert(0, str(ROOT / "benchmarks" / "gg-factorized-top-current"))
import tl_release as T  # noqa: E402
from inventory import read  # noqa: E402

WORD = {"SE_A": "tH-a~a-Gtb", "SE_B": "tG-a~a-Htb", "VH_A": "ta~H~a-Gtb", "VH_B": "tG-a~H~atb",
        "Vg_A": "tH-a~G~atb", "Vg_B": "ta~G~a-Htb", "BOX_A": "ta~H~G~atb", "BOX_B": "ta~G~H~atb"}
ORD = [-2, -1, 0, 1]


def main(raw_dir, run, out):
    raw_dir = Path(raw_dir).resolve()
    doc = read(run)
    sc = doc["scales"]["1.0"]
    kappa = {g["word"]: complex(*g["kappa"]) for g in sc["graphs"].values()}
    mine = {}
    for d, w in WORD.items():
        cr = sc["one_loop_current_per_word"][w]["complex_raw"]   # orders -4..1, sum B* M1 (full colour)
        mine[d] = {k: 2 * complex(*cr[k + 4]) * T.CF / kappa[w] for k in ORD}
    rres = json.loads((raw_dir / "raw_radial.json").read_text())["results"]
    praw = json.loads((raw_dir / "raw_projective.json").read_text())
    LR = {lab: T.laurent_r(rres, "evt0/" + lab)[0] for lab in ("central", "order", "deform", "cycle", "ladder")}
    LP = T.laurent_p(praw["specs"], praw["per_sector"], 0, "main")[0]
    rows = {}
    worst = {k: 0.0 for k in ORD}
    for d in WORD:
        row = {"word": WORD[d], "kappa_native": [kappa[WORD[d]].real, kappa[WORD[d]].imag]}
        for k in ORD:
            r = 4 * T.CF * 1j * T.A * LR["central"][d][k]
            p = 4 * T.CF * 1j * T.A * LP[d][k]
            var = max(abs(4 * T.CF * T.A * (LR[v][d][k] - LR["central"][d][k])) for v in LR)
            m = mine[d][k]
            row[str(k)] = {"native": [m.real, m.imag], "radial": [r.real, r.imag], "projective": [p.real, p.imag],
                           "native_minus_radial_abs": abs(m - r), "native_minus_projective_abs": abs(m - p),
                           "radial_variation_abs": var,
                           "rel_native_radial": abs(m - r) / max(abs(r), 1e-300)}
            if abs(r) > 1e-12:
                worst[k] = max(worst[k], abs(m - r) / abs(r))
        rows[d] = row
    res = {"source": "eight-graph topline raw_radial.json and raw_projective.json", "mu2_GeV2": 1.0, "observable": "2 sum B* M1, C_F part, raw, one flavour-independent",
           "rows": rows, "max_relative_native_vs_radial_by_order": {str(k): v for k, v in worst.items()}}
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["max_relative_native_vs_radial_by_order"]))
    for d in WORD:
        print(d, WORD[d], " ".join("%d:%.2e/%.2e(var %.1e)" % (k, rows[d][str(k)]["rel_native_radial"], rows[d][str(k)]["native_minus_projective_abs"] / max(1e-300, abs(complex(*rows[d][str(k)]["projective"]))), rows[d][str(k)]["radial_variation_abs"] / max(1e-300, abs(complex(*rows[d][str(k)]["radial"])))) for k in ORD))


if __name__ == "__main__":
    main(*sys.argv[1:3])
