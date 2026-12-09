"""Controls against public data and residual checks (after freeze):
  * every released 1 TeV S[n<=0] entry (squared_expected.json, 'authors/...') vs this contraction (hybrid = release inputs,
    and central), in units of the released error; released amplitude cells eps^-2..eps^2 (hybrid);
  * public n_l^2 S[1] (light_squared_double_virtual summary, one_loop_squared_hv[eps^1]);
  * triangle eps^1/eps^2 under-coverage seen in held-out A: extra S[1] error if those cells' sigma are scaled by the
    observed max ratio; master-level sheet power: |2 Im I3| / (sigma_mine + sigma_AMFlow) for blind masters;
  * removal: deleting any single 3-5-line eps^3 cell or tadpole/bubble eps^4 cell must be refused by the column demand.
  python -B src/published_controls.py -> results/published_controls.json"""
import json, sys
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.insert(0, str(HERE))
import square as S  # noqa: E402
import summarize as Z  # noqa: E402
SNAP = paths.ROOT
exp = json.loads((SNAP / "one_loop_squared/fixtures/squared_expected.json").read_text())
lsd = json.loads((SNAP / "light_squared_double_virtual/fixtures/summary.json").read_text())
out = {"released_S_n_le_0": {}, "public_nl2_eps1": {}}
for v in ("hybrid", "independent"):
    rep = json.loads((CAMP / f"results/control_runs/{v}.json").read_text())
    worst, zmax = (0.0, None), 0.0
    for k, (val, err) in exp.items():
        pt, ch, s_, piece, n = k.split("/")
        if pt != "authors" or val == "incomplete":
            continue
        mine = rep["channels"][ch]["results"][s_][f"{piece}/{n}"]
        d = abs(mine - val)
        if val == 0.0 and err == 0.0:          # structural zero in the release
            zmax = max(zmax, d)
            continue
        if d / err > worst[0]:
            worst = (d / err, k, d, err)
    out["released_S_n_le_0"][v] = {"max_diff_over_released_error": worst[0], "at": worst[1:],
                                   "structural_zero_entries_max_abs": zmax,
                                   "n_entries": sum(1 for k, (x, e) in exp.items() if k.startswith("authors/") and x != "incomplete")}
    if v == "hybrid":
        out["released_amplitude_cells_hybrid_max_abs_over_amp"] = {
            ch: {kk: vv for kk, vv in rep["channels"][ch]["checks"].items() if "vs_release" in kk} for ch in ("qqbar", "gg")}
    for r in lsd["rows"]:
        if r["event"] == "authors_1tev" and r["scheme"] in ("bare", "renormalized"):
            pub = r["one_loop_squared_hv"][5]
            mine = rep["channels"][r["channel"]]["results"][r["scheme"]]["nl2/1"]
            out["public_nl2_eps1"][f"{v}/{r['channel']}/{r['scheme']}"] = {"public": pub, "mine": mine, "diff": mine - pub,
                                                                          "rel": (mine - pub) / abs(pub)}
# triangle under-coverage impact
H = json.loads((CAMP / "results/heldout.json").read_text())
D = json.loads((CAMP / "results/definitions.json").read_text())
ratio = {q: max([r["ratio"] for r in H["A_rows"] if r["power"] == q and r["lines"] == 3] + [1.0]) for q in (1, 2)}
rep = json.loads((CAMP / "results/control_runs/independent.json").read_text())
imp = {}
for ch in ("qqbar", "gg"):
    lines = {c["column"]: c["lines"] for c in D["channels"][ch]["columns"]}
    for s in ("bare", "renormalized"):
        cells = rep["channels"][ch]["results"][s]["all_cells"]
        extra = sum(c["contribution"] * (ratio[c["power"]] - 1) for c in cells if lines[c["column"]] == 3 and c["power"] in (1, 2) and ratio[c["power"]] > 1)
        imp[f"{ch}/{s}"] = {"extra_error_if_triangle_eps1_eps2_sigma_scaled": extra,
                            "over_central_error": extra / rep["channels"][ch]["results"][s]["error_linear_worst_case"]}
out["triangle_eps1_eps2_undercoverage"] = {"observed_max_ratio": ratio, "impact": imp}
# master-level sheet power
M3 = json.loads((CAMP / "results/masters_eps3.json").read_text())
pw = []
for r in H["A_rows"]:
    if r["power"] == 3:
        z = complex(*M3["channels"]["gg"][str(r["column"])]["all_orders_primary"]["3"])
        pw.append((2 * abs(z.imag) / (r["sigma_mine"] + r["sigma_amflow"]), r["column"], r["lines"]))
pw.sort(reverse=True)
out["master_level_eps3_sheet_power"] = {"n_masters_conjugation_detectable_gt_5": sum(p > 5 for p, _, _ in pw), "n": len(pw),
                                        "top": pw[:8], "n_real_eps3_masters_(no_sheet_information)": sum(p < 1 for p, _, _ in pw)}
# removal / demand refusal
ref = []
for ch in ("qqbar", "gg"):
    d, W, born, mins, hels = S.load_weights(ch)
    mu2 = float(S.fixture(ch)["doc"]["kinematics"]["mu_squared"])
    m = Z.central_masters(ch, True)
    for j in sorted(m):
        lines = len(S.released_masters(ch)[1][j]["masses"])
        q = 3 if lines >= 3 else 4
        if q not in m[j]:
            continue
        mm = {k: dict(v) for k, v in m.items()}
        mm[j].pop(q)
        try:
            S.bare_amplitude(W, mm, d["top_mass"], mu2, last=3)
            ref.append((ch, j, q, "NOT refused"))
        except KeyError:
            ref.append((ch, j, q, "refused"))
out["single_cell_removal"] = {"cells_tested": len(ref), "refused": sum(r[3] == "refused" for r in ref),
                              "not_refused": [r for r in ref if r[3] != "refused"]}
(CAMP / "results/published_controls.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
print(json.dumps({k: v for k, v in out.items()}, indent=1, default=str)[:4000])
