"""v5 gate (runs/amendment-v5-preregistration.json): D0466 (one three-gluon vertex) and D0159 (two) at 500 GeV.
Verifier only. Phase `select` uses route-A outputs only (per-class K check, rho_class, u) and is written first; phase
`compare` reads that file and only then the pySecDec results.

usage (repository root): python3 -B benchmarks/gg-wp5-box-v5/gate.py select OUT.json
                          python3 -B benchmarks/gg-wp5-box-v5/gate.py compare SELECTION.json OUT.json
"""
import json, sys
sys.path.insert(0, "benchmarks/gg-wp5-box-v5")
import v5lib as L

P = "benchmarks/gg-wp5-box-integration/runs/"
S = "benchmarks/gg-wp5-box-production/runs/"
GATE = ("D0466", "D0159")
if sys.argv[1] == "select":
    out = {"classes": {}}
    for h in GATE:
        kc = L.k_check(h)
        K = kc["K"]
        G80, G64, Galt = L.host_runs(h, "archived", K)
        rho, ratios = L.rho_class(G80, G64, Galt)
        piece, u, _, _ = L.uncertainties(G80, G64, Galt, rho)
        graph = {}
        for b in G80["values"]:
            M, charts = L.graph_entry(G80["values"], u, b)
            graph[b] = {"M": M, "max_U_over_M": max(e["U_over_M"] for cs in charts.values() for e in cs.values()),
                        "labels": ["%s %s: %s" % (c, p, e["label"]) for c, cs in charts.items() for p, e in cs.items() if "label" in e]}
        out["classes"][L.cls(h)] = {"gate_host": h, "lambda_c": L.lam(h)[0], "lambda_alt": L.lam(h)[1], "K_check": kc, "K": K,
                                    "rho_class": rho, "rho_ratios": ratios, "piece_u": piece, "graph": graph,
                                    "runs": {"G80": G80["path"], "G64": G64["path"], "G64alt": Galt["path"]}}
    with open(sys.argv[2], "x") as f:
        json.dump(out, f, indent=1)
    print(json.dumps({c: {k: v[k] for k in ("gate_host", "K", "rho_class", "piece_u")} | {"K_check_pieces": v["K_check"]["pieces"],
                      "graph_max_U_over_M": {b: g["max_U_over_M"] for b, g in v["graph"].items()}} for c, v in out["classes"].items()}, indent=1))
else:
    sel = json.load(open(sys.argv[2]))
    by_host = {v["gate_host"]: v for v in sel["classes"].values()}
    refs = {("D0466", "metric"): (P + "export/D0466-metric-archived-v2.json", P + "psd/D0466m2-archived-e5.json"),
            ("D0466", "long"): (P + "export/D0466-long_direct-archived.json", P + "psd/D0466l-archived-e5.json"),
            ("D0159", "metric"): (P + "export/D0159-metric-archived-v2.json", P + "psd/D0159m2-archived-e5.json"),
            ("D0159", "long"): (S + "export/D0159-long_direct-archived-t1e-12.json", "benchmarks/gg-wp5-box-v4/runs/psd/D0159lt12-archived-e5.json")}
    res, ok = {}, True
    for (h, p), (e, r) in refs.items():
        s = by_host[h]
        G = L.load_run(h, "archived", s["lambda_c"], 80, s["K"])["host"][p]
        c = L.compare_psd(G, s["piece_u"][p]["u"], e, r)
        c["pass"] = c["agree"] and c["combined"] <= 5e-4
        ok &= c["pass"]
        res["%s %s" % (h, p)] = c
    v4 = json.load(open("benchmarks/gg-wp5-box-v4/runs/gate-result-k32.json"))
    out = {"selection_file": sys.argv[2], "K_by_class": {c: v["K"] for c, v in sel["classes"].items()}, "pieces": res, "gate_pass_v5": ok,
           "v4_rule_side_by_side": {"source": "benchmarks/gg-wp5-box-v4/runs/gate-result-k32.json (v4 record r2)", "gate_pass_v4": v4["gate_pass"],
                                    "pieces": {k: {kk: v[kk] for kk in ("d", "e_psd", "u_A", "combined", "agree", "pass")} for k, v in v4["pieces"].items()}}}
    with open(sys.argv[3], "x") as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps({k: {kk: v[kk] for kk in ("d", "e_psd", "u", "combined", "agree", "pass")} for k, v in res.items()}, indent=1), "\ngate_pass_v5", ok)
