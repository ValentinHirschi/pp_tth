# redacted copy (sha256 of the original: cec8f1b0eb76b884c3e5d00a69367c30d0cee48c62bd938e6a1ad6750a725799); redaction rule: a path under a private file-system root -> '<private path>' | the reviewer's private working directory name -> '<review directory>' | the reviewer's crate name -> '<review crate>' | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>' | the reviewer's two-letter account label -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at ' | the reviewer's literal privacy-scan pattern -> a description
"""v5 milestone writer (glue + verifier; produces no physics values, only reads gg_crossline / pySecDec JSON).

usage (repository root): python3 -B benchmarks/gg-wp5-box-v5/write_record.py MODE OUT.json SELECTION.json GATE_RESULT.json [NOTES.json]
MODE: gatefail | batch1 | batch2   (batch2 is cumulative over all 28 hosts). OUT is opened with O_EXCL."""
import datetime, glob, hashlib, json, os, subprocess, sys
sys.path.insert(0, "benchmarks/gg-wp5-box-v5")
import v5lib as L

V5 = "benchmarks/gg-wp5-box-v5"
UX = "benchmarks/gg-wp5-box-v4/runs/export/union"
mode, outp, selp, gatep = sys.argv[1:5]
notes = json.load(open(sys.argv[5])) if len(sys.argv) > 5 else {}
sel = json.load(open(selp))
gate = json.load(open(gatep)) if os.path.exists(gatep) else None
plan = json.load(open("benchmarks/gg-wp5-box-production/runs/plan-wp5.json"))
fam_of = {h: f for f, hs in plan["cross_families"].items() for h in hs}
B1 = ["D0466", "D0477", "D0494", "D0505", "D0159", "D0160", "D0165", "D0166", "D0462", "D0474", "D0490", "D0502", "D0464", "D0471"]
B2 = ["D0492", "D0499", "D0459", "D0468", "D0487", "D0496", "D0156", "D0158", "D0162", "D0164", "D0155", "D0157", "D0161", "D0163"]
EVS = ("archived", "authors1tev")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def sign_control(h):
    rs = {}
    for var in ("orig", "rev", "perm"):
        p = "%s/runs/sign/S-%s-archived-%s.json" % (V5, h, var)
        if not os.path.exists(p):
            return None, {"missing": p}
        d = json.load(open(p))["archived"]["methods"]["A-direct"]
        if "error" in d:
            return False, {"error": d["error"], "variant": var}
        rs[var] = d["values"]
    dev = {var: max(L.L4.graph_dev(rs["orig"], rs[var]).values()) for var in ("rev", "perm")}
    return all(v <= 0.05 for v in dev.values()), {"max_deviation": dev, "threshold": 0.05}


def psd_check(h, ev, part, G80, u):
    tag = "m" if part == "metric" else "l"
    res = "%s/runs/psd/u5%s%s-%s-e5.json" % (V5, tag, h, ev)
    if not os.path.exists(res):
        return None
    return L.compare_psd(G80["host"]["metric" if part == "metric" else "long"], u, "%s/U-%s-%s-%s.json" % (UX, h, ev, part), res)


hosts = B1 if mode == "batch1" else (B1 + B2 if mode == "batch2" else [])
per_graph, failures, signs, psd_all, missing, psd_missing = [], [], {}, {}, [], []
SKIPPED = {l.split("-")[1] for l in open(V5 + "/runs/jobs/skipped-third-order.txt").read().split()}
for h in hosts:
    c = sel["classes"][L.cls(h)]
    K, lc, rho = c["K"], c["lambda_c"], c["rho_class"]
    s_ok, s_info = sign_control(h)
    signs[h] = {"pass": s_ok, **s_info}
    for ev in EVS:
        G80, G64, Galt = L.host_runs(h, ev, K)
        bad = [n for n, r in (("G80", G80), ("G64", G64)) if r is None or "error" in r]
        if Galt is not None and "error" in Galt:
            Galt = None
        if bad:
            why = [r["error"] for r in (G80, G64) if r is not None and "error" in r]
            why = ("route A error: " + why[0]) if why else ("route-A jobs SKIPPED (same deterministic error as its sign-control runs; runs/jobs/skipped-third-order.txt)" if h in SKIPPED else "route-A output missing")
            bad = "%s; %s" % (bad, why)
            missing.append("%s %s: %s" % (h, ev, bad))
            for b in ("light-quark loop", "ghost loop", "gluon loop"):
                per_graph.append({"graph": h if b == "light-quark loop" else L.PLAN[h]["partners"][b]["name"], "host": h, "bubble": b, "event": ev,
                                  "batch": 1 if h in B1 else 2, "status": "not computed: missing %s" % bad})
            continue
        piece, u, _, _ = L.uncertainties(G80, G64, Galt, rho)
        checks = {}
        for part in ("metric", "long_direct"):
            ck = psd_check(h, ev, part, G80, piece["metric" if part == "metric" else "long"]["u"])
            if ck:
                checks[part] = ck
        if h == "D0159" and ev == "archived" and gate:
            checks["long_direct"] = gate["pieces"]["D0159 long"]
        if h == "D0466" and ev == "archived" and gate:
            checks.setdefault("long_direct", gate["pieces"]["D0466 long"])
        psd_all["%s %s" % (h, ev)] = {k: {kk: v[kk] for kk in ("d", "e_psd", "u", "combined", "agree")} | {"psd": v["psd"]} for k, v in checks.items()}
        if "metric" not in checks:
            psd_missing.append("%s %s: pySecDec metric result missing (QMC abort, see logs)" % (h, ev))
        label = ("two-route" if "metric" in checks and "long_direct" in checks else
                 "metric two-route, longitudinal single-route (route A)" if "metric" in checks else
                 "longitudinal two-route, metric single-route (route A)" if "long_direct" in checks else "single-route (route A)")
        for b in G80["values"]:
            gid = h if b == "light-quark loop" else L.PLAN[h]["partners"][b]["name"]
            M, charts = L.graph_entry(G80["values"], u, b)
            st, worst = L.graph_status(M, charts, checks, s_ok)
            per_graph.append({"graph": gid, "graph_id": L.PLAN[h]["id"] if b == "light-quark loop" else L.PLAN[h]["partners"][b]["id"],
                              "bubble": b, "host": h, "family": fam_of.get(h), "batch": 1 if h in B1 else 2, "class": L.cls(h), "event": ev,
                              "lambda": lc, "npts_central": 80, "K": K, "route_label": label, "status": st, "max_U_over_M": worst, "M": M,
                              "u_rule": "max(e_res, e_lambda)" if Galt else "rho_class %.3g x e_res (no lambda_alt run)" % rho,
                              "host_piece_u": piece, "pySecDec": {k: {kk: v[kk] for kk in ("d", "e_psd", "u", "combined", "agree")} for k, v in checks.items()},
                              "sign_control_pass": s_ok, "charts": charts, "central_run": G80["path"]})

ok = [g for g in per_graph if g["status"] == "ok"]
okl = [g for g in per_graph if g["status"].startswith("ok, labelled")]
fl = [g for g in per_graph if g["status"].startswith("flagged")]
nc = [g for g in per_graph if g["status"].startswith("not computed")]
if mode == "gatefail":
    failures.append({"item": "v5 GATE FAILED: production NOT started (0 of 84 graphs); as instructed no further amendment, the coordinator decides",
                     "pieces": {k: {kk: v[kk] for kk in ("d", "e_psd", "u", "combined", "agree", "pass")} for k, v in gate["pieces"].items()}})
else:
    if fl:
        failures.append({"item": "%d of %d graph-events flagged (values kept)" % (len(fl), len(per_graph)),
                         "graph_events": ["%s (%s) %s: %s" % (g["graph"], g["bubble"], g["event"], g["status"][:300]) for g in fl]})
    if nc:
        failures.append({"item": "%d graph-events not computed" % len(nc), "which": missing})
    if psd_missing:
        failures.append({"item": "%d host-events without a pySecDec metric result (metric single-route there)" % len(psd_missing), "which": psd_missing})
    sf = {h: v for h, v in signs.items() if v["pass"] is not True}
    if sf:
        failures.append({"item": "sign control failed or missing", "hosts": sf})
    dis = {k: {p: v for p, v in c.items() if not v["agree"]} for k, c in psd_all.items()}
    dis = {k: v for k, v in dis.items() if v}
    if dis:
        failures.append({"item": "pySecDec disagreements", "pieces": dis})
for k, c in sel["classes"].items():
    if not c["K_check"]["pass"]:
        failures.append({"item": "K check failed for class %s: K = 32 used for the whole class (0.1 u criterion)" % k,
                         "pieces": c["K_check"]["pieces"], "graph": c["K_check"]["graph"]})
failures += notes.get("failures", [])
failures.append({"item": "known defect, disclosed: the rank-1 lattice rule (d8506d9) is O(1) wrong on D0159 long_direct at every lambda (sectors with two second-order integration-by-parts directions) while correct on D0466 long_direct and the integer-power box; known and no longer used anywhere (dropped in v4, still dropped in v5)"})
failures.append({"item": "production hosts are not K-checked individually; K per class from the gate host (pre-registered, disclosed)"})

led = [json.loads(l) for l in open(V5 + "/runs/cpu-ledger.jsonl")]
cat = {}
for r in led:
    k = r["label"].split("-")[0] + ("-" + r["label"].split("-")[1] if r["label"].startswith("psd") else "")
    cat[k] = cat.get(k, 0) + r["cpu_user_s"] + r["cpu_sys_s"]
tot = sum(cat.values())
born = {}
for p in glob.glob(V5 + "/runs/born/*.json"):
    d = json.load(open(p))
    born = {ev: d[ev]["born"] for ev in EVS if ev in d}
head = subprocess.run(["git", "--no-optional-locks", "log", "--format=%h %s", "4090a7a~1..HEAD"], capture_output=True, text=True).stdout.splitlines()
files = sorted(set([V5 + "/" + f for f in os.listdir(V5) if f.endswith((".py", ".sh", ".md"))] + [V5 + "/runs/amendment-v5-preregistration.json", selp] + ([gatep] if gate else [])))
out = {
    "schema": "gg-wp5-box-v5/%s" % mode, "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ"),
    "failed_or_unmet_first": failures,
    "counts": {"hosts_in_record": len(hosts), "graphs_in_record": len(hosts) * 3, "graph_events": len(per_graph), "ok": len(ok),
               "ok_labelled_near_cancellation": len(okl), "flagged": len(fl), "not_computed": len(nc),
               "route_labels": {lab: sum(g.get("route_label") == lab for g in per_graph) for lab in sorted({g.get("route_label") for g in per_graph if g.get("route_label")})}},
    "preregistration": {"file": V5 + "/runs/amendment-v5-preregistration.json", "sha256": sha(V5 + "/runs/amendment-v5-preregistration.json"), "commit": "4090a7a (2026-12-11T06:44:55Z, before any v5 run)"},
    "gate": {"selection": sel, "result": gate},
    "erratum_r2": {"file": "W/milestones/gg-wp5-box-production-v4-gate-r2-erratum.json", "sha256": "32881e1c8cb9d9bb647f905d7a47d40919f1e71c21a96cca8207e45eb1b679c3"},
    "sign_controls": signs, "born_calibration": born, "pySecDec": psd_all,
    "per_graph": per_graph,
    "notes": notes.get("notes", []),
    "costs": {"v5_cpu_s_rusage": tot, "v5_cpu_h": tot / 3600, "by_kind_cpu_s": cat, "budget_h": 37.6,
              "max_rss_kb": max(r.get("max_rss_kb") or 0 for r in led), "ledger": V5 + "/runs/cpu-ledger.jsonl",
              "earlier": "v4 2.41 CPU-h, step 1 5.93 CPU-h (own ledgers)"},
    "commits": head, "branch": "t3/gg-crossline-kernel-extensions (worktree, unpushed)",
    "binaries": {"gg_crossline": "b51d27e8f21f095cd6e5ca69d5528bb0761a4e50dc097b58621a03eb3d45f4a2 (d8506d9 sources), <private path>"},
    "files_sha256": {f: sha(f) for f in files},
    "policy": "no edits to files cited by the WP4 or WP5-pilot records (v5 code in new files under benchmarks/gg-wp5-box-v5); route-A values from gg_crossline, verifier scripts only read JSON; CPU from getrusage",
}
fd = os.open(outp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
with os.fdopen(fd, "w") as f:
    json.dump(out, f, indent=1, default=str)
print(outp, sha(outp), json.dumps(out["counts"]))
