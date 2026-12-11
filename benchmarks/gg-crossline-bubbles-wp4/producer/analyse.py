"""WP4 production: collect and compare (verifier; every value comes from the gg_crossline runs).

usage (repository root): python3 -B benchmarks/gg-wp4-crossline-production/analyse.py OUT.json

Primary value of every graph: high resolution, route A on the Ward-reduced pieces (A-reduced), both
events, four charts, eps^-4..eps^0, parts graph / metric / longitudinal. Differences are max over charts,
parts and orders of |x - y| / max(|x|, |y|) per (chart, part), as in the pilot.
"""
import collections, json, os, sys

O = "benchmarks/gg-wp4-crossline-production/runs"
EVENTS = ("archived", "authors1tev")
PARTS = ("graph", "metric", "longitudinal")
BUBBLES = ("light-quark loop", "ghost loop", "gluon loop")
plan = json.load(open(O + "/plan-wp4.json"))


def load(name):
    p = os.path.join(O, name)
    return json.load(open(p)) if os.path.exists(p) else None


def cvec(part):
    return [complex(r, i) for r, i in zip(part["two_re"], part["two_im"])]


def rd(a, b):
    m = max(max(abs(x) for x in a), max(abs(x) for x in b))
    return max(abs(x - y) for x, y in zip(a, b)) / m if m > 0 else 0.0


def chart_kind(ch):
    return ch.split("|", 1)[1]


def diff_values(va, vb, bubbles=BUBBLES, parts=PARTS, sign=1.0, conj=False):
    """va, vb: values[bubble][chart][part]; charts matched by kind (event prefix may differ)."""
    worst = 0.0
    for b in bubbles:
        ca = {chart_kind(c): v for c, v in va[b].items()}
        cb = {chart_kind(c): v for c, v in vb[b].items()}
        for k in ca:
            for p in parts:
                x = cvec(ca[k][p])
                y = [sign * (z.conjugate() if conj else z) for z in cvec(cb[k][p])]
                worst = max(worst, rd(x, y))
    return worst


def per_bubble_diff(va, vb, parts):
    return {b: diff_values(va, vb, (b,), parts) for b in BUBBLES}


lib = load("lib-combine.json")
libmap = {r["id"]: r for r in lib["results"]} if lib else {}
libreq = load("lib-request.json")
reqmeta = {m["id"]: m for m in libreq["meta"]} if libreq else {}

ledger = [json.loads(l) for l in open(O + "/cpu-ledger.jsonl")]
cpu_by_label = collections.defaultdict(float)
for r in ledger:
    cpu_by_label[r["label"]] += r["cpu_user_s"] + r["cpu_sys_s"]

SINGLE_METRIC = {"Xa4b01b253d", "X1ac46373a4"}
SINGLE_LONG = {"X1ac46373a4"}
hosts_out, graphs_out = [], []
nominal_cache = {}
for h in plan["hosts"]:
    n, cf = h["name"], h["cross_family"]
    nom, hi = load(n + "-nominal.json"), load(n + "-highres.json")
    rec = {"host": n, "native_name": h["native_name"], "id": h["id"], "fixed_family": h["fixed_family"], "cross_family": cf,
           "partners": {b: {"name": p["name"], "id": p["id"]} for b, p in h["partners"].items()}}
    if nom is None or hi is None:
        rec["status"] = "missing run output"
        hosts_out.append(rec)
        continue
    nominal_cache[n] = nom
    rec["methods_nominal"] = {ev: {m: ("ok" if "values" in v else v.get("error")) for m, v in nom[ev]["methods"].items()} for ev in EVENTS}
    rec["methods_high"] = {ev: {m: ("ok" if "values" in v else v.get("error")) for m, v in hi[ev]["methods"].items()} for ev in EVENTS}
    per_ev = {}
    for ev in EVENTS:
        hm, nm = hi[ev]["methods"], nom[ev]["methods"]
        prim = hm["A-reduced"]["values"]
        d = {"resolution_nominal_vs_high": per_bubble_diff(prim, nm["A-reduced"]["values"], PARTS)}
        routes = {}
        if "B-reduced" in hm and "values" in hm["B-reduced"]:
            routes["metric: A vs B"] = per_bubble_diff(prim, hm["B-reduced"]["values"], ("metric",))
            routes["longitudinal reduced: A vs B"] = per_bubble_diff(prim, hm["B-reduced"]["values"], ("longitudinal",))
        if "AB-reduced" in hm and "values" in hm["AB-reduced"]:
            routes["longitudinal reduced: A vs B"] = per_bubble_diff(prim, hm["AB-reduced"]["values"], ("longitudinal",))
        if "A-direct" in hm and "values" in hm["A-direct"]:
            routes["longitudinal: reduced vs direct (route A, 2nd-order subtraction)"] = per_bubble_diff(prim, hm["A-direct"]["values"], ("longitudinal",))
        d["routes"] = routes
        for tag in ("lam4", "lastset", "lam12"):
            v = load("%s-%s.json" % (n, tag))
            if v:
                d[tag + "_vs_nominal"] = {m: per_bubble_diff(nm[m]["values"], v[ev]["methods"][m]["values"], PARTS)
                                          for m in v[ev]["methods"] if "values" in v[ev]["methods"][m] and m in nm and "values" in nm[m]}
        v = load("%s-lam4-highres.json" % n)
        if v:
            d["lam4-highres_vs_highres"] = {m: per_bubble_diff(hm[m]["values"], v[ev]["methods"][m]["values"], PARTS)
                                            for m in v[ev]["methods"] if "values" in v[ev]["methods"][m] and m in hm and "values" in hm[m]}
        # integer-power control and analytic leading pole (host level, metric part)
        key = "%s|%s" % (h["id"], ev)
        L = libmap.get(key)
        if L:
            hs = nm["A-reduced"]["host_series"]["metric"]
            o = hs["orders"]
            dressed = {k: complex(hs["two_re"][i], hs["two_im"][i]) for i, k in enumerate(o)}
            lib_int = [complex(*z) for z in L["library_orders_m2_to_0"]]
            a_int = [complex(*z) for z in L["route_a_orders_m2_to_0"]]
            scale = max(abs(dressed[-1]), 1e-300)
            d["integer_power_control"] = {"route_a_vs_library": L["route_a_vs_library_max_over_orders_relative_to_max_coeff"],
                                          "route_b_vs_library": L["route_b_vs_library"], "component_problems": len(L["component_problems"])}
            d["analytic_leading_pole"] = {
                "statement": "host metric eps^-1 at nu_d = 1+eps equals 1/2 x the eps^-1 coefficient at nu_d = 1 (collinear endpoint lambda^(-1-2eps) vs lambda^(-1-eps)); "
                             "library value analytic (masters), eps^-2 must vanish in both",
                "dressed_eps_m1": [dressed[-1].real, dressed[-1].imag],
                "half_library_int_eps_m1": [lib_int[1].real / 2, lib_int[1].imag / 2],
                "relative_deviation": abs(dressed[-1] - lib_int[1] / 2) / scale,
                "dressed_eps_m2_relative": abs(dressed[-2]) / scale,
                "library_int_eps_m2_relative": abs(lib_int[0]) / max(abs(lib_int[1]), 1e-300)}
            if abs(lib_int[0]) > 1e-6 * abs(lib_int[1]):
                # double-pole hosts: the eps^-1 relation does not apply; the leading (eps^-2) coefficients are compared
                hsh = hi[ev]["methods"]["A-reduced"]["host_series"]["metric"]
                dh = {k: complex(hsh["two_re"][i], hsh["two_im"][i]) for i, k in enumerate(hsh["orders"])}
                r = dh[-2] / lib_int[0]
                rat = min((abs(r - q), q) for q in (1 / 2, 1 / 3, 1 / 4))
                d["analytic_leading_pole"].update({
                    "applies": False, "double_pole": True,
                    "leading_eps_m2_ratio_dressed_over_integer": [r.real, r.imag],
                    "nearest_simple_rational": rat[1], "deviation_from_rational": rat[0],
                    "note": "eps^-1 relation (1/2) not applicable: the integer-power metric part has an eps^-2 pole. Observed "
                            "eps^-2 ratio is exactly rational (1/4 on two-route X943a7fd494, 1/3 on Xa4b01b253d); "
                            "the 1/4 follows from a double collinear endpoint lambda^(-1-2eps)^2 vs lambda^(-1-eps)^2, the 1/3 is observed, not derived"})
            else:
                d["analytic_leading_pole"].update({"applies": True, "double_pole": False})
        per_ev[ev] = d
    rec["per_event"] = per_ev
    rec["status_metric"] = "single-route (route A only)" if cf in SINGLE_METRIC else "two routes (A, B)"
    rec["status_longitudinal"] = "single-route (route A, reduced and direct)" if cf in SINGLE_LONG else "two routes (A, B)"
    labs = [k for k in cpu_by_label if k.endswith("-" + n)]
    rec["cpu_seconds"] = {k: cpu_by_label[k] for k in labs}
    rec["cpu_seconds_total"] = sum(cpu_by_label[k] for k in labs)
    hosts_out.append(rec)

# permuted-event partners: G(sigma E) against G'(E), same cross family, sign +-1 and optional conjugation
perm = []
for h in plan["hosts"]:
    P = load(h["name"] + "-permuted.json")
    if not P:
        continue
    for ev in EVENTS:
        for sg in ("b", "t", "bt"):
            evp = "%s-%s" % (ev, sg)
            vp = P[evp]["methods"]["A-reduced"]["values"]
            cands = []
            for h2 in plan["hosts"]:
                if h2["cross_family"] != h["cross_family"] or h2["name"] not in nominal_cache:
                    continue
                v2 = nominal_cache[h2["name"]][ev]["methods"]["A-reduced"]["values"]
                for s in (1.0, -1.0):
                    for cj in (False, True):
                        cands.append((diff_values(vp, v2, sign=s, conj=cj), h2["name"], s, cj))
            cands.sort()
            best = cands[0]
            perm.append({"host": h["name"], "cross_family": h["cross_family"], "event": ev, "permutation": sg,
                         "best_partner": best[1], "sign": best[2], "conjugated": best[3], "max_relative_deviation": best[0],
                         "next_best": {"partner": cands[1][1], "sign": cands[1][2], "conjugated": cands[1][3], "deviation": cands[1][0]}})

# pilot reproduction
pil = load("D0500-nominal.json")
pilot_prev = json.load(open("benchmarks/gg-crossline-kernel-pilot/runs/pilot-nominal.json"))
pilot_repro = None
if pil:
    pilot_repro = max(diff_values(pil[ev]["methods"][m]["values"], pilot_prev[ev]["methods"][m]["values"])
                      for ev in EVENTS for m in ("A-direct", "A-reduced", "B-reduced"))

# per-graph table
for rec in hosts_out:
    if "per_event" not in rec:
        continue
    hi = load(rec["host"] + "-highres.json")
    for b in BUBBLES:
        gname = rec["host"] if b == "light-quark loop" else rec["partners"][b]["name"]
        unc = 0.0
        ctrl = {}
        for ev in EVENTS:
            d = rec["per_event"][ev]
            u = [d["resolution_nominal_vs_high"][b]] + [r[b] for r in d["routes"].values()]
            tags = ["lastset_vs_nominal", "lam12_vs_nominal"]
            tags.append("lam4-highres_vs_highres" if "lam4-highres_vs_highres" in d else "lam4_vs_nominal")
            for tag in tags:
                if tag in d:
                    u += [x[b] for m, x in d[tag].items() if m == "A-reduced"]
            unc = max(unc, max(u))
        graphs_out.append({
            "graph": gname, "bubble": b, "host": rec["host"], "fixed_family": rec["fixed_family"], "cross_family": rec["cross_family"],
            "status": "computed", "metric_part": rec["status_metric"], "longitudinal_part": rec["status_longitudinal"],
            "uncertainty_relative_to_max_coefficient": unc,
            "uncertainty_components": "max over events of: nominal vs high resolution, route/method differences, last-set, lambda=12, "
                                      "lambda=4 (high resolution where run, else nominal); A-reduced, per (chart, part), relative to max coefficient",
            "controls": {ev: {
                "integer_power_route_a_vs_NinjaRS": rec["per_event"][ev]["integer_power_control"]["route_a_vs_library"],
                "integer_power_route_b_vs_NinjaRS": rec["per_event"][ev]["integer_power_control"]["route_b_vs_library"],
                "leading_pole": ({"relation": "eps^-1 dressed = 1/2 eps^-1 integer (derived)",
                                  "deviation": rec["per_event"][ev]["analytic_leading_pole"]["relative_deviation"]}
                                 if rec["per_event"][ev]["analytic_leading_pole"]["applies"] else
                                 {"relation": "eps^-2 dressed / eps^-2 integer = %g" % rec["per_event"][ev]["analytic_leading_pole"]["nearest_simple_rational"],
                                  "deviation": rec["per_event"][ev]["analytic_leading_pole"]["deviation_from_rational"]}),
                "permuted_partners_worst": max((q["max_relative_deviation"] for q in perm if q["host"] == rec["host"] and q["event"] == ev), default=None)}
                for ev in EVENTS},
            "values_primary_high_resolution_A_reduced": {ev: hi[ev]["methods"]["A-reduced"]["values"][b] for ev in EVENTS},
            "cpu_seconds_host_shared_by_3_graphs": rec["cpu_seconds_total"]})

out = {"hosts": hosts_out, "graphs": graphs_out, "permuted_partners": perm, "pilot_reproduction_max_relative": pilot_repro,
       "cpu_ledger_total_seconds": sum(r["cpu_user_s"] + r["cpu_sys_s"] for r in ledger),
       "cpu_ledger_by_label": dict(cpu_by_label)}
with open(sys.argv[1], "x") as f:
    json.dump(out, f, indent=1)
print("graphs", len(graphs_out), "pilot repro", pilot_repro, "cpu h", out["cpu_ledger_total_seconds"] / 3600)
