"""Offline verifier: q qbar n_l^0 one-loop products, stage 2 (28 graphs).  Python standard library only (no numpy needed).

    python3 -B verify.py              # checks, mutation tests, then compares results.json byte for byte
    python3 -B verify.py --write      # rewrites results.json

It re-derives every published central value and uncertainty from the shipped route values with the release rule,
checks the hashes and schema, the true leading order of every graph, the raw/exp and mu relations among the four
configurations, and the independent values of the nine reviewer-checked graphs.  Nine mutation tests change the data
in memory and must each make the named check fail.
"""
import copy
import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GE = 0.57721566490153286061
EVENTS = ("archived", "authors")
SCALES = ("mu_mt", "mu2_1")
MEAS = ("raw", "exp")
ITEM1 = ["D337", "D339", "D614", "D616"]
ITEM2 = ["D118", "D122", "D202", "D205", "D209", "D212", "D383", "D384"]
SUPP = ["D206", "D382"]
ITEM3 = ["D318", "D322", "D352", "D367", "D631", "D645", "D652", "D663", "D690", "D705", "D709", "D725"]
SOFT = ["D462", "D463"]
ITEM5 = ["D540", "D544", "D554", "D561", "D585", "D589", "D600", "D604"]
UNLABELLED = ["D337", "D705", "D725", "D118", "D122", "D202", "D205", "D462"]
REVIEWED = ["D337", "D118", "D122", "D202", "D205", "D705", "D725", "D206", "D462"]
LEAD = {**{g: -1 for g in ITEM1}, **{g: -2 for g in ("D118", "D122", "D202", "D205")}, **{g: -1 for g in ("D206", "D209", "D212", "D382", "D383", "D384")},
        **{g: -2 for g in ITEM3}, **{g: -3 for g in SOFT}}
CENTRAL = {**{g: ("A", "B") for g in ITEM1 + ITEM2 + SUPP}, **{g: ("C", "B") for g in ITEM3}, **{g: ("B", "A") for g in SOFT}}
SOURCE = {**{g: "item1-products.json" for g in ITEM1}, "D118": "fig8-D118-D122.json", "D122": "fig8-D118-D122.json",
          **{g: "fig8t-tensor-coupled.json" for g in ITEM2[2:] + SUPP}, **{g: "item3-topline-products.json" for g in ITEM3},
          **{g: "d462-d463.json" for g in SOFT}}
PRIVATE = re.compile("|".join("/" + d + "/" for d in ("shared", "home", "common")) + r"|claude" + "-account|native" + "-campaign|"
                     + r"\b(" + "|".join(c + c for c in "COJQLHMAEP") + r"|Ne" + r"on)\b|"
                     + r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def cx(v):
    return complex(v[0], v[1])


def load():
    D = {"graphs": {}, "files": {}}
    for p in sorted(HERE.rglob("*")):
        if p.is_file() and "__pycache__" not in p.parts:
            D["files"][str(p.relative_to(HERE))] = p.read_bytes()
    for k, b in D["files"].items():
        if k.startswith("fixtures/graphs/"):
            fx = json.loads(b)
            D["graphs"][fx["graph"]] = fx
    D["table"] = json.loads(D["files"]["fixtures/release-table.json"])
    D["pins"] = json.loads(D["files"]["fixtures/pins.json"])
    D["review"] = json.loads(D["files"]["review/independent-review.json"])
    ev = ROOT / "benchmarks/qqbar-nl0-one-loop-products38/fixtures/events.json"
    D["events_bytes"] = ev.read_bytes()
    D["events"] = json.loads(D["events_bytes"])["events"]
    D["stage1_bytes"] = (ROOT / "benchmarks/qqbar-nl0-one-loop-products38/fixtures/values.json.gz").read_bytes()
    D["stage1"] = json.loads(gzip.decompress(D["stage1_bytes"]))["graphs"]
    return D


# ---------------------------------------------------------------- the release rule
def transport(d, L):
    os_ = sorted(d, key=int)
    lo = int(os_[0])
    return {o: sum(abs(L) ** k / math.factorial(k) * d[str(int(o) - k)] for k in range(int(o) - lo + 1)) for o in os_}


def derive(fx):
    """central value and uncertainty from the shipped route values"""
    g = fx["graph"]
    cen, sec = CENTRAL[g]
    out = {}
    for ev in EVENTS:
        for sc in SCALES:
            for m in MEAS:
                R = fx["routes"][ev][sc][m]
                blk = {}
                for o in sorted(R[cen], key=int):
                    d = abs(cx(R[cen][o]) - cx(R[sec][o]))
                    if g in SOFT:
                        P = fx["producer_central_with_uncertainty"][ev][sc][m][o]
                        u = P["uncertainty_abs"]
                    else:
                        u = d
                    blk[o] = {"value": R[cen][o], "uncertainty_abs": u, "route_difference_abs": d}
                if g in ITEM3:
                    G = fx["grid_check"][ev]
                    dd = {o: abs(cx(G["central_raw_mu_mt"][o]) - cx(G["check_raw_mu_mt"][o])) for o in G["central_raw_mu_mt"]}
                    L = (0.0 if sc == "mu_mt" else 2 * math.log(1 / G["mu2_GeV2"])) + (0.0 if m == "raw" else 2 * GE)
                    gt = transport(dd, L)
                    for o in blk:
                        blk[o]["grid_check_abs"] = gt[o]
                        blk[o]["uncertainty_abs"] = max(blk[o]["uncertainty_abs"], gt[o])
                out.setdefault(ev, {}).setdefault(sc, {})[m] = blk
    return out


def gmax(blk):
    return max(abs(cx(x["value"])) for x in blk.values())


# ---------------------------------------------------------------- checks
def check_manifest(D):
    lines = D["files"]["MANIFEST.sha256"].decode().splitlines()
    man = {l.split("  ", 1)[1]: l.split("  ", 1)[0] for l in lines if l.strip()}
    bad = [k for k, h in man.items() if k not in D["files"] or sha(D["files"][k]) != h]
    unlisted = sorted(set(D["files"]) - set(man) - {"MANIFEST.sha256"})
    pub = D["pins"]["public"]["benchmarks/qqbar-nl0-one-loop-products38/fixtures/events.json"] == sha(D["events_bytes"]) \
        and D["pins"]["public"]["benchmarks/qqbar-nl0-one-loop-products38/fixtures/values.json.gz"] == sha(D["stage1_bytes"])
    pins = D["pins"]["producer_files_current_sha256"]
    src_bad = [g for g, fx in D["graphs"].items() if fx["source"]["file"] != SOURCE[g] or fx["source"]["sha256"] != pins[fx["source"]["file"]]]
    rep = {r["current_sha256"] for r in D["pins"]["repinned_files"]}
    repin_ok = pins["fig8t-tensor-coupled.json"] in rep and pins["m-currents-compare.json"] in rep and len(D["pins"]["repinned_files"]) == 3 \
        and D["pins"]["private_records_sha256"]["soft-box-current-independent.json"] in rep and "C5" in D["pins"]["repin_basis"]
    ok = not bad and not unlisted and pub and not src_bad and repin_ok
    return ok, {"files": len(man), "mismatched": bad, "unlisted": unlisted, "public_events_pin": pub, "graph_source_pins_bad": src_bad,
                "repinned_current_files_pinned": repin_ok}


def check_schema(D):
    T, G = D["table"], D["graphs"]
    req = ["graph", "stable_id", "item", "release", "source", "central_route", "second_route", "leading_order", "orders", "routes", "values"]
    bad = [g for g, fx in G.items() if any(k not in fx for k in req)]
    rows = {r["graph"]: r for r in T["released"]}
    claimed = ITEM1 + ITEM2 + SUPP + ITEM3 + SOFT
    res = {"graphs": len(G), "missing_keys": bad,
           "graph_set_is_the_28": set(G) == set(claimed) == set(rows) and len(claimed) == 28,
           "stable_ids_match_table": all(rows[g]["stable_id"] == fx["stable_id"] and len(fx["stable_id"]) == 32 for g, fx in G.items()),
           "central_routes": all((fx["central_route"], fx["second_route"]) == CENTRAL[g] == (rows[g]["central_route"], CENTRAL[g][1]) for g, fx in G.items()),
           "unlabelled_8": sorted(g for g, fx in G.items() if fx["release"]["label"] is None) == sorted(UNLABELLED) == sorted(T["unlabelled"]),
           "labelled_20_with_review_label": sum(1 for fx in G.values() if fx["release"]["label"]) == 20
           and all(fx["release"]["label"] == D["review"]["release_table"][g]["label"] for g, fx in G.items() if fx["release"]["label"]),
           "blocks_complete": all(set(fx["routes"]) == set(EVENTS) and all(set(fx["routes"][e]) == set(SCALES) and all(set(fx["routes"][e][s]) == set(MEAS)
                                                                                                                for s in SCALES) for e in EVENTS) for fx in G.values())}
    return not bad and all(v for k, v in res.items() if k not in ("graphs", "missing_keys")), res


def check_central_and_uncertainty(D):
    bad, n, gd = [], 0, 0
    for g, fx in D["graphs"].items():
        der = derive(fx)
        for ev in EVENTS:
            for sc in SCALES:
                for m in MEAS:
                    have, want = fx["values"][ev][sc][m], der[ev][sc][m]
                    if set(have) != set(want):
                        bad.append([g, ev, sc, m, "orders"])
                        continue
                    for o in want:
                        n += 1
                        h, w = have[o], want[o]
                        if h["value"] != w["value"] or abs(h["uncertainty_abs"] - w["uncertainty_abs"]) > 1e-15 * w["uncertainty_abs"]:
                            bad.append([g, ev, sc, m, o])
                        gd += w.get("grid_check_abs", -1) > w["route_difference_abs"]
                        if g in SOFT:
                            P = fx["producer_central_with_uncertainty"][ev][sc][m][o]
                            d = w["route_difference_abs"]
                            if not (P["value"] == fx["routes"][ev][sc][m]["B"][o] and P["uncertainty_abs"] == max(P["producer_abs_A_minus_B"], P["producer_routeB_precision_abs"])
                                    and abs(P["producer_abs_A_minus_B"] - d) <= 1e-6 * d + 1e-15 * gmax(want)):
                                bad.append([g, ev, sc, m, o, "producer uncertainty"])
    return not bad, {"entries": n, "mismatched": bad[:8], "item3_entries_where_grid_check_dominates": gd}


def check_leading_order(D):
    bad = []
    tiny = 0.0
    for g, fx in D["graphs"].items():
        if fx["leading_order"] != LEAD[g] or fx["orders"] != list(range(LEAD[g], 1)):
            bad.append([g, "declared", fx["leading_order"]])
        for ev in EVENTS:
            for sc in SCALES:
                for m in MEAS:
                    blk = fx["values"][ev][sc][m]
                    if sorted(int(o) for o in blk) != list(range(LEAD[g], 1)):
                        bad.append([g, ev, sc, m, "orders", sorted(blk, key=int)])
                        continue
                    for r, R in fx["routes"][ev][sc][m].items():
                        if sorted(int(o) for o in R) != list(range(LEAD[g], 1)):
                            bad.append([g, ev, sc, m, r, "route orders"])
                    lead = blk[str(LEAD[g])]
                    G = gmax(blk)
                    if not (abs(cx(lead["value"])) > 1e-6 * G and abs(cx(lead["value"])) > 10 * lead["uncertainty_abs"]):
                        bad.append([g, ev, sc, m, "leading coefficient not resolved"])
                    tiny = max(tiny, lead["uncertainty_abs"] / abs(cx(lead["value"])))
    return not bad, {"graphs": len(D["graphs"]), "bad": bad[:8], "worst_u_over_leading_coefficient": tiny,
                     "leading_orders": {str(k): sorted(g for g in LEAD if LEAD[g] == k) for k in (-3, -2, -1)}}


def series_times_exp(s, L):
    os_ = sorted(s, key=int)
    lo = int(os_[0])
    return {o: sum(s[str(int(o) - k)] * L ** k / math.factorial(k) for k in range(int(o) - lo + 1)) for o in os_}


def check_relations(D):
    """exp = raw x exp(2 gamma_E eps); mu^2 = 1 = (mu = m_t) x exp(2 ln(1/m_t^2) eps), within the stated uncertainties"""
    worst = {"exp_vs_raw": 0.0, "mu2_1_vs_mu_mt": 0.0}
    bad = []
    for g, fx in D["graphs"].items():
        for ev in EVENTS:
            mt = D["events"][ev]["mt_GeV"]
            pairs = [("exp_vs_raw", (sc, "raw"), (sc, "exp"), 2 * GE) for sc in SCALES] + \
                    [("mu2_1_vs_mu_mt", ("mu_mt", m), ("mu2_1", m), 2 * math.log(1 / mt ** 2)) for m in MEAS]
            for name, src, tgt, L in pairs:
                S, T = fx["values"][ev][src[0]][src[1]], fx["values"][ev][tgt[0]][tgt[1]]
                pred = series_times_exp({o: cx(x["value"]) for o, x in S.items()}, L)
                pu = transport({o: x["uncertainty_abs"] for o, x in S.items()}, L)
                G = gmax(T)
                for o in T:
                    d = abs(cx(T[o]["value"]) - pred[o])
                    tol = T[o]["uncertainty_abs"] + pu[o] + 1e-12 * G
                    worst[name] = max(worst[name], d / tol)
                    if d > tol:
                        bad.append([g, ev, name, o, d / G])
    return not bad, {"worst_ratio_to_allowance": worst, "bad": bad[:8], "allowance": "u(target) + transported u(source) + 1e-12 of the block maximum"}


def check_independent_values(D):
    """the reviewer's own values of the nine graphs against the published central value and uncertainty"""
    res, ok = {}, True
    for g in REVIEWED:
        fx = D["graphs"][g]
        IV = fx["independent_values"]["values"]
        w_pre, w_strict, w_G, n, worst_at = 0.0, 0.0, 0.0, 0, None
        for ev in EVENTS:
            for cfg, O in IV[ev].items():
                sc, m = cfg.split("|")
                blk = fx["values"][ev][sc][m]
                G = gmax(blk)
                for o, y in O.items():
                    if o not in blk:  # below the leading order: the reviewer's value must be a numerical zero
                        if abs(cx(y["value"])) > 1e-13 * G:
                            ok = False
                        continue
                    x = blk[o]
                    for i in (0, 1):
                        n += 1
                        d = abs(y["value"][i] - x["value"][i])
                        T = max(3 * x["uncertainty_abs"], 3 * y["e_abs"], 1e-13 * G)
                        s = d / (x["uncertainty_abs"] + y["e_abs"]) if x["uncertainty_abs"] + y["e_abs"] > 0 else 0.0
                        w_pre = max(w_pre, d / T)
                        if s > w_strict:
                            w_strict, worst_at = s, [ev, cfg, o, "2Re" if i == 0 else "2Im", d / G]
                        w_G = max(w_G, d / G)
        res[g] = {"entries": n, "worst_over_preregistered_T": w_pre, "worst_over_u_plus_e_mine": w_strict, "at": worst_at, "worst_over_G": w_G}
        ok = ok and w_pre <= 1
    return ok, {"rule": "pass if |mine - central| <= T = max(3 u, 3 e_mine, 1e-13 G) per entry (the review's pre-registered rule, with the published u)",
                "graphs": res}


def check_poles_vs_first_stage(D):
    """D462/D463 eps^-3..eps^-1 here against the poles published by the first-stage package, within both uncertainties"""
    worst, n, bad = 0.0, 0, []
    for g in SOFT:
        old = D["stage1"][g]["blocks"]
        for ev in EVENTS:
            for sc in SCALES:
                for m in MEAS:
                    ob = old[f"{ev}|{sc}"][m]
                    nb = D["graphs"][g]["values"][ev][sc][m]
                    for i, o in enumerate(ob["orders"]):
                        x = nb[str(o)]
                        for c, key in ((0, "2Re"), (1, "2Im")):
                            n += 1
                            r = abs(x["value"][c] - ob[key][i]) / (x["uncertainty_abs"] + ob["u"])
                            worst = max(worst, r)
                            if r > 1:
                                bad.append([g, ev, sc, m, o, key, r])
    return not bad and n == 96, {"entries": n, "worst_ratio_to_u_here_plus_u_first_stage": worst, "bad": bad[:6]}


def check_route_numbers_in_labels(D):
    """the worst route differences quoted in the review labels are those of the shipped route values"""
    def worst(gs):
        w = 0.0
        for g in gs:
            fx = D["graphs"][g]
            for ev in EVENTS:
                for sc in SCALES:
                    for m in MEAS:
                        blk = fx["values"][ev][sc][m]
                        G = gmax(blk)
                        w = max(w, max(x["route_difference_abs"] for x in blk.values()) / G)
        return w
    r = {"item1_siblings_D339_D614_D616": worst(["D339", "D614", "D616"]), "item2_D209_D212_D383_D384": worst(["D209", "D212", "D383", "D384"]),
         "D206_D382": worst(SUPP)}
    ok = r["item1_siblings_D339_D614_D616"] <= 9.05e-12 and 7.0e-9 <= r["item2_D209_D212_D383_D384"] <= 7.15e-9 and r["D206_D382"] <= 2.6e-6
    return ok, {"worst_route_difference_over_block_max": r, "quoted": {"item 1": "9.0e-12", "item 2": "7.1e-9", "D206/D382": "up to 2.5e-6 G at 1 TeV"}}


def check_scope(D):
    T = D["table"]
    ns = [x["graph"] for x in T["not_started"]]
    res = {"item5_not_started": sorted(ns) == sorted(ITEM5) and all(x["status"] == "not started" for x in T["not_started"]),
           "item5_absent_from_values": not any(g in D["graphs"] for g in ITEM5)
           and not any(g in b.decode("utf-8", "replace") for k, b in D["files"].items() if k.startswith("fixtures/graphs/") for g in ITEM5),
           "counts": T["released_count"] == 28 == len(T["released"]) and T["labelled_count"] == 20 and len(T["unlabelled"]) == 8,
           "supplement_read_with_stage2": all(D["graphs"][g]["item"] == "item 2 (supplement)" for g in SUPP) and "supplement" in T["inventory"]}
    return all(res.values()), res


def check_hygiene(D):
    hits = []
    for k, b in D["files"].items():
        m = PRIVATE.search(b.decode("utf-8", "replace"))
        if m:
            hits.append([k, m.group(0)])
    return not hits, {"files_scanned": len(D["files"]), "hits": hits}


README_NEED = ["Claude Opus 5.5, independent account", "D462/D463 light-vertex factor", "xint.py", "two evaluations, not two routes",
               "three distinct Ward controls", "not started", "D540", "5580f73a", "919fc851", "1959ed81", "43122c17", "4a8c765a", "6a3d308b", "C5",
               "route C for item 3", "two producer routes", "python3 -B verify.py"]


def check_readme(D):
    t = D["files"]["README.md"].decode()
    miss = [x for x in README_NEED if x not in t]
    miss += [g for g in ITEM1 + ITEM2 + SUPP + ITEM3 + SOFT + ITEM5 if g not in t]
    return not miss, {"missing": miss}


CHECKS = [("manifest_and_pins", check_manifest), ("schema", check_schema), ("central_and_uncertainty", check_central_and_uncertainty),
          ("leading_order", check_leading_order), ("raw_exp_and_mu_relations", check_relations), ("independent_values", check_independent_values),
          ("poles_vs_first_stage", check_poles_vs_first_stage), ("route_numbers_in_labels", check_route_numbers_in_labels), ("scope", check_scope), ("hygiene", check_hygiene), ("readme", check_readme)]


# ---------------------------------------------------------------- mutation tests
def m_value(D):
    v = D["graphs"]["D705"]["values"]["authors"]["mu_mt"]["raw"]["0"]["value"]
    v[0] *= 1 + 1e-9


def m_uncert(D):
    for b in D["graphs"]["D206"]["values"]["authors"].values():
        for blk in b.values():
            for x in blk.values():
                x["uncertainty_abs"] /= 2


def m_route_b_central(D):
    fx = D["graphs"]["D206"]
    for ev in EVENTS:
        for sc in SCALES:
            for m in MEAS:
                for o, x in fx["values"][ev][sc][m].items():
                    x["value"] = fx["routes"][ev][sc][m]["B"][o]


def m_dropped_pole(D):
    fx = D["graphs"]["D118"]
    for ev in EVENTS:
        for sc in SCALES:
            for m in MEAS:
                fx["values"][ev][sc][m].pop("-2")
                for R in fx["routes"][ev][sc][m].values():
                    R.pop("-2")


def m_exp_wrong(D):
    for fx in D["graphs"].values():
        for ev in EVENTS:
            for sc in SCALES:
                raw = {o: cx(x["value"]) for o, x in fx["values"][ev][sc]["raw"].items()}
                new = series_times_exp(raw, GE)
                for o, x in fx["values"][ev][sc]["exp"].items():
                    x["value"] = [new[o].real, new[o].imag]


def m_indep(D):
    blk = D["graphs"]["D462"]["values"]["authors"]["mu_mt"]["raw"]["0"]
    y = D["graphs"]["D462"]["independent_values"]["values"]["authors"]["mu_mt|raw"]["0"]
    y["value"][0] += 10 * (blk["uncertainty_abs"] + y["e_abs"])


def m_grid_dropped(D):
    for g in ITEM3:
        for ev in EVENTS:
            G = D["graphs"][g]["grid_check"][ev]
            G["check_raw_mu_mt"] = copy.deepcopy(G["central_raw_mu_mt"])


def m_stale_pin(D):
    D["graphs"]["D202"]["source"]["sha256"] = "4a8c765a7c587d983e85543ccb9a50f5f14158971739258233c2c3984585fdfa"


def m_item5(D):
    D["table"]["not_started"] = D["table"]["not_started"][1:]


MUTATIONS = [("central_value_changed_1e-9", m_value, "central_and_uncertainty"),
             ("uncertainty_halved_D206_1TeV", m_uncert, "central_and_uncertainty"),
             ("route_B_as_central_D206", m_route_b_central, "central_and_uncertainty"),
             ("dropped_leading_pole_D118", m_dropped_pole, "leading_order"),
             ("exp_measure_exp_gammaE_eps", m_exp_wrong, "raw_exp_and_mu_relations"),
             ("independent_value_D462_moved_10u", m_indep, "independent_values"),
             ("item3_grid_check_dropped", m_grid_dropped, "central_and_uncertainty"),
             ("stale_fig8t_pin", m_stale_pin, "manifest_and_pins"),
             ("item5_graph_dropped_from_not_started", m_item5, "scope")]


def run(D, fn):
    try:
        return fn(D)
    except Exception as e:  # noqa: BLE001
        return False, {"exception": repr(e)[:300]}


def main():
    D = load()
    res = {"schema": "qqbar-nl0-one-loop-products-stage2/results/1", "checks": {}, "mutations": {}}
    for name, fn in CHECKS:
        ok, det = run(D, fn)
        res["checks"][name] = {"pass": bool(ok), "detail": det}
        print("%-28s %s" % (name, "PASS" if ok else "FAIL"))
    fns = dict(CHECKS)
    for name, mfn, target in MUTATIONS:
        M = copy.deepcopy(D)
        mfn(M)
        ok, _ = run(M, fns[target])
        res["mutations"][name] = {"check_that_must_fail": target, "failed_as_required": not ok}
        print("mutation %-40s %s" % (name, "fails as required" if not ok else "DID NOT FAIL"))
    npass = sum(c["pass"] for c in res["checks"].values())
    nmut = sum(m["failed_as_required"] for m in res["mutations"].values())
    res["summary"] = {"checks": len(CHECKS), "passed": npass, "mutations": len(MUTATIONS), "failed_as_required": nmut}
    out = json.dumps(res, indent=1, sort_keys=True) + "\n"
    print("checks %d/%d passed; mutations %d/%d failed as required" % (npass, len(CHECKS), nmut, len(MUTATIONS)))
    ok = npass == len(CHECKS) and nmut == len(MUTATIONS)
    rp = HERE / "results.json"
    if "--write" in sys.argv:
        rp.write_text(out)
    elif not rp.exists() or rp.read_text() != out:
        print("results.json differs from this run")
        ok = False
    else:
        print("results.json reproduced byte for byte")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
