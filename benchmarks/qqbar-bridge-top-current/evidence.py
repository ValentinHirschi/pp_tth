"""Independent positive-order coverage, propagated external residuals, error model and cancellations.

All two-loop quantities are doubled bare interferences 2 sum_{h,c} B* M2 per unit n_l in GeV^-2.
One-loop word currents are undoubled sum_{h,c} B* M1 with the native colour factor included, so the
selected graph equals Pi(s) times its current and a one-loop difference dJ enters as Pi x 2 dJ.
"""
import math

import assemble as a
from map_graphs import read

EPS1_RELATIVE = 2e-6          # acceptance of one independent per-word epsilon^1 comparison
SCALE_FLAG = 2.0              # report a correlated cancellation when the triangle bound exceeds this ratio
COMPONENTS = ("2Re", "2Im")
EXPECTED_TRANSVERSE = {"archived": 11, "authors": 9}


def comp(z):
    return (z.real, z.imag)


def labels(ref):
    return dict(zip(("mu2_1", "mu_mt"), sorted(ref, key=float), strict=True))


def ser(pairs, first=-4):
    return a.series(pairs, first)


def propagate(pi, dj):
    """Doubled two-loop change for an undoubled one-loop change dj (dict power -> complex)."""
    return a.dressed(pi, {p: 2 * z for p, z in dj.items()})


def independent(campaign, external, extra, results):
    """Per-word epsilon^1 comparisons and propagated eps^0 shifts against every saved independent source."""
    out = {}
    for ev in a.CASE:
        ref = campaign[a.CASE[ev][0]]["scales"]
        lab = labels(ref)
        sc = ref[lab["mu_mt"]]
        low = ref[lab["mu2_1"]]
        pi = a.bubble(sc["s"], float(lab["mu_mt"]))
        words = {g["word"]: (gid, g["name"], complex(*g["colour"])) for gid, g in sc["graphs"].items()}
        native = {w: ser(v) for w, v in sc["currents"].items()}
        native_low = {w: ser(v) for w, v in low["currents"].items()}
        rows = {w: {"graph": words[w][1], "two_loop_id": words[w][0], "comparisons": []} for w in sorted(words)}

        def record(source, word, indep, reference, cur, scale):
            for k, v in reference.items():
                a.require(abs(complex(*v) - cur[int(k)]) <= 1e-12 * abs(cur[int(k)]) + 2e-17,
                          f"{source}: stored native reference differs from the released current ({word}, eps^{k})")
            item = {"source": source, "scale": scale, "orders": {}}
            for k, v in sorted(indep.items(), key=lambda kv: int(kv[0])):
                d = cur[int(k)] - complex(*v)
                item["orders"][k] = {"native_minus_independent": a.pair(d), "absolute": abs(d),
                                     "relative": abs(d) / abs(cur[int(k)]) if cur[int(k)] else None}
            if "1" in indep:
                d1 = cur[1] - complex(*indep["1"])
                item["eps1_only_shift_2B_M2_eps0"] = a.pair(2 * pi[-1] * d1)
                item["passes"] = item["orders"]["1"]["relative"] <= EPS1_RELATIVE
            rows[word]["comparisons"].append(item)

        for name, src in extra["sources"].items():
            for word, r in src["events"][ev].items():
                record(name, word, r["central"], r.get("native_reference", {}), native[word], "mu = m_t")
                if "alternate" in r:
                    alt = r["alternate"]
                    rows[word]["comparisons"][-1]["alternate_setting_minus_central_abs"] = {
                        k: abs(complex(*alt[k]) - complex(*r["central"][k])) for k in r["central"]}
        if ev == "archived":
            radial = external["radial-projective-eps1.json"]
            a.require(float(radial["mu2_GeV2"]) == 1.0, "radial/projective controls are not at mu^2 = 1")
            for row in radial["rows"].values():
                w = row["word"]
                f = words[w][2] / (4 / 3) / 2
                conv = {k: [(complex(*row[k]["radial"]) * f).real, (complex(*row[k]["radial"]) * f).imag] for k in ("-1", "0", "1")}
                refn = {k: [(complex(*row[k]["native"]) * f).real, (complex(*row[k]["native"]) * f).imag] for k in ("-1", "0", "1")}
                record("published_eight_graph_radial_projective", w, conv, refn, native_low[w], "mu^2 = 1 GeV^2")
        for w, r in rows.items():
            ok = [c for c in r["comparisons"] if c.get("passes")]
            r["transverse_eps1_sources"] = sorted({c["source"] for c in ok})
            r["largest_passing_eps1_shift_2B_M2_eps0"] = [max((abs(c["eps1_only_shift_2B_M2_eps0"][i]) for c in ok), default=None) for i in (0, 1)]
            r["failing_comparisons"] = sorted(c["source"] for c in r["comparisons"] if c.get("passes") is False)
        anchored = sorted(r["graph"] for r in rows.values() if r["transverse_eps1_sources"])
        missing = sorted(r["graph"] for r in rows.values() if not r["transverse_eps1_sources"])
        summary = {"transverse_eps1_anchored": len(anchored), "of": len(rows), "anchored_graphs": anchored, "without_independent_transverse_eps1": missing,
                   "sum_of_passing_eps1_shifts_abs": [math.fsum(r["largest_passing_eps1_shift_2B_M2_eps0"][i] or 0. for r in rows.values()) for i in (0, 1)],
                   "longitudinal_CA_ward_relative": extra["longitudinal_CA_ward_relative"][ev]}
        if missing:
            summary["remaining_constraint"] = ("epsilon^-1 and epsilon^0 from COLLIER per graph and the MadLoop sum; epsilon^1 only through the "
                                               "longitudinal C_A Ward combination and the native grid/contour/range variations")
        out[ev] = {"summary": summary, "words": rows}
    return out


def collier(campaign, external):
    """COLLIER per-graph residuals at eps^-1 and eps^0 propagated to both scales and measures."""
    out = {}
    for ev in a.CASE:
        ref = campaign[a.CASE[ev][0]]["scales"]
        lab = labels(ref)
        sc = ref[lab["mu_mt"]]
        tag = "archived" if ev == "archived" else "authors1tev"
        col = external["collier-qq.json"][tag]["per_word"]
        dj = {}
        for k in (-1, 0):
            terms = []
            for w, r in col.items():
                cur = complex(*sc["currents"][w][k + 4])
                a.require(abs(cur - complex(*r[str(k)]["native"])) < 1e-17, "COLLIER record does not refer to the released current")
                terms.append(cur - complex(*r[str(k)]["collier"]))
            dj[k] = a.csum(terms)
        mt = propagate(a.bubble(sc["s"], float(lab["mu_mt"])), dj)
        log = 2 * math.log(float(lab["mu2_1"]) / float(lab["mu_mt"]))
        low = a.shift(mt, log)
        rows = {}
        for label, values in (("mu_mt", mt), ("mu2_1", low)):
            rows[label] = {cv: {str(p): a.pair(a.convention(values, cv)[p]) for p in (-2, -1, 0)} for cv in ("raw", "exp")}
        out[ev] = {"summed_native_minus_COLLIER_one_loop": {str(k): a.pair(v) for k, v in dj.items()},
                   "propagated_2B_M2": rows,
                   "note": "eps^0 contains Pi0 dJ0 + Pi1 dJ-1 (and the scale logarithms); Pi-1 dJ1 is not constrained by COLLIER"}
    return out


def error_model(results, coll, indep):
    """Signed grid+contour, triangle-transported scale bound, refinements and propagated residuals."""
    out = {}
    for ev, rows in results["events"].items():
        ln = 2 * math.log(rows["mu2_1"]["mu_squared_GeV2"] / rows["mu_mt"]["mu_squared_GeV2"])
        shift_indep = indep[ev]["summary"]["sum_of_passing_eps1_shifts_abs"]
        out[ev] = {}
        for label in ("mu_mt", "mu2_1"):
            out[ev][label] = {}
            for cv in ("raw", "exp"):
                unc = rows[label]["schemes"][cv]["uncertainty_by_power"]
                top = rows["mu_mt"]["schemes"][cv]["uncertainty_by_power"]
                by_power = {}
                for p in a.POWERS:
                    t = unc[str(p)]
                    gpc = t["grid_plus_contour"]
                    if label == "mu_mt":
                        tri = list(gpc)
                    else:
                        tri = [math.fsum(top[str(i)]["grid_plus_contour"][c] * abs(ln) ** (p - i) / math.factorial(p - i) for i in a.POWERS if i <= p) for c in (0, 1)]
                    n52 = [abs(x) for x in t["N52_lambda6_minus_central"]]
                    rng = [abs(x) for x in t["range36_minus_central"]] if t["range36_minus_central"] else [0., 0.]
                    col = [abs(x) for x in coll[ev]["propagated_2B_M2"][label][cv][str(p)]] if p >= -2 else [0., 0.]
                    ind = list(shift_indep) if p == 0 else [0., 0.]
                    terms = {"signed_grid_plus_contour": gpc, "triangle_transported_from_mu_mt": tri, "N52_lambda6_displacement": n52,
                             "box_range_3p6_displacement": rng, "COLLIER_propagated": col, "independent_eps1_propagated": ind}
                    model = [max(v[c] for v in terms.values()) for c in (0, 1)]
                    ratio = [tri[c] / gpc[c] if gpc[c] > 0 else math.inf for c in (0, 1)]
                    by_power[str(p)] = {"terms": terms, "modelled_absolute_error": model,
                                        "triangle_over_signed": ratio,
                                        "correlated_scale_cancellation": [label == "mu2_1" and r > SCALE_FLAG for r in ratio],
                                        "dominant_term": [max(terms, key=lambda k: terms[k][c]) for c in (0, 1)]}
                out[ev][label][cv] = by_power
    return out


def cancellations(campaign, results):
    """Graph-wise and Laurent-block cancellation factors of the finite raw coefficient."""
    out = {}
    for ev in a.CASE:
        ref = campaign[a.CASE[ev][0]]["scales"]
        lab = labels(ref)
        out[ev] = {}
        for label, mu in lab.items():
            sc = ref[mu]
            row = results["events"][ev][label]
            pi = a.bubble(sc["s"], float(mu))
            total = complex(*row["schemes"]["raw"]["unit_nl_2B_M2"][4])
            graphs = [complex(*g["raw"][4]) for g in row["graphs"].values()]
            blocks = {"Pi-1 J+1 (C_F and C_F-C_A/2)": 0j, "Pi-1 J+1 (non-Abelian)": 0j, "Pi0 J0": 0j, "Pi+1 J-1": 0j}
            for g in sc["graphs"].values():
                j = ser(sc["currents"][g["word"]])
                nonab = abs(complex(*g["colour"]).imag) > 1
                blocks["Pi-1 J+1 (non-Abelian)" if nonab else "Pi-1 J+1 (C_F and C_F-C_A/2)"] += 2 * pi[-1] * j[1]
                blocks["Pi0 J0"] += 2 * pi[0] * j[0]
                blocks["Pi+1 J-1"] += 2 * pi[1] * j[-1]
            a.require(abs(sum(blocks.values()) - total) <= 1e-12 * sum(map(abs, blocks.values())), "Laurent blocks do not rebuild the finite coefficient")
            a.require(abs(a.csum(graphs) - total) <= 1e-15 * sum(map(abs, graphs)), "graphs do not rebuild the finite coefficient")
            out[ev][label] = {
                "finite_raw_2B_M2": a.pair(total),
                "laurent_blocks": {k: a.pair(v) for k, v in blocks.items()},
                "graphwise_factor": [math.fsum(abs(comp(z)[c]) for z in graphs) / abs(comp(total)[c]) for c in (0, 1)],
                "laurent_block_factor": [math.fsum(abs(comp(z)[c]) for z in blocks.values()) / abs(comp(total)[c]) for c in (0, 1)],
                "largest_graph_abs": [max(abs(comp(z)[c]) for z in graphs) for c in (0, 1)],
            }
    return out


def calculate(results):
    campaign = read(a.FIX / "production-and-refinements.json.gz")
    external = read(a.FIX / "external-controls.json.gz")
    extra = read(a.FIX / "independent-eps1.json.gz")
    ind = independent(campaign, external, extra, results)
    for ev, n in EXPECTED_TRANSVERSE.items():
        a.require(ind[ev]["summary"]["transverse_eps1_anchored"] == n, f"{ev}: independent transverse eps^1 coverage changed")
    coll = collier(campaign, external)
    model = error_model(results, coll, ind)
    for ev in model:
        for label in model[ev]:
            for cv in model[ev][label]:
                for p, row in model[ev][label][cv].items():
                    for c in (0, 1):
                        a.require(row["terms"]["COLLIER_propagated"][c] <= row["modelled_absolute_error"][c], "COLLIER residual outside model")
    return {"independent_eps1": ind, "COLLIER_propagation": coll, "error_model": model,
            "cancellation": cancellations(campaign, results),
            "constants": {"eps1_relative_acceptance": EPS1_RELATIVE, "scale_cancellation_flag_ratio": SCALE_FLAG}}
