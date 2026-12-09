"""Assemble results.json for the twelve q qbar -> t tbar H s-channel light-bubble partners.

Standard library only.  Inputs are the frozen producer runs shipped in fixtures/ (see provenance.json):

  fixtures/run-{archived,authors1tev}-one.json.gz    native, 12 graphs, both scales
  fixtures/run-{archived,authors1tev}-five.json.gz   native, 60 five-flavour copies, both scales
  fixtures/run-analytic.json.gz                      independent closed form (analytic.py)
  fixtures/run-controls-*.json.gz                    falsification controls (controls.py)
  fixtures/run-madloop-comparison.json.gz            MadLoop one-loop factor comparison
  fixtures/census-partners.json                      directed IDs, classes, five-flavour map

  python -B build.py            # writes results.json
  python -B build.py --check    # rebuilds in memory and compares with results.json (exit 1 on any change)
"""
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
ORDERS = [-4, -3, -2, -1, 0, 1]          # stored; physically required: -4..0
EVENTS = {
    "archived": {"label": "archived 500 GeV event (benchmarks/two-loop-complete-mixed-gg.json, point 'archived')"},
    "authors1tev": {"label": "authors' 1 TeV event (same fixture as the eleven-graph campaign)"},
}
SCALES = {"mu=mt": None, "mu2=1GeV2": 1.0}
CONVS = ("raw", "exp")
FLOOR_REL = 3e-15                       # review R1 asks >= 2e-15 (producer used 4e-16)
# block label of the graph -> group; groups -> independent selections
GROUP = {"Vq1-A": "incoming_vertex_abelian", "Vq1-NA": "incoming_vertex_nonabelian",
         "Bg": "gluon_bubble", "Bgh": "ghost_bubble"}
ANALYTIC_GROUP = {"incoming_vertex_abelian": "vertex_A", "incoming_vertex_nonabelian": "vertex_NA",
                  "gluon_bubble": "gluon_bubble", "ghost_bubble": "ghost_bubble"}
SELECTIONS = {
    "incoming_vertex_abelian": ["incoming_vertex_abelian"],
    "incoming_vertex_nonabelian": ["incoming_vertex_nonabelian"],
    "incoming_vertex_total": ["incoming_vertex_abelian", "incoming_vertex_nonabelian"],
    "gluon_bubble": ["gluon_bubble"],
    "ghost_bubble": ["ghost_bubble"],
    "gluon_plus_ghost_bubbles": ["gluon_bubble", "ghost_bubble"],
    "all_12": ["incoming_vertex_abelian", "incoming_vertex_nonabelian", "gluon_bubble", "ghost_bubble"],
}
FLAVOUR = {1: "d", 2: "u", 3: "s", 4: "c", 5: "b"}


def rd(p):
    p = Path(p)
    return json.load(gzip.open(p, "rt")) if p.suffix == ".gz" else json.loads(p.read_text())


def vec(d, conv):
    return [complex(a, b) for a, b in zip(d[f"two_re_{conv}"], d[f"two_im_{conv}"])]


def split(z):
    return {"2Re": [x.real for x in z], "2Im": [x.imag for x in z]}


def add(*vs):
    return [sum(c) for c in zip(*vs)]


def scale_key(doc, mu2):
    for k, v in doc.items():
        if abs(v["mu2_GeV2"] - mu2) <= 1e-9 * mu2:
            return k
    raise KeyError(mu2)


def delta(nat, ana):
    """Per-order uncertainty max(|native - closed form|, floor), separately for 2Re and 2Im.

    floor = 3e-15 x max_{n=-3..0} |closed form_n| (physical orders only; review item R1/R2: the binary64 Born
    overlaps of both routes carry ~1.2e-15 relative error, which |native - closed form| cannot see).  The stored
    eps^1 uses the same rule with its own magnitude included."""
    phys = FLOOR_REL * max(abs(x) for x in ana[1:5])
    fl = [phys] * 5 + [FLOOR_REL * max(abs(x) for x in ana)]
    return {"2Re": [max(abs((n - a).real), f) for n, a, f in zip(nat, ana, fl)],
            "2Im": [max(abs((n - a).imag), f) for n, a, f in zip(nat, ana, fl)]}


def build():
    cen = rd(FIX / "census-partners.json")
    an = rd(FIX / "run-analytic.json.gz")
    one = {x["id"]: x for x in cen["bridge_bubble_one"]}
    p12 = cen["partners_one"]
    out = {
        "schema": "pp-tth/qqbar-bridge-partners/results/1",
        "observable": ("2 sum_{h,c} B^* M2 per unit n_l (one massless flavour in the s-channel light bubble), "
                       "unaveraged over the 16 HV helicities and explicit SU(3) colours, GeV^-2"),
        "conventions": {
            "couplings": "g_s = |g_Htt| = 1",
            "scheme": "HV (4-d external states), Feynman gauge, +i0, bare (no counterterms, no LSZ)",
            "raw": "loop measure (i/16 pi^2)(mu^2)^eps d^Dk/(i pi^{D/2}) per loop",
            "exp": "raw x exp(2 gamma_E eps) (per two loops); the (4 pi)^eps factor is dropped",
            "born": "B = q qbar colour-octet tree (two diagrams: Higgs next to t, Higgs next to tbar)",
            "orders": ORDERS,
            "orders_physical": [-4, -3, -2, -1, 0],
            "eps1_status": "eps^1 is stored for completeness; it is not needed for the bare eps^0 coefficient",
        },
        "events": {},
        "graphs": {},
        "values": {},
    }
    # ------------------------------------------------------------- graph inventory and five-flavour map
    for gid in p12:
        x = one[gid]
        spine = x["spine"]
        kd = [b for b in spine if b in GROUP][0]
        grp = GROUP[kd]
        copies = cen["partners_five_by_parent"][gid]
        out["graphs"][gid] = {
            "native_name_one_flavour": x["name"],
            "group": grp,
            "incoming_vertex_selection": {"incoming_vertex_abelian": "abelian", "incoming_vertex_nonabelian": "non_abelian"}.get(grp),
            "s_channel_bubble_selection": {"gluon_bubble": "gluon", "ghost_bubble": "ghost"}.get(grp),
            "class": x["class"],
            "spine": spine,
            "weight": x["weight"],
            "born_diagram": "H next to t" if spine[-1].endswith("@t") else "H next to tbar",
            "s_channel_only": x["s_channel_only"],
            "five_flavour_copies": [{"flavour_pdg": f, "flavour": FLAVOUR[f], "id": cid, "native_name_five_flavour": nm}
                                    for f, cid, nm in copies],
        }
    # ------------------------------------------------------------- values
    for ev in EVENTS:
        n1 = rd(FIX / f"run-{ev}-one.json.gz")
        n5 = rd(FIX / f"run-{ev}-five.json.gz")
        ctl = rd(FIX / f"run-controls-{ev}.json.gz")
        aev = an["events"][ev]
        e = n1["event"]
        out["events"][ev] = {"label": EVENTS[ev]["label"], "mt_GeV": e["mt_GeV"], "mh_GeV": e["mh_GeV"],
                             "momenta_GeV": e["momenta_GeV"], "s_GeV2": aev["s_GeV2"],
                             "controls_all_pass": ctl["all_pass"],
                             "controls": {"native": ctl["native"], "analytic": ctl["analytic"]}}
        for slab, mu2 in SCALES.items():
            mu2 = e["mt_GeV"] ** 2 if mu2 is None else mu2
            s1 = n1["scales"][scale_key(n1["scales"], mu2)]
            s5 = n5["scales"][scale_key(n5["scales"], mu2)]
            sa = aev["scales"][scale_key(aev["scales"], mu2)]
            born_traces = sum(complex(*x) for x in aev["born_overlap"])
            blk = {"mu2_GeV2": mu2,
                   "born_colour_summed_GeV-2": s1["born_colour_summed"],
                   "born_overlap_per_diagram_native": s1["born_overlap_per_diagram"],
                   "born_overlap_per_diagram_traces": aev["born_overlap"],
                   "born_rel_diff_native_vs_traces": abs(s1["born_colour_summed"] - aev["born_sum"]) / aev["born_sum"]}
            for conv in CONVS:
                gnat = {gid: vec(s1["graphs"][gid], conv) for gid in p12}
                gana = {}
                for gid in p12:
                    a = sa["graphs"][one[gid]["name"]]
                    if conv == "raw":
                        gana[gid] = [complex(r, i) for r, i in zip(a["two_re_raw"], a["two_im_raw"])]
                grp_nat = {g: add(*[gnat[i] for i in p12 if out["graphs"][i]["group"] == g]) for g in ANALYTIC_GROUP}
                grp_ana = {g: vec(sa["groups"][ANALYTIC_GROUP[g]], conv) for g in ANALYTIC_GROUP}
                sel = {}
                for name, gs in SELECTIONS.items():
                    nat = add(*[grp_nat[g] for g in gs])
                    ana = add(*[grp_ana[g] for g in gs])
                    sel[name] = {"central": split(nat), "analytic": split(ana), "delta": delta(nat, ana),
                                 "graphs": sorted(i for i in p12 if out["graphs"][i]["group"] in gs)}
                tot_nat, tot_ana = vec(s1["total"], conv), vec(sa["total"], conv)
                t5 = vec(s5["total"], conv)
                blk[conv] = {
                    "total": {"central": split(tot_nat), "analytic": split(tot_ana), "delta": delta(tot_nat, tot_ana),
                              "abs_native_minus_analytic": {"2Re": [abs((n - a).real) for n, a in zip(tot_nat, tot_ana)],
                                                            "2Im": [abs((n - a).imag) for n, a in zip(tot_nat, tot_ana)]}},
                    "selections": sel,
                    "graphs": {gid: split(gnat[gid]) for gid in p12},
                    "five_flavour_total": split(t5),
                    "five_flavour_total_minus_5x_one_maxabs_physical_orders": max(abs(a - 5 * b) for a, b in zip(t5[:5], tot_nat[:5])),
                }
                if conv == "raw":
                    blk["raw"]["graphs_analytic"] = {gid: split(gana[gid]) for gid in p12}
                    blk["raw"]["graph_max_rel_native_minus_analytic"] = {
                        gid: max(abs(n - a) for n, a in zip(gnat[gid][1:5], gana[gid][1:5])) / max(abs(a) for a in gana[gid][1:5])
                        for gid in p12}
            # five-flavour copies vs parents
            spread = 0.0
            for gid in p12:
                ref = vec(s1["graphs"][gid], "raw")
                for c in out["graphs"][gid]["five_flavour_copies"]:
                    spread = max(spread, max(abs(a - b) for a, b in zip(vec(s5["graphs"][c["id"]], "raw"), ref)))
            blk["five_flavour_max_copy_minus_parent_raw"] = spread
            blk["five_flavour_graphs_evaluated"] = len(s5["graphs"])
            # eps^0 decomposition by the order of the light bubble Pi_q (analytic factor series, raw)
            sf = sa["single_factors_laurent"]
            dec = {}
            for key, mult, name in (("F_A", 1, "incoming_vertex_abelian"), ("F_NA", 1, "incoming_vertex_nonabelian"),
                                    ("pi_gl", 2, "gluon_bubble"), ("pi_gh", 2, "ghost_bubble")):
                # the Born overlap of the factorised graphs is that of the full Born (each factor multiplies one
                # Born diagram, and the two diagrams of a group carry the same factor)
                terms = {}
                for i in (-1, 0, 1, 2):
                    j = -i
                    if str(j) in sf[key]:
                        v = 2 * mult * complex(*sf["pi_q"][str(i)]) * complex(*sf[key][str(j)]) * born_traces
                        terms[f"Pi_q[{i}] x X[{j}]"] = {"2Re": v.real, "2Im": v.imag}
                dec[name] = terms
            dec["all_12"] = {k: {c: sum(dec[g][k][c] for g in ANALYTIC_GROUP if k in dec[g]) for c in ("2Re", "2Im")}
                             for k in dec["incoming_vertex_abelian"]}
            blk["eps0_decomposition_raw"] = dec
            blk["positive_order_term_raw"] = {
                "definition": "Pi_q[-1] x X[+1]: UV pole of the light bubble times the eps^1 part of the other one-loop factor",
                "2Re": dec["all_12"]["Pi_q[-1] x X[1]"]["2Re"], "2Im": dec["all_12"]["Pi_q[-1] x X[1]"]["2Im"],
                "fraction_of_eps0_2Re": dec["all_12"]["Pi_q[-1] x X[1]"]["2Re"] / blk["raw"]["total"]["central"]["2Re"][4],
                "fraction_of_eps0_2Im": dec["all_12"]["Pi_q[-1] x X[1]"]["2Im"] / blk["raw"]["total"]["central"]["2Im"][4],
            }
            bb = s1.get("bubble_blocks") or {}
            blk["bubble_transversality"] = {k: {kk: vv for kk, vv in v.items() if kk not in ("A", "B", "factors")}
                                            for k, v in bb.items()}
            blk["native_seconds_graphwise"] = {"one_flavour": s1["seconds"]["graphwise_wall"],
                                               "five_flavour": s5["seconds"]["graphwise_wall"]}
            out["values"][f"{ev}|{slab}"] = blk
    # independent 60-digit oracle of the Neon review (totals, eps^-3..eps^0)
    orc = rd(FIX / "review-oracle60.json")
    cov = {}
    worst = 0.0
    for key, o in orc["oracle60"].items():
        ev, slab, conv = key.split("|")
        t = out["values"][f"{ev}|{slab}"][conv]["total"]
        rows = {}
        for k, (re_, im_) in o.items():
            i = ORDERS.index(int(k.replace("eps^", "")))
            dr, di = abs(t["central"]["2Re"][i] - re_), abs(t["central"]["2Im"][i] - im_)
            rows[k] = {"abs_native_minus_oracle60": [dr, di], "delta": [t["delta"]["2Re"][i], t["delta"]["2Im"][i]],
                       "within_delta": dr <= t["delta"]["2Re"][i] and di <= t["delta"]["2Im"][i]}
            sc = max(abs(complex(*v)) for v in o.values())
            worst = max(worst, abs(complex(t["central"]["2Re"][i] - re_, t["central"]["2Im"][i] - im_)) / sc)
        cov[key] = rows
    # per-order error budget with distinct terms (review R1/R2); delta is the stated uncertainty, the input terms
    # are NOT included because the events are defined by their stored binary64 four-vectors
    for key, o in orc["oracle60"].items():
        ev, slab, conv = key.split("|")
        t = out["values"][f"{ev}|{slab}"][conv]["total"]
        bud = {}
        for k in o:
            i = ORDERS.index(int(k.replace("eps^", "")))
            bud[k] = {"native_minus_closed_form": [t["abs_native_minus_analytic"]["2Re"][i], t["abs_native_minus_analytic"]["2Im"][i]],
                      "native_minus_oracle60": cov[key][k]["abs_native_minus_oracle60"],
                      "half_ulp_binary64": orc["half_ulp_binary64"][key][k],
                      "binary64_born_overlap": orc["born_float64_err_native"][key][k],
                      "floor_3e-15": FLOOR_REL * max(abs(complex(a, b)) for a, b in zip(t["analytic"]["2Re"][1:5], t["analytic"]["2Im"][1:5])),
                      "delta": [t["delta"]["2Re"][i], t["delta"]["2Im"][i]]}
        out["values"][f"{ev}|{slab}"][conv]["error_budget"] = bud
    ins = orc["input_sensitivities_absolute_GeV-2"]
    out["input_sensitivity_not_in_delta"] = {
        "convention": "events are their stored binary64 four-vectors and masses (as for the eleven); these shifts "
                      "measure alternative readings of the same events and are not part of delta",
        "archived_mu=mt_raw": ins["archived"], "authors1tev_mu=mt_raw": ins["authors1tev"]}
    out["review_oracle60_coverage"] = {"source": orc["source"], "source_sha256": orc["source_sha256"],
                                       "max_rel_native_vs_oracle60_all_blocks": worst, "blocks": cov,
                                       "all_within_delta": all(r["within_delta"] for b in cov.values() for r in b.values())}
    acc = 0.0
    for key, blk in out["values"].items():
        for conv in CONVS:
            t = blk[conv]["total"]
            nat, ana = [complex(*z) for z in zip(t["central"]["2Re"], t["central"]["2Im"])], [complex(*z) for z in zip(t["analytic"]["2Re"], t["analytic"]["2Im"])]
            acc = max(acc, max(abs(n - a) for n, a in zip(nat[1:5], ana[1:5])) / max(abs(a) for a in ana[1:5]))
    out["native_vs_closed_form_max_rel_all_8_blocks"] = acc
    # Feynman-gauge Z3 pole coefficients from the closed-form bubble series (16 pi^2 x eps^-1 coefficient)
    sfl = an["events"]["archived"]["scales"]
    sf = sfl[scale_key(sfl, 1.0)]["single_factors_laurent"]
    z3 = {n: 16 * 3.141592653589793 ** 2 * complex(*sf[k]["-1"]).real for n, k in (("gluon", "pi_gl"), ("ghost", "pi_gh"), ("quark", "pi_q"))}
    out["external_checks"] = {
        "madloop": rd(FIX / "run-madloop-comparison.json.gz"),
        "literature_form_factor_GHM2005": an["literature_form_factor"],
        "z3_feynman_gauge_poles": {**z3, "expected": {"gluon": 19 / 4, "ghost": 1 / 4, "quark": -2 / 3},
                                   "note": "16 pi^2 x eps^-1 coefficient of the closed-form pi_gl, pi_gh, pi_q series at mu^2 = 1 GeV^2 "
                                           "(review R5b: analytic.py's own z3_poles field is hard-coded and is not used)"},
    }
    return out


def dumps(doc):
    return json.dumps(doc, indent=1, allow_nan=False) + "\n"


def main(argv):
    doc = build()
    target = HERE / "results.json"
    if "--check" in argv:
        same = target.read_text() == dumps(doc)
        print("results.json rebuild:", "identical" if same else "DIFFERS")
        return 0 if same else 1
    target.write_text(dumps(doc))
    print("wrote", target.name)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
