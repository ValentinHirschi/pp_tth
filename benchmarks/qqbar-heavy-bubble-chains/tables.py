"""Markdown tables of README.md, generated from results.json and controls.json only.  Standard library.

  python -B tables.py --write     fill the tables between the table:NAME and /table:NAME comment markers
  (verify.py regenerates them and requires README.md to contain exactly these tables)
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BLOCKS = [("archived_mu_mt", "500 GeV, μ = mₜ"), ("archived_mu2_1", "500 GeV, μ² = 1 GeV²"),
          ("authors_mu_mt", "1 TeV, μ = mₜ"), ("authors_mu2_1", "1 TeV, μ² = 1 GeV²")]
ORDER = {-4: "ε⁻⁴", -3: "ε⁻³", -2: "ε⁻²", -1: "ε⁻¹", 0: "ε⁰", 1: "ε¹"}


def f(x, n=10):
    return ("%+." + str(n) + "e") % x


def e(x, n=2):
    return ("%." + str(n) + "e") % x


def val(x, scale):
    """a coefficient; round-off of an analytic zero (|x| < 1e-15 of the largest coefficient) is shown as ≈ 0"""
    return "≈ 0" if abs(x) < 1e-15 * scale else f(x)


def table(head, rows, align=None):
    align = align or (["---"] + ["---:"] * (len(head) - 1))
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(align) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out)


def t_headline(d):
    rows = []
    for b, lab in BLOCKS:
        for m in ("raw", "exp"):
            a = d["selections"][b]["a_top_current_11"]
            bb = d["selections"][b]["b_partners_12"]
            al = d["selections"][b]["all_23"]
            rows.append(["%s, %s" % (lab, m),
                         "%s ± %s" % (f(a[m][4][0]), e(a["allowance"][m][4][0])), "%s ± %s" % (f(a[m][4][1]), e(a["allowance"][m][4][1])),
                         "%s ± %s" % (f(bb[m][4][0]), e(bb["delta"][m][4][0])), "%s ± %s" % (f(bb[m][4][1]), e(bb["delta"][m][4][1])),
                         "%s ± %s" % (f(al[m][4][0]), e(al["allowance"][m][4][0])), "%s ± %s" % (f(al[m][4][1]), e(al["allowance"][m][4][1]))])
    return table(["block, measure", "(a) 11: 2Re ε⁰", "(a) 11: 2Im ε⁰", "(b) 12: 2Re ε⁰", "(b) 12: 2Im ε⁰", "all 23: 2Re ε⁰", "all 23: 2Im ε⁰"], rows)


def t_orders(d, b):
    s = d["selections"][b]
    a, bb = s["a_top_current_11"], s["b_partners_12"]
    sa = max(abs(x) for p in a["raw"] + a["exp"] for x in p)
    sb = max(abs(x) for p in bb["raw"] + bb["exp"] for x in p)
    rows = []
    for k, o in enumerate(range(-4, 2)):
        r = [ORDER[o]]
        for m in ("raw", "exp"):
            if o <= 0:
                r += [val(a[m][k][0], sa), val(a[m][k][1], sa)]
            else:
                r += ["withheld", "withheld"]
            r += [val(bb[m][k][0], sb), val(bb[m][k][1], sb)]
        rows.append(r)
    return table(["order", "(a) raw 2Re", "(a) raw 2Im", "(b) raw 2Re", "(b) raw 2Im", "(a) exp 2Re", "(a) exp 2Im", "(b) exp 2Re", "(b) exp 2Im"], rows)


def t_allowance(d):
    rows = []
    rv = d["review"]["class_a_ratio_route_max_rel_eps_m4_to_0"]
    for b, lab in BLOCKS:
        for m in ("raw", "exp"):
            em = d["class_a_error_model"][b][m]["0"]
            a = d["selections"][b]["a_top_current_11"]
            rows.append(["%s, %s" % (lab, m), "%s / %s" % (e(em["modelled_absolute_error"][0]), e(em["modelled_absolute_error"][1])),
                         "%s / %s" % (e(em["producer_quoted"][0]), e(em["producer_quoted"][1])),
                         "%s / %s" % (em["dominant_term"][0].replace("_", " "), em["dominant_term"][1].replace("_", " ")),
                         "%s / %s" % (e(a["route_B_minus_A_abs_eps0_raw"][0]), e(a["route_B_minus_A_abs_eps0_raw"][1])) if m == "raw" else "—",
                         e(rv[b][m])])
    return table(["block, measure", "allowance 2Re / 2Im (corrected)", "producer quoted (×½)", "dominant term", "route A − route B, abs., raw (this package)",
                  "review ratio route, max rel. per graph ε⁻⁴…ε⁰"], rows)


def t_terms(d):
    rows = []
    names = ["signed_grid_plus_contour", "N52_lambda6_displacement", "box_range_3p6_displacement",
             "light_COLLIER_and_independent_eps1_through_R", "route_A_minus_N44_route_B", "triangle_transported_from_mu_mt"]
    for b, lab in BLOCKS:
        t = d["class_a_error_model"][b]["raw"]["0"]["terms"]
        rows.append([lab] + ["%s / %s" % (e(t[n][0]), e(t[n][1])) if n in t else "—" for n in names])
    return table(["raw ε⁰ (2Re / 2Im)", "grid + contour", "N52 λ6", "box range 3.6", "light COLLIER + indep. ε¹ through R", "route A − N44 route B",
                  "triangle from μ = mₜ"], rows)


def t_selections(d):
    rows = []
    nm = [("b_incoming_vertex_abelian", "incoming vertex, Abelian (Vq1-A)"), ("b_incoming_vertex_nonabelian", "incoming vertex, g g g (Vq1-NA)"),
          ("b_gluon_plus_ghost_bubbles", "gluon + ghost bubble chains (use only together)"), ("b_partners_12", "all 12 (b)"),
          ("a_top_current_11", "open-top current (a), 11"), ("all_23", "all 23")]
    for key, lab in nm:
        r = [lab, str(d["selections"]["archived_mu_mt"][key]["graphs"])]
        for b in ("archived_mu_mt", "authors_mu_mt"):
            s = d["selections"][b][key]
            r += [f(s["raw"][4][0], 6), f(s["raw"][4][1], 6)]
        rows.append(r)
    return table(["selection", "graphs", "500 GeV 2Re", "500 GeV 2Im", "1 TeV 2Re", "1 TeV 2Im"], rows)


def t_graphs(d, b):
    rows = []
    gs = sorted(d["graphs"].items(), key=lambda kv: (kv[1]["class"], kv[1]["name"]))
    for gid, g in gs:
        vv = g["values"][b]
        if g["class"] == "a":
            unc = "%s / %s" % (e(vv["allowance"]["raw"][4][0]), e(vv["allowance"]["raw"][4][1]))
            what = "`%s`" % g["top_word"]
        else:
            unc = "binary64"
            what = g["born_diagram"]
        rows.append(["`%s`" % gid, g["name"], g["light_sibling_name"], g["group"].replace("_", " "), what,
                     f(vv["raw"][2][0], 6), f(vv["raw"][4][0], 6), f(vv["raw"][4][1], 6), unc, e(vv["route_B_minus_A_rel"])])
    return table(["directed ID", "heavy", "light sibling", "group", "top word / Born diagram", "2Re ε⁻²", "2Re ε⁰", "2Im ε⁰",
                  "allowance ε⁰ (2Re / 2Im)", "route B − A, rel."], rows,
                 ["---", "---", "---", "---", "---", "---:", "---:", "---:", "---:", "---:"])


def t_softbox(d):
    rows = []
    for sc, lab in (("mu_mt", "μ = mₜ"), ("mu2_1", "μ² = 1 GeV²")):
        for m in ("raw", "exp"):
            x = d["soft_box_1TeV"]["blocks"][sc][m]
            rows.append(["%s, %s" % (lab, m), "%s / %s" % (f(x["heavy_shift_eps0_2Re_2Im"][0], 2), f(x["heavy_shift_eps0_2Re_2Im"][1], 2)),
                         "%s / %s" % (f(x["light_shift_eps0_2Re_2Im"][0], 2), f(x["light_shift_eps0_2Re_2Im"][1], 2)),
                         "%s / %s" % (e(x["corrected_allowance_eps0"][0]), e(x["corrected_allowance_eps0"][1])),
                         "%.3f / %.3f" % tuple(x["ratio_heavy_shift_to_allowance"])])
    return table(["1 TeV, scale, measure", "heavy shift 2Re / 2Im (Π_t)", "light shift (Π_l, = public check)", "corrected allowance", "ratio"], rows)


def t_native(d):
    rows = []
    for key in sorted(d["native_crosscheck"]["runs"]):
        x = d["native_crosscheck"]["runs"][key]
        part, ev, fx = key.split("-")
        mo = x["max_rel_by_order"]
        rows.append([part, {"archived": "500 GeV", "authors": "1 TeV"}[ev], "corrected" if fx == "causal" else "public sectors.py",
                     str(x["compared"]), e(x["max_rel"])] + [e(mo[str(o)]) if str(o) in mo else "—" for o in (-2, -1, 0, 1)]
                    + [str(x["affected_nodes"]) if x["affected_nodes"] is not None else "—", "%.1f" % x["wall_s"]])
    return table(["class", "event", "logarithm", "values", "max rel.", "ε⁻²", "ε⁻¹", "ε⁰", "ε¹", "nodes with Re Q < 0, Im Q ≥ 0", "wall (s)"], rows)


def t_checks(d):
    rows = []
    for k, c in d["checks"].items():
        meas = c["measured"]
        ms = e(meas) if isinstance(meas, float) else (", ".join("%s %s" % (kk.replace("_", " "), e(vv)) for kk, vv in meas.items())
                                                    if isinstance(meas, dict) else (" – ".join(e(x, 10) for x in meas) if isinstance(meas, list) else str(meas)))
        th = c["threshold"]
        ts = e(th) if isinstance(th, float) else (" – ".join("%.8f" % x for x in th) if isinstance(th, list) else str(th))
        rows.append(["`%s`" % k, str(c["compared"]), ms, ts, "pass" if c["pass"] else "**FAIL**", c["statement"]])
    return table(["check", "values compared", "measured", "threshold", "result", "what it compares"], rows,
                 ["---", "---:", "---", "---", "---", "---"])


def t_controls(ctl):
    rows = []
    for c in ctl["controls"]:
        rows.append(["`%s`" % c["name"], c["mutation"], ", ".join("`%s`" % t for t in c["must_fail"]),
                     "; ".join("%s: %s" % (t, c["observed"][t]) for t in c["must_fail"]), "fails as stated" if c["fails_as_stated"] else "**did not fail**"])
    return table(["control", "mutation", "must fail", "observed", "result"], rows, ["---", "---", "---", "---", "---"])


def t_transport(d):
    st = d["scale_transport"]
    rows = [["12 class (b) graphs, both events, raw and exp, ε⁻⁴…ε¹", e(st["class_b_max_rel"])],
            ["class (a): 11 graphs at 500 GeV and 9 at 1 TeV, ε⁻⁴…ε⁰", e(st["class_a_9_plus_11_max_rel"])],
            ["class (a): D613 (sibling D125) at 1 TeV", e(st["per_graph_1TeV_soft_boxes"]["D613"])],
            ["class (a): D621 (sibling D126) at 1 TeV", e(st["per_graph_1TeV_soft_boxes"]["D621"])],
            ["public light D125 at 1 TeV: ε⁻² at μ = mₜ minus μ² = 1 (relative)", e(st["public_light_eps-2"]["D125"]["relative"])],
            ["public light D126 at 1 TeV: same", e(st["public_light_eps-2"]["D126"]["relative"])],
            ["the other public light graphs (both events): same", e(st["light_eps-2_other_graphs_max_rel"])]]
    return table(["scale transport μ = mₜ → μ² = 1 GeV² (decimal arithmetic on the stored values)", "max relative residual"], rows, ["---", "---:"])


def make(d, ctl):
    t = {"headline": t_headline(d), "allowance": t_allowance(d), "terms": t_terms(d), "selections": t_selections(d),
         "graphs-500": t_graphs(d, "archived_mu_mt"), "graphs-1000": t_graphs(d, "authors_mu_mt"), "softbox": t_softbox(d),
         "native": t_native(d), "transport": t_transport(d), "checks": t_checks(d), "controls": t_controls(ctl)}
    for b, _ in BLOCKS:
        t["orders-" + b] = t_orders(d, b)
    return t


MARK = re.compile(r"(<!-- table:([a-z0-9_\-]+) -->\n)(.*?)(<!-- /table:\2 -->)", re.S)


def fill(text, tabs):
    seen = []

    def sub(m):
        seen.append(m.group(2))
        return m.group(1) + tabs[m.group(2)] + "\n" + m.group(4)
    out = MARK.sub(sub, text)
    return out, seen


if __name__ == "__main__":
    d = json.loads((HERE / "results.json").read_text())
    ctl = json.loads((HERE / "controls.json").read_text())
    tabs = make(d, ctl)
    rd = (HERE / "README.md").read_text()
    new, seen = fill(rd, tabs)
    missing = sorted(set(tabs) - set(seen))
    if "--write" in sys.argv:
        (HERE / "README.md").write_text(new)
    print("tables:", len(seen), "missing markers:", missing, "changed:", new != rd)
