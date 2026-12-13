#!/usr/bin/env python3
"""Offline verifier for benchmarks/massless-bubble-insertions-final12-gg8-qqbar4/ (standard library only).

    python3 -B verify.py                      # auto-detects the repository around the package (published-host checks)
    python3 -B verify.py --standalone         # package files only, no prior packages
    python3 -B verify.py --with-priors DIR    # DIR holds benchmarks/<prior packages> (a repository root)
    python3 -B verify.py --negative-controls  # also run the tamper/corruption controls (each must exit nonzero)

Checks MANIFEST.sha256; the 12 target graphs (keys, cells, hosts, dispositions, per-graph labels); a byte-for-byte
rebuild of the certified producer table (every central value, u_abs_35d, u_abs and entry unchanged) and the pinned
calibration host values; the exact post-serialization squared-magnitude zero floor on all 2,880 zero orders; outward
binary64 u_abs on all 5,184 orders (printed and exact); exact c_d colour zeros and the separate eps^1 labels (864);
the 4 serialized identities (total = metric + long, full = sum of components, exact chart transport eps^-4..eps^1,
partner Ward ratio r(eps) = (-15 + 9 eps)/(2(1 - eps))) to 1e-26; the 7 required release labels verbatim in
results.json and README.md; the dashboard arithmetic; privacy (no bare scheme abbreviation, no local paths).
With the prior packages present it re-derives the host-vs-published discrepancies A_rel (kinematic allowance) from
the published host packages and re-runs the relation-on-public cross-check. Writes nothing unless --summary-json.
"""
import argparse
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 100
HERE = Path(__file__).resolve().parent
PKG = "massless-bubble-insertions-final12-gg8-qqbar4"
FILES = ("README.md", "results.json", "verify.py")
EVENTS = ("archived500", "authors1tev")
ORDERS = (-4, -3, -2, -1, 0, 1)
CHARTS = ("raw|mu2=1", "exp|mu2=1", "raw|mu=mt", "exp|mu=mt")
PUBCHART = {"raw|mu2=1": "raw_mu2=1", "exp|mu2=1": "exp_mu2=1", "raw|mu=mt": "raw_mu=mt", "exp|mu=mt": "exp_mu=mt"}
PARTS = ("metric", "long", "total")
GLUON_COMPS = ("c_AB", "c_BA", "c_d", "full")
PUBCOMP = {"full_colour": "full"}  # qqbar component name in the table -> host/published component name
# display name: (stable_id, cell, host, family, bubble)
TARGETS = {
    "D0249": ("1ce4d850af29264ac0f7656bd7de3e79", "gg-two_loop_born-0", "D0141", "F1", "ghost loop"),
    "D0250": ("c4c279b291bf09062b49ad7c2e5971b9", "gg-two_loop_born-0", "D0140", "F2", "ghost loop"),
    "D0319": ("01c1e1ea70f7af2d4067b565e56f1418", "gg-two_loop_born-0", "D0431", "F3", "ghost loop"),
    "D0320": ("636b5add67c138bd5834ca55ef6fef60", "gg-two_loop_born-0", "D0432", "F4", "ghost loop"),
    "D0520": ("2609e3a3cc7427f6dec93c2df299a4a9", "gg-two_loop_born-0", "D0140", "F2", "gluon loop"),
    "D0521": ("1c3fe67aec39871a2bfd6455c11e96d9", "gg-two_loop_born-0", "D0141", "F1", "gluon loop"),
    "D0703": ("57ccf34158ca719df0a82f0d95a0d600", "gg-two_loop_born-0", "D0431", "F3", "gluon loop"),
    "D0704": ("0137a0e92db403ed5bf89548322655a8", "gg-two_loop_born-0", "D0432", "F4", "gluon loop"),
    "D035": ("90117c41b7a903e85ac06eca6bdd080b", "qqbar-two_loop_born-0", "D041", "F1", "ghost loop"),
    "D036": ("a31b384bcca67e28cea4f35b779426f3", "qqbar-two_loop_born-0", "D040", "F2", "ghost loop"),
    "D104": ("360cd10d895aded0ef72ca8cafa497ab", "qqbar-two_loop_born-0", "D040", "F2", "gluon loop"),
    "D105": ("d38cfe6f011ff3ec7147ddea7cabb92b", "qqbar-two_loop_born-0", "D041", "F1", "gluon loop"),
}
HOSTS = {"D0141": "ec79cb24f749d692fcdeb122a6cf3c69", "D0140": "1068e6cf867611fa187b103aa0ec7909",
         "D0431": "46292b812a3fce8b5a9b3c601f152f4e", "D0432": "f10370996c99ce337ad58cb5a0a86c46",
         "D041": "56a279035d7a6d6e2c4db4e560260ee5", "D040": "abee8f5975eabd9c2559adc3b37a0e43"}
# Certified producer table (Claude Opus 5.5), certified PASS-WITH-FINDINGS by the independent review (Gemini 4 Neon).
PINS = {
    "certified_table_file_sha256": "3bc0316b957d7a68c14591b01f97f3b3e04aeef21e5a6738d0c57a8aef008b25",
    "certified_table_content_sha256": "281c972f910a514a841e662d42ba6ab9100ab34c2e6119956ef855a229c84453",
    "producer_checks_content_sha256": "6ea521784736aebd7fa08d0adfbbe6a0a92421072df55e7d6c09fabb69949cae",
    "calibration_hosts_canonical_sha256": "4c12185c4760c73f90a38d661066809b6982e50bbd93192f1b06a1101cab41bf",
    "producer_milestone_content_sha256": "10c43d3e6b02c514bc38d1262220e673c0fc5ccf44d2cb9504174f06502348d2",
    "independent_review_content_sha256": "405ec2b33d15f3de3a0ebe182e5cc86b6942b5f7891f6ae02327dbf7e2ad9b3f",
}
PRIOR_PINS = {
    "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json":
        "a42d4b24a239fd1c106bc7ae52aa437b44355d8a61026f7b501959fd1fbdadee",
    "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json":
        "21fe0c3ff7518dd24aee4b6fc2dba7c1bc9a53fb9ab0d09caa2d2785974f7c59",
}
SCHEME = "'t Hooft-Veltman"
LABEL_KEYS = ("post_prereg_3x_host_discrepancy_allowance", "authors1tev_kinematic_root_cause_finding", "f1_f2_zero_order_residues",
              "gg_full_sum_of_components_foldin", "separate_eps1_beyond_science_orders", "feynman_gauge_no_individual_totals",
              "post_prereg_g3_step_and_f34_soft_factor")
# The 7 required release labels of the independent review, verbatim (sha256 of each text).
LABEL_SHA = {
    "post_prereg_3x_host_discrepancy_allowance": "2305d22ee13329424b64af172a676294b3156ef582834cc055811b53b697d216",
    "authors1tev_kinematic_root_cause_finding": "61a8ebce4c764786d020bd9ca328741e25e2f970ee713a9e2116bf09d8bc9a4d",
    "f1_f2_zero_order_residues": "78602339899c145a23e0a5813f513304654bccff4b94991c13c751349ad710c2",
    "gg_full_sum_of_components_foldin": "96db366eeb613d68e978bb2e1b802a41109ae6bb0b1d52229d72d067eb9d9b47",
    "separate_eps1_beyond_science_orders": "99a224f3cc27a823be2108afa71cf761c63f52f52146cb6bdfb18363a0d029af",
    "feynman_gauge_no_individual_totals": "e9f91241778e09778023d17146074db4201ad51ae2920c811a8ee0a8d3f6b7e2",
    "post_prereg_g3_step_and_f34_soft_factor": "411120864f6aef5414f82bced5ebd38d574a77aa7a76ae7cbbb8d30beee03616",
}
# Per-graph label mapping of the independent review.
L_ALL = ("post_prereg_3x_host_discrepancy_allowance", "separate_eps1_beyond_science_orders", "feynman_gauge_no_individual_totals")
GRAPH_LABELS = {
    n: set(L_ALL)
    | ({"gg_full_sum_of_components_foldin"} if t[1].startswith("gg") else set())
    | ({"f1_f2_zero_order_residues"} if t[3] in ("F1", "F2") else {"post_prereg_g3_step_and_f34_soft_factor"})
    | ({"authors1tev_kinematic_root_cause_finding"} if t[2] in ("D0140", "D040", "D041") else set())
    for n, t in TARGETS.items()
}
MT2 = {"archived500": Decimal(3003289) / Decimal(100), "authors1tev": Decimal(30625)}
GATE = Decimal("1e-26")
COUNTS = {"orders": 5184, "nonzero": 2304, "zero": 2880, "eps1": 864}


class Fail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Fail(msg)


def sha256(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")


def content_sha(doc):
    return sha256(canon({k: v for k, v in doc.items() if k not in ("content_sha256", "content_sha256_rule")}))


def euler_gamma():
    """Brent-McMillan, 100 digits (independent of any stored constant)."""
    n = 115
    U, V, A, B, n2, k = -Decimal(n).ln(), Decimal(1), -Decimal(n).ln(), Decimal(1), Decimal(n * n), 1
    while True:
        B = B * n2 / (k * k)
        A = (A * n2 / k + B) / k
        U += A
        V += B
        if abs(A) < Decimal("1e-98") and abs(B) < Decimal("1e-98"):
            return U / V
        k += 1


def cv(o):
    return (Decimal(o["value_30d"][0]), Decimal(o["value_30d"][1]))


def cabs(z):
    return (z[0] * z[0] + z[1] * z[1]).sqrt()


def part_scale(rec):
    return max(cabs(cv(rec["orders"][str(n)])) for n in ORDERS) or Decimal(1)


def exp_series(l, nmax):
    out, t = [], Decimal(1)
    for k in range(nmax + 1):
        out.append(t)
        t = t * l / (k + 1)
    return out


# ---------------------------------------------------------------------------- loading
def load(pkg, priors):
    ctx = {"pkg": pkg, "priors": priors, "raw": {}}
    for name in FILES + ("MANIFEST.sha256",):
        p = pkg / name
        ctx["raw"][name] = p.read_bytes() if p.is_file() else None
    raw = ctx["raw"]["results.json"]
    ctx["res"] = json.loads(raw) if raw is not None else None
    return ctx


def graphs_by_name(ctx):
    return {g["display_name"]: g for g in ctx["res"]["certified_table"]["graphs"].values()}


def comps(g):
    return GLUON_COMPS if g["cell"].startswith("gg") else ("full_colour",)


def iter_orders(ctx):
    for name, g in graphs_by_name(ctx).items():
        for ev in EVENTS:
            for comp, cdoc in g["events"][ev]["components"].items():
                for c in CHARTS:
                    for p in PARTS:
                        for n, o in cdoc[c][p]["orders"].items():
                            yield name, ev, comp, c, p, int(n), o


# ---------------------------------------------------------------------------- checks
def check_manifest(ctx):
    need(ctx["raw"]["MANIFEST.sha256"] is not None, "MANIFEST.sha256 missing")
    lines = ctx["raw"]["MANIFEST.sha256"].decode().splitlines()
    want = {}
    for ln in lines:
        h, _, n = ln.partition("  ")
        want[n] = h
    need(sorted(want) == sorted(FILES), f"MANIFEST lists {sorted(want)}, expected {sorted(FILES)}")
    for n in FILES:
        need(ctx["raw"][n] is not None, f"{n} missing")
        need(sha256(ctx["raw"][n]) == want[n], f"{n}: sha256 mismatch with MANIFEST")
    return f"{len(FILES)}/{len(FILES)} files match MANIFEST.sha256"


def check_identity(ctx):
    res = ctx["res"]
    gs = res["certified_table"]["graphs"]
    need(len(gs) == 12, f"{len(gs)} graphs in the certified table, expected 12")
    byn = graphs_by_name(ctx)
    need(sorted(byn) == sorted(TARGETS), f"graph names {sorted(byn)}")
    for n, (sid, cell, host, fam, bub) in TARGETS.items():
        g = byn[n]
        need(f"{sid}|{cell}" in gs and gs[f"{sid}|{cell}"] is g, f"{n}: key stable_id|cell")
        need((g["stable_id"], g["cell"], g["host"], g["family"], g["bubble"]) == (sid, cell, host, fam, bub), f"{n}: identity fields")
        need(g["host_stable_id"] == HOSTS[host], f"{n}: host stable id")
        need(sorted(g["events"]) == sorted(EVENTS), f"{n}: events")
        for ev in EVENTS:
            need(tuple(sorted(g["events"][ev]["components"])) == tuple(sorted(comps(g))), f"{n} {ev}: components")
            for comp in comps(g):
                for c in CHARTS:
                    for p in PARTS:
                        need(sorted(int(k) for k in g["events"][ev]["components"][comp][c][p]["orders"]) == list(ORDERS),
                             f"{n} {ev} {comp} {c} {p}: orders")
        d = res["release"]["dispositions"][n]
        need((d["stable_id"], d["cell"], d["host"], d["status"], d["change"]) == (sid, cell, host, "release-with-label", "new"),
             f"{n}: disposition")
    rc = res["release"]["counts"]
    need(rc == {"release": 0, "release_with_label": 12, "withhold": 0} and res["release"]["new_graph_count"] == 12, "release counts")
    need(sorted(res["release"]["dispositions"]) == sorted(TARGETS), "disposition set")
    return "12 targets (gg 8, qqbar 4) by (stable_id, cell), hosts, families, bubbles; 12 release-with-label, 0 release, 0 withheld"


def check_certified(ctx):
    res = ctx["res"]
    tab = res["certified_table"]
    rebuilt = (json.dumps(tab, indent=2, ensure_ascii=True) + "\n").encode("ascii")
    need(sha256(rebuilt) == PINS["certified_table_file_sha256"], f"certified table rebuild sha256 {sha256(rebuilt)[:12]} != 3bc0316b957d")
    need(content_sha(tab) == PINS["certified_table_content_sha256"] == tab.get("content_sha256"), "certified table content_sha256")
    need(sha256(canon(res["calibration_hosts"])) == PINS["calibration_hosts_canonical_sha256"], "calibration host values: canonical sha256")
    pv = res["provenance"]
    need(pv["certified_table"]["file_sha256"] == PINS["certified_table_file_sha256"]
         and pv["certified_table"]["content_sha256"] == PINS["certified_table_content_sha256"]
         and pv["producer_checks_record"]["content_sha256"] == PINS["producer_checks_content_sha256"]
         and pv["producer_checks_record"]["calibration_host_values_canonical_sha256"] == PINS["calibration_hosts_canonical_sha256"]
         and pv["producer_milestone_content_sha256"] == PINS["producer_milestone_content_sha256"]
         and pv["independent_review_content_sha256"] == PINS["independent_review_content_sha256"], "provenance digests")
    return ("certified producer table rebuilt byte for byte (file 3bc0316b957d, content 281c972f910a); calibration host values "
            "4c12185c4760; 0 central values, u_abs_35d, u_abs or entries changed")


def check_serialization(ctx):
    n_tot = n_zero = n_nz = sq_fail = repr_fail = exact_fail = fmt_bad = 0
    for name, ev, comp, c, p, n, o in iter_orders(ctx):
        n_tot += 1
        re_s, im_s = o["value_30d"]
        re_d, im_d = Decimal(re_s), Decimal(im_s)
        if f"{re_d:.29e}" != re_s and not (re_d == 0 and re_s == "0.00000000000000000000000000000e+0"):
            fmt_bad += 1
        if f"{im_d:.29e}" != im_s and not (im_d == 0 and im_s == "0.00000000000000000000000000000e+0"):
            fmt_bad += 1
        u35, u = Decimal(o["u_abs_35d"]), o["u_abs"]
        if not isinstance(u, float) or Decimal(repr(u)) < u35:
            repr_fail += 1
        if not isinstance(u, float) or Decimal(u) < u35:
            exact_fail += 1
        if o["zero_order"]:
            n_zero += 1
            if u35 * u35 < re_d * re_d + im_d * im_d:
                sq_fail += 1
        else:
            n_nz += 1
    need(n_tot == COUNTS["orders"] and n_zero == COUNTS["zero"] and n_nz == COUNTS["nonzero"],
         f"order counts {n_tot}/{n_zero}/{n_nz}, expected 5184/2880/2304")
    need(fmt_bad == 0, f"{fmt_bad} value_30d strings not in 30-digit form")
    need(sq_fail == 0, f"zero floor: {sq_fail}/{n_zero} zero orders with u_abs_35d^2 < re^2 + im^2")
    need(repr_fail == 0 and exact_fail == 0, f"outward binary64 u_abs shortfalls: printed {repr_fail}, exact {exact_fail} of {n_tot}")
    ctx["ser"] = (n_tot, n_zero, n_nz)
    return (f"{n_zero}/{n_zero} zero orders satisfy Decimal(u_abs_35d)^2 >= re^2 + im^2 exactly (0 failures); outward binary64 u_abs "
            f"0/{n_tot} printed and 0/{n_tot} exact shortfalls; {2 * n_tot} value_30d strings in 30-digit form")


def check_labels_orders(ctx):
    colour_zero_bad = eps1 = eps1_bad = lab_bad = 0
    for name, ev, comp, c, p, n, o in iter_orders(ctx):
        lab = o["label"]
        if comp == "c_d":
            if (o["value_30d"] != ["0.00000000000000000000000000000e+0"] * 2 or o["u_abs_35d"] != "0" or o["u_abs"] != 0.0
                    or lab != "exact_colour_zero" or not o["zero_order"]):
                colour_zero_bad += 1
        if n == 1:
            eps1 += 1
            if lab != ("exact_colour_zero" if comp == "c_d" else "eps1_beyond_science_orders"):
                eps1_bad += 1
        elif comp != "c_d":
            want = ("internal_structural_order_m4" if n == -4 else "physical_zero_order" if o["zero_order"] else "science_order")
            if lab != want:
                lab_bad += 1
    need(colour_zero_bad == 0, f"c_d non-zero violations: {colour_zero_bad}")
    need(eps1 == COUNTS["eps1"] and eps1_bad == 0, f"eps^1 label violations {eps1_bad}/{eps1}")
    need(lab_bad == 0, f"order label violations: {lab_bad}")
    return f"c_d exact colour zero: 0 violations; eps^1 kept separate: 0/{eps1} label violations; science/zero/structural labels consistent"


def check_identities(ctx):
    byn = graphs_by_name(ctx)
    cal = ctx["res"]["calibration_hosts"]
    g_e = euler_gamma()
    mx = {"total_eq_metric_plus_long": Decimal(0), "full_eq_sum_components": Decimal(0), "chart_transport": Decimal(0),
          "partner_ward_r_eps_host": Decimal(0), "partner_ward_internal": Decimal(0)}
    for name, g in byn.items():
        for ev in EVENTS:
            L = MT2[ev].ln()
            dl = {"exp|mu2=1": 2 * g_e, "raw|mu=mt": 2 * L, "exp|mu=mt": 2 * g_e + 2 * L}
            cs = g["events"][ev]["components"]
            for comp, cdoc in cs.items():
                for c in CHARTS:
                    t, m, l = cdoc[c]["total"], cdoc[c]["metric"], cdoc[c]["long"]
                    sc = part_scale(t)
                    for n in ORDERS:
                        a, b, e = cv(t["orders"][str(n)]), cv(m["orders"][str(n)]), cv(l["orders"][str(n)])
                        mx["total_eq_metric_plus_long"] = max(mx["total_eq_metric_plus_long"], cabs((a[0] - b[0] - e[0], a[1] - b[1] - e[1])) / sc)
                for p in PARTS:
                    src = cdoc["raw|mu2=1"][p]
                    for c in CHARTS[1:]:
                        tgt = cdoc[c][p]
                        es = exp_series(dl[c], 6)
                        sc = part_scale(tgt)
                        for n in ORDERS:
                            acc = [Decimal(0), Decimal(0)]
                            for k in range(0, n + 5):
                                v = cv(src["orders"][str(n - k)])
                                acc[0] += es[k] * v[0]
                                acc[1] += es[k] * v[1]
                            w = cv(tgt["orders"][str(n)])
                            mx["chart_transport"] = max(mx["chart_transport"], cabs((w[0] - acc[0], w[1] - acc[1])) / sc)
            if "c_AB" in cs:
                for c in CHARTS:
                    for p in PARTS:
                        full = cs["full"][c][p]
                        sc = part_scale(full)
                        for n in ORDERS:
                            s = [sum(cv(cs[x][c][p]["orders"][str(n)])[i] for x in ("c_AB", "c_BA", "c_d")) for i in (0, 1)]
                            f = cv(full["orders"][str(n)])
                            mx["full_eq_sum_components"] = max(mx["full_eq_sum_components"], cabs((f[0] - s[0], f[1] - s[1])) / sc)
    # partner Ward: ghost + gluon = r(eps) x host (total), r = -15/2 - 3 sum_{k>=1} eps^k; internal ghost/gluon ratios
    rser = [Decimal(-15) / 2] + [Decimal(-3)] * 8
    pairs = {}
    for n, t in TARGETS.items():
        pairs.setdefault(t[2], {})[t[4]] = byn[n]
    need(len(pairs) == 6 and all(sorted(v) == ["ghost loop", "gluon loop"] for v in pairs.values()), "partner pairs")
    for h, pr in pairs.items():
        gh, gl = pr["ghost loop"], pr["gluon loop"]
        for ev in EVENTS:
            for comp in comps(gh):
                if comp == "c_d":
                    continue
                hk = f"{h}|{ev}|{PUBCOMP.get(comp, comp)}"
                need(hk in cal, f"calibration host block {hk} missing")
                for c in CHARTS:
                    q = cal[hk][c]["total"]
                    a, b = gh["events"][ev]["components"][comp][c]["total"], gl["events"][ev]["components"][comp][c]["total"]
                    sc = max(part_scale(a), part_scale(b))
                    for n in ORDERS:
                        rhs = [sum(rser[k] * cv(q["orders"][str(n - k)])[i] for k in range(0, n + 5)) for i in (0, 1)]
                        lhs = [cv(a["orders"][str(n)])[i] + cv(b["orders"][str(n)])[i] for i in (0, 1)]
                        mx["partner_ward_r_eps_host"] = max(mx["partner_ward_r_eps_host"], cabs((lhs[0] - rhs[0], lhs[1] - rhs[1])) / sc)
                    for p, (cg, cgh) in (("metric", ((-1, 0), (-19, 12))), ("long", ((1, -1), (-11, 7)))):
                        A, B = gl["events"][ev]["components"][comp][c][p], gh["events"][ev]["components"][comp][c][p]
                        sc = part_scale(A)
                        for n in ORDERS:
                            d = [Decimal(0), Decimal(0)]
                            for k, coef in enumerate(cg):
                                if n - k >= -4:
                                    v = cv(A["orders"][str(n - k)])
                                    d = [d[0] + coef * v[0], d[1] + coef * v[1]]
                            for k, coef in enumerate(cgh):
                                if n - k >= -4:
                                    v = cv(B["orders"][str(n - k)])
                                    d = [d[0] - coef * v[0], d[1] - coef * v[1]]
                            mx["partner_ward_internal"] = max(mx["partner_ward_internal"], cabs(tuple(d)) / sc)
    bad = {k: float(v) for k, v in mx.items() if not v <= GATE}
    ctx["identities"] = {k: float(v) for k, v in mx.items()}
    need(not bad, f"serialized identities above 1e-26: {bad}")
    return "all <= 1e-26: " + ", ".join(f"{k} {float(v):.2e}" for k, v in mx.items())


def _norm(s):
    return " ".join(s.split())


def check_labels(ctx):
    res = ctx["res"]
    lab = res["required_labels"]
    need(isinstance(lab, dict) and tuple(lab) == LABEL_KEYS, f"required_labels keys {list(lab) if isinstance(lab, dict) else lab}")
    for k in LABEL_KEYS:
        need(sha256(lab[k].encode()) == LABEL_SHA[k], f"label {k}: text differs from the independent review")
    readme = _norm(ctx["raw"]["README.md"].decode())
    for k in LABEL_KEYS:
        need(f"`{k}`" in readme and _norm(lab[k]) in readme, f"README.md: label {k} missing or not verbatim")
    for n, want in GRAPH_LABELS.items():
        got = res["release"]["dispositions"][n]["labels"]
        need(set(got) == want and len(got) == len(want), f"{n}: per-graph labels {got}")
    hv = re.compile(r"(?<![A-Za-z0-9])" + "H" + "V" + r"(?![A-Za-z0-9])")
    for name in ("README.md", "results.json"):
        txt = ctx["raw"][name].decode()
        need(not hv.search(txt), f"{name}: bare scheme abbreviation")
        need(SCHEME in txt, f"{name}: scheme name missing")
    return "7/7 required labels verbatim in results.json and README.md; per-graph mapping 12/12; 0 bare scheme abbreviations"


def check_counts(ctx):
    n_gluon, n_quark = 288 + 8, 80 + 4
    need((n_gluon, n_quark) == (296, 84), "group closure")
    need(2310 + 12 == 2322 and f"{100 * 2322 / 4482:.1f}" == "51.8", "coverage arithmetic")
    readme = _norm(ctx["raw"]["README.md"].decode())
    for s in ("2,310 -> 2,322 / 4,482", "296/296", "84/84", "380/380"):
        need(s in readme, f"README.md: {s!r} missing")
    dm = ctx["res"]["dashboard_move"]
    need("288 -> 296 / 296" in dm["gg-two_loop_born-0"]["group_massless_bubble_insertions"]
         and "80 -> 84 / 84" in dm["qqbar-two_loop_born-0"]["group_massless_bubble_insertions"]
         and "2,310 -> 2,322 / 4,482" in dm["public_two_loop_coverage"], "results.json dashboard_move")
    return "dashboard move 2,310 -> 2,322 / 4,482 (51.8%); gg massless-bubble-insertions 296/296, qqbar 84/84 (380/380)"


def _scanners():
    banned = ("sha" + "red", "ho" + "me", "com" + "mon", "us" + "ers", "sc" + "ratch", "tm" + "p", "ro" + "ot", "m" + "nt")
    words = ("sec" + "ret", "to" + "ken", "pass" + "word", "e" + "mail", "user" + "name", "sl" + "urm", "sba" + "tch",
             "sque" + "ue", "ube" + "lix", "itph" + "lies", "vhi" + "rschi", "hir" + "schi", "job" + "[ _-]?id",
             "api" + "[ _-]?key", "bear" + "er", "s" + "run", "sche" + "duler", "cred" + "ential", "gm" + "ail", "o" + "auth")
    general = re.compile(chr(64) + r"|(?i:/(?:" + "|".join(banned) + r")\b|\b(?:" + "|".join(words)
                         + r")s?\b|(?:neon|astra|op[0-9])-v\d|gh[pousr]_|sk-[a-z0-9]{16,}|https?:" + "/)")
    doubled = re.compile(r"(?<![A-Za-z0-9])([A-Z])\1(?![A-Za-z0-9])"
                         + r"|(?<![A-Za-z0-9])(" + "|".join(ch * 2 for ch in "abcdefhijklmnorstuvwxyz") + r")(?![A-Za-z0-9])")
    tags = re.compile(r"(?<![A-Za-z0-9])(?:" + "|".join(("H" + "V", "D" + "R", "C" + "D" + "R")) + r"|"
                      + "|".join(("c" + "c", "c" + "x", "g" + "x", "o" + "x", "o" + "a", "g" + "p", "c" + "d", "p" + "p", "q" + "q"))
                      + r")(?![A-Za-z0-9])")
    return general, doubled, tags


def privacy_hits(text):
    hits = []
    for pat in _scanners():
        for n, line in enumerate(text.splitlines(), 1):
            for m in pat.finditer(line):
                hits.append((n, m.group(0)))
    return hits


def check_privacy(ctx):
    total, detail = 0, []
    for name in FILES + ("MANIFEST.sha256",):
        text = ctx["raw"][name].decode()
        hits = privacy_hits(text)
        total += len(hits)
        if hits:
            detail.append(f"{name}: {hits[:3]}")
    need(total == 0, f"privacy hits {total}: {detail}")
    return "0 privacy hits (local paths, identities, batch systems, keys, bare scheme abbreviations, two-letter tags)"


def find_priors(arg_dir, standalone):
    if standalone:
        return None
    cands = [Path(arg_dir)] if arg_dir else [HERE.parent.parent, HERE.parent]
    for c in cands:
        if all((c / rel).is_file() for rel in PRIOR_PINS):
            return c.resolve()
    if arg_dir:
        raise SystemExit(f"--with-priors {arg_dir}: prior packages not found")
    return None


def _published_hosts(root):
    top = json.loads((root / "benchmarks/gg-topside6-wp5-top6-precision-upgrade/results.json").read_bytes())
    rem = json.loads((root / "benchmarks/gg-wp4-rem19-d0431-d0432-precision-upgrade/results.json").read_bytes())
    pub = {}
    for g in top["graphs"]:
        if g["display_name"] in ("D0141", "D0140", "D041", "D040"):
            need(g["stable_id"] == HOSTS[g["display_name"]], f"published host {g['display_name']} stable id")
            for ev in EVENTS:
                pub[(g["display_name"], ev, "full")] = {c: g["events"][ev]["charts"][PUBCHART[c]] for c in CHARTS}
    for g in rem["graphs"]:
        if g["display_name"] in ("D0431", "D0432"):
            need(g["stable_id"] == HOSTS[g["display_name"]], f"published host {g['display_name']} stable id")
            for ev in EVENTS:
                for comp in GLUON_COMPS:
                    pub[(g["display_name"], ev, comp)] = {c: g["events"][ev]["charts"][PUBCHART[c]][comp] for c in CHARTS}
    need(len(pub) == 4 * 2 + 2 * 2 * 4, f"published host blocks {len(pub)}")
    return pub


def _rho(bubble):
    if bubble == "ghost loop":
        return [Decimal(-3) / 8] * 9, [Decimal(3) / 4] + [Decimal(0)] * 8
    return [Decimal(-57) / 8] + [Decimal(-21) / 8] * 8, [Decimal(-66) / 8] + [Decimal(-24) / 8] * 8


def check_published_hosts(ctx):
    root = ctx["priors"]
    if root is None:
        return "SKIPPED (standalone: published host packages absent)"
    for rel, h in PRIOR_PINS.items():
        need(sha256((root / rel).read_bytes()) == h, f"prior file {rel}: sha256 mismatch")
    pub = _published_hosts(root)
    cal = ctx["res"]["calibration_hosts"]
    byn = graphs_by_name(ctx)
    # (1) A_rel(host, event) = 3 x max |producer host - published| / published part scale, re-derived and compared
    arel = {}
    for (h, ev, comp), pch in pub.items():
        m = Decimal(0)
        for c in CHARTS:
            for p in PARTS:
                po = pch[c][p]["orders"]
                sc = max(cabs(cv(po[str(n)])) for n in ORDERS if str(n) in po)
                if sc == 0:
                    continue
                for n in ORDERS:
                    if str(n) in po:
                        a, q = cv(cal[f"{h}|{ev}|{comp}"][c][p]["orders"][str(n)]), cv(po[str(n)])
                        m = max(m, cabs((a[0] - q[0], a[1] - q[1])) / sc)
        arel[(h, ev)] = max(arel.get((h, ev), Decimal(0)), 3 * m)
    worst_a = 0.0
    for n, t in TARGETS.items():
        for ev in EVENTS:
            shipped = ctx["res"]["release"]["dispositions"][n]["A_rel_host"][ev]
            mine = float(arel[(t[2], ev)])
            need(math.isclose(mine, shipped, rel_tol=1e-12, abs_tol=0.0), f"{n} {ev}: A_rel {mine!r} != shipped {shipped!r}")
            worst_a = max(worst_a, mine)
    # (2) relation on public: graph total = rho_metric x pub metric + rho_long x pub long, within the summed allowances
    fails, worst, nent = 0, 0.0, 0
    for n, t in TARGETS.items():
        g = byn[n]
        rg, rl = _rho(t[4])
        for ev in EVENTS:
            for comp in comps(g):
                pk = (t[2], ev, PUBCOMP.get(comp, comp))
                if pk not in pub:
                    continue
                for c in CHARTS:
                    pm, plg = pub[pk][c]["metric"]["orders"], pub[pk][c]["long"]["orders"]
                    for o in ORDERS:
                        pred, allow = [Decimal(0), Decimal(0)], Decimal(0)
                        for k in range(0, o + 5):
                            for ser, po in ((rg, pm), (rl, plg)):
                                e = po.get(str(o - k))
                                if e is None:
                                    continue
                                v = cv(e)
                                pred[0] += ser[k] * v[0]
                                pred[1] += ser[k] * v[1]
                                allow += abs(ser[k]) * Decimal(repr(e["u_abs"]))
                        rec = g["events"][ev]["components"][comp][c]["total"]["orders"][str(o)]
                        allow += Decimal(rec["u_abs_35d"])
                        ours = cv(rec)
                        d = cabs((ours[0] - pred[0], ours[1] - pred[1]))
                        nent += 1
                        if d > allow:
                            fails += 1
                        worst = max(worst, float(d / allow) if allow > 0 else (0.0 if d == 0 else math.inf))
    need(fails == 0, f"relation on public: {fails}/{nent} entries outside the summed allowances (max pull {worst:.4f})")
    ctx["published"] = {"A_rel_max": worst_a, "relation_entries": nent, "relation_fails": fails, "relation_max_pull": worst}
    extra = ""
    items = root / "dashboard/remaining"
    if items.is_dir():
        seen = {}
        for cell in ("gg-two_loop_born-0", "qqbar-two_loop_born-0"):
            for line in (items / f"{cell}-items.jsonl").read_text().splitlines():
                r = json.loads(line)
                for n, t in TARGETS.items():
                    if r["graph_id"] == t[0] and cell == t[1]:
                        need(r["name"] == n and r["group"] == "massless-bubble-insertions", f"dashboard row {n}")
                        need(r["status"] in ("not_started", "complete"), f"dashboard row {n} status {r['status']}")
                        seen[n] = r["status"]
        need(len(seen) == 12, f"dashboard rows found {len(seen)}/12")
        extra = f"; 12/12 dashboard rows in group massless-bubble-insertions ({sum(s == 'complete' for s in seen.values())} complete)"
    return (f"prior pins 2/2; host stable ids 6/6; A_rel re-derived for 12 host-events, 24/24 graph-events match the shipped values "
            f"(max {worst_a:.3e}); relation on public {nent} entries, 0 outside the summed allowances (max pull {worst:.4f})" + extra)


CHECKS = [("manifest", check_manifest), ("identity", check_identity), ("certified_rebuild", check_certified),
          ("serialization_zero_floor", check_serialization), ("orders_colour_zero_eps1", check_labels_orders),
          ("identities", check_identities), ("labels", check_labels), ("counts", check_counts), ("privacy", check_privacy),
          ("published_hosts", check_published_hosts)]


def run_checks(ctx):
    results, failed = [], []
    for name, fn in CHECKS:
        try:
            msg = fn(ctx)
            results.append((name, "SKIP" if msg.startswith("SKIPPED") else "PASS", msg))
        except Fail as exc:
            results.append((name, "FAIL", str(exc)))
            failed.append(name)
        except Exception as exc:  # malformed input must fail loudly, not crash silently
            results.append((name, "FAIL", f"{type(exc).__name__}: {exc}"))
            failed.append(name)
    return results, failed


# ---------------------------------------------------------------------------- negative controls
def _res_edit(fn):
    def apply(d):
        res = json.loads((d / "results.json").read_bytes())
        fn(res)
        (d / "results.json").write_text(json.dumps(res, indent=1, ensure_ascii=True) + "\n")
    return apply


def _g(res, name):
    return next(g for g in res["certified_table"]["graphs"].values() if g["display_name"] == name)


def _shift_central(res):
    o = _g(res, "D0249")["events"]["archived500"]["components"]["c_AB"]["raw|mu2=1"]["metric"]["orders"]["0"]
    o["value_30d"][0] = f"{Decimal(o['value_30d'][0]) * (1 + Decimal('1e-24')):.29e}"


def _drop_ulp(res):
    o = _g(res, "D036")["events"]["authors1tev"]["components"]["full_colour"]["exp|mu=mt"]["total"]["orders"]["-1"]
    o["u_abs"] = math.nextafter(o["u_abs"], 0.0)


def _zero_floor(res):
    o = _g(res, "D0250")["events"]["authors1tev"]["components"]["c_BA"]["raw|mu2=1"]["long"]["orders"]["-2"]
    mod = max(abs(Decimal(s)) for s in o["value_30d"])
    o["u_abs_35d"] = f"{mod / 2:.34e}"
    o["u_abs"] = float(Decimal(o["u_abs_35d"])) * (1 + 2 ** -50)


def _chart_corrupt(res):
    for o in _g(res, "D104")["events"]["archived500"]["components"]["full_colour"]["exp|mu=mt"]["metric"]["orders"].values():
        o["value_30d"] = [f"{Decimal(s) * (1 + Decimal('1e-20')):.29e}" for s in o["value_30d"]]


def _ward_perturb(res):
    for c in CHARTS:
        for p in PARTS:
            for o in _g(res, "D105")["events"]["authors1tev"]["components"]["full_colour"][c][p]["orders"].values():
                o["value_30d"] = [f"{Decimal(s) * (1 + Decimal('1e-20')):.29e}" for s in o["value_30d"]]


def _missing_graph(res):
    gs = res["certified_table"]["graphs"]
    del gs[next(k for k, g in gs.items() if g["display_name"] == "D105")]


def _colour_zero_nonzero(res):
    o = _g(res, "D0320")["events"]["archived500"]["components"]["c_d"]["raw|mu=mt"]["total"]["orders"]["0"]
    o["value_30d"][0] = "1.00000000000000000000000000000e-40"


def _eps1_label(res):
    o = _g(res, "D0521")["events"]["archived500"]["components"]["full"]["raw|mu=mt"]["metric"]["orders"]["1"]
    o["label"] = "science_order"


def _drop_label(res):
    del res["required_labels"]["post_prereg_g3_step_and_f34_soft_factor"]


def _host_shift(res):
    for c in CHARTS:
        for p in PARTS:
            for o in res["calibration_hosts"]["D040|authors1tev|full"][c][p]["orders"].values():
                o["value_30d"] = [f"{Decimal(s) * (1 + Decimal('1e-11')):.29e}" for s in o["value_30d"]]


def _readme_edit(fn):
    def apply(d):
        p = d / "README.md"
        p.write_text(fn(p.read_text()))
    return apply


def _manifest_tamper(d):
    p = d / "README.md"
    p.write_text(p.read_text() + "\n")


NEGATIVE_CONTROLS = [
    # (name, mutation, expected failing checks, keep MANIFEST consistent?, needs priors?)
    ("manifest tamper (README byte appended, MANIFEST not updated)", _manifest_tamper, ["manifest"], False, False),
    ("central value shift 1e-24 relative (D0249 c_AB eps^0)", _res_edit(_shift_central), ["certified_rebuild", "identities"], True, False),
    ("1-ULP binary64 u_abs drop (D036 authors1tev eps^-1)", _res_edit(_drop_ulp), ["certified_rebuild", "serialization_zero_floor"], True, False),
    ("squared zero floor breached (D0250 c_BA long eps^-2)", _res_edit(_zero_floor), ["certified_rebuild", "serialization_zero_floor"], True, False),
    ("chart transport corruption 1e-20 of the exp|mu=mt chart (D104)", _res_edit(_chart_corrupt), ["certified_rebuild", "identities"], True, False),
    ("partner Ward perturbation 1e-20 (D105 authors1tev, all charts and parts)", _res_edit(_ward_perturb), ["certified_rebuild", "identities"], True, False),
    ("missing graph (D105 removed)", _res_edit(_missing_graph), ["identity", "certified_rebuild"], True, False),
    ("bare scheme abbreviation replaces 't Hooft-Veltman in README", _readme_edit(lambda t: t.replace(SCHEME, "H" + "V")),
     ["labels", "privacy"], True, False),
    ("required label post_prereg_g3_step_and_f34_soft_factor removed from results.json", _res_edit(_drop_label), ["labels"], True, False),
    ("c_d exact colour zero violated (D0320)", _res_edit(_colour_zero_nonzero), ["certified_rebuild", "orders_colour_zero_eps1"], True, False),
    ("eps^1 relabelled as science order (D0521)", _res_edit(_eps1_label), ["certified_rebuild", "orders_colour_zero_eps1"], True, False),
    ("local path injected into README", _readme_edit(lambda t: t + "\nsee /" + "ho" + "me/x/y\n"), ["privacy"], True, False),
    ("calibration host D040 authors1tev shifted 1e-11 (published-host cross-check)", _res_edit(_host_shift),
     ["certified_rebuild", "published_hosts"], True, True),
]


def write_manifest(d):
    (d / "MANIFEST.sha256").write_text("".join(f"{sha256((d / n).read_bytes())}  {n}\n" for n in FILES))


def run_negative_controls(priors):
    rows = []
    with tempfile.TemporaryDirectory(prefix="nc-") as tmp:
        for i, (name, mutate, expect, remanifest, need_priors) in enumerate(NEGATIVE_CONTROLS, 1):
            if need_priors and priors is None:
                rows.append((f"NC{i}", name, "SKIPPED (needs prior packages)", None))
                continue
            d = Path(tmp) / f"nc{i}" / PKG
            d.mkdir(parents=True)
            for n in FILES + ("MANIFEST.sha256",):
                shutil.copy2(HERE / n, d / n)
            mutate(d)
            if remanifest:
                write_manifest(d)
            cmd = [sys.executable, "-B", str(d / "verify.py"), "--json-only"]
            cmd += ["--with-priors", str(priors)] if priors is not None else ["--standalone"]
            p = subprocess.run(cmd, capture_output=True, text=True)
            try:
                js = json.loads(p.stdout)
                failed = js["failed"]
                detail = {c["name"]: c["detail"][:300] for c in js["checks"] if c["verdict"] == "FAIL"}
            except Exception:
                failed, detail = ["<unparseable>"], {}
            ok = p.returncode != 0 and all(x in failed for x in expect)
            rows.append((f"NC{i}", name, "DETECTED" if ok else "MISSED", {"exit": p.returncode, "failed": failed, "expected": expect, "detail": detail}))
            print(f"  [{rows[-1][2]}] NC{i} {name} -> exit {p.returncode}, failed {failed}", file=sys.stderr, flush=True)
    return rows


# ---------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--standalone", action="store_true", help="ignore prior packages even when present")
    ap.add_argument("--with-priors", default=None, help="directory holding benchmarks/<prior packages>")
    ap.add_argument("--negative-controls", action="store_true", help="run the tamper controls (each must fail loudly)")
    ap.add_argument("--json-only", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--summary-json", default=None, help="write a JSON summary to this file")
    a = ap.parse_args()
    priors = find_priors(a.with_priors, a.standalone)
    ctx = load(HERE, priors)
    results, failed = run_checks(ctx)
    summary = {"package": PKG, "mode": "with-priors" if priors else "standalone",
               "checks": [{"name": n, "verdict": v, "detail": m} for n, v, m in results], "failed": failed,
               "identities": ctx.get("identities"), "published_hosts": ctx.get("published")}
    if a.json_only:
        print(json.dumps(summary))
        sys.exit(1 if failed else 0)
    print(f"verify {PKG} ({summary['mode']})")
    for n, v, m in results:
        print(f"  [{v}] {n}: {m}")
    nc_missed = 0
    if a.negative_controls:
        print("negative controls (each tampered copy must exit nonzero with the expected checks failing):", flush=True)
        rows = run_negative_controls(priors)
        for tag, name, verdict, info in rows:
            print(f"  [{verdict}] {tag} {name}" + (f" -> exit {info['exit']}, failed {info['failed']}" if info else ""))
        nc_missed = sum(r[2] == "MISSED" for r in rows)
        summary["negative_controls"] = [{"id": t, "name": n, "verdict": v, **(i or {})} for t, n, v, i in rows]
        summary["negative_controls_detected"] = sum(r[2] == "DETECTED" for r in rows)
    n_pass = sum(v == "PASS" for _, v, _ in results)
    n_skip = sum(v == "SKIP" for _, v, _ in results)
    line = f"summary: {n_pass}/{len(results) - n_skip} checks passed" + (f" ({n_skip} skipped)" if n_skip else "")
    if a.negative_controls:
        nc_skip = sum(r["verdict"].startswith("SKIPPED") for r in summary["negative_controls"])
        line += (f"; {summary['negative_controls_detected']}/{len(summary['negative_controls']) - nc_skip} negative controls detected"
                 + (f" ({nc_skip} skipped)" if nc_skip else ""))
    print(line)
    summary["verdict"] = "PASS" if not failed and not nc_missed else "FAIL"
    if a.summary_json:
        Path(a.summary_json).write_text(json.dumps(summary, indent=1) + "\n")
    sys.exit(0 if summary["verdict"] == "PASS" else 1)


if __name__ == "__main__":
    main()
