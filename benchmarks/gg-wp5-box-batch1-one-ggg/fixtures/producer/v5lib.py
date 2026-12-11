"""v5 verifier library (reads JSON written by gg_crossline and pySecDec; produces no physics values): the v5 amendment's
uncertainties, K check, graph norm and status (runs/amendment-v5-preregistration.json). v4lib is imported unchanged."""
import json, math, os, sys
sys.path.insert(0, "benchmarks/gg-wp5-box-v4")
import v4lib as L4

V5 = "benchmarks/gg-wp5-box-v5"
V4 = "benchmarks/gg-wp5-box-v4"
ORD = (-2, -1, 0)
GORD = (-4, -3, -2, -1, 0)
PLAN = L4.PLAN
ser, psd_series = L4.ser, L4.psd_series
MU1 = ("mu2=1|exp", "mu2=1|raw")
MT = ("mu=mt|exp", "mu=mt|raw")


def lam(host):
    return (3, 2) if PLAN[host]["three_gluon_vertices"] == 1 else (5, 8)


def cls(host):
    return "one-ggg" if PLAN[host]["three_gluon_vertices"] == 1 else "two-ggg"


def run_path(host, ev, l, n, K):
    p = "%s/runs/routeA/A-%s-%s-l%d-n%d-k%d.json" % (V5, host, ev, l, n, K)
    q = "%s/runs/routeA/A-%s-%s-l%d-n%d-k%d.json" % (V4, host, ev, l, n, K)
    return p if os.path.exists(p) or not os.path.exists(q) else q


def load_run(host, ev, l, n, K):
    p = run_path(host, ev, l, n, K)
    if not os.path.exists(p):
        return None
    d = json.load(open(p))[ev]["methods"]["A-direct"]
    if "error" in d:
        return {"error": d["error"], "path": p}
    vals = {b: {c: {pt: ser(s) for pt, s in cs.items()} for c, cs in ch.items()} for b, ch in d["values"].items()}
    return {"host": {k: ser(v) for k, v in d["host_series"].items()}, "values": vals, "seconds": d.get("total_seconds"), "path": p}


def chart_key(c):
    return c.split("|", 1)[1]


def piece_dev(a, b, ref):
    m = max(abs(ref.get(n, 0)) for n in ORD)
    return max(abs(a.get(n, 0) - b.get(n, 0)) for n in ORD) / m if m > 0 else 0.0


def absdiff(va, vb):
    """per bubble, chart, part, order: |a - b|"""
    return {b: {c: {p: {n: abs(s[n] - vb[b][c][p][n]) for n in s} for p, s in cs.items()} for c, cs in ch.items()} for b, ch in va.items()}


def gmax(d, b):
    return max(x for cs in d[b].values() for s in cs.values() for x in s.values())


def M_of(vals, b):
    return max(abs(vals[b][c]["graph"][n]) for c in vals[b] if chart_key(c) in ("mu2=1|exp", "mu2=1|raw") for n in GORD)


def host_runs(host, ev, K):
    lc, la = lam(host)
    return load_run(host, ev, lc, 80, K), load_run(host, ev, lc, 64, K), load_run(host, ev, la, 64, K)


def uncertainties(G80, G64, Galt, rho):
    """amendment: u = max(e_res, e_lambda) where G64alt exists, else rho x e_res (pieces and graph coefficients)"""
    piece = {}
    for p in ("metric", "long"):
        er = piece_dev(G80["host"][p], G64["host"][p], G80["host"][p])
        el = piece_dev(G64["host"][p], Galt["host"][p], G80["host"][p]) if Galt else None
        piece[p] = {"e_res": er, "e_lambda": el, "u": max(er, el) if Galt else rho * er}
    dr = absdiff(G80["values"], G64["values"])
    dl = absdiff(G64["values"], Galt["values"]) if Galt else None
    u = {b: {c: {p: {n: (max(dr[b][c][p][n], dl[b][c][p][n]) if Galt else rho * dr[b][c][p][n]) for n in s} for p, s in cs.items()}
             for c, cs in ch.items()} for b, ch in dr.items()}
    return piece, u, dr, dl


def rho_class(G80, G64, Galt):
    """ratio max|e_lambda| / max|e_res| over the two host pieces and the three bubbles (graph level), floored at 1"""
    r = [piece_dev(G64["host"][p], Galt["host"][p], G80["host"][p]) / piece_dev(G80["host"][p], G64["host"][p], G80["host"][p]) for p in ("metric", "long")]
    dr, dl = absdiff(G80["values"], G64["values"]), absdiff(G64["values"], Galt["values"])
    r += [gmax(dl, b) / gmax(dr, b) for b in dr]
    return max([1.0] + r), r


def k_check(host, ev="archived"):
    """per class at the gate host, lambda_c, npts 64: |G(K16) - G(K32)| <= 0.1 u(K16), pieces and graph level"""
    lc, la = lam(host)
    A16, B16, C16 = host_runs(host, ev, 16)
    K32 = load_run(host, ev, lc, 64, 32)
    piece_u, u, _, _ = uncertainties(A16, B16, C16, 1.0)
    out, ok = {"pieces": {}, "graph": {}}, True
    for p in ("metric", "long"):
        dk = piece_dev(B16["host"][p], K32["host"][p], B16["host"][p])
        out["pieces"][p] = {"K16_vs_K32": dk, "u_K16": piece_u[p]["u"], "pass": dk <= 0.1 * piece_u[p]["u"]}
        ok &= out["pieces"][p]["pass"]
    dK = absdiff(B16["values"], K32["values"])
    for b in dK:
        M = M_of(A16["values"], b)
        a, um = gmax(dK, b), gmax(u, b)
        out["graph"][b] = {"max_abs_K16_vs_K32_over_M": a / M, "max_abs_u_K16_over_M": um / M, "pass": a <= 0.1 * um}
        ok &= out["graph"][b]["pass"]
    # information only: the same difference at npts 80
    K32_80 = load_run(host, ev, lc, 80, 32)
    if K32_80:
        out["info_npts80"] = {p: piece_dev(A16["host"][p], K32_80["host"][p], A16["host"][p]) for p in ("metric", "long")}
    out["pass"], out["K"] = ok, 16 if ok else 32
    return out


def compare_psd(G, u, export, result):
    """d = |G80 - V_psd| (host-piece norm, normalised by G80); agree if d <= 3 sqrt(u^2 + e_psd^2)"""
    exp, res = json.load(open(export)), json.load(open(result))
    v, e = psd_series(exp, res)
    m = max(abs(G.get(n, 0)) for n in ORD)
    d = max(abs(G.get(n, 0) - v.get(n, 0)) for n in ORD) / m
    ep = max(e.get(n, 0) for n in ORD) / m
    comb = math.hypot(u, ep)
    return {"d": d, "e_psd": ep, "u": u, "combined": comb, "agree": d <= 3 * comb,
            "per_order_d": {n: abs(G.get(n, 0) - v.get(n, 0)) / m for n in ORD}, "psd_cpu_s": res.get("cpu_s"), "export": export, "psd": result}


def cj(z):
    return [z.real, z.imag]


def graph_entry(vals, u, b):
    """values and absolute uncertainties of one graph, per chart and part; U = per-chart max over orders"""
    M = M_of(vals, b)
    charts = {}
    for c, cs in vals[b].items():
        charts[c] = {}
        for p, s in cs.items():
            U = max(u[b][c][p].values())
            e = {"value": {str(n): cj(s[n]) for n in GORD}, "u_abs": {str(n): u[b][c][p][n] for n in GORD}, "U_abs": U, "U_over_M": U / M}
            if chart_key(c) in ("mu=mt|exp", "mu=mt|raw"):
                c0 = abs(s[0])
                R = U / c0 if c0 > 0 else math.inf
                e["eps0_relative_uncertainty"] = R
                if R > 1e-3:
                    e["label"] = ("mu=mt eps^0 relative uncertainty %.2g is large only because of the near-cancellation (|c0|/M = %.2g, U/M = %.2g)" % (R, c0 / M, U / M)
                                  if U / M <= 1e-3 else
                                  "mu=mt eps^0 relative uncertainty %.2g (|c0|/M = %.2g); U/M = %.2g exceeds the status bound" % (R, c0 / M, U / M))
            charts[c][p] = e
    return M, charts


def graph_status(M, charts, psd_checks, sign_ok):
    reasons, labels = [], []
    worst = max(e["U_over_M"] for cs in charts.values() for e in cs.values())
    if worst > 1e-3:
        reasons.append("status bound: max U/M = %.2g > 1e-3" % worst)
    for c in charts:
        if chart_key(c) in ("mu2=1|exp", "mu2=1|raw"):
            e = charts[c]["graph"]
            up = max(e["u_abs"][str(n)] for n in (-4, -3, -2, -1))
            mp = max(math.hypot(*e["value"][str(n)]) for n in (-4, -3, -2, -1))
            if up > 1e-3 * mp:
                reasons.append("pole bound in %s: max pole u / max |pole| = %.2g > 1e-3" % (c, up / mp))
    for name, ck in psd_checks.items():
        if not ck["agree"]:
            reasons.append("pySecDec %s disagrees: d %.2g > 3 x %.2g" % (name, ck["d"], ck["combined"]))
    if sign_ok is False:
        reasons.append("sign control failed")
    elif sign_ok is None:
        reasons.append("sign control missing")
    for c, cs in charts.items():
        for p, e in cs.items():
            if "label" in e:
                labels.append("%s %s: %s" % (c, p, e["label"]))
    if reasons:
        return "flagged: " + "; ".join(reasons + labels), worst
    if labels:
        return "ok, labelled near-cancellation: " + "; ".join(labels), worst
    return "ok", worst
