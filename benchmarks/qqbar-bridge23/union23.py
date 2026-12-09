"""Validate the eleven-graph release against the twelve partners and form the 23-graph bridge-bubble union.

Standard library only.  Extended from benchmarks/qqbar-bridge-partners/union23.py at f2ffd52 (git blob
bcf585ed485438e927619707ccec2f6e390e3b3f).  The prior CLI and the checks for the producer layout and the
partner-package layout are unchanged; this version adds the actual public eleven schema
"qqbar-bridge-top-current/1" (aca4b4d) and measured convention metadata.

  python -B union23.py --eleven-git REV:PATH [--repo DIR] [--out union23.json]     # public pin (release)
  python -B union23.py --eleven-file FILE --eleven-sha256 HEX [--out FILE]         # content pin (clean archive)
  python -B union23.py --eleven-file FILE --unpinned [--out FILE]                  # dry run on a draft/producer file

The twelve are read from --twelve-dir (default: inputs/twelve next to this script, i.e. the pinned f2ffd52 copy of
benchmarks/qqbar-bridge-partners/{results.json,fixtures/census-partners.json}); --twelve-sha256 pins its results.json.

Checks before adding (any failure aborts, nothing is written):
  ids          the 11 one-flavour IDs are exactly the census Vq0|Bq|T1 chains; 11 & 12 = {} and 55 & 60 = {};
               public schema: no duplicate JSON keys, identical graph sets in every block, names = census names,
               flavour orbits 11 x 5 = 55 unique directed IDs with flavour 1 = parent
  events       identical events (momenta, m_t, m_H) and scales when the eleven ship them; identical Born
  flavour      both per unit n_l; the eleven's five-flavour total is 5 x one where reported
  measure      the eleven obey exp = raw x exp(2 gamma_E eps) and raw(m_t^2) = (m_t^2)^{2eps} raw(1 GeV^2)
  branch       declared +i0 / Feynman gauge / HV / bare conventions; public schema: measured instead (below)
  uncertainty  every eleven coefficient carries a finite non-negative uncertainty; the union adds them linearly
Public schema, measured (recorded under "measured_conventions"):
  orders       the eleven's regulator orders are -4..0; the union is formed on the common interval -4..0
  graph sums   the 11 per-graph series add up to the published per-unit-n_l totals (raw and exp)
  scales       mu^2 identical to the twelve's; mu = m_t is the binary64 square of the shipped m_t
  orientation  2Im[eps^-2] / (2 pi 2Re[eps^-3]) = 1 for the twelve (shared (-s-i0)^(-2eps), B* M2) and
               2Im_11[eps^-2] / (pi/v_tt 2Re_12[eps^-3]) = 1 (Coulomb phase of the octet t tbar pair against the
               incoming-vertex double pole: same Pi_q(s), Born, couplings and conjugation in both sets)
  uncertainty  modelled_absolute_error >= every listed term (incl. the triangle scale-transport envelope);
               analytically vanishing eleven orders (eps^-4, eps^-3) carry |value| as an extra term
"""
import argparse
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GAMMA_E = 0.57721566490153286060651209
EVENT_KEYS = {"archived": ("archived_500GeV", "archived"), "authors1tev": ("authors_1TeV", "authors1tev")}
SCALES = ("mu=mt", "mu2=1GeV2")
PUBLIC11 = "qqbar-bridge-top-current/1"
P11_EVENT = {"archived": "archived", "authors1tev": "authors"}
P11_SCALE = {"mu=mt": "mu_mt", "mu2=1GeV2": "mu2_1"}
ORDERS = (-4, -3, -2, -1, 0)
ELEVEN_ANALYTIC_ZERO = (-4, -3)          # Pi_q has 1/eps, the massive open top current at most 1/eps


class Fail(Exception):
    pass


def need(c, m):
    if not c:
        raise Fail(m)


def strict_loads(raw):
    """json.loads that rejects duplicate object keys (a duplicated directed ID would otherwise collapse silently)."""
    def hook(pairs):
        d = {}
        for k, v in pairs:
            need(k not in d, f"duplicate JSON key {k!r}")
            d[k] = v
        return d
    return json.loads(raw, object_pairs_hook=hook)


def git(a, *args, **kw):
    return subprocess.run(["git", "-C", a.repo, *args], check=True, capture_output=True, **kw).stdout


def load_eleven(a):
    if a.eleven_git:
        rev, path = a.eleven_git.split(":", 1)
        full = git(a, "rev-parse", rev + "^{commit}", text=True).strip()
        raw = git(a, "show", f"{full}:{path}")
        anc = subprocess.run(["git", "-C", a.repo, "merge-base", "--is-ancestor", full, a.public_ref]).returncode == 0
        src = {"git_commit": full, "path": path, "sha256": hashlib.sha256(raw).hexdigest(), "ancestor_of": a.public_ref,
               "is_ancestor_of_public_ref": anc}
        need(anc, f"{full} is not an ancestor of {a.public_ref}: not public")
        pts_path = str(Path(path).parent / "fixtures" / "points.json")
        try:
            pts = git(a, "show", f"{full}:{pts_path}")
            src["points"] = {"path": pts_path, "sha256": hashlib.sha256(pts).hexdigest()}
        except subprocess.CalledProcessError:
            pts = None
    else:
        need(a.unpinned or a.eleven_sha256, "--eleven-file needs --eleven-sha256 (content pin) or --unpinned (the union stays a candidate)")
        f = Path(a.eleven_file)
        raw = f.read_bytes()
        h = hashlib.sha256(raw).hexdigest()
        if a.eleven_sha256:
            need(h == a.eleven_sha256, f"eleven sha256 {h} != pinned {a.eleven_sha256}")
            src = {"file": f.name, "sha256": h, "pinned": "sha256"}
        else:
            src = {"file": str(a.eleven_file), "sha256": h, "pinned": False}
        pf = Path(a.eleven_points) if a.eleven_points else f.parent / "fixtures" / "points.json"
        pts = pf.read_bytes() if pf.exists() else None
        if pts is not None:
            src["points"] = {"file": "fixtures/points.json" if not a.eleven_points else pf.name,
                             "sha256": hashlib.sha256(pts).hexdigest()}
    E = strict_loads(raw)
    return E, src, (strict_loads(pts) if pts is not None else None)


# --------------------------------------------------------------------------------------------- prior layouts
def eleven_view(E):
    """Normalise known layouts to {ev: {scale: {conv: {"central": {2Re,2Im}, "uncertainty": {...}}}}}."""
    out = {}
    for ev, keys in EVENT_KEYS.items():
        blk = next((E[k] for k in keys if k in E), None)
        if blk is None and "values" in E:
            blk = {s: E["values"][f"{ev}|{s}"] for s in SCALES if f"{ev}|{s}" in E["values"]}
        need(blk, f"eleven: no block for event {ev} (layout not recognised; add an adapter here)")
        out[ev] = {}
        for s in SCALES:
            need(s in blk, f"eleven: {ev} lacks scale {s}")
            b = blk[s]
            out[ev][s] = {"born": b.get("born_colour_summed", b.get("born_colour_summed_GeV-2")),
                          "positive_order": b.get("eps0_from_Pi_minus1_times_M1_eps1"),
                          "five": None}
            for conv in ("raw", "exp"):
                c = b[conv]
                if "2Re" in c and isinstance(c["2Re"], dict):             # producer layout
                    out[ev][s][conv] = {"central": {k: c[k]["central"] for k in ("2Re", "2Im")},
                                        "uncertainty": {k: c[k]["uncertainty"] for k in ("2Re", "2Im")}}
                elif "total" in c:                                        # this package's layout
                    out[ev][s][conv] = {"central": c["total"]["central"], "uncertainty": c["total"]["delta"]}
                else:
                    raise Fail(f"eleven: {ev} {s} {conv} layout not recognised")
        ff = blk.get("five_flavour")
        if isinstance(ff, dict):
            for s in SCALES:
                if s in ff:
                    out[ev][s]["five"] = ff[s]
    return out


def eleven_ids(E):
    c = E.get("census", {})
    one = c.get("selected_one") or E.get("graphs_one_flavour") or E.get("graphs")
    need(one, "eleven: no one-flavour ID list")
    if isinstance(one, dict):
        ids1 = [v["id"] if isinstance(v, dict) and "id" in v else k for k, v in one.items()]
    else:
        ids1 = [x["id"] if isinstance(x, dict) else x for x in one]
    ids5 = c.get("selected_five_ids") or E.get("five_flavour_ids")
    need(ids5, "eleven: no five-flavour ID list")
    return ids1, ids5


# --------------------------------------------------------------------------------------------- public schema
def pairs(lst, what):
    need(isinstance(lst, list) and len(lst) == len(ORDERS) and all(isinstance(x, list) and len(x) == 2 for x in lst),
         f"eleven: {what} is not {len(ORDERS)} [2Re,2Im] pairs")
    need(all(isinstance(v, (int, float)) and math.isfinite(v) for x in lst for v in x), f"eleven: {what} not finite")
    return {"2Re": [float(x[0]) for x in lst], "2Im": [float(x[1]) for x in lst]}


def public11_ids(E, cen):
    need(E.get("epsilon_powers") == list(ORDERS), f"eleven: regulator orders {E.get('epsilon_powers')} != {list(ORDERS)}")
    sets, names = [], {}
    for ev in P11_EVENT.values():
        for sc in P11_SCALE.values():
            g = E["events"][ev][sc]["graphs"]
            sets.append(tuple(sorted(g)))
            for gid, row in g.items():
                names.setdefault(gid, set()).add(row["name"])
    need(len(set(sets)) == 1, "eleven: graph sets differ between event/scale blocks")
    ids1 = list(sets[0])
    byid = {x["id"]: x["name"] for x in cen["bridge_bubble_one"]}
    for gid, nm in names.items():
        need(len(nm) == 1 and byid.get(gid) == next(iter(nm)), f"eleven: graph {gid} name {nm} != census {byid.get(gid)}")
    orb = E["flavour_orbits"]
    need(sorted(orb) == ids1, "eleven: flavour orbits do not cover exactly the 11 graphs")
    ids5 = []
    for gid, o in orb.items():
        need(sorted(o) == ["1", "2", "3", "4", "5"] and o["1"] == gid, f"eleven: orbit of {gid} is not flavours 1..5 with 1 = parent")
        ids5 += [o[k] for k in sorted(o)]
    cn = E["census"]
    need(cn["one"]["bridge-bubble x open-top-current"] == 11 and cn["five"]["bridge-bubble x open-top-current"] == 55,
         "eleven: census counts")
    return ids1, ids5


def public11_view(E, pts, R):
    """Normalise schema qqbar-bridge-top-current/1 and record measured conventions."""
    out, meas = {}, {}
    em = E["evidence"]["error_model"]
    for ev, ev11 in P11_EVENT.items():
        out[ev] = {}
        for s, s11 in P11_SCALE.items():
            b = E["events"][ev11][s11]
            row = {"born": b["born"], "mu2": b["mu_squared_GeV2"], "positive_order": None, "five": None}
            mrow = {}
            for conv in ("raw", "exp"):
                sch = b["schemes"][conv]
                cen_ = pairs(sch["unit_nl_2B_M2"], f"{ev} {s} {conv} unit_nl_2B_M2")
                five = pairs(sch["nl5_2B_M2"], f"{ev} {s} {conv} nl5_2B_M2")
                unc = {"2Re": [], "2Im": []}
                terms_out = {}
                for i, o in enumerate(ORDERS):
                    e = em[ev11][s11][conv][str(o)]
                    m = e["modelled_absolute_error"]
                    need(isinstance(m, list) and len(m) == 2 and all(isinstance(x, (int, float)) and math.isfinite(x) and x >= 0 for x in m),
                         f"eleven: {ev} {s} {conv} eps^{o} modelled_absolute_error not finite non-negative")
                    for tname, t in e["terms"].items():
                        for c in (0, 1):
                            need(abs(t[c]) <= m[c] * (1 + 1e-12), f"eleven: {ev} {s} {conv} eps^{o} term {tname} exceeds modelled error")
                    extra = [0.0, 0.0]
                    if o in ELEVEN_ANALYTIC_ZERO:
                        extra = [abs(cen_["2Re"][i]), abs(cen_["2Im"][i])]
                    for c, k in enumerate(("2Re", "2Im")):
                        unc[k].append(m[c] + extra[c])
                    terms_out[str(o)] = {"modelled_absolute_error": m, "analytic_zero_noise": extra,
                                         "dominant_term": e.get("dominant_term")}
                # per-graph sum
                gs = {"2Re": [0.0] * 5, "2Im": [0.0] * 5}
                scale_abs = [0.0] * 5
                for gid in sorted(b["graphs"]):
                    gv = pairs(b["graphs"][gid][conv], f"{ev} {s} {conv} graph {gid}")
                    for k in ("2Re", "2Im"):
                        for i in range(5):
                            gs[k][i] += gv[k][i]
                            scale_abs[i] = max(scale_abs[i], abs(gv[k][i]))
                gsum_dev = max(abs(gs[k][i] - cen_[k][i]) / (scale_abs[i] * 1e-13 + unc[k][i] + 1e-300) for k in ("2Re", "2Im") for i in range(5))
                need(gsum_dev <= 1.0, f"eleven: {ev} {s} {conv} per-graph series do not add to the published total ({gsum_dev:.3g})")
                # five = 5 x one
                d5 = max(abs(five[k][i] - 5 * cen_[k][i]) for k in ("2Re", "2Im") for i in range(5))
                tol5 = max(b["five_flavour_direct_max_abs"]["total"] * 4, 1e-14 * max(abs(x) for k in ("2Re", "2Im") for x in cen_[k]))
                need(d5 <= tol5, f"eleven: {ev} {s} {conv} five-flavour total != 5 x one ({d5:.3g} > {tol5:.3g})")
                row[conv] = {"central": cen_, "uncertainty": unc, "five": five,
                             "five_minus_5x_one_maxabs": max(d5, b["five_flavour_direct_max_abs"]["total"]),
                             "graph_abs_sum_eps0": [sum(abs(b["graphs"][g][conv][4][c]) for g in b["graphs"]) for c in (0, 1)]}
                mrow[conv] = {"graph_sum_minus_total_over_tolerance": gsum_dev, "five_minus_5x_one_maxabs": d5,
                              "five_flavour_direct_sum_residual": b["five_flavour_direct_max_abs"]["total"],
                              "five_over_one_eps0": [five[k][4] / cen_[k][4] for k in ("2Re", "2Im")],
                              "error_terms": terms_out}
            # positive-order pieces (raw finite) from the eleven's Laurent-block decomposition
            cb = E["evidence"]["cancellation"][ev11][s11]["laurent_blocks"]
            pm = [cb["Pi-1 J+1 (C_F and C_F-C_A/2)"][c] + cb["Pi-1 J+1 (non-Abelian)"][c] for c in (0, 1)]
            row["positive_order"] = {"Pi_q[-1] x X[1]": pm, "Pi_q[1] x X[-1]": cb["Pi+1 J-1"], "Pi_q[0] x X[0]": cb["Pi0 J0"]}
            blocks = [sum(v[c] for v in cb.values()) for c in (0, 1)]
            need(all(abs(blocks[c] - row["raw"]["central"][("2Re", "2Im")[c]][4]) <= 1e-12 * max(abs(v[c]) for v in cb.values()) + row["raw"]["uncertainty"][("2Re", "2Im")[c]][4]
                     for c in (0, 1)), f"eleven: {ev} {s} Laurent blocks do not add to the finite total")
            out[ev][s] = row
            meas[f"{ev}|{s}"] = mrow
    return out, meas


def boost_v(pt):
    m = pt["mt_GeV"]
    p3, p4 = pt["momenta_GeV"][2], pt["momenta_GeV"][3]
    d = p3[0] * p4[0] - p3[1] * p4[1] - p3[2] * p4[2] - p3[3] * p4[3]
    return math.sqrt(1 - m ** 4 / d ** 2)


def cplx(d):
    return [complex(a, b) for a, b in zip(d["2Re"], d["2Im"])]


def half_ulp(x):
    return 0.5 * math.ulp(abs(x))


def up_sum(*xs):
    """Correctly rounded sum of non-negative terms, moved one ulp up: never below the exact sum (conservative)."""
    return math.nextafter(math.fsum(xs), math.inf)


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("--eleven-git")
    ap.add_argument("--eleven-file")
    ap.add_argument("--eleven-sha256")
    ap.add_argument("--eleven-points")
    ap.add_argument("--repo", default=str(HERE.parents[1]))
    ap.add_argument("--public-ref", default="origin/main")
    ap.add_argument("--unpinned", action="store_true")
    ap.add_argument("--twelve-dir", type=Path, default=HERE / "inputs" / "twelve")
    ap.add_argument("--twelve-sha256")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    try:
        rraw = (a.twelve_dir / "results.json").read_bytes()
        rsha = hashlib.sha256(rraw).hexdigest()
        need(not a.twelve_sha256 or rsha == a.twelve_sha256, f"twelve sha256 {rsha} != pinned {a.twelve_sha256}")
        R = strict_loads(rraw)
        craw = (a.twelve_dir / "fixtures" / "census-partners.json").read_bytes()
        cen = strict_loads(craw)
        E, src, pts = load_eleven(a)
    except Fail as e:
        print("FAIL:", e)
        return 1
    public = E.get("schema") == PUBLIC11
    rep = {"eleven_source": src, "checks": {}}
    try:
        # ---------------------------------------------------------------- ids
        ids1, ids5 = public11_ids(E, cen) if public else eleven_ids(E)
        t1 = {x["id"] for x in cen["bridge_bubble_one"] if x["class"] == "chain:Vq0|Bq|T1"}
        p12 = set(R["graphs"])
        p60 = {c["id"] for g in R["graphs"].values() for c in g["five_flavour_copies"]}
        need(len(p12) == 12 and len(p60) == 60, "twelve: 12 / 60 IDs")
        need(len(ids1) == 11 == len(set(ids1)) and set(ids1) == t1, "eleven IDs are not the census Vq0|Bq|T1 chains")
        need(len(ids5) == 55 == len(set(ids5)), "eleven: 55 unique five-flavour IDs")
        need(not (set(ids1) & p12) and not (set(ids5) & p60) and not (set(ids5) & p12), "ID overlap between the 11 and the 12")
        need(set(ids1) <= set(ids5), "eleven: one-flavour IDs not among the five-flavour copies (flavour-1 = parent)")
        rep["checks"]["ids"] = {"eleven_one": 11, "eleven_five": 55, "overlap_one": 0, "overlap_five": 0}
        if public:
            rep["checks"]["ids"].update({"union_one_unique": len(set(ids1) | p12), "union_five_unique": len(set(ids5) | p60),
                                         "duplicate_json_keys": 0})
            need(len(set(ids1) | p12) == 23 and len(set(ids5) | p60) == 115, "union: 23 / 115 unique directed IDs")
        # ---------------------------------------------------------------- conventions
        if public:
            obs = E.get("observable", "").lower()
            for word in ("bare", "hv", "unaveraged", "2 sum b* m2", "per unit n_l", "gev^-2", "[real, imaginary]"):
                need(word in obs, f"eleven: observable does not declare '{word}'")
            r_obs = R["observable"].lower() + " " + json.dumps(R["conventions"]).lower()
            for word in ("2 sum_{h,c} b^* m2", "per unit n_l", "unaveraged", "hv", "feynman gauge", "+i0", "bare", "g_s = |g_htt| = 1",
                         "exp(2 gamma_e eps)"):
                need(word in r_obs, f"twelve: convention '{word}' not declared")
            need(R["conventions"]["orders_physical"] == list(ORDERS), "twelve: physical orders")
            rep["checks"]["declared_conventions"] = ("eleven observable: bare HV unaveraged 2 sum B* M2 per unit n_l, GeV^-2, [2Re,2Im]; "
                                                     "twelve: HV, Feynman gauge, +i0, bare, g_s=|g_Htt|=1, raw/exp; the eleven's gauge, "
                                                     "couplings, +i0 and measure are measured below (and declared in its README)")
            V, meas = public11_view(E, pts, R)
        else:
            obs = (E.get("observable", "") + " " + json.dumps(E.get("conventions", ""))).lower()
            for word in ("per unit n_l", "feynman gauge", "hv", "bare", "exp(2 gamma_e eps)"):
                need(word in obs, f"eleven: convention '{word}' not declared")
            rep["checks"]["declared_conventions"] = "per unit n_l, Feynman gauge, HV, bare, raw/exp measure"
            V, meas = eleven_view(E), None
        status = "release" if (a.eleven_git or a.eleven_sha256) else "CANDIDATE (eleven not pinned)"
        out = {"schema": "pp-tth/qqbar-bridge-partners/union23/1", "status": status, "eleven_source": src,
               "twelve_source": {"file": "results.json", "sha256": rsha, "census_sha256": hashlib.sha256(craw).hexdigest()},
               "values": {}}
        if public:
            out["schema"] = "pp-tth/qqbar-bridge23/union23/2"
            out["orders"] = list(ORDERS)
            out["ids"] = {"one_flavour": {"eleven": sorted(ids1), "twelve": sorted(p12)},
                          "five_flavour": {"eleven": sorted(ids5), "twelve": sorted(p60)},
                          "names": {x["id"]: x["name"] for x in cen["bridge_bubble_one"] if x["id"] in set(ids1)}}
            for gid in sorted(p12):
                out["ids"]["names"][gid] = R["graphs"][gid]["native_name_one_flavour"]
            out["measured_conventions"] = {}
        no = len(ORDERS)
        for ev in EVENT_KEYS:
            # ------------------------------------------------------------ events / Born
            if not public and "events" in E and ev in E["events"]:
                e11, e12 = E["events"][ev], R["events"][ev]
                for k in ("mt_GeV", "mh_GeV", "momenta_GeV"):
                    need(e11[k] == e12[k], f"{ev}: event field {k} differs")
            if public:
                need(pts is not None, "eleven: public schema needs fixtures/points.json for the event check")
                pt = next((p for p in pts if p["name"] == P11_EVENT[ev]), None)
                need(pt is not None, f"eleven points: no {P11_EVENT[ev]}")
                e12 = R["events"][ev]
                for k in ("mt_GeV", "mh_GeV", "momenta_GeV"):
                    need(pt[k] == e12[k], f"{ev}: event field {k} differs (binary64)")
            for s in SCALES:
                b11 = V[ev][s]
                blk = R["values"][f"{ev}|{s}"]
                need(b11["born"] is not None and abs(b11["born"] - blk["born_colour_summed_GeV-2"]) <= 1e-15 * blk["born_colour_summed_GeV-2"],
                     f"{ev} {s}: Born differs ({b11['born']} vs {blk['born_colour_summed_GeV-2']})")
                if b11["five"] is not None:
                    need(b11["five"].get("five_minus_5x_one_maxabs", 0.0) <= 1e-14 * max(abs(x) for x in cplx(b11["raw"]["central"])),
                         f"{ev} {s}: eleven five-flavour total != 5 x one")
                for conv in ("raw", "exp"):
                    for k in ("2Re", "2Im"):
                        u = b11[conv]["uncertainty"][k]
                        need(len(u) == (no if public else len(R["conventions"]["orders"])) and all(math.isfinite(x) and x >= 0 for x in u),
                             f"{ev} {s} {conv} {k}: eleven uncertainties")
                if public:
                    need(b11["mu2"] == blk["mu2_GeV2"], f"{ev} {s}: mu^2 differs ({b11['mu2']} vs {blk['mu2_GeV2']})")
                    if s == "mu=mt":
                        need(b11["mu2"] == pt["mt_GeV"] * pt["mt_GeV"], f"{ev}: mu^2 != m_t^2 in binary64")
            # ------------------------------------------------------------ measure: exp and scale conversion of the eleven
            mlaw = {}
            for s in SCALES:
                raw, ex = cplx(V[ev][s]["raw"]["central"]), cplx(V[ev][s]["exp"]["central"])
                ur, ue = V[ev][s]["raw"]["uncertainty"], V[ev][s]["exp"]["uncertainty"]
                worst = 0.0
                for o in range(5):
                    pred = sum(raw[o - j] * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(o + 1))
                    tol = sum(math.hypot(ur["2Re"][o - j], ur["2Im"][o - j]) * (2 * GAMMA_E) ** j / math.factorial(j) for j in range(o + 1)) \
                        + math.hypot(ue["2Re"][o], ue["2Im"][o]) + 1e-14 * max(abs(x) for x in raw)
                    worst = max(worst, abs(pred - ex[o]) / tol)
                    need(abs(pred - ex[o]) <= tol, f"{ev} {s}: eleven exp != raw x exp(2 gamma_E eps) at order {o - 4}")
                mlaw[f"exp_law_{s}_max_residual_over_tolerance"] = worst
            hi, lo = V[ev]["mu=mt"]["raw"], V[ev]["mu2=1GeV2"]["raw"]
            L = 2 * math.log(R["values"][f"{ev}|mu=mt"]["mu2_GeV2"])
            A, B = cplx(hi["central"]), cplx(lo["central"])
            worst = 0.0
            for o in range(5):
                pred = sum(B[o - j] * L ** j / math.factorial(j) for j in range(o + 1))
                tol = sum(math.hypot(lo["uncertainty"]["2Re"][o - j], lo["uncertainty"]["2Im"][o - j]) * abs(L) ** j / math.factorial(j) for j in range(o + 1)) \
                    + math.hypot(hi["uncertainty"]["2Re"][o], hi["uncertainty"]["2Im"][o]) + 1e-13 * max(abs(x) for x in A + B)
                worst = max(worst, abs(pred - A[o]) / tol)
                need(abs(pred - A[o]) <= tol, f"{ev}: eleven violates the (mu^2)^(2eps) measure at order {o - 4}")
            mlaw["scale_law_raw_max_residual_over_tolerance"] = worst
            # ------------------------------------------------------------ measured orientation / normalisation (public schema)
            if public:
                v = boost_v(pt)
                orient = {"v_ttbar": v}
                for s in SCALES:
                    for conv in ("raw", "exp"):
                        t12 = R["values"][f"{ev}|{s}"][conv]["total"]["central"]
                        r12 = t12["2Im"][2] / (2 * math.pi * t12["2Re"][1])
                        r11 = V[ev][s][conv]["central"]["2Im"][2] / (math.pi / v * t12["2Re"][1])
                        need(abs(r12 - 1) <= 1e-9, f"{ev} {s} {conv}: twelve orientation 2Im[-2]/(2pi 2Re[-3]) = {r12}")
                        need(abs(r11 - 1) <= 1e-9, f"{ev} {s} {conv}: eleven/twelve Coulomb orientation ratio = {r11}")
                        orient[f"{s}|{conv}"] = {"twelve_2Im[-2]_over_2pi_2Re[-3]": r12, "eleven_2Im[-2]_over_(pi/v)_twelve_2Re[-3]": r11}
                for s in SCALES:
                    out["measured_conventions"][f"{ev}|{s}"] = dict(meas[f"{ev}|{s}"], born_eleven=V[ev][s]["born"],
                                                                    born_twelve=R["values"][f"{ev}|{s}"]["born_colour_summed_GeV-2"],
                                                                    mu2_GeV2=V[ev][s]["mu2"])
                out["measured_conventions"][ev] = dict(mlaw, orientation=orient)
            # ------------------------------------------------------------ union
            for s in SCALES:
                blk = R["values"][f"{ev}|{s}"]
                row = {"mu2_GeV2": blk["mu2_GeV2"], "born_colour_summed_GeV-2": blk["born_colour_summed_GeV-2"]}
                for conv in ("raw", "exp"):
                    c12, d12 = blk[conv]["total"]["central"], blk[conv]["total"]["delta"]
                    c11, d11 = V[ev][s][conv]["central"], V[ev][s][conv]["uncertainty"]
                    if not public:
                        row[conv] = {"eleven": c11, "eleven_uncertainty": d11, "twelve": c12, "twelve_delta": d12,
                                     "union23": {k: [x + y for x, y in zip(c11[k], c12[k])] for k in ("2Re", "2Im")},
                                     "union23_uncertainty_linear": {k: [x + y for x, y in zip(d11[k], d12[k])] for k in ("2Re", "2Im")}}
                        continue
                    c12, d12 = ({k: c12[k][:no] for k in c12}, {k: d12[k][:no] for k in d12})
                    f12 = {k: blk[conv]["five_flavour_total"][k][:no] for k in ("2Re", "2Im")}
                    f12dev = blk[conv]["five_flavour_total_minus_5x_one_maxabs_physical_orders"]
                    need(max(abs(f12[k][i] - 5 * c12[k][i]) for k in f12 for i in range(no)) <= max(4 * f12dev, 1e-300),
                         f"{ev} {s} {conv}: twelve five-flavour total != 5 x one")
                    c5_11, d5_11 = V[ev][s][conv]["five"], V[ev][s][conv]["five_minus_5x_one_maxabs"]
                    u23 = {k: [x + y for x, y in zip(c11[k], c12[k])] for k in ("2Re", "2Im")}
                    rnd = {k: [half_ulp(x) for x in u23[k]] for k in u23}
                    unc = {k: [up_sum(d11[k][i], d12[k][i], rnd[k][i]) for i in range(no)] for k in u23}
                    f23 = {k: [x + y for x, y in zip(c5_11[k], f12[k])] for k in ("2Re", "2Im")}
                    func = {k: [up_sum(5 * d11[k][i], 5 * d12[k][i], d5_11, f12dev, half_ulp(f23[k][i]), half_ulp(5 * u23[k][i]),
                                       math.ulp(5 * (d11[k][i] + d12[k][i]))) for i in range(no)]
                            for k in u23}
                    row[conv] = {"unit_nl": {"eleven": c11, "eleven_uncertainty": d11, "twelve": c12, "twelve_delta": d12,
                                             "union23": u23, "union23_uncertainty": unc, "binary64_addition_half_ulp": rnd},
                                 "nl5": {"eleven": c5_11, "twelve": f12, "union23": f23, "union23_uncertainty": func,
                                         "union23_minus_5x_unit": {k: [f23[k][i] - 5 * u23[k][i] for i in range(no)] for k in u23}}}
                    g12 = [sum(abs(g[k][4]) for g in blk[conv]["graphs"].values()) for k in ("2Re", "2Im")]
                    need(len(blk[conv]["graphs"]) == 12, f"{ev} {s} {conv}: twelve per-graph values")
                    g11 = V[ev][s][conv]["graph_abs_sum_eps0"]
                    row[conv]["conditioning_eps0"] = {
                        k: {"eleven_graphwise": g11[c] / abs(c11[k][4]), "twelve_graphwise": g12[c] / abs(c12[k][4]),
                            "union23_graphwise": (g11[c] + g12[c]) / abs(u23[k][4]),
                            "summand_addition": (abs(c11[k][4]) + abs(c12[k][4])) / abs(u23[k][4])}
                        for c, k in enumerate(("2Re", "2Im"))}
                po11 = V[ev][s]["positive_order"]
                if po11 and not public:
                    t11 = [sum(v[0] for v in po11.values()), sum(v[1] for v in po11.values())]
                    p12_ = blk["positive_order_term_raw"]
                    row["positive_order_term_raw"] = {"eleven": t11, "twelve": [p12_["2Re"], p12_["2Im"]],
                                                      "union23": [t11[0] + p12_["2Re"], t11[1] + p12_["2Im"]],
                                                      "union23_eps0_raw": [row["raw"]["union23"]["2Re"][4], row["raw"]["union23"]["2Im"][4]]}
                elif public:
                    dec = blk["eps0_decomposition_raw"]["all_12"]
                    blocks = {}
                    for key in ("Pi_q[-1] x X[1]", "Pi_q[0] x X[0]", "Pi_q[1] x X[-1]"):
                        e11v, e12v = po11[key], [dec[key]["2Re"], dec[key]["2Im"]]
                        blocks[key] = {"eleven": e11v, "twelve": e12v, "union23": [e11v[0] + e12v[0], e11v[1] + e12v[1]]}
                    e12v = [dec["Pi_q[2] x X[-2]"]["2Re"], dec["Pi_q[2] x X[-2]"]["2Im"]]
                    blocks["Pi_q[2] x X[-2]"] = {"eleven": [0.0, 0.0], "twelve": e12v, "union23": e12v}
                    fin = [row["raw"]["unit_nl"]["union23"][k][4] for k in ("2Re", "2Im")]
                    blocks["union23_eps0_raw"] = fin
                    blocks["positive_order_fraction_of_eps0"] = [blocks["Pi_q[-1] x X[1]"]["union23"][c] / fin[c] for c in (0, 1)]
                    row["eps0_laurent_blocks_raw"] = blocks
                out["values"][f"{ev}|{s}"] = row
        rep["checks"].update({"events_born": "identical", "flavour": "per unit n_l; five = 5 x one", "measure": "exp and (mu^2)^(2eps) consistent",
                              "uncertainty": "finite, non-negative; union linear"})
        if public:
            rep["checks"].update({"regulator_orders": "eleven -4..0, twelve -4..1 (eps^1 stored); union on -4..0",
                                  "graph_sums": "11 per-graph series = published totals in all 8 event x scale x measure blocks",
                                  "scales": "mu^2 identical; mu = m_t equals the binary64 m_t^2",
                                  "orientation": "twelve 2pi identity and eleven/twelve Coulomb identity = 1 to <= 1e-9 in all 8 blocks",
                                  "uncertainty": "componentwise: eleven modelled_absolute_error (>= all its terms, incl. the triangle "
                                                 "scale-transport envelope) + analytic-zero noise + twelve delta + half ulp of the sum, "
                                                 "summed with fsum and rounded one ulp up"})
        out["checks"] = rep["checks"]
        out["branch_and_pi_q"] = ("Both sets share Pi_q(s) with (-s-i0)^(-eps); the producer of the 12 compared its closed-form Pi_q "
                                  "with the eleven-graph run to <= 1.5e-42 relative at both scales (results.json is built from that "
                                  "producer; see README).  The eleven's declared conventions are checked above.")
        out["authors1tev_qualification"] = ("Inherited from the eleven-graph review: the soft Abelian boxes D125/D126 have no dedicated "
                                            "independent transverse eps^1 anchor at 1 TeV (C_A Ward identity to 6.7e-6, COLLIER/MadLoop "
                                            "through eps^0, internal variations only); D042 independent eps^1 agrees to 7.5e-7 relative "
                                            "(~1e-13 on 2Im eps^0).  Kept until dedicated independent evidence arrives.")
        out["not_separately_gauge_invariant"] = ("The 23 are the Feynman-gauge reducible bridge class; gauge-parameter independence needs the "
                                                 "coupled n_l graphs and external-leg/counterterm pieces as well.  Bare.")
    except Fail as e:
        print("FAIL:", e)
        return 1
    except (KeyError, TypeError, IndexError, ValueError, ZeroDivisionError) as e:
        print("FAIL: eleven/twelve layout:", type(e).__name__, e)
        return 1
    if a.out:
        a.out.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n" if public else json.dumps(out, indent=1) + "\n")
    if not a.quiet:
        if public:
            v = out["values"]["archived|mu=mt"]["raw"]["unit_nl"]
            u, du = v["union23"], v["union23_uncertainty"]
        else:
            v = out["values"]["archived|mu=mt"]["raw"]
            u, du = v["union23"], v["union23_uncertainty_linear"]
        print("union23 archived mu=mt raw eps^0: 2Re %.10e +- %.1e, 2Im %.10e +- %.1e" % (u["2Re"][4], du["2Re"][4], u["2Im"][4], du["2Im"][4]))
        print("status:", out["status"])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
