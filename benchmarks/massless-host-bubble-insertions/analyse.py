"""Values, pair relations and structural zeros from forms.json -> results.json (standard library only).

    python3 -B analyse.py [forms.json] [results.json]

Charts: archived 500 GeV and authors' 1 TeV events x (mu = m_t, mu^2 = 1 GeV^2) x (raw, exp) measure.
Orders eps^-3 .. eps^1 (eps^1 is given for convenience; the leading pole of every graph is eps^-3 or eps^-2).
Per graph: the value of the graph and, for gluon/ghost-loop insertions, its metric and longitudinal parts;
per colour structure (Casimir monomial) fragments of the graph value.  Per gluon-loop/ghost-loop pair on the
same host: the transverse sums (metric, longitudinal, both) and the relation to the n_l^1 partner,
    V[gluon loop] + V[ghost loop] = (C_A/T_F) r(eps) V[light-quark loop],  r(eps) = -(5 - 3 eps)/(4 (1 - eps)),
which holds part by part.  No sum over graphs other than these pair sums is formed.
"""
import gzip
import json
import math
import sys
import time
from fractions import Fraction as Fr

import common
import colour as C
import exact as X
import kinematics as K
import observable as O

ORD = common.ORDERS
NMAX = max(ORD)
CAS_SU3 = {"CA^2": 9.0, "CA*CF": 4.0, "CF^2": 16.0 / 9.0, "CA*TF": 1.5, "CF*TF": 2.0 / 3.0}
R_SERIES = {n: (-1.25 if n == 0 else -0.5) for n in range(12)}          # r(eps) = -(5 - 3 eps)/(4 (1 - eps))


def load_forms(path):
    F = json.loads(open(path).read())
    G = {}
    for gid, g in F["graphs"].items():
        parts = {}
        for pn, byck in g["parts"].items():
            parts[pn] = {int(ck): [(tuple((tuple(k), n) for k, n in m), X.Form.from_json(fj)) for m, fj in rows]
                         for ck, rows in byck.items()}
        col = []
        for c in g["colour"]:
            ov = {int(k): (Fr(a), Fr(b)) for k, (a, b) in c["overlap"].items()}
            nn = {int(k): (Fr(a), Fr(b)) for k, (a, b) in c["norm"].items()}
            col.append(dict(kappa=C.n_eval(ov, 3) / C.n_eval(nn, 3),
                            casimir={k: complex(float(Fr(a)), float(Fr(b))) for k, (a, b) in c["casimir"].items()}))
        G[gid] = dict(g, parts=parts, colour=col)
    return F, G


def series_cache(G):
    """Laurent series of every stored form (event independent), computed once"""
    cache = {}
    for gid, g in G.items():
        for pn, byck in g["parts"].items():
            for ck, rows in byck.items():
                for i, (m, f) in enumerate(rows):
                    cache[(gid, pn, ck, i)] = O.form_series(f, NMAX + 6)
    return cache


def mono_coeff_fn(g, ev, ovq, omg):
    if g["channel"] == "gg":
        side = g["born_side"]
        if side not in omg:
            omg[side] = O.GGOverlap(ev, side)
        return omg[side]
    ov = ovq[g["born_side"]]
    return lambda m: ov if m == () else 0


def graph_values(gid, g, ser, mc, ev, mu2, meas):
    """{'parts': {pn: series}, 'casimir': {basis: series of the graph value with kappa -> 1 per basis element}}"""
    q = K.vadd((1, ev["p1"]), (1, ev["p2"]))
    s = K.dot(q, q).real
    pre = (1j ** (g["phase"] % 4)) * Fr(g["sign"]) / Fr(g["aut"]) / (16 * math.pi ** 2) ** 2 * 2
    pre = complex(pre)
    sc = O.scale_series(mu2, s, meas, NMAX + 6)
    parts, cas = {}, {}
    for pn, byck in g["parts"].items():
        tot = {}
        for ck, rows in byck.items():
            col = g["colour"][ck]
            raw = {}
            for i, (m, f) in enumerate(rows):
                c = mc(m)
                if c == 0:
                    continue
                for k, v in ser[(gid, pn, ck, i)].items():
                    raw[k] = raw.get(k, 0) + c * v
            for k, v in raw.items():
                tot[k] = tot.get(k, 0) + col["kappa"] * v
            for b, cb in col["casimir"].items():
                if cb == 0:
                    continue
                d = cas.setdefault(b, {})
                for k, v in raw.items():
                    d[k] = d.get(k, 0) + cb * v
        parts[pn] = {k: pre * v for k, v in O.cseries_mul(tot, sc, NMAX).items()}
    cas = {b: {k: pre * v for k, v in O.cseries_mul(d, sc, NMAX).items()} for b, d in cas.items()}
    return parts, cas


def ser_add(*ss):
    out = {}
    for s in ss:
        for k, v in s.items():
            out[k] = out.get(k, 0) + v
    return out


def fmt(s):
    """2<B|G> = 2Re + i 2Im, orders ORD"""
    return {"two_re": [complex(s.get(o, 0)).real for o in ORD], "two_im": [complex(s.get(o, 0)).imag for o in ORD]}


def leading(s, rel=1e-20):
    big = max([abs(v) for v in s.values()] or [0])
    for o in ORD:
        if abs(s.get(o, 0)) > rel * big and big > 0:
            return o
    return None


def rel_diff(a, b):
    big = max([abs(v) for o, v in a.items() if o <= NMAX] + [abs(v) for o, v in b.items() if o <= NMAX] + [0])
    d = max([abs(a.get(o, 0) - b.get(o, 0)) for o in ORD] + [0])
    return d / big if big else d, big


def released_partner(name, evn, sc, meas, pol, ina, short):
    """released n_l^1 partner value (complex series) or None"""
    if name in ("D014", "D017"):
        key = "%s|%s|%s" % (evn, sc, meas)
        if key not in pol["charts"]:
            return None
        fr = pol["charts"][key]["fragments"][name + ":full"]
        return {o: complex(a, b) for o, a, b in zip(fr["orders"], fr["two_re"], fr["two_im"])}
    if name in ("D032", "D034", "D037", "D039", "D098", "D106"):
        key = "%s|%s" % (evn, "mu=mt" if sc == "mu=mt" else "mu2=1GeV2")
        g = ina["values"][key][meas]["graphs"][name]
        return {o: complex(a, b) for o, a, b in zip(ina["orders"], g["2Re"], g["2Im"])}
    if name in ("D0311", "D0313") and evn == "archived" and sc == "mu=mt":
        rec = _find_short(short, name)
        if rec is None:
            return None
        return {o: complex(float(x), 0.0) for o, x in zip(range(-4, 1), rec[meas])}
    return None


def _find_short(d, name):
    stack = [d]
    while stack:
        x = stack.pop()
        if isinstance(x, dict):
            if x.get("name") == name and "raw" in x and "exp" in x:
                return x
            stack.extend(x.values())
        elif isinstance(x, list):
            stack.extend(x)
    return None


def structural_zero_check(G, graphs_meta):
    """exact check: in every opposite-beam-type reference (e1.p2 = e2.p1 = 0) the gg H253 graphs vanish identically:
    after dropping monomials with e1.p2 or e2.p1, the colour-weighted forms cancel per Casimir element, exactly."""
    out = {}
    for gm in graphs_meta:
        if gm["channel"] != "gg" or gm["host_family_fixed"] != "H253ad5e36e":
            continue
        g = G[gm["id"]]
        res = {}
        for pn, byck in g["parts"].items():
            acc = {}
            n_dropped = 0
            for ck, rows in byck.items():
                cas = json_colour[gm["id"]][ck]["casimir"]
                for m, f in rows:
                    keys = [k for k, n in m]
                    if ("e1", "p2") in keys or ("e2", "p1") in keys:
                        n_dropped += 1
                        continue
                    for b, (re, im) in cas.items():
                        for comp, c in (("re", Fr(re)), ("im", Fr(im))):
                            if c == 0:
                                continue
                            kk = (b, comp, m)
                            acc[kk] = acc[kk] + f * c if kk in acc else f * c
            nz = [repr(k) for k, f in acc.items() if not f.is_zero()]
            res[pn] = dict(colour_weighted_monomials=len(acc), monomials_with_e1p2_or_e2p1=n_dropped, nonzero_after_cancellation=nz,
                           exact_zero=not nz)
        out[gm["name"]] = dict(id=gm["id"], role=gm["role"], parts=res)
    return out


json_colour = {}


def main():
    fpath = common.HERE / (sys.argv[1] if len(sys.argv) > 1 else "forms.json")
    rpath = common.HERE / (sys.argv[2] if len(sys.argv) > 2 else "results.json")
    t0 = time.time()
    Fraw, G = load_forms(fpath)
    for gid, g in Fraw["graphs"].items():
        json_colour[gid] = g["colour"]
    meta = common.load_graphs()
    M = {g["id"]: g for g in meta}
    ser = series_cache(G)
    t_series = time.time() - t0
    pol = json.load(open(common.POL14))
    ina = json.load(open(common.INA))
    short = json.load(gzip.open(common.GG_SHORT))
    results = {"schema": "massless-host-bubble-results/1", "orders": ORD, "charts": [common.chart_key(*c) for c in common.CHARTS],
               "graphs": {}, "pairs": {}, "costs_seconds": {}}
    vals = {}
    per_event = {}
    for evn in ("archived", "authors1tev"):
        te = time.time()
        ev = K.load_event(common.EVENTS[evn])
        ovq = K.qq_born_overlaps(ev)
        omg = {}
        for sc in ("mu=mt", "mu2=1"):
            mu2 = ev["mt"] ** 2 if sc == "mu=mt" else 1.0
            for meas in ("raw", "exp"):
                ck = common.chart_key(evn, sc, meas)
                for gid, g in G.items():
                    mc = mono_coeff_fn(g, ev, ovq, omg)
                    parts, cas = graph_values(gid, g, ser, mc, ev, mu2, meas)
                    vals[(gid, ck)] = (parts, cas)
        per_event[evn] = time.time() - te
    # ---------------------------------------------------------------- per graph
    for gm in meta:
        gid = gm["id"]
        g = G[gid]
        rec = {k: gm[k] for k in ("name", "route_name", "cell", "channel", "role", "bubble", "dressed_line", "host_family_fixed",
                                  "host_family_cross", "mode", "partner")}
        rec["label"] = ("individually gauge-dependent piece (Feynman gauge); metric and longitudinal parts given"
                        if gm["gauge_dependent_piece"] else
                        ("n_l^1 partner (calibration / relation input, one light flavour, T_F = 1/2)" if gm["role"].startswith("partner")
                         else "single graph (Feynman gauge)"))
        rec["born_side"] = g["born_side"]
        rec["colour"] = [dict(casimir=cj["casimir"], kappa_su3=[c["kappa"].real, c["kappa"].imag])
                         for cj, c in zip(json_colour[gid], g["colour"])]
        rec["values"] = {}
        lead = None
        for c in common.CHARTS:
            ck = common.chart_key(*c)
            parts, cas = vals[(gid, ck)]
            full = ser_add(*parts.values())
            v = {"graph": fmt(full)}
            if set(parts) == {"metric", "longitudinal"}:
                v["metric"] = fmt(parts["metric"])
                v["longitudinal"] = fmt(parts["longitudinal"])
            v["colour_fragments"] = {b: fmt(s) for b, s in sorted(cas.items())}
            rec["values"][ck] = v
            lo = leading(full)
            if lo is not None:
                lead = lo if lead is None else min(lead, lo)
        rec["leading_order"] = lead
        results["graphs"][gid] = rec
    # ---------------------------------------------------------------- pairs and relations
    pairs = {}
    for gm in meta:
        if gm["role"] == "WP1" and gm["partner"]:
            pairs.setdefault(gm["partner"]["id"], []).append(gm)
    worst_rel_own, worst_rel_released = 0.0, 0.0
    for pid, members in sorted(pairs.items(), key=lambda kv: kv[1][0]["name"]):
        members = sorted(members, key=lambda m: m["bubble"])        # ghost loop, gluon loop
        assert [m["bubble"] for m in members] == ["ghost loop", "gluon loop"], members
        pm = M[pid]
        key = "%s+%s" % (members[1]["name"], members[0]["name"])
        prec = dict(gluon_loop=members[1]["id"], ghost_loop=members[0]["id"], host_family_fixed=pm["host_family_fixed"],
                    channel=pm["channel"], partner=dict(id=pid, name=pm["name"], where=pm["role"].split("-")[1]),
                    label="transverse pair sum on one host; still a gauge-dependent subset, not a channel total",
                    charts={})
        for c in common.CHARTS:
            ck = common.chart_key(*c)
            pg, _ = vals[(members[1]["id"], ck)]
            ph, _ = vals[(members[0]["id"], ck)]
            pq, _ = vals[(pid, ck)]
            out = {}
            for pn in ("metric", "longitudinal"):
                ssum = ser_add(pg[pn], ph[pn])
                pred = {k: 6 * v for k, v in O.cseries_mul(R_SERIES, pq[pn], NMAX).items()}
                d, big = rel_diff(ssum, pred)
                out[pn] = dict(sum=fmt(ssum), relation_rel_diff_own_partner=d)
                worst_rel_own = max(worst_rel_own, d if big > 1e-30 else 0.0)
            tsum = ser_add(pg["metric"], pg["longitudinal"], ph["metric"], ph["longitudinal"])
            out["transverse_sum"] = fmt(tsum)
            predown = {k: 6 * v for k, v in O.cseries_mul(R_SERIES, ser_add(pq["metric"], pq["longitudinal"]), NMAX).items()}
            d, big = rel_diff(tsum, predown)
            out["relation_rel_diff_own_partner"] = d
            out["scale"] = big
            rel = released_partner(pm["name"], c[0], c[1], c[2], pol, ina, short)
            if rel is not None:
                predrel = {k: 6 * v for k, v in O.cseries_mul(R_SERIES, rel, NMAX).items()}
                comp = {o: v for o, v in tsum.items() if o <= max(rel)}
                d2, big2 = rel_diff(comp, {o: v for o, v in predrel.items() if o <= max(rel)})
                out["prediction_from_released_partner"] = fmt(predrel)
                out["relation_rel_diff_released_partner"] = d2
                if big > 1e-30:
                    worst_rel_released = max(worst_rel_released, d2)
                else:
                    out["note"] = "pair sum and released partner are both zero within binary64 noise (absolute %.1e vs %.1e)" % (big, big2)
            prec["charts"][ck] = out
        pairs_key = key
        results["pairs"][pairs_key] = prec
    results["relation_summary"] = dict(
        pairs=len(results["pairs"]), worst_rel_diff_own_partner_nonzero_pairs=worst_rel_own,
        worst_rel_diff_released_partner_nonzero_pairs=worst_rel_released,
        relation="V[gluon loop] + V[ghost loop] = (C_A/T_F) r(eps) V[light-quark loop] part by part, r = -(5-3eps)/(4(1-eps)), C_A/T_F = 6")
    results["structural_zeros"] = structural_zero_check(G, meta)
    results["costs_seconds"] = dict(laurent_series_of_all_forms_one_off=round(t_series, 3),
                                    per_event_all_70_graphs_8_scale_measure_charts={k: round(v, 3) for k, v in per_event.items()},
                                    total=round(time.time() - t0, 3))
    common.add_uncertainty(results)
    rpath.write_text(json.dumps(results, separators=(",", ":"), sort_keys=True) + "\n")
    print("wrote", rpath.name, rpath.stat().st_size, "bytes;", "relation worst (own partner) %.2e, (released) %.2e" % (worst_rel_own, worst_rel_released),
          "time %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
