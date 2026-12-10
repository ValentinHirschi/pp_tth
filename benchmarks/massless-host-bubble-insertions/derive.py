"""Route 1: exact, event-independent forms of the 54 graphs and their 16 n_l^1 partners -> forms.json.

Graphs are processed host family by host family (fixed labels).  Every distinct host tensor integral
(propagator set with powers, loop monomial) is computed once and shared by all graphs that use it
(graphs.host_integrate); the counts are written to forms.json.  Standard-library Python only.

    python3 -B derive.py            -> forms.json
"""
import json
import sys
import time
from fractions import Fraction as Fr

import common
import colour as C
import graphs as G


def fr2(z):
    return [str(z[0]), str(z[1])]


def npoly(p):
    return {str(k): fr2(v) for k, v in sorted(p.items())}


def mono_json(m):
    return [[list(k), n] for k, n in m]


def derive_one(rdata, channel):
    g = G.compute_graph(rdata, channel)
    ckeys = []
    for pn, res in g["parts"].items():
        for ck in res:
            if ck not in ckeys:
                ckeys.append(ck)
    colour = []
    nl1 = g["bubble"]["content"] == "light-quark loop"
    basis = C.BASIS_NL1 if nl1 else C.BASIS_NL0
    for ck in ckeys:
        ov, nn = g["kappas"][ck]
        split = C.casimir_split(ov, {k: C.n_mul(b, nn) for k, b in basis.items()})
        colour.append(dict(key=repr(ck), overlap=npoly(ov), norm=npoly(nn),
                           casimir={k: fr2(v) for k, v in split.items()}))
    parts = {}
    for pn, res in g["parts"].items():
        parts[pn] = {str(ckeys.index(ck)): [[mono_json(m), f.to_json()] for m, f in sorted(res.items(), key=lambda kv: repr(kv[0]))]
                     for ck, res in res.items()}
    b = g["bubble"]
    return dict(phase=g["phase"], sign=str(g["sign"]), aut=str(g["aut"]), born_side=g["h_next_to"],
                bubble_kind=b["kind"], bubble_content=b["content"], colour=colour, parts=parts)


def main():
    graphs = common.load_graphs()
    routes = common.load_routes()
    fams = {}
    for g in graphs:
        fams.setdefault(g["host_family_fixed"], []).append(g)
    out = {"schema": "massless-host-bubble-forms/1",
           "form_convention": "2<B|G> = i^phase * sign/aut * 2/(16 pi^2)^2 * sum_parts sum_colour kappa_SU3 * sum_mono form(eps) * Omega(mono)"
                              " * (mu^2/s)^{2 eps} e^{2 pi i eps} [e^{2 gamma_E eps} for exp];  form = sum RF(eps) prod Gamma(1+c eps)^n;"
                              " ('Y','Y') carries powers of Y = -s;  kappa = overlap/norm (SU(N) polynomials, [re, im] Fractions).",
           "graphs": {}, "families": {}}
    t_all = time.time()
    for fam in sorted(fams):
        t0 = time.time()
        c0, k0 = G.HOST_STATS["calls"], G.HOST_STATS["computed"]
        for g in fams[fam]:
            rec = derive_one(routes[g["id"]], g["channel"])
            rec.update(name=g["name"], channel=g["channel"], role=g["role"])
            out["graphs"][g["id"]] = rec
        out["families"][fam] = dict(graphs=len(fams[fam]), wp1_graphs=sum(1 for g in fams[fam] if g["role"] == "WP1"),
                                    host_integral_uses=G.HOST_STATS["calls"] - c0,
                                    host_integrals_computed=G.HOST_STATS["computed"] - k0,
                                    seconds=round(time.time() - t0, 3))
        print("%-12s graphs %2d  host integrals computed %4d  uses %4d  %.1f s" % (
            fam, len(fams[fam]), out["families"][fam]["host_integrals_computed"], out["families"][fam]["host_integral_uses"],
            time.time() - t0), flush=True)
    out["totals"] = dict(host_integrals_computed=G.HOST_STATS["computed"], host_integral_uses=G.HOST_STATS["calls"],
                         seconds=round(time.time() - t_all, 3))
    path = common.HERE / (sys.argv[1] if len(sys.argv) > 1 else "forms.json")
    path.write_text(json.dumps(out, separators=(",", ":"), sort_keys=True) + "\n")
    print("wrote", path.name, path.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
