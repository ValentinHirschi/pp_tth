"""The 16 pure-gauge s-channel chains of the q qbar n_l^0 cell (bare, HV, Feynman gauge).

Graphs: Vq0|B|B'|T0 (B, B' in {gluon bubble Bg, ghost bubble Bgh}; 8 graphs) and Vq1-X|B|T0
(X = A Abelian or NA with g g g; B in {Bg, Bgh}; 8 graphs).  Each graph is c_G(eps) <B|B_k> with
k the Born diagram (H next to t / tbar) and c_G the product of two scalar one-loop factors
(the q^mu q^nu parts of every bubble vanish against the conserved massless quark current).

Route A (closed form): c_G from the D-dimensional closed forms of the factors
   pi_gl = C_A (6D-5)/(4(D-1)) B0 m,  pi_gh = C_A/(4(D-1)) B0 m,
   F_A = (C_F - C_A/2)(-2 sC0 - (3+2eps) B0) m,  F_NA = -(C_A/2) B0 m
 (first-principles checks of these four formulas: factor_check.py), Born overlaps from explicit
 Dirac traces (public partners analytic.born_overlaps), mpmath 40 digits, Cauchy circle.
Route B (ratio to an independent native graph): the public native value of the light-bubble sibling
 (qqbar-bridge-partners/results.json, the graph with one gauge bubble replaced by the light bubble)
 times the analytic ratio pi_X/pi_q.  For the two-gauge-bubble chains both siblings are used
 (B1: keep the gluon bubble native, B2: keep the ghost bubble native, where both exist).

  run.sh chains.py PUB_ROOT CENSUS.json OUT.json
"""
import json
import sys
import time
from pathlib import Path

import mpmath as mp

ORD = list(range(-4, 2))     # -4..1 (eps^1 reported, not required)
CF, CA, TF = mp.mpf(4) / 3, mp.mpf(3), mp.mpf(1) / 2


def laurent(f, lo, hi, rho=mp.mpf("0.2"), M=128):
    pts = [rho * mp.expj(2 * mp.pi * (j + mp.mpf(1) / 2) / M) for j in range(M)]
    vals = [f(z) for z in pts]
    return {k: sum(v * pts[j] ** (-k) for j, v in enumerate(vals)) / M for k in range(lo, hi + 1)}


def factors(s, mu2):
    def rG(e):
        return mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e)

    def ms(e):
        return mp.power(s, -e) * mp.expj(mp.pi * e) * mp.power(mu2, e) / (16 * mp.pi ** 2)

    def B0(e):
        return rG(e) / (e * (1 - 2 * e)) * ms(e)

    def sC0(e):
        return rG(e) / e ** 2 * ms(e)
    return {"q": lambda e: -TF * 2 * (2 - 2 * e) / (3 - 2 * e) * B0(e),
            "Bg": lambda e: CA * (6 * (4 - 2 * e) - 5) / (4 * (3 - 2 * e)) * B0(e),
            "Bgh": lambda e: CA / (4 * (3 - 2 * e)) * B0(e),
            "Vq1-A": lambda e: (CF - CA / 2) * (-2 * sC0(e) - (3 + 2 * e) * B0(e)),
            "Vq1-NA": lambda e: -(CA / 2) * B0(e)}


def main(pub, census, outp):
    t0 = time.perf_counter()
    mp.mp.dps = 40
    pub = Path(pub)
    sys.path.insert(0, str(pub / "benchmarks" / "qqbar-bridge-partners"))
    import analytic as AN  # public: event fixtures and explicit-trace Born overlaps
    C = json.load(open(census))
    light = json.load(open(pub / "benchmarks/qqbar-bridge-partners/results.json"))
    lgr = {g["native_name_one_flavour"]: (gid, g) for gid, g in light["graphs"].items()}
    # light siblings by spine
    lspine = {"|".join(g["spine"]): name for name, (gid, g) in lgr.items()}
    chains = {gid: g for gid, g in C["graphs"].items() if g["census_class"].startswith("chain:") and g["census_class"].endswith("|T0")}
    assert len(chains) == 16, len(chains)
    evs = AN.load_events()
    blocks = {"archived": ("archived", "archived"), "authors": ("authors1tev", "authors1tev")}
    out = {"schema": "qq-nl0-products/chains/1", "orders": ORD, "graphs": {}, "blocks": {}}
    for evkey, (evname, lkey) in blocks.items():
        e = evs[evname]
        b0, b1, s = AN.born_overlaps(e)
        for scale, mu2 in (("mu_mt", e["mt_GeV"] ** 2), ("mu2_1", 1.0)):
            F = factors(mp.mpf(s), mp.mpf(mu2))
            ser = {k: laurent(f, -2, 4) for k, f in F.items()}
            lab = "%s|%s" % (lkey, "mu=mt" if scale == "mu_mt" else "mu2=1GeV2")
            lv = light["values"][lab]["raw"]["graphs"]
            out["blocks"][evkey + "|" + scale] = {"mu2": float(mu2), "s": float(s),
                                                   "born_overlap": [[b0.real, b0.imag], [b1.real, b1.imag]]}
            for gid, g in sorted(chains.items(), key=lambda kv: kv[1]["name"]):
                spine = list(g["spine"])
                k = 0 if spine[-1] == "T0:H@t" else 1
                assert spine[-1] in ("T0:H@t", "T0:H@tb")
                fac = spine[:-1]                      # e.g. ['Vq0','Bgh','Bg'] or ['Vq1-A','Bg']
                keys = [x for x in fac if x != "Vq0"]
                assert len(keys) == 2
                ov = mp.mpc(*((b0, b1)[k].real, (b0, b1)[k].imag))

                def conv(a, b, o):
                    return sum(a[i] * b[o - i] for i in range(-2, 5) if (o - i) in b and i in a)
                A = {o: 2 * conv(ser[keys[0]], ser[keys[1]], o) * ov for o in ORD}
                # route B: replace one gauge bubble of the spine by the light bubble Bq -> public native graph
                routesB = {}
                for j, x in enumerate(fac):
                    if x not in ("Bg", "Bgh"):
                        continue
                    sib = list(fac)
                    sib[j] = "Bq"
                    sname = lspine.get("|".join(sib + [spine[-1]]))
                    if sname is None:
                        continue
                    sid, _ = lgr[sname]
                    nat = {o: mp.mpc(lv[sid]["2Re"][o + 4], lv[sid]["2Im"][o + 4]) for o in ORD}
                    ratio = laurent(lambda z, x=x: F[x](z) / F["q"](z), 0, 6)
                    routesB["B_keep_%s_native_%s" % ("+".join(y for i, y in enumerate(fac) if i != j and y != "Vq0"), sname)] = {
                        o: sum(nat[o - i] * ratio[i] for i in range(0, 6) if (o - i) in nat) for o in ORD}
                rec = out["graphs"].setdefault(gid, {"name": g["name"], "spine": "|".join(g["spine"]), "family": g["inventory_family"],
                                                     "born_diagram": "H next to t" if k == 0 else "H next to tbar", "values": {}})
                blk = {"A_closed_form": {"2Re": [float(mp.re(A[o])) for o in ORD], "2Im": [float(mp.im(A[o])) for o in ORD]}}
                for name, B in routesB.items():
                    blk[name] = {"2Re": [float(mp.re(B[o])) for o in ORD], "2Im": [float(mp.im(B[o])) for o in ORD]}
                    scale_ref = max(abs(A[o]) for o in range(-4, 1))
                    blk[name]["max_abs_diff_physical_orders"] = float(max(abs(A[o] - B[o]) for o in range(-4, 1)))
                    blk[name]["max_rel_to_largest_physical"] = float(max(abs(A[o] - B[o]) for o in range(-4, 1)) / scale_ref)
                rec["values"][evkey + "|" + scale] = blk
    out["seconds"] = time.perf_counter() - t0
    json.dump(out, open(outp, "w"), indent=1)
    worst = 0
    for gid, r in out["graphs"].items():
        for b, blk in r["values"].items():
            for k, v in blk.items():
                if k.startswith("B_"):
                    worst = max(worst, v["max_rel_to_largest_physical"])
        nb = sum(1 for k in blk if k.startswith("B_"))
        print(r["name"], r["spine"], "routesB", nb, "eps0 2Re archived mu_mt %.10e" % r["values"]["archived|mu_mt"]["A_closed_form"]["2Re"][4])
    print("worst A-B relative to largest physical coefficient:", worst, "seconds", out["seconds"])


if __name__ == "__main__":
    main(*sys.argv[1:4])
