"""R2: leading-order and exp/raw check that does not share the order window of products.py.

For every graph of a products.json (both events, both scales, routes A and B where present):
  (1) expected leading order = lead(F_X) + lead(M), each read from the input series themselves
      (F_X: closed-form factor series of chains.py; M: route-A heavy series, native-currents-*.json or closed-higgs-A.json),
      lead = lowest order whose coefficient exceeds 1e-10 of the largest coefficient at orders <= 1;
      the reported orders must be exactly expected_lead .. 0;
  (2) the full raw series G = 2 F_X * M is rebuilt here (own convolution, all orders from the true leading pole) and the
      reported raw route-A values must equal it at every reported order (<= 1e-10 of the largest |G| order);
  (3) the reported exp values (route A and route B) must equal exp(2 gamma_E eps) x [full raw series] at every order,
      where the full raw series is G (route A) or the reported raw route-B series, which must start at the expected
      leading order (<= 1e-12 of the largest coefficient).
  run.sh leadcheck.py PRODUCTS.json INDIR OUT.json
"""
import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).parent))
from chains import factors, laurent  # noqa: E402

mp.mp.dps = 30
EVS = ("archived", "authors")
SCALES = ("mu_mt", "mu2_1")


def lead_of(ser):
    ref = max(abs(v) for k, v in ser.items() if k <= 1)
    return min(k for k, v in ser.items() if k <= 1 and abs(v) > mp.mpf("1e-10") * ref)


def times_exp(ser, L, hi=0):
    lo = min(ser)
    return {o: sum(ser[o - j] * L ** j / mp.factorial(j) for j in range(0, o - lo + 1) if (o - j) in ser) for o in range(lo, hi + 1)}


def main(prod, indir, outp):
    P = json.load(open(prod))
    od = Path(indir)
    inv = json.load(open(od / "invariants.json"))
    NA = {ev: json.load(open(od / f"native-currents-{ev}.json")) for ev in EVS}
    TA = json.load(open(od / "closed-higgs-A.json"))
    res = {"products_file": str(prod), "graphs": {}, "failed": []}
    g2 = 2 * mp.euler
    for gid, r in sorted(P["graphs"].items(), key=lambda kv: kv[1]["name"]):
        name = r["name"]
        X, arg = r["factors"]["light"][1], r["factors"]["light"][2]
        hk = r["factors"]["heavy"][1]
        rows = {}
        bad = []
        for ev in EVS:
            for sc in SCALES:
                mu2 = mp.mpf(inv[ev]["mt"]) ** 2 if sc == "mu_mt" else mp.mpf(1)
                F = laurent(factors(mp.mpf(inv[ev][arg]), mu2)[X], -2, 5)
                if hk == "TH":
                    M = {int(k): mp.mpc(*v) for k, v in TA["events"][ev]["scales"][sc]["M_TH"].items()}
                else:
                    M = {int(k): mp.mpc(*v) for k, v in NA[ev]["scales"][sc]["words"][hk]["M1"].items()}
                lF, lM = lead_of(F), lead_of(M)
                lead = lF + lM
                Ft = {k: v for k, v in F.items() if k >= lF}
                Mt = {k: v for k, v in M.items() if k >= lM}
                G = {o: 2 * sum(Ft[i] * Mt[o - i] for i in Ft if (o - i) in Mt) for o in range(lead, 1)}
                Gexp = times_exp(G, g2)
                blk = r["values"][f"{ev}|{sc}"]
                rep = sorted(int(k) for k in blk["raw"]["A"])
                d = {"expected_lead": lead, "lead_F": lF, "lead_M": lM, "reported_orders": [rep[0], rep[-1]]}
                if rep != list(range(lead, 1)):
                    bad.append(f"{ev}|{sc}: reported orders {rep[0]}..{rep[-1]}, expected {lead}..0")
                ref = max(abs(v) for v in G.values())
                refe = max(abs(v) for v in Gexp.values())
                rawA = {int(k): mp.mpc(*v) for k, v in blk["raw"]["A"].items()}
                expA = {int(k): mp.mpc(*v) for k, v in blk["exp"]["A"].items()}
                d["raw_A_vs_rebuilt"] = float(max(abs(rawA.get(o, 0) - G[o]) for o in G) / ref)
                d["exp_A_vs_exp_x_full_raw"] = float(max(abs(expA.get(o, 0) - Gexp[o]) for o in Gexp) / refe)
                if d["raw_A_vs_rebuilt"] > 1e-10:
                    bad.append(f"{ev}|{sc}: raw A differs from the rebuilt full series by {d['raw_A_vs_rebuilt']:.2e}")
                if d["exp_A_vs_exp_x_full_raw"] > 1e-12:
                    bad.append(f"{ev}|{sc}: exp A differs from exp(2 gamma_E eps) x full raw by {d['exp_A_vs_exp_x_full_raw']:.2e}")
                if "B" in blk["raw"]:
                    rawB = {int(k): mp.mpc(*v) for k, v in blk["raw"]["B"].items()}
                    expB = {int(k): mp.mpc(*v) for k, v in blk["exp"]["B"].items()}
                    if not rawB or min(rawB) != lead:
                        bad.append(f"{ev}|{sc}: route B raw starts at {min(rawB) if rawB else None}, expected {lead}")
                    else:
                        BE = times_exp(rawB, g2, hi=max(rawB))
                        refb = max(abs(v) for v in BE.values())
                        d["exp_B_vs_exp_x_raw_B"] = float(max(abs(expB.get(o, 0) - BE[o]) for o in BE) / refb)
                        if d["exp_B_vs_exp_x_raw_B"] > 1e-12:
                            bad.append(f"{ev}|{sc}: exp B differs from exp x raw B by {d['exp_B_vs_exp_x_raw_B']:.2e}")
                rows[f"{ev}|{sc}"] = d
        res["graphs"][name] = {"factor": X, "heavy": hk, "blocks": rows, "result": "PASS" if not bad else "FAIL", "failures": bad}
        if bad:
            res["failed"].append(name)
    res["summary"] = {"graphs": len(res["graphs"]), "failed": len(res["failed"]), "passed": len(res["graphs"]) - len(res["failed"])}
    json.dump(res, open(outp, "w"), indent=1)
    print(json.dumps(res["summary"]), res["failed"])


if __name__ == "__main__":
    main(*sys.argv[1:4])
