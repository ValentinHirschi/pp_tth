"""Class A convention anchor, recomputed (new in this release of the V2/V3 check).

The frozen review states a 25-digit match with the public Class A open-top self-energies
(D5249 ... D5543) but ships no script or artifact for it.  This script rebuilds that
anchor with the bundled reviewer modules only: the reviewer's closed-top Compton parent
c_qp(eps) (indep_parents, n_gl = 96, through eps^2), Born, HELAS states, colour Gram and
closed-current normalisation (indep_kin / indep_freeze_blind conventions), times an
independently written one-loop top self-energy on the internal open-top propagator:

  Sigma(q) = C_F/(16 pi^2) Gamma(eps) int_0^1 dx [-(D-2) x qslash + D m] (Delta/mu^2)^(-eps),
  Delta = (1-x)(m^2 - x q^2),   D = 4 - 2 eps,   raw measure, mu = m_t,

inserted as S(q) [-i Sigma(q)] S(q).  The x-integrals use tanh-sinh at 50 digits and are
repeated at 65 digits.  Only the Class A *census* (graph -> closed beam, open-beam side)
is read from the public Class A results.json; values are compared in verify.py.

Output: check/out/class_a_anchor.json.gz (or --out PATH).
"""
import argparse
import datetime
import gzip
import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
SRC = Path(os.environ.get("C32_REVIEWER_SRC") or HERE.parent / "reviewer" / "src")
sys.path.insert(0, str(SRC))

from indep_kin import (  # noqa: E402
    REPO_ROOT,
    born_ordered,
    colour_project,
    external_states,
    frac_to_mpf,
    gamma1p_series,
    get_eye,
    get_gamma,
    gram_mpf,
    helicity_label,
    helicity_list,
    load_event,
    madd,
    mdot,
    mm,
    mscale,
    rmc,
    slash,
    top_prop,
    vsub,
)
from indep_parents import closed_top_c_qp_p1  # noqa: E402

CLASS_A_RESULTS = "benchmarks/gg-closed-higgs-open-top-self-energy/results.json"
CF = Fraction(4, 3)


def sigma_series(q, mt, mu2):
    """Return {n: (a_n, b_n)} for n = -1, 0, 1 with Sigma = C_F/(16pi^2) sum_n eps^n (a_n qslash + b_n m)."""
    q2 = mdot(q, q)
    mt2 = mt * mt
    assert q2 < mt2  # Euclidean: no cut on [0, 1]

    def I(j, k):
        f = lambda x: x ** j * mp.log((1 - x) * (mt2 - x * q2) / mu2) ** k if x < 1 else mp.mpf(0)
        return mp.quad(f, [0, 1])

    Iv = {(j, k): I(j, k) for j in (0, 1) for k in range(3)}
    # F(eps) = sum_k (-eps)^k/k! [coef(eps) I_jk]; coefficients -(2-2eps) for j=1 (qslash), (4-2eps) for j=0 (m)
    def F(j, c0, c1):
        out = [mp.mpf(0)] * 3
        for k in range(3):
            base = (-1) ** k / mp.factorial(k) * Iv[(j, k)]
            for e, c in ((0, c0), (1, c1)):
                if k + e < 3:
                    out[k + e] += base * c
        return out

    Fa = F(1, mp.mpf(-2), mp.mpf(2))
    Fb = F(0, mp.mpf(4), mp.mpf(-2))
    g = gamma1p_series(2)
    a = [sum(g[i] * Fa[n - i] for i in range(n + 1)) for n in range(3)]  # eps^(n-1)
    b = [sum(g[i] * Fb[n - i] for i in range(n + 1)) for n in range(3)]
    return {n - 1: (a[n], b[n]) for n in range(3)}, {f"I{j}{k}": mp.nstr(v, 40) for (j, k), v in Iv.items()}


def anchor_event(ev_name, census, dps):
    mp.mp.dps = dps
    ev = load_event(ev_name, use_p5_closure=True)
    p1, p2, p3, p4, p5 = ev["p"]
    mt, mt2 = ev["mt"], ev["mt2"]
    G, E, GR = get_gamma(), get_eye(), gram_mpf()
    I = mp.mpc(0, 1)
    pi2 = mp.pi ** 2
    cf = frac_to_mpf(CF)
    parents = {}
    for cb, pb in (("g1", p1), ("g2", p2)):
        qR = vsub(pb, p5)
        R2 = mdot(qR, qR)
        parents[cb] = (closed_top_c_qp_p1(mt2, ev["mh2"], R2, mt2, max_ord=3, n_gl=96), qR, R2)
    sig_cache, ints = {}, {}
    out = {}
    for row in census:
        nm, cb, ob, side = row["name"], row["closed_beam"], row["open_beam"], row["beam_at"]
        po = p1 if ob == "g1" else p2
        q = vsub(p3, po) if side == "t" else vsub(po, p4)
        key = (side, ob)
        if key not in sig_cache:
            sig_cache[key], ints[f"{side}:{ob}"] = sigma_series(q, mt, mt2)
        sig = sig_cache[key]
        S = top_prop(q, mt, G, E)
        cqp, qR, R2 = parents[cb]
        pb = p1 if cb == "g1" else p2
        hel_out = []
        for h in helicity_list():
            st = external_states(ev, h)
            B = born_ordered(ev, st, G, E)
            cab = colour_project(B, [mp.mpc(1), mp.mpc(0), mp.mpc(0)], GR)
            cba = colour_project(B, [mp.mpc(0), mp.mpc(1), mp.mpc(0)], GR)
            eb = st["e1"] if cb == "g1" else st["e2"]
            eo = st["e1"] if ob == "g1" else st["e2"]
            Vvec = [-mdot(pb, qR) * eb[m] + mdot(eb, qR) * pb[m] for m in range(4)]
            pref = -mt / (8 * pi2 * R2)
            iV, iEo = mscale(I, slash(Vvec, G)), mscale(I, slash(eo, G))
            if side == "t":
                left, right = iEo, iV
                c_proj = cba if cb == "g1" else cab  # T^{open} T^{closed}
            else:
                left, right = iV, iEo
                c_proj = cab if cb == "g1" else cba  # T^{closed} T^{open}
            chain = {}
            for n, (an, bn) in sig.items():
                msig = mscale(-I * cf / (16 * pi2), madd(mscale(an, slash(q, G)), mscale(bn * mt, E)))
                chain[n] = rmc(st["ubar"], mm(mm(mm(mm(left, S), msig), S), right), st["v"])
            overall = 2 * c_proj * (-I) * pref
            ser = {}
            for N in (-1, 0, 1):
                ser[N] = overall * sum((cqp[N - n] * chain[n] for n in (-1, 0, 1) if 0 <= N - n <= 3), mp.mpc(0))
            hel_out.append({str(N): [mp.nstr(v.real, 32), mp.nstr(v.imag, 32)] for N, v in ser.items()})
        out[nm] = hel_out
    return out, ints


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "out" / "class_a_anchor.json.gz"))
    args = ap.parse_args()
    t0 = time.perf_counter()
    census = json.loads((REPO_ROOT / CLASS_A_RESULTS).read_text())["census"]["classA"]
    payload = {"schema": "c32-v2v3-check/class-a-anchor/1",
               "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
               "census_read": [{k: r[k] for k in ("name", "closed_beam", "open_beam", "beam_at", "dressed_momentum_p1p2p3p4")} for r in census],
               "helicities": [helicity_label(h) for h in helicity_list()],
               "events": {}, "timings_seconds": {}}
    for ev_name in ("archived", "authors1TeV"):
        for dps in (50, 65):
            t1 = time.perf_counter()
            vals, ints = anchor_event(ev_name, census, dps)
            payload["events"].setdefault(ev_name, {})[f"dps{dps}"] = {"graph_helicity_mt_raw": vals, "sigma_x_integrals": ints}
            payload["timings_seconds"][f"{ev_name}:dps{dps}"] = round(time.perf_counter() - t1, 3)
            print(f"{ev_name} dps{dps}: {time.perf_counter() - t1:.1f}s", flush=True)
    mp.mp.dps = 50
    payload["timings_seconds"]["total"] = round(time.perf_counter() - t0, 3)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, indent=1, sort_keys=True) + "\n").encode()
    out.write_bytes(gzip.compress(raw, mtime=0) if out.suffix == ".gz" else raw)
    print(f"wrote {out} in {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
