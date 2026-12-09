"""Per-helicity input-chart audit for the 16 Class C V2/V3 graphs (both events, 50 digits).

New in the release of the independent V2/V3 check (not part of the frozen review).  It
recomputes, with the bundled reviewer modules (reviewer/src, byte-pinned), every graph x
helicity x order (16 x 16 x 4, eps^-2..eps^+1, mu = m_t, raw) in four input charts:

  closure        p1..p4 = binary64 JSON values, p5 := p1+p2-p3-p4, m_H^2 := p5^2   (the review's
                 nominal chart and the Class C producer's chart: P = p3+p4, p_H = p1+p2-P)
  p5json         p5 = binary64 JSON value in Born and loops, m_H^2 := p5_json^2
  mhpin          closure momenta, m_H^2 := (pinned m_H)^2 in the closed parents
  p5json_mhpin   p5 = JSON in Born and loops, m_H^2 := (pinned m_H)^2 in the closed parents

The closure chart must reproduce the frozen blind per-helicity values string for string
(32 significant digits).  It also records, per helicity, the two colour-projected Born
factors <B|T^aT^b>, <B|T^bT^a> (Gram metric) and their cancellation amplification, and it
runs a V2 endpoint-subtraction quadrature-n scan (Gauss-Legendre n replacing tanh-sinh) as
the 'insufficient endpoint n' control.

Inputs: the pinned public points.json and native census (through reviewer/src/indep_kin.py).
It reads no release value.  Output: check/out/chart_audit.json.gz (or --out PATH).
"""
import argparse
import datetime
import gzip
import json
import os
import platform
import sys
import time
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
SRC = Path(os.environ.get("C32_REVIEWER_SRC") or HERE.parent / "reviewer" / "src")
sys.path.insert(0, str(SRC))

from indep_freeze_blind import assemble_v2_v3_event, nstr32  # noqa: E402
from indep_kin import (  # noqa: E402
    born_ordered,
    colour_project,
    external_states,
    get_eye,
    get_gamma,
    gram_mpf,
    helicity_label,
    helicity_list,
    load_event,
    load_v2_v3_routes,
    mdot,
    vsub,
)
from indep_parents import closed_top_c_qp_p1, gl01  # noqa: E402
import indep_v2_vertex as v2mod  # noqa: E402
from indep_v2_vertex import v2_scalar_integrals_exact_2f1  # noqa: E402
from indep_v3_vertex import v3_scalar_integrals_cheng_wu  # noqa: E402

ORD_KEYS = ("eps_m2", "eps_m1", "eps_0", "eps_p1")
CHARTS = ("closure", "p5json", "mhpin", "p5json_mhpin")


def chart_event(ev_name, chart):
    ev = load_event(ev_name, use_p5_closure=chart in ("closure", "mhpin"))
    mh2 = ev["mh2_pin"] if chart in ("mhpin", "p5json_mhpin") else ev["mh2"]
    return ev, mh2


def scalars(ev, mh2):
    p1, p2, p3, p4, p5 = ev["p"]
    mt2 = ev["mt2"]
    R1_2 = mdot(vsub(p1, p5), vsub(p1, p5))
    R2_2 = mdot(vsub(p2, p5), vsub(p2, p5))
    parents = {
        "R1": closed_top_c_qp_p1(mt2, mh2, R1_2, mt2, max_ord=3, n_gl=96),
        "R2": closed_top_c_qp_p1(mt2, mh2, R2_2, mt2, max_ord=3, n_gl=96),
    }
    v2_M2 = {
        "p3-p1": mdot(vsub(p3, p1), vsub(p3, p1)),
        "p4-p1": mdot(vsub(p4, p1), vsub(p4, p1)),
        "p3-p2": mdot(vsub(p3, p2), vsub(p3, p2)),
        "p4-p2": mdot(vsub(p4, p2), vsub(p4, p2)),
    }
    v2 = {k: v2_scalar_integrals_exact_2f1(mt2, M2, mt2, max_ord=1) for k, M2 in v2_M2.items()}
    v3_kin = {
        "R1_t": (R1_2, v2_M2["p4-p2"]),
        "R1_tbar": (R1_2, v2_M2["p3-p2"]),
        "R2_t": (R2_2, v2_M2["p4-p1"]),
        "R2_tbar": (R2_2, v2_M2["p3-p1"]),
    }
    v3 = {k: v3_scalar_integrals_cheng_wu(mt2, M2, q2, mt2, max_ord=1, h_step="0.04") for k, (q2, M2) in v3_kin.items()}
    kin = {"mh2_used": nstr32(mh2), "R1_2": nstr32(R1_2), "R2_2": nstr32(R2_2),
           "p5_sq": nstr32(mdot(p5, p5)), "mh2_pin": nstr32(ev["mh2_pin"])}
    return parents, v2, v3, v2_M2, kin


def born_projections(ev):
    G, E, GR = get_gamma(), get_eye(), gram_mpf()
    out = {}
    for h in helicity_list():
        st = external_states(ev, h)
        B = born_ordered(ev, st, G, E)
        row = {}
        for ch, vec in (("ab", 0), ("ba", 1)):
            terms = [mp.conj(B[i]) * GR[i][vec] for i in range(3)]
            proj = colour_project(B, [mp.mpc(1 if j == vec else 0) for j in range(3)], GR)
            amp = sum(abs(t) for t in terms) / abs(proj)
            row[ch] = {"re": nstr32(proj.real), "im": nstr32(proj.imag), "amplification": mp.nstr(amp, 6)}
        row["born_ordered"] = [[nstr32(x.real), nstr32(x.imag)] for x in B]
        out[helicity_label(h)] = row
    return out


class GLQuad:
    """Replace mp.quad on [0, 1] by an n-point Gauss-Legendre rule (control only)."""

    def __init__(self, n):
        self.xs, self.ws = gl01(n)

    def __call__(self, f, interval, **kw):
        a, b = interval
        assert a == 0 and b == 1
        return sum(w * f(x) for x, w in zip(self.xs, self.ws))


def endpoint_n_scan(ev, routes, parents, v2_exact, v3, ns):
    """V2 J/K by explicit endpoint subtraction with GL-n instead of tanh-sinh, assembled."""
    p1, p2, p3, p4, _ = ev["p"]
    mt2 = ev["mt2"]
    v2_M2 = {
        "p3-p1": mdot(vsub(p3, p1), vsub(p3, p1)),
        "p4-p1": mdot(vsub(p4, p1), vsub(p4, p1)),
        "p3-p2": mdot(vsub(p3, p2), vsub(p3, p2)),
        "p4-p2": mdot(vsub(p4, p2), vsub(p4, p2)),
    }
    out = {}
    real_quad = mp.quad
    for n in ns:
        try:
            if n is not None:
                mp.quad = GLQuad(n)
            v2_sub = {k: v2mod.v2_scalar_integrals_endpoint_sub(mt2, M2, mt2, max_ord=1) for k, M2 in v2_M2.items()}
        finally:
            mp.quad = real_quad
        tot = assemble_v2_v3_event(ev, routes, parents, v2_sub, v3, collect_details=False)["graph_tot"]
        out["tanh_sinh" if n is None else f"gl{n}"] = {
            g: {ORD_KEYS[k]: [nstr32(tot[g][k].real), nstr32(tot[g][k].imag)] for k in range(4)}
            for g in sorted(routes) if routes[g]["vertex_type"] == "V2"
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "out" / "chart_audit.json.gz"))
    ap.add_argument("--events", default="archived,authors1TeV")
    args = ap.parse_args()
    t_all = time.perf_counter()
    mp.mp.dps = 50
    routes = load_v2_v3_routes()
    payload = {
        "schema": "c32-v2v3-check/chart-audit/1",
        "created_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "mpmath": mp.__version__, "dps": 50,
                        "omp_num_threads": os.environ.get("OMP_NUM_THREADS")},
        "charts": {
            "closure": "binary64 JSON p1..p4; p5 := p1+p2-p3-p4 in Born and loops; mH^2 := p5^2 (release and review nominal chart)",
            "p5json": "binary64 JSON p1..p5; p5 = JSON in Born and loops; mH^2 := p5_json^2",
            "mhpin": "closure momenta; mH^2 := pinned mH^2 in the closed parents only",
            "p5json_mhpin": "JSON p5 in Born and loops; mH^2 := pinned mH^2 in the closed parents",
        },
        "events": {},
        "timings_seconds": {},
    }
    for ev_name in args.events.split(","):
        evout = {"charts": {}}
        for chart in CHARTS:
            t0 = time.perf_counter()
            ev, mh2 = chart_event(ev_name, chart)
            parents, v2, v3, _, kin = scalars(ev, mh2)
            res = assemble_v2_v3_event(ev, routes, parents, v2, v3, collect_details=True)
            hel = {
                g: {h: {ORD_KEYS[k]: [nstr32(s[k].real), nstr32(s[k].imag)] for k in range(4)}
                    for h, s in res["graph_hel"][g].items()}
                for g in sorted(routes)
            }
            evout["charts"][chart] = {
                "kinematics": kin,
                "parents_c_qp": {r: [nstr32(x) for x in parents[r]] for r in ("R1", "R2")},
                "helicities_mt_raw": hel,
                "born_colour_projections": born_projections(ev),
            }
            payload["timings_seconds"][f"{ev_name}:{chart}"] = round(time.perf_counter() - t0, 3)
            print(f"{ev_name} {chart}: {time.perf_counter() - t0:.1f}s", flush=True)
            if chart == "closure":
                t0 = time.perf_counter()
                evout["v2_endpoint_n_scan_mt_raw"] = endpoint_n_scan(ev, routes, parents, v2, v3, (None, 8, 16, 32, 64))
                payload["timings_seconds"][f"{ev_name}:endpoint_n_scan"] = round(time.perf_counter() - t0, 3)
                evout["v2_exact_reference_mt_raw"] = {
                    g: {ORD_KEYS[k]: [nstr32(res["graph_tot"][g][k].real), nstr32(res["graph_tot"][g][k].imag)] for k in range(4)}
                    for g in sorted(routes) if routes[g]["vertex_type"] == "V2"
                }
                print(f"{ev_name} endpoint scan: {time.perf_counter() - t0:.1f}s", flush=True)
        payload["events"][ev_name] = evout
    payload["timings_seconds"]["total"] = round(time.perf_counter() - t_all, 3)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    raw = (json.dumps(payload, indent=1, sort_keys=True) + "\n").encode()
    out.write_bytes(gzip.compress(raw, mtime=0) if out.suffix == ".gz" else raw)
    print(f"wrote {out} in {time.perf_counter() - t_all:.1f}s")


if __name__ == "__main__":
    main()
