"""Portable command line for the Class-B calculator.

  python -B -m calc.cli census                       # census, partitions, exact colour (stdout JSON)
  python -B -m calc.cli run --point archived --out runs/archived.json.gz
  python -B -m calc.cli run --point authors1TeV --out runs/authors1TeV.json.gz [--quick]

Run from the package directory.  Requires numpy and mpmath; set OMP/OPENBLAS/MKL_NUM_THREADS=1 for one core.
A run evaluates, at one public event and mu = m_t (raw measure):

  nominal     all components at rule L1 (six directed boxes each integrated), factorised cells per graph x helicity
  parents     the same assembly with the tree vertex: one-loop parents 2<B|M1>_k, k = 0..2 (anchors)
  variations  one component at a time at L0, L2 and (where defined) a chart change; product series per graph x helicity
  ref_top     top-momentum polarisation reference (alternate gauge), L1
  direct_mu1  every component recomputed at mu^2 = 1 GeV^2 (control of the exact scale transport), L1
  controls    wrong causal sheet, dropped Pauli form factor, sign flip, Born-projected off-shell vertex,
              vertex without the HV evanescent terms
  anchors     F1 pole / F2 analytic + dispersion, wrong-sheet F2, Schwinger, Compton WTI, non-Born fraction,
              closed-triangle transversality, Furry reversal of the six boxes

Everything at mu^2 = 1 and in the exp measure is obtained later by exact series transport (verify.py).
"""
import argparse
import gzip
import hashlib
import json
import os
import platform
import resource
import sys
import time

import mpmath as mp
import numpy as np

from . import census as C
from . import engine as E

LEVELS = ("L0", "L2", "chart")


def ser_json(series_h):
    return [[[s[n].real, s[n].imag] for n in E.ORDERS] for s in series_h]


def cells_json(cells_h):
    return [[[o, k, E.TAGS.index(t), v.real, v.imag] for (o, k, t, v) in cells] for cells in cells_h]


def mp_spread(a, b):
    """max over orders of |a_k - b_k| / max_k |b_k| (mp precision)."""
    sc = max(abs(v) for v in b.values())
    return float(max(abs(a[k] - b[k]) for k in b) / sc)


def run(point, out, quick=False, nominal_only=False):
    E.setup_precision()
    t_proc, c_proc = time.perf_counter(), time.process_time()
    T = {}
    cen, T["census_colour"] = E.timed(C.derive)
    routes = cen["routes"]
    P, T["states_borns"] = E.timed(E.Point, point)
    mu2_mp, mu2 = P.m2_mp, float(P.m2_mp)

    comp = {}
    comp["onshell", "L1"], T["onshell_L1"] = E.timed(E.comp_onshell, P, mu2_mp, "L1")
    (comp["compton", "L1"], compton_mp), T["compton_L1"] = E.timed(E.comp_compton, P, mu2_mp, "L1")
    comp["triR", "L1"], T["triR_L1"] = E.timed(E.comp_triR, P, mu2, "L1")
    comp["triS", "L1"], T["triS_L1"] = E.timed(E.comp_triS, P, mu2, "L1")
    comp["box", "L1"], T["box_L1_six_directed"] = E.timed(E.comp_box, P, mu2, "L1", all_directed=True)

    def nominal_args(**over):
        a = {s: comp[s, "L1"] for s in E.SOURCES}
        a.update(over)
        return a

    def asm(P_, a, **kw):
        return E.assemble(P_, routes, a["onshell"], a["compton"], a["triR"], a["triS"], a["box"], **kw)

    nominal, T["assemble_nominal"] = E.timed(asm, P, nominal_args())
    parents = asm(P, nominal_args(), tree_vertex=True)
    res = {
        "schema": "classB28-run-v1", "point": point, "mt": P.mt, "mu2_GeV2": mu2, "K2": P.K2, "s": P.s,
        "born_sum_GeV_minus2": P.born_sq, "helicities": ["".join("+" if x > 0 else "-" for x in h) for h in P.hels],
        "graphs": [r["name"] for r in routes], "rules": {"onshell": E.RULES["onshell"], "compton": E.RULES["compton"],
                                                         "triR": E.RULES["triR"], "triS": E.RULES["triS"],
                                                         "box": E.RULES["box"][point], "self_energy_nx": E.RULES["self_energy_nx"],
                                                         "edges": E.EDGES, "mp_dps": E.DPS},
        "nominal_cells": {g: cells_json(c) for g, c in nominal.items()},
        "parent_series": {g: [[[s[k].real, s[k].imag] for k in (0, 1, 2)] for s in E.parent_series(c)]
                          for g, c in parents.items()},
    }

    if nominal_only:  # second-stack replay: the nominal cells and parents only
        res["timing"] = T
        return finish(res, out, t_proc, c_proc, quick, nominal_only)

    # --- variations: one source at a time ---
    var = {}
    pvar = {}
    spread = {"onshell_F1_F2_rel_to_L1": {}, "compton_wti_rel": {}}
    for src in E.SOURCES:
        for lev in LEVELS:
            if quick and lev != "L0":
                continue
            if lev == "chart" and "chart" not in (E.RULES[src][point] if src == "box" else E.RULES[src]):
                continue
            key = f"{src}_{lev}"
            t0 = time.perf_counter()
            if src == "onshell":
                c, T[key] = E.timed(E.comp_onshell, P, mu2_mp, lev)
                ref = comp["onshell", "L1"]
                spread["onshell_F1_F2_rel_to_L1"][lev] = {
                    "F1": mp_spread(c["F1_mp"], ref["F1_mp"]), "F2": mp_spread(c["F2_mp"], ref["F2_mp"])}
            elif src == "compton":
                (c, c_mp), T[key] = E.timed(E.comp_compton, P, mu2_mp, lev)
                spread["compton_wti_rel"][lev] = E.compton_wti(P, c_mp, mu2_mp)
            elif src == "triR":
                c, T[key] = E.timed(E.comp_triR, P, mu2, lev)
            elif src == "triS":
                c, T[key] = E.timed(E.comp_triS, P, mu2, lev)
            else:
                c, T[key] = E.timed(E.comp_box, P, mu2, lev, all_directed=False)
            a = nominal_args(**{src: c})
            var[key] = {g: ser_json(E.series_from_cells(ch)) for g, ch in asm(P, a).items()}
            if src in ("triR", "triS", "box"):
                pvar[key] = {g: [[[s[k].real, s[k].imag] for k in (0, 1, 2)] for s in E.parent_series(ch)]
                             for g, ch in asm(P, a, tree_vertex=True).items()}
            print(f"[{point}] variation {key} {time.perf_counter() - t0:.1f}s", flush=True)
    res["variations"] = var
    res["parent_variations"] = pvar

    # --- alternate gauge: top-momentum polarisation reference ---
    t0 = time.perf_counter()
    P_rt = E.Point(point, ref_top=True)
    box_rt, T["box_L1_ref_top"] = E.timed(E.comp_box, P_rt, mu2, "L1", all_directed=False)
    rt = asm(P_rt, nominal_args(box=box_rt))
    res["ref_top"] = {g: ser_json(E.series_from_cells(ch)) for g, ch in rt.items()}
    T["ref_top_total"] = {"wall_s": round(time.perf_counter() - t0, 3)}
    print(f"[{point}] ref_top {time.perf_counter() - t0:.1f}s", flush=True)

    # --- direct mu^2 = 1 run (control of the exact transport) ---
    if not quick:
        t0 = time.perf_counter()
        one = mp.mpf(1)
        d = {"onshell": E.comp_onshell(P, one, "L1"), "compton": E.comp_compton(P, one, "L1")[0],
             "triR": E.comp_triR(P, 1.0, "L1"), "triS": E.comp_triS(P, 1.0, "L1"),
             "box": E.comp_box(P, 1.0, "L1", all_directed=False)}
        res["direct_mu1_cells"] = {g: cells_json(c) for g, c in asm(P, d).items()}
        T["direct_mu1_total"] = {"wall_s": round(time.perf_counter() - t0, 3)}
        print(f"[{point}] direct mu1 {time.perf_counter() - t0:.1f}s", flush=True)

    # --- controls ---
    t0 = time.perf_counter()
    ctl = {}
    ws = nominal_args(onshell=E.comp_onshell(P, mu2_mp, "L1", sheet=+1), triS=E.comp_triS(P, mu2, "L1", sheet=+1),
                      box=E.comp_box(P, mu2, "L1", sheet=+1, all_directed=False))
    ctl["wrong_sheet_plus_i0"] = asm(P, ws)
    on = comp["onshell", "L1"]
    ctl["drop_pauli_F2"] = asm(P, nominal_args(onshell={"F1": on["F1"], "F2": {k: 0j for k in on["F2"]}}))
    ctl["vertex_sign_flip"] = asm(P, nominal_args(onshell={"F1": {k: -v for k, v in on["F1"].items()},
                                                           "F2": {k: -v for k, v in on["F2"].items()}},
                                                  compton={k: -v for k, v in comp["compton", "L1"].items()}))
    ctl["offshell_vertex_born_projection_only"] = asm(P, nominal_args(), nonborn=False)
    ctl["vertex_without_hv_evanescent"] = asm(P, nominal_args(
        onshell=E.comp_onshell(P, mu2_mp, "L1", evanescent=False),
        compton=E.comp_compton(P, mu2_mp, "L1", evanescent=False)[0]))
    ctl["colour_CF_instead_of_CF_minus_CA_half"] = asm(P, nominal_args(), colour_scale=-8.0)
    res["controls"] = {k: {g: ser_json(E.series_from_cells(ch)) for g, ch in v.items()} for k, v in ctl.items()}
    T["controls_total"] = {"wall_s": round(time.perf_counter() - t0, 3)}
    print(f"[{point}] controls {time.perf_counter() - t0:.1f}s", flush=True)

    # --- anchors ---
    res["anchors"] = {}
    res["anchors"]["vertex"], T["anchors_vertex"] = E.timed(E.vertex_anchors, P, comp["onshell", "L1"], compton_mp, mu2_mp, "L1")
    res["anchors"]["closed_triangle_transversality"] = E.parent_ward(P, comp["triR", "L1"], comp["triS", "L1"])
    res["anchors"]["boxes"] = E.box_checks(P, comp["box", "L1"])
    res["anchors"]["rule_level_spread_mp"] = spread
    res["anchors"]["external_top_offshellness_rel_binary64"] = P.top_offshellness_rel
    res["timing"] = T
    return finish(res, out, t_proc, c_proc, quick, nominal_only)


def finish(res, out, t_proc, c_proc, quick, nominal_only):
    point = res["point"]
    here = os.path.dirname(os.path.abspath(__file__))
    res["calc_sources_sha256"] = {f: hashlib.sha256(open(os.path.join(here, f), "rb").read()).hexdigest()
                                  for f in sorted(os.listdir(here)) if f.endswith(".py")}
    res["process"] = {"wall_s": round(time.perf_counter() - t_proc, 3), "cpu_s": round(time.process_time() - c_proc, 3),
                      "max_rss_MiB": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1),
                      "python": platform.python_version(), "numpy": np.__version__, "mpmath": mp.__version__,
                      "threads_env": {k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
                      "quick": quick, "nominal_only": nominal_only}
    raw = json.dumps(res, sort_keys=True, separators=(",", ":")).encode()
    with open(out, "wb") as f:
        f.write(gzip.compress(raw, mtime=0))
    print(f"[{point}] wrote {out} in {res['process']['wall_s']} s", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("census")
    r = sub.add_parser("run")
    r.add_argument("--point", choices=("archived", "authors1TeV"), required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--quick", action="store_true",
                   help="production subset only (the G9 cost configuration): L1 nominal, L0 variations, ref_top, controls "
                        "and anchors; no L2 / chart variations, no direct mu^2 = 1 run")
    r.add_argument("--nominal-only", action="store_true", help="nominal cells and parents only (cross-stack replay)")
    a = ap.parse_args(argv)
    if a.cmd == "census":
        d = C.derive()
        print(json.dumps({k: d[k] for k in ("ledger", "partitions", "colour_verification")}, indent=1))
    else:
        run(a.point, a.out, a.quick, a.nominal_only)


if __name__ == "__main__":
    sys.exit(main())
