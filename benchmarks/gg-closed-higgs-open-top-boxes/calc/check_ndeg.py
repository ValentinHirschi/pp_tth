"""Degree check of the HV dimension continuation: numerator contraction coefficients at n = 0,2,4,6 determine a cubic
in n; the independent evaluation at n = 8 (Dn = 12, 64x64 gamma matrices) must agree.  Also reports the size of the
n-linear (eps-rational) coefficient relative to n^0 per structure."""
import argparse
import json
import time
from pathlib import Path

import numpy as np

import common
from common import kin
import boxes
import dirac
import pv
import run_d


def run(a):
    mem, byid = common.members()
    pt, P = common.point(a.point)
    mt = float(kin.MT)
    step = boxes.parse_step(a.step, mt)
    basis = boxes.probe_basis(a.basis, mt)
    out = {"point": a.point, "step_GeV": step, "basis": a.basis, "graphs": {}}
    ns = (0, 2, 4, 6, 8)
    for c in mem:
        t0 = time.perf_counter()
        bx = boxes.Box(byid[c["id"]], P, mt)
        co = {}
        for n in ns:
            C = dirac.Cliff(n)
            rows, cols = run_d.spinor_rows_cols(C, pt)
            cc = boxes.contraction_coefficients(bx, C, rows, cols, step=step, basis=basis)
            cc.pop("n_evals")
            co[n] = cc
        V = np.vander(np.array(ns[:4], float), 4, increasing=True)
        Vi = np.linalg.inv(V)
        rec = {}
        worst = 0.0
        for name in co[0]:
            stack = np.array([co[n][name] for n in ns[:4]])
            cfit = np.tensordot(Vi, stack, axes=(1, 0))
            pred8 = sum(cfit[p] * 8.0 ** p for p in range(4))
            sc = max(float(np.max(np.abs(co[8][name]))), 1e-300)
            d = float(np.max(np.abs(pred8 - co[8][name]))) / sc
            worst = max(worst, d)
            rec[name] = {"n8_rel_resid": d, "max_abs": sc,
                         "n_coeff_rel": [float(np.max(np.abs(cfit[p]))) / max(float(np.max(np.abs(cfit[0]))), 1e-300) for p in range(4)]}
        out["graphs"][c["name"]] = {"structures": rec, "worst_n8_rel_resid": worst, "seconds": time.perf_counter() - t0}
        print(c["name"], f"worst n=8 residual {worst:.2e}", {k: [f"{x:.1e}" for x in v["n_coeff_rel"]] for k, v in rec.items()}, flush=True)
    out["worst"] = max(g["worst_n8_rel_resid"] for g in out["graphs"].values())
    return out
