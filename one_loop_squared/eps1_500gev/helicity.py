"""Per-helicity S[1]: signed values, per-helicity linear error, largest master-cell sensitivities, wrong-sheet test.

  EPS1_WORKDIR=W python -B helicity.py  -> W/results/helicity.json

For helicity h, S_h[1] = sum_{i+j=1} <M_i,h|G|M_j,h> (colour summed). Its sensitivity to master cell (j, q) is the
exact first derivative (dS_h/dRe I_j^(q), dS_h/dIm I_j^(q)), and the per-helicity linear worst-case error is
sum (|dRe| + |dIm|) x abs_error over every supplied cell (same cell errors as the spin-summed error of
assemble_square.py). The wrong-sheet control conjugates every eps^3 cell of the 3-5-line masters and compares the
per-helicity shift with the per-helicity error (the spin-summed square is blind to Im I^(3)).
Central variant only (independent_positive). New in the public package; it does not change any S[1] value.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402
import square as S  # noqa: E402
import assemble_square as A  # noqa: E402
import replay_squared as rs  # noqa: E402

CAMP = paths.workdir()


def masters_independent(ch, conj=False):
    m, _ = S.released_masters(ch)
    e3 = A.load_eps3(CAMP / "results/masters_eps3.json", ch)
    m = S.add_positive(ch, m, e3)
    doc = json.loads((CAMP / "results/masters_eps3.json").read_text())["channels"][ch]
    for j, rec in doc.items():
        for q in (1, 2):
            m[int(j)][q] = (complex(*rec["all_orders_primary"][str(q)]), rec["sigma"][str(q)])
    if conj:
        for j in e3:
            v, e = m[j][3]
            m[j][3] = (v.conjugate(), e)
    return m


def amplitudes(ch, m):
    d, W, born, mins, hels = S.load_weights(ch)
    Mb = S.bare_amplitude(W, m, d["top_mass"], 1.0, last=3)
    Mr = S.renormalize(ch, Mb, born, mins, d["top_mass"], 1.0)
    keep = lambda M: {p: v for p, v in M.items() if p >= -2}  # noqa: E731
    return W, d["top_mass"], hels, {"bare": keep(Mb), "renormalized": keep(Mr)}


def per_hel(ch, M):
    G = rs.gram(ch)
    return np.array([sum((np.conj(M[i][h]) @ G @ M[1 - i][h]) for i in range(-2, 4) if 1 - i in M).real
                     for h in range(16)])


def grad_per_hel(ch, M, W, m, mt):
    """{(j, q): (dRe[16], dIm[16])} for S_h[1]."""
    G = rs.gram(ch)
    pmin = min(p for p, _ in W)
    first_out = S.FIRST + min(pmin, 0)
    sc = S.scale_series(mt, 1.0, 12)
    out = {}
    for j in sorted({j for _, j in W}):
        for q in sorted(m[j]):
            acc = np.zeros(16, complex)
            for (p, jj), w in W.items():
                if jj != j:
                    continue
                for k, s in enumerate(sc):
                    n_ = q + p + k
                    if n_ < first_out or (1 - n_) not in M or n_ > S.LAST:
                        continue
                    acc += s * np.einsum("hc,cd,hd->h", np.conj(M[1 - n_]), G, w)
            out[(j, q)] = (2 * acc.real, -2 * acc.imag)
    return out


def main():
    out = {"schema": "one_loop_squared.eps1_500gev.helicity/1", "variant": "independent_positive", "channels": {}}
    for ch in ("qqbar", "gg"):
        m = masters_independent(ch)
        W, mt, hels, Ms = amplitudes(ch, m)
        _, _, _, Mc = amplitudes(ch, masters_independent(ch, conj=True))
        names = ["".join("+" if x > 0 else "-" for x in h) for h in hels]
        for s in ("bare", "renormalized"):
            M = Ms[s]
            v = per_hel(ch, M)
            g = grad_per_hel(ch, M, W, m, mt)
            err = np.zeros(16)
            err_q = {}
            contrib = []
            for (j, q), (gr, gi) in g.items():
                c = (np.abs(gr) + np.abs(gi)) * m[j][q][1]
                err += c
                err_q[q] = err_q.get(q, np.zeros(16)) + c
                contrib.append((j, q, gr, gi, c))
            shift = per_hel(ch, Mc[s]) - v
            rows = []
            for h in range(16):
                top = sorted(contrib, key=lambda t: -t[4][h])[:3]
                rows.append({"helicity": names[h], "S1": float(v[h]), "error_linear": float(err[h]),
                             "error_by_master_power": {str(q): float(e[h]) for q, e in sorted(err_q.items())},
                             "largest_cells": [{"column": j, "power": q, "dS_dRe": float(gr[h]), "dS_dIm": float(gi[h]),
                                                "contribution": float(c[h])} for j, q, gr, gi, c in top],
                             "wrong_sheet_eps3_shift": float(shift[h]),
                             # None for the vanishing helicities (equal q qbar helicities: amplitude and error exactly 0)
                             "wrong_sheet_shift_over_helicity_error": float(shift[h] / err[h]) if err[h] > 0 else None})
            nz = err > 0
            out["channels"][f"{ch}/{s}"] = {
                "helicities": rows, "sum_S1": float(v.sum()), "sum_of_helicity_errors": float(err.sum()),
                "wrong_sheet_spin_sum_shift": float(shift.sum()),
                "nonvanishing_helicities": int(nz.sum()),
                "wrong_sheet_min_abs_shift_over_helicity_error": float(np.min(np.abs(shift[nz] / err[nz]))),
                "wrong_sheet_max_abs_shift_over_helicity_error": float(np.max(np.abs(shift[nz] / err[nz])))}
    (CAMP / "results/helicity.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out["channels"].items():
        print(k, f"sum {v['sum_S1']:.12e}", f"|shift|/err_h in [{v['wrong_sheet_min_abs_shift_over_helicity_error']:.3g},"
              f" {v['wrong_sheet_max_abs_shift_over_helicity_error']:.3g}]")


if __name__ == "__main__":
    main()
