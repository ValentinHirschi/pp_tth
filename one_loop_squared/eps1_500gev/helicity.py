"""Per-helicity S[1]: signed values, per-helicity linear error, largest master-cell sensitivities, wrong-sheet test.

  EPS1_WORKDIR=W python -B helicity.py  -> W/results/helicity.json

For helicity h, S_h[1] = sum_{i+j=1} <M_i,h|G|M_j,h> (colour summed). Its sensitivity to master cell (j, q) is the
exact first derivative (dS_h/dRe I_j^(q), dS_h/dIm I_j^(q)), and the per-helicity linear worst-case error is
sum (|dRe| + |dIm|) x abs_error over every supplied cell (same cell errors as the spin-summed error of
assemble_square.py). The wrong-sheet control conjugates every eps^3 cell of the 3-5-line masters and compares the
per-helicity shift with the per-helicity error (the spin-summed square is blind to Im I^(3)).
Central variant only (independent_positive). New in the public package; it does not change any S[1] value.
flavour_errors: master-cell errors of the n_l pieces with the published (exact) light loop, and the historical
light-subset route (flavour_errors_subset_historical, the errors published at 11897a9).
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


def cell_derivatives(W, mt, j, q, first_out):
    """dM[n]/dI_j^(q) (linear): {n: (16, NC)} for n = first_out..LAST."""
    sc = S.scale_series(mt, 1.0, 12)
    d = {}
    for (p, jj), w in W.items():
        if jj != j:
            continue
        for k, s in enumerate(sc):
            n = q + p + k
            if first_out <= n <= S.LAST:
                d[n] = d.get(n, 0) + s * w
    return d


def flavour_errors(ch, m, route="exact"):
    """Separate linear worst-case errors of nl0 = |A|^2, nl1 = 2Re<A|L>, nl2 = |L|^2 (A = M - 5 L) and of the total,
    from the exact derivatives with respect to every master cell (Re and Im directions), same cell errors.
    Master cells only. route "exact": the published analytic light loop (no master dependence, dL = 0, as for
    q qbar); route "subset": the historical gg light-subset weights (the 11897a9 published flavour errors)."""
    d, W, born, mins, hels = S.load_weights(ch)
    mt = d["top_mass"]
    Mb = S.bare_amplitude(W, m, mt, 1.0, last=3)
    Mr = S.renormalize(ch, Mb, born, mins, mt, 1.0)
    fx = S.fixture(ch)
    WL = None
    if ch == "gg" and route == "subset":
        _, WL, _, _, _ = S.load_weights(ch, CAMP / f"results/weights-light/weights_{ch}_L5_subset.json")
        Lall = S.bare_amplitude(WL, m, mt, 1.0, last=3)
        Lsub = {p: v / A.N_L for p, v in Lall.items() if p >= -1}
    else:
        Lsub = None
    Lb, Lr = A.light_series(ch, fx, born, mt, Lsub, route=route)
    pmin = min(p for p, _ in W)
    first_out = S.FIRST + min(pmin, 0)
    bil = lambda X, Y: S.square(ch, X, Y, n=1)  # noqa: E731
    out = {}
    for s, M, L in (("bare", Mb, Lb), ("renormalized", Mr, Lr)):
        M = {p: v for p, v in M.items() if p >= -2}
        Aa = {p: M[p] - A.N_L * L.get(p, 0) for p in M}
        err = {"total": 0.0, "nl0": 0.0, "nl1": 0.0, "nl2": 0.0}
        for j in sorted({j for _, j in W}):
            for q in sorted(m[j]):
                e = m[j][q][1]
                dM = {p: v for p, v in cell_derivatives(W, mt, j, q, first_out).items() if p >= -2}
                dL = {}
                if WL is not None:
                    dL = {p: v / A.N_L for p, v in cell_derivatives(WL, mt, j, q, first_out).items() if p >= -1}
                for ph in (1.0, 1j):
                    dm = {p: ph * v for p, v in dM.items()}
                    dl = {p: ph * v for p, v in dL.items()}
                    da = {p: dm.get(p, 0) - A.N_L * dl.get(p, 0) for p in set(dm) | set(dl)}
                    err["total"] += abs(2 * bil(M, dm).real) * e if dm else 0.0
                    err["nl0"] += abs(2 * bil(Aa, da).real) * e if da else 0.0
                    err["nl1"] += abs(2 * (bil(da, L) + bil(Aa, dl)).real) * e if (da or dl) else 0.0
                    err["nl2"] += abs(2 * bil(L, dl).real) * e if dl else 0.0
        out[s] = err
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
                "wrong_sheet_max_abs_shift_over_helicity_error": float(np.max(np.abs(shift[nz] / err[nz]))),
                "wrong_sheet_min_abs_shift_over_helicity_eps3_error": float(np.min(np.abs(shift[nz] / err_q[3][nz]))),
                "wrong_sheet_max_abs_shift_over_helicity_eps3_error": float(np.max(np.abs(shift[nz] / err_q[3][nz])))}
    out["flavour_errors"] = {}
    out["flavour_errors_subset_historical"] = {}
    for ch in ("qqbar", "gg"):
        for s, e in flavour_errors(ch, masters_independent(ch)).items():
            out["flavour_errors"][f"{ch}/{s}"] = e
        for s, e in flavour_errors(ch, masters_independent(ch), route="subset").items():
            out["flavour_errors_subset_historical"][f"{ch}/{s}"] = e
    (CAMP / "results/helicity.json").write_text(json.dumps(out, indent=1) + "\n")
    for k, v in out["channels"].items():
        print(k, f"sum {v['sum_S1']:.12e}", f"|shift|/err_h in [{v['wrong_sheet_min_abs_shift_over_helicity_error']:.3g},"
              f" {v['wrong_sheet_max_abs_shift_over_helicity_error']:.3g}]")


if __name__ == "__main__":
    main()
