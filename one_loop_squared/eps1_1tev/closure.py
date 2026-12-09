"""Colour/helicity closure, Hermitian Gram and individual helicity phase tests for S[1] (central variant).

  * Gram: the hard-coded Gram equals the explicit SU(3) contraction of colour_tensors(), is Hermitian and positive.
  * 16-helicity / colour closure: S[1] recomputed by an explicit SU(3) index convolution of the full colour tensors
    (sum_h sum_{i+j=1} conj(T_i^h) . T_j^h over all open colour indices) vs the Gram contraction.
  * helicity count and order equal the released fixture; every helicity enters (dropping any one moves S[1]).
  * phase tests: a common phase on all orders of one helicity leaves S[1] unchanged; the same phase on M_3 alone
    (or conj of M_3 of one helicity) moves it -- per helicity, quoted in units of the spin-summed error.
  python -B src/closure.py -> results/closure.json
"""
import json, sys
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths  # noqa: E402  (eps1_1tev: path roots)
CAMP = paths.workdir()
sys.path.insert(0, str(HERE))
import square as S  # noqa: E402
import summarize as Z  # noqa: E402
import replay_squared as rs  # noqa: E402


def explicit_S(ch, M, n=1):
    C = rs.colour_tensors(ch)                         # (ncol, ...indices)
    tot = 0j
    for i in M:
        if n - i not in M:
            continue
        Ti = np.einsum("hc,c...->h...", M[i], C)
        Tj = np.einsum("hc,c...->h...", M[n - i], C)
        tot += np.sum(np.conj(Ti) * Tj)
    return tot


def sigma_per_helicity(ch, M, W, masters, mt, mu2, n=1):
    """sigma_h = sum_cells (|dS_h/dRe| + |dS_h/dIm|) abs_error(cell) + weight/contraction roundoff for helicity h alone
    (500 GeV review: single-helicity tests must be quoted against sigma_h, not the spin-summed error)."""
    G = rs.gram(ch)
    sc = S.scale_series(mt, mu2, 12)
    sig = np.zeros(16)
    for (p, j), w in W.items():
        for q, (val, e) in masters[j].items():
            g = np.zeros(16, complex)
            for k, s_ in enumerate(sc):
                m = q + p + k
                if m < S.FIRST or m > S.LAST or (n - m) not in M:
                    continue
                g += s_ * np.einsum("hc,cd,hd->h", np.conj(M[n - m]), G, w)
            sig += 2 * (np.abs(g.real) + np.abs(g.imag)) * e
    T = S.term_sums(W, masters, mt, mu2)
    for i in M:
        if n - i in M and i in T:
            sig += 2 * np.einsum("hc,cd,hd->h", np.abs(M[n - i]), np.abs(G), 4 * 2.0 ** -53 * T[i])
    return sig


def main():
    ind = json.loads((CAMP / "results/control_runs/independent.json").read_text())
    out = {}
    for ch in ("qqbar", "gg"):
        G, Ge = rs.gram(ch), rs.explicit_gram(ch)
        rec = {"gram_minus_explicit_max": float(np.max(np.abs(G - Ge))), "gram_hermitian_residual": float(np.max(np.abs(G - G.conj().T))),
               "gram_min_eigenvalue": float(np.min(np.linalg.eigvalsh(G)))}
        Ms, hels = Z.amps(ch, True)
        d, W, born, mins, _ = S.load_weights(ch)
        mst = Z.central_masters(ch)
        mu2 = float(S.fixture(ch)["doc"]["kinematics"]["mu_squared"])
        for s in ("bare", "renormalized"):
            M = Ms[s]
            err = ind["channels"][ch]["results"][s]["error_linear_worst_case"]
            g = S.square(ch, M, n=1)
            e = explicit_S(ch, M, 1)
            ph = Z.per_hel(ch, M)
            sigh = sigma_per_helicity(ch, M, W, mst, d["top_mass"], mu2)
            drop = []
            nz = [h for h in range(16) if sigh[h] > 0]
            for h in nz:
                Md = {p: v.copy() for p, v in M.items()}
                for p in Md:
                    Md[p][h] = 0
                drop.append(abs(S.square(ch, Md, n=1).real - g.real) / err)
            common, only3, conj3 = [], [], []
            for h in range(16):
                Mc = {p: v.copy() for p, v in M.items()}
                for p in Mc:
                    Mc[p][h] = Mc[p][h] * np.exp(0.7j)
                common.append(abs(S.square(ch, Mc, n=1).real - g.real))
                M3 = {p: v.copy() for p, v in M.items()}
                M3[3][h] = M3[3][h] * np.exp(0.7j)
                only3.append(abs(S.square(ch, M3, n=1).real - g.real) / err)
                Mj = {p: v.copy() for p, v in M.items()}
                Mj[3][h] = np.conj(Mj[3][h])
                if sigh[h] > 0:                     # q qbar: 8 helicity-violating configurations vanish identically
                    conj3.append(abs(Z.per_hel(ch, Mj)[h] - ph[h]) / sigh[h])
            rec[s] = {"S1_gram": g.real, "S1_explicit_SU3": e.real, "explicit_minus_gram_rel": abs(e - g) / abs(g),
                      "imag_S1": g.imag, "helicity_sum_closure": float(abs(np.sum(ph) - g.real) / abs(g)),
                      "n_helicities": len(hels), "n_nonvanishing_helicities": len(nz),
                      "vanishing_helicities_max_abs_S1h": float(max((abs(ph[h]) for h in range(16) if sigh[h] == 0), default=0.0)), "min_drop_one_helicity_over_error": float(min(drop)),
                      "common_phase_one_helicity_max_abs_shift": float(max(common)),
                      "phase_on_M3_only_min_max_over_error": [float(min(only3)), float(max(only3))],
                      "conj_M3_one_helicity_min_max_over_sigma_h": [float(min(conj3)), float(max(conj3))],
                      "sigma_h": {"".join("+" if x > 0 else "-" for x in h): float(v) for h, v in zip(hels, sigh)},
                      "sum_sigma_h_over_spin_summed_error": float(np.sum(sigh) / err),
                      "signed_helicity_values": {"".join("+" if x > 0 else "-" for x in h): float(v) for h, v in zip(hels, ph)}}
        out[ch] = rec
    (CAMP / "results/closure.json").write_text(json.dumps(out, indent=1) + "\n")
    for ch, r in out.items():
        print(ch, {k: v for k, v in r.items() if not isinstance(v, dict)})
        for s in ("bare", "renormalized"):
            print("  ", s, {k: v for k, v in r[s].items() if k != "signed_helicity_values"})


if __name__ == "__main__":
    main()
