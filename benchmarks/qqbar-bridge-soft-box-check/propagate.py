"""Propagate the independent one-loop soft-box projections <B|M1>_w (eps^-1..eps^1) into the bare
bridge two-loop interference <B|M2>_w = Pi(s) <B|M1>_w for each word, through eps^0.

Pi is derived here from first principles (massless quark loop, Feynman gauge, per flavour, raw
measure (mu^2)^eps d^Dk/(i pi^{D/2})/(16 pi^2)):
   Pi(s) = -(T_F / (2 pi^2)) Gamma(eps) Gamma(2-eps)^2 / Gamma(4-2eps) (mu^2/(-s-i0))^eps,
   (-s-i0)^(-eps) = s^(-eps) exp(+i pi eps)   (physical timelike sheet, s > 0).
Outputs 2Re/2Im of <B|M2> at eps^-2..eps^0 (raw and exp = raw * exp(2 gamma_E eps)), GeV^-2.
  python -B propagate.py RESULT_MU_MT.json [RESULT_MU2_1.json] OUT.json
"""
import json, math, sys
import mpmath as mp
mp.mp.dps = 40
TF = mp.mpf(1) / 2


def pi_series(s, mu2, sheet=+1, n=4):
    f = lambda e: -(TF / (2 * mp.pi ** 2)) * mp.gamma(2 - e) ** 2 / mp.gamma(4 - 2 * e) * mp.power(mu2 / s, e) * mp.exp(sheet * 1j * mp.pi * e) * mp.gamma(1 + e)
    # Gamma(eps) = Gamma(1+eps)/eps : series of e*Pi
    c = mp.taylor(f, 0, n)
    return {k - 1: complex(c[k]) for k in range(n)}  # orders -1..n-2


def m1_series(word_row):
    return {int(k): complex(*v) for k, v in word_row["BstarM1_raw"].items()}


def conv(Pi, M1, kmin=-2, kmax=0):
    return {k: sum(Pi[a] * M1[k - a] for a in Pi if (k - a) in M1) for k in range(kmin, kmax + 1)}


def exp_norm(M2, kmax=0):
    g = float(mp.euler)
    e = {0: 1.0, 1: 2 * g, 2: (2 * g) ** 2 / 2}
    return {k: sum(e[j] * M2[k - j] for j in e if (k - j) in M2) for k in M2 if k <= kmax}


def run(res, sheet=+1, drop_eps1=False):
    s = mp.mpf(res["s_GeV2"]); mu2 = mp.mpf(res["mu2_GeV2"])
    Pi = pi_series(s, mu2, sheet)
    out = {"Pi_raw": {str(k): [v.real, v.imag] for k, v in Pi.items()}, "words": {}}
    tot = {k: 0j for k in (-2, -1, 0)}
    for w, row in res["words"].items():
        M1 = m1_series(row)
        if drop_eps1:
            M1[1] = 0j
        M2 = conv(Pi, M1)
        Me = exp_norm(M2)
        piM1p = Pi[-1] * M1[1]
        out["words"][w] = {"BstarM2_raw": {str(k): [v.real, v.imag] for k, v in M2.items()},
                           "two_re_raw": {str(k): 2 * v.real for k, v in M2.items()}, "two_im_raw": {str(k): 2 * v.imag for k, v in M2.items()},
                           "two_re_exp": {str(k): 2 * v.real for k, v in Me.items()}, "two_im_exp": {str(k): 2 * v.imag for k, v in Me.items()},
                           "Pi_m1_times_M1_p1_two_re_im": [2 * piM1p.real, 2 * piM1p.imag],
                           "Pi_0_times_M1_0_two_re_im": [2 * (Pi[0] * M1[0]).real, 2 * (Pi[0] * M1[0]).imag],
                           "Pi_p1_times_M1_m1_two_re_im": [2 * (Pi[1] * M1[-1]).real, 2 * (Pi[1] * M1[-1]).imag]}
        for k in tot:
            tot[k] += M2[k]
    out["sum_D125_D126"] = {"two_re_raw": {str(k): 2 * v.real for k, v in tot.items()}, "two_im_raw": {str(k): 2 * v.imag for k, v in tot.items()},
                            "Pi_m1_times_M1_p1_two_re_im": [sum(v["Pi_m1_times_M1_p1_two_re_im"][i] for v in out["words"].values()) for i in (0, 1)]}
    return out


if __name__ == "__main__":
    *ins, outp = sys.argv[1:]
    R = [json.load(open(f)) for f in ins]
    out = {"mu_mt": run(R[0]), "mu_mt_wrong_Pi_sheet": run(R[0], sheet=-1), "mu_mt_drop_M1_eps1": run(R[0], drop_eps1=True)}
    if len(R) > 1:
        out["mu2_1_direct"] = run(R[1])
        # transport check: M2(mu2=1) = (1/mu0^2)^{2 eps} M2(mu0)
        L = 2 * math.log(1.0 / R[0]["mu2_GeV2"])
        chk = {}
        for w in out["mu_mt"]["words"]:
            a = {int(k): complex(*v) for k, v in out["mu_mt"]["words"][w]["BstarM2_raw"].items()}
            b = {int(k): complex(*v) for k, v in out["mu2_1_direct"]["words"][w]["BstarM2_raw"].items()}
            tr = {k: a[k] + (L * a[k - 1] if k - 1 in a else 0) + (L * L / 2 * a[k - 2] if k - 2 in a else 0) for k in a}
            chk[w] = max(abs(tr[k] - b[k]) for k in a)
        out["scale_transport_max_abs_diff"] = chk
    json.dump(out, open(outp, "w"), indent=1)
    for key in out:
        if isinstance(out[key], dict) and "sum_D125_D126" in out[key]:
            print(key, json.dumps(out[key]["sum_D125_D126"]))
