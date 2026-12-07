"""Recover the independent complex HV hard through ε¹ from a dotted-scalar replay."""
import csv
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as m


def number(value):
    return m.mpf(re.sub(r"`{1,2}[0-9.]*", "", value).replace("*^", "e"))


def rational(value):
    q = Fraction(value)
    return m.mpf(q.numerator) / q.denominator


def fit(xs, ys):
    scale = max(map(abs, xs))
    matrix = m.matrix([[(e / scale)**k for k in range(len(xs))] for e in xs])
    fit = m.lu_solve(matrix, m.matrix([e**2 * y for e, y in zip(xs, ys)]))
    return [fit[k] / scale**k for k in range(4)]


def main(samples, native, measured):
    m.mp.dps = 90
    data = json.loads(Path(samples).read_text())
    label = data["event"]
    xs = list(map(rational, data["regulators"]))
    ys = [m.mpc(number(re), number(im)) for re, im in data["renormalized_complex"]]
    born = number(data["born"])
    # The original authors benchmark stores GeV⁻². These scalar samples
    # and the boosted MadLoop controls set mt=1 in the dimensional observable.
    scale = m.mpf(175)**2 if label == "authors" else m.mpf(1)
    with Path(measured).open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["point"] == label and r["helicity"] == "sum"
                and r.get("channel", "gg") == "gg" and r.get("scale", "mu_mt") == "mu_mt"]
    if len(rows) != 1:
        raise ValueError(f"{label} needs one independent spin-sum row")
    row = rows[0]
    r2, r3 = -m.pi**2 / 12, m.zeta(3) / 3
    def external_input(k):
        prefix, infix = ("full_ren_", "_eps_") if label == "authors" else ("five_light_one_top_", "_")
        return 16 * m.pi**2 * scale * m.mpc(row[prefix + "re" + infix + k], row[prefix + "im" + infix + k])
    mg = [external_input(k) for k in ("m2", "m1", "0")]
    mg[2] += r2 * mg[0]
    def msbar(v):
        # R=e^(-gamma epsilon)/Gamma(1+epsilon); the MSbar coupling
        # counterterm in the published convention is not multiplied by R.
        return [v[0], v[1], v[2] - r2*v[0], v[3] - r2*v[1] - r3*v[0] - 2*born*(m.mpf(23)/3)*r2]
    predicted = msbar(fit(xs, ys))
    variations = [msbar(fit(xs[:i]+xs[i+1:], ys[:i]+ys[i+1:])) for i in range(len(xs))]
    spreads = [max(abs(v[k] - predicted[k]) for v in variations) for k in range(4)]
    source = json.loads(Path(native).read_text(), parse_float=m.mpf)
    if "events" in source:
        source = source["events"][label]
    hard = source["hard"]["hv_hard_epsilon_one"]
    native_hard = scale * m.mpc(hard["re"], hard["im"])
    pair = lambda z: {"re": float(z.real), "im": float(z.imag)}
    lower = [float(abs(z-r) / born) for z, r in zip(predicted[:3], mg)]
    delta = predicted[3] - native_hard
    result = dict(point=label, scheme="unaveraged doubled signed interference, a=alpha_s^(5)/(4pi) stripped, mu=mt, top-mass units",
                  check="The 82 scalar inputs and Feynman sheet are shared. The published angular tensors, helicity projectors, IBP decomposition and UV counterterms are independent.",
                  born=float(born), born_relative_difference=float(abs(scale*m.mpf(row["born"])-born)/born),
                  ancillary_complex_hv_powers_m2_m1_0_plus1=list(map(pair, predicted)),
                  leave_one_regulator_out_max_abs=list(map(float,spreads)), lower_loop_abs_difference_over_born=lower,
                  native_complex_hv_hard_epsilon_one=pair(native_hard), ancillary_minus_native=pair(delta),
                  maximum_ancillary_minus_native_over_born=float(abs(delta)/born),
                  authors_code_sha256=data["authors_code_sha256"], dotted_input_sha256=data["dotted_input_sha256"])
    print(json.dumps(result, indent=2))
    if result["born_relative_difference"] > 3e-7 or max(lower) > 3e-6:
        raise ValueError("independent lower-order or Born control failed")
    if abs(delta) > m.mpf("2e-5")*born + 12*spreads[3]:
        raise ValueError("independent and native positive-order physical hard disagree")


if __name__ == "__main__":
    main(*sys.argv[1:])
