#!/usr/bin/env python3
"""Independent real two-loop HV simple pole at the massive Buccioni benchmark."""
import argparse
import cmath
import csv
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from reproduce_bank import charts

CA, CF, TF, NL = 3, 4/3, 1/2, 5
PI = math.pi
ZETA3 = 1.2020569031595942854
COLOURS = ("TaTb", "TbTa", "delta")
# Ordered colour coefficients to the singlet, antisymmetric and symmetric octets
# of Chen et al. The latter basis has the diagonal SU(3) metric given here.
U = ((1/6,1/6,1),(1/2,-1/2,0),(1/2,1/2,0))
METRIC = (24,12,20/3)
MIX = ((0,1/2,0),(1,-3/4,5/12),(0,3/4,-3/4))
TRIPARTON = ((0,3/2,0),(-3,0,0),(0,0,0))


def polylog(order, x):
    """Absolutely convergent series for the massive cusp, 0 < exp(-2u) < 1."""
    if not 0 < x < 1:
        raise ValueError("expected a real positive physical heavy-pair rapidity")
    terms = []
    power = x
    for k in range(1,10000):
        terms.append(power/k**order)
        if terms[-1]/(1-x) < 1e-18:
            return math.fsum(terms)
        power *= x
    raise ArithmeticError("polylogarithm series failed to converge")


def anomalous_dimensions(coordinates):
    _, h, s, a, b, c, d = map(float, coordinates)
    pair = h+2-s-a-b-c-d
    rapidity = math.acosh(pair/2)
    beta = complex(rapidity, -PI)
    coth = 1/cmath.tanh(beta)
    x = math.exp(-2*rapidity)
    logx = math.log1p(-x)
    li2, li3 = polylog(2,x), polylog(3,x)
    quadratic = PI**2/6 + ZETA3 + beta**2
    quadratic += coth**2*(li3 + beta*li2 - ZETA3 + PI**2*beta/6 + beta**3/3)
    quadratic += coth*(li2 - 2*beta*logx - PI**2*(1+beta)/6 - beta**2 - beta**3/3)
    g_beta = coth*(beta**2+2*beta*logx-li2+PI**2/6)-beta**2-PI**2/6
    cusp1 = CA*(268/9-4*PI**2/3)-80*TF*NL/9
    gg1 = CA**2*(-692/27+11*PI**2/18+2*ZETA3)+CA*TF*NL*(256/27-2*PI**2/9)+4*CF*TF*NL
    gQ1 = CF*CA*(-98/9+2*PI**2/3-4*ZETA3)+40*CF*TF*NL/9
    log_s = complex(math.log(s),-PI)
    log_o = complex(math.log((1-a)*(1-d)/s),PI)
    asymmetry = math.log((1-a)*(1-d)/((1-b)*(1-c)))
    def operator(cusp, massive, gluon, heavy, triparton):
        unit = CA*cusp*log_s+CF*massive+2*(gluon+heavy)
        octet = CA*(cusp*log_o-massive)/2
        return [[(unit + (octet if i else 0))*(i==j) +
                 asymmetry*(cusp*MIX[i][j]+triparton*TRIPARTON[i][j])
                 for j in range(3)] for i in range(3)]
    return (operator(4,4*beta*coth,-23/3,-2*CF,0),
            operator(cusp1,cusp1*beta*coth+8*CA*quadratic,gg1,gQ1,4*g_beta))


def ordered_matrix(operator):
    return [[sum(U[m][i]*METRIC[m]*operator[m][n]*U[n][j]
                 for m in range(3) for n in range(3))
             for j in range(3)] for i in range(2)]


def components(z):
    return {"re": z.real, "im": z.imag}


def signed_value(entry):
    return complex(entry["re"],entry["im"])


def reference():
    with (HERE / "gg_one_loop_colour_bilinears.csv").open() as f:
        entries = {(COLOURS.index(r["born_colour"]),COLOURS.index(r["loop_colour"])):r
                   for r in csv.DictReader(f) if r["point"]=="authors" and r["helicity"]=="sum"}
    if len(entries)!=6:
        raise ValueError("missing authors' spin-summed colour products")
    def project(weight, prefix):
        return sum(weight[i][j]*complex(float(r[prefix+"_re"]),float(r[prefix+"_im"]))
                   for (i,j),r in entries.items())
    identity = ordered_matrix([[int(i==j) for j in range(3)] for i in range(3)])
    gamma0,gamma1 = (ordered_matrix(op) for op in anomalous_dimensions(charts()["authors"]))
    born = project(identity,"raw_born").real/2
    double = project(identity,"raw_m2")*16*PI**2
    single = project(identity,"raw_m1")*16*PI**2
    spin_check = abs(project(gamma0,"raw_born")/2-single)/born
    if spin_check>2e-10 or abs(double+12*born)/born>2e-10:
        raise ValueError("the colour basis failed the signed one-loop pole check")
    # Buccioni et al. Eq. (8.2) uses Cε, α_s=59/500 and the exact Yukawa input
    # from tutorial.wl. The decoupled OS gluon-coupling CT also changes the ε¹.
    norm = (4*PI*(59/500))**3*(82979727/120018599)**2/256
    printed_eps1, last_digit = -4.9282871e-7, 1.e-14
    r2, r3 = -PI**2/12, ZETA3/3
    beta0 = (11*CA-4*TF*NL)/3
    eps1 = 16*PI**2*printed_eps1/norm-r2*single.real-r3*double.real-2*born*beta0*r2
    eps1_print_error = 16*PI**2*last_digit/(2*norm)
    g1_born = project(gamma1,"raw_born")
    g0_hard = project(gamma0,"stripped_ms_H1_0")
    terms = {"Gamma1_Born_quarter": g1_born.real/4,
             "Gamma0_H1_epsilon0_half": g0_hard.real/2,
             "H1_epsilon1_times_minus_2CA": -2*CA*eps1}
    return {"point":"authors","spin":"HV, four-dimensional, summed",
            "scheme":"five-flavour MS-bar strong coupling, on-shell top mass and Yukawa",
            "common_factor":"unit gs and Higgs vertex; no initial averages; (alpha_s/(4*pi))^2 removed; GeV^-2",
            "born":born,"stripped_one_loop_double":components(double),
            "stripped_one_loop_single":components(single),"one_loop_single_colour_check_over_born":spin_check,
            "paper_eq8_2_epsilon1":printed_eps1,"paper_coupling_and_average_factor":norm,
            "stripped_H1_epsilon1_real":eps1,"H1_epsilon1_printed_rounding":eps1_print_error,
            "two_Born_Gamma1_Born":components(g1_born),"two_Born_Gamma0_H1_epsilon0":components(g0_hard),
            "two_loop_simple_real_contributions":terms,"two_loop_simple_real":sum(terms.values()),
            "two_loop_simple_real_printed_rounding":2*CA*eps1_print_error,
            "sources":["https://arxiv.org/abs/2202.02913","https://arxiv.org/abs/1003.5827",
                       "https://arxiv.org/abs/2312.10015",
                       "https://github.com/Philipp-Alexander-Kreer/TTH/blob/13118efec74c5bfc81fba7c3df6194fea185f748/tutorial.wl"]}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path,nargs="?")
    parser.add_argument("--candidate",type=Path,help="native complete gluon-pole report")
    parser.add_argument("--complex-hard",type=Path,help="higher-order one-loop hard input from the public Wolfram contraction")
    opt = parser.parse_args()
    result = reference()
    if opt.complex_hard:
        independent = json.loads(opt.complex_hard.read_text())
        raw = independent["independent_V1_native"][independent["native_epsilon_powers"].index(1)]
        value = (signed_value(result["two_Born_Gamma1_Born"])/4
                 + signed_value(result["two_Born_Gamma0_H1_epsilon0"])/2 - 2*CA*signed_value(raw))
        result["ancillary_one_loop_H1_eps1"] = raw
        result["ancillary_two_loop_signed_simple"] = components(value)
        result["ancillary_input"] = {"TTH_sha256":independent["public_TTH_sha256"],
              "scalar_results_sha256":independent["master_samples_sha256"],
              "validation":"The public and native higher-order amplitudes share 82 scalar inputs. Their numerator and colour projections are independent."}
    if opt.candidate:
        report = json.loads(opt.candidate.read_text())
        signed = report["native_colour_epsilon_one"]["hv"]["single"]
        candidate = signed["re"]
        error = abs(candidate-result["two_loop_simple_real"])
        fraction = error/result["two_loop_simple_real_printed_rounding"]
        if not math.isfinite(fraction) or fraction>1:
            sys.exit("native result is outside the published printing uncertainty")
        result.update(native_spin_summed_simple_real=candidate,
                      absolute_difference=error, fraction_of_printed_uncertainty=fraction)
        if opt.complex_hard:
            delta = abs(complex(signed["re"],signed["im"])-value)/result["born"]
            if not math.isfinite(delta) or delta>1.e-8:
                sys.exit("native result failed the signed ancillary hard-amplitude comparison")
            result.update(native_signed=signed,ancillary_complex_difference_over_born=delta)
    text = json.dumps(result,indent=2)+"\n"
    if opt.output:
        opt.output.write_text(text)
    else:
        print(text,end="")
