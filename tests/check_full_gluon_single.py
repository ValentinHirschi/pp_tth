"""Independent full-colour, all-flavour HV simple-pole check at Buccioni Eq. (8.2).

uv run --offline --with mpmath python -B tests/check_full_gluon_single.py benchmarks/full-gluon-ir-poles.json
"""
import csv
import json
from pathlib import Path
import sys

import mpmath as mp

mp.mp.dps = 80
root = Path(__file__).resolve().parents[1] / "benchmarks"


def rational(s):
    a, sep, b = str(s).partition("/")
    return mp.mpf(a) / (mp.mpf(b) if sep else 1)


def main():
    source = json.loads((root / "renormalization/buccioni-one-loop.json").read_text(), parse_float=mp.mpf)
    event = json.loads((root / "public-full-calculator.json").read_text(), parse_float=mp.mpf)["cli_request"]
    native = json.loads(Path(sys.argv[1]).read_text())["native_colour_epsilon_one"]["hv"]
    mt, mu2 = event["top_mass"], event["mu_squared"]
    p = [[k / mt for k in leg] for leg in event["anchor"]]
    def twice(a, b):
        return 2 * (p[a][0] * p[b][0] - sum(p[a][i] * p[b][i] for i in (1, 2, 3)))
    c, f, tf, nl = mp.mpf(3), mp.mpf(4)/3, mp.mpf(1)/2, 5
    b0 = (11*c-4*tf*nl)/3
    pi, z3, z2 = mp.pi, mp.zeta(3), mp.zeta(2)
    eta = mp.acosh(twice(2, 3)/2)
    beta = eta - mp.j*pi
    k, x = mp.coth(beta), mp.exp(-2*eta)
    li2, li3, ln = mp.polylog(2, x), mp.polylog(3, x), mp.log(1-x)
    massive = k*k*(li3 + beta*li2 - z3 + z2*beta + beta**3/3)
    massive += k*(li2-2*beta*ln-z2*(1+beta)-beta**2-beta**3/3) + z2+z3+beta**2
    g = k*(beta**2+2*beta*ln-li2+z2)-beta**2-z2
    cusp = c*(mp.mpf(268)/9-4*pi**2/3)-80*tf*nl/9
    gg = c*c*(-mp.mpf(692)/27+11*pi**2/18+2*z3)+c*tf*nl*(mp.mpf(256)/27-2*pi**2/9)+4*f*tf*nl
    gq = f*c*(-mp.mpf(98)/9+2*pi**2/3-4*z3)+f*tf*nl*40/9
    gram = mp.matrix([[mp.mpf(16)/3,-mp.mpf(2)/3,4],[-mp.mpf(2)/3,mp.mpf(16)/3,4],[4,4,24]])
    # The six crossed pair charges follow directly from T^a X T^a =
    # tr(X)1/2 - X/(2N), with independent ordered-generator unit columns.
    half = mp.mpf(1)/2
    direct=mp.matrix([[-c/2,0,-1],[0,0,1],[0,half/2,0]])
    crossed=mp.matrix([[0,0,1],[0,-c/2,-1],[half/2,0,0]])
    beam=mp.matrix([[-c/2,0,0],[0,-c/2,0],[-half/2,-half/2,-c]])
    top=mp.matrix([[half/c,0,0],[0,half/c,0],[-half/2,-half/2,-f]])
    lm=mp.log(mu2/mt**2)
    mixed=lambda a,b: lm/2-mp.log(twice(a,b))
    gamma0=2*(-b0-2*f)*mp.eye(3)
    gamma0+=4*((lm-mp.log(twice(0,1))+mp.j*pi)*beam + (mixed(0,2)+mixed(1,3))*direct
               +(mixed(0,3)+mixed(1,2))*crossed-beta*k*top)
    ratio=mp.log(twice(0,2)*twice(1,3)/(twice(0,3)*twice(1,2)))
    gamma1=(gamma0-2*(-b0-2*f)*mp.eye(3))*cusp/4-8*c*massive*top+2*(gg+gq)*mp.eye(3)
    # Chen's three-parton matrix equals twice [T_1.T_2,T_1.T_3].
    gamma1+=8*g*ratio*(beam*direct-direct*beam)
    born, finite = mp.matrix(2,3), mp.matrix(2,3)
    names=["TaTb", "TbTa", "delta"]
    seen=set()
    with (root / "oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv").open() as fp:
        for r in csv.DictReader(fp):
            if r["point"] != "authors" or r["helicity"] != "sum":
                continue
            i,j=names.index(r["born_colour"]),names.index(r["loop_colour"])
            for target, prefix in ((born,"raw_born"),(finite,"stripped_ms_H1_0")):
                target[i,j]=mp.mpc(r[prefix+"_re"],r[prefix+"_im"])
            seen.add((i,j))
    assert len(seen)==6
    def contract(matrix, density):
        weights=gram*matrix
        return sum(weights[i,j]*density[i,j] for i,j in seen)
    B=contract(mp.eye(3),born).real/2
    M1m2=-4*c*B
    M1m1=contract(gamma0,born)/2
    norm=(4*pi*rational(source["alpha_s"]))**3*rational(source["yt"])**2/256
    paper=source["renormalized_real_interference_GeV_minus2"][3]
    r2,r3=-pi*pi/12,z3/3
    hard1=16*pi*pi*paper/norm-r2*M1m1.real-r3*M1m2-2*B*b0*r2
    universal=contract(gamma1,born)/4
    mixing=contract(gamma0,finite)/2
    single=universal.real+mixing.real-2*c*hard1
    uncertainty=16*pi*pi*mp.mpf("0.00000005e-7")/norm*2*c
    diff=abs(single-native["single"]["re"])
    if diff > uncertainty*1.02 + mp.mpf("2e-12"):
        raise ValueError(f"independent HV single pole differs by {diff} versus {uncertainty}")
    pair = lambda a: dict(re=float(a.real), im=float(a.imag))
    print(json.dumps(dict(
        source="Buccioni et al. arXiv:2312.10015 Eq. (8.2) real ε¹, independent MadLoop/COLLIER 2×3 complex colour bilinears, 80-decimal direct polylogs and crossed charge commutator",
        convention="5F on-shell heavy top, mu=mt, unaveraged spin/colour sum 2<B|M2>, (alpha_s/(4pi))² stripped, GeV^-2",
        born=float(B),gamma1_born_over_four=pair(universal),gamma0_finite_over_two=pair(mixing),
        stripped_hv_H1_epsilon_one_real=float(hard1),native_signed_hv_single=native["single"],
        independently_assembled_hv_single_real=float(single),absolute_difference=float(diff),
        difference_over_born=float(diff/B),source_printing_resolution_on_simple=float(uncertainty),
        fraction_of_printing_resolution=float(diff/uncertainty),independent_imaginary_epsilon_one_reference=None,
    ), indent=2))


if __name__ == "__main__":
    main()
