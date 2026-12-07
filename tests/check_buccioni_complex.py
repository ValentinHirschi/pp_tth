"""Recover the complete HV two-loop simple pole from the authors' complex one-loop contraction.

uv run --offline --with mpmath python -B tests/check_buccioni_complex.py benchmarks/renormalization/buccioni-complex-samples.json
"""
import csv
from fractions import Fraction
import json
from pathlib import Path
import re
import sys

import mpmath as m

m.mp.dps=100
bench=Path(__file__).resolve().parents[1]/"benchmarks"


def read_rat(v):
    q=Fraction(v)
    return m.mpf(q.numerator)/q.denominator


def coefficients(xs, ys):
    # Scaling the regulator keeps the relative interpolation nodes near one.
    h=sum(xs)/len(xs)
    mat=m.matrix([[(x/h)**k for k in range(len(xs))] for x in xs])
    y=m.matrix([z*x*x for x,z in zip(xs,ys)])
    solution=m.lu_solve(mat,y)
    return [solution[k]/h**k for k in range(5)]


def main():
    raw=json.loads(Path(sys.argv[1]).read_text())
    assert raw["masters"]==82 and raw["scalar_results_SHA256"]=="73c95118b0c3c38257227be57857bf76d55e948b3820b8b145c9c391b2b5aeef"
    point=json.loads((bench/"renormalization/buccioni-one-loop.json").read_text(),parse_float=m.mpf)
    controls=json.loads((bench/"full-gluon-hv-single-check.json").read_text(),parse_float=m.mpf)
    split=lambda x:m.mpc(x["re"],x["im"])
    prefactor=(4*m.pi*read_rat(point["alpha_s"]))**3*read_rat(point["yt"])**2/256
    scale=16*m.pi**2/prefactor
    x=list(map(read_rat,raw["regulators"]))
    def decimal(s):
        return re.sub(r"`{1,2}[0-9.]*","",s).replace("*^","e")
    y=[m.mpc(decimal(r),decimal(i)) for r,i in raw["renormalized_complex_samples"]]
    central=coefficients(x,y)
    variations=[coefficients(x[:i]+x[i+1:],y[:i]+y[i+1:]) for i in range(len(x))]
    with (bench/"oracle/authors_madloop.csv").open() as f:
        mg=next(r for r in csv.DictReader(f) if (r["point"],r["scale"],r["channel"],r["helicity"])==("authors","mu_mt","gg","sum"))
    B=m.mpf(mg["born"])
    def oracle(power):
        return 16*m.pi**2*m.mpc(mg["full_ren_re_eps_"+power],mg["full_ren_im_eps_"+power])
    r2,r3=-m.pi**2/12,m.zeta(3)/3
    reference=[oracle("m2"),oracle("m1"),oracle("0")+r2*oracle("m2")]
    def native(q):
        v=[z*scale for z in q]
        return [v[0],v[1],v[2]-r2*v[0], v[3]-r2*v[1]-r3*v[0]-2*B*(m.mpf(23)/3)*r2]
    ren=native(central)
    checks=[abs(a-b)/B for a,b in zip(ren,reference)]
    real_half=[m.mpf(5e-16),m.mpf(5e-15),m.mpf(5e-16),m.mpf(5e-15),m.mpf(5e-15)]
    real_checks=[abs(q.real-c)/w for q,c,w in zip(central,point["renormalized_real_interference_GeV_minus2"],real_half)]
    if max(checks)>m.mpf("2e-6") or max(real_checks[:4])>1.1:
        raise ValueError(f"authors' complex contraction differs at independently known orders: {list(map(float,checks))}, real/last-half {list(map(float,real_checks))}")
    common=split(controls["gamma1_born_over_four"])+split(controls["gamma0_finite_over_two"])
    single=common-6*ren[3]
    measured=split(controls["native_signed_hv_single"])
    diff=single-measured
    spread=[max(abs(native(z)[k]-ren[k]) for z in variations) for k in range(4)]
    if abs(diff)>m.mpf("2e-5")*B+12*spread[3]:
        raise ValueError(f"complete complex HV comparison differs by {diff} with one-loop leave-one-out variation {spread[3]}")
    def out(z):
        return dict(re=float(z.real),im=float(z.imag))
    print(json.dumps(dict(
        reference="Buccioni et al. public TTH tensor projectors, IBP tables and unmodified complex loop–Born contraction before the final real projection, eight published finite-epsilon scalar samples",
        convention="GeV^-2, alpha_s^(5)/(4pi) stripped per loop, 5 light and one decoupled on-shell heavy top, mu=mt",
        validation="The two amplitude calculations use different numerator and projection implementations and share the authors' 82 scalar measurements. The colour-correlated finite input is independently generated with CutTools and COLLIER.",
        independent_V1_native= list(map(out,ren)), native_epsilon_powers=[-2,-1,0,1],
        madloop_control_complex_difference_over_born=list(map(float,checks)),printed_real_difference_over_last_half=list(map(float,real_checks)),
        printed_real_scope="All orders required by the two-loop simple pole, through one-loop epsilon^1, meet the printed half-unit. The unconditioned extra epsilon^2 fit differs by 1.58 half-units and does not enter the pole.",
        maximum_leave_one_regulator_out_complex_change_per_one_loop_order=list(map(float,spread)),
        signed_hv_simple_native=out(measured),signed_hv_simple_ancillary=out(single),
        difference=out(diff),absolute_difference_over_born=float(abs(diff)/B),master_samples_sha256=raw["scalar_results_SHA256"],
        public_TTH_sha256=raw["TTH_SHA256"],
        replay=[
            "Set TTH_PUBLIC_DIRECTORY to the public TTH.wl directory, TTH_SCALAR_SAMPLES to its one_loop_amflow directory, and TTH_COMPLEX_OUTPUT to an output JSON path. Run WolframKernel -script benchmarks/renormalization/buccioni-complex.wls.",
            "uv run --offline --with mpmath python -B tests/check_buccioni_complex.py benchmarks/renormalization/buccioni-complex-samples.json"
        ]
    ),indent=2))


if __name__=="__main__":
    main()
