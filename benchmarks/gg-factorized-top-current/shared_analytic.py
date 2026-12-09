"""The two shared bubble/self-energy graphs by independent analytic one-loop insertions."""
import argparse
from pathlib import Path

import mpmath as mp

import kin
from generate import load_point
from inventory import require, write

ORDERS = range(-4, 2)
# Distinct directed open-line Higgs placements are fixed by the native/previous release.
PLACEMENTS = {"95b3acea69a4d6edaabfbe274766e614": ("H", "G"), "9d73d589e5637b3bc5c2351dac9f701e": ("G", "H")}


def massive_integral(alpha, eps, q2, m2):
    """Integral 1/(A^alpha B), A=-l², B=m²-(Q-l)², physical q²+i0 in 2F1."""
    d2 = 2-eps
    p = d2-alpha-1
    z = mp.mpc(q2/m2, "1e-65")
    return mp.gamma(-p)*mp.gamma(p+1)*m2**p/mp.gamma(d2)*mp.hyp2f1(-p, alpha, d2, z)


def graph_function(pt, order, mu2):
    # The common external-state algebra is the published HV convention.
    p1,p2,p3,_,p5 = pt["momenta"]
    q = p1+p2
    s = mp.mpf(float(kin.mdot(q,q)))
    m = pt["mt"]
    Q = p3 + (p5 if order[0] == "H" else -q)
    Q2, m2 = mp.mpf(float(kin.mdot(Q,Q))), mp.mpf(m)**2
    W = {}
    for name, matrix in (("Q", kin.slash), ("M", lambda _: m*kin.ONE)):
        a, b = 0j, 0j
        for helicity in kin.HELICITIES:
            st = kin.states(pt, helicity)
            B = kin.born_colour_vector(kin.born_terms(pt, st))
            project = kin.cdot(B, kin.COL_F)
            J = kin.chain(pt, st, order, inserts={0: matrix})
            u = kin.ggg_current(pt, st)
            a += project*kin.mdot(u,J)
            b += project*kin.mdot(u,q)*kin.mdot(q,J)
        W[name] = (mp.mpc(complex(a)), mp.mpc(complex(b)))

    def value(e):
        d = 4-2*e
        bubble = massive_integral(1,e,Q2,m2)
        tadpole = massive_integral(0,e,Q2,m2)
        # l.Q = [B-A+(Q²-m²)]/2; cancelling B gives a scaleless massless tadpole.
        jQ = (2-d)*((1-(Q2-m2)/(2*Q2))*bubble+tadpole/(2*Q2))
        jM = d*bubble
        insertion = -1j/(16*mp.pi**2)*mu2**e
        FQ, FM = insertion*jQ, insertion*jM
        massless = mp.gamma(e)*mp.gamma(1-e)**2/mp.gamma(2-2*e)*s**(-e)*mp.expj(mp.pi*e)
        AL = insertion*2*(d-2)/(d-1)*s*massless
        BL = -AL/s
        return (-1j)*mp.mpf(2)/3*(-1j/s)**2*(AL*(FQ*W["Q"][0]+FM*W["M"][0]) +
                                                 BL*(FQ*W["Q"][1]+FM*W["M"][1]))
    return value


def calculate():
    out = {}
    with mp.workdps(55):
        radius, count = mp.mpf("0.085"), 64
        roots = [mp.expj(2*mp.pi*k/count) for k in range(count)]
        for point, key, scale in (("archived","archived",None), ("archived","archived_mu1",1), ("le4","le4",None), ("q5zr","q5zr",None)):
            pt = load_point(point)
            out[key] = {}
            for gid, placement in PLACEMENTS.items():
                f = graph_function(pt, placement, mp.mpf(scale or pt["mt"]**2))
                evaluations = [f(radius*w) for w in roots]
                raw = [sum(v*w**(-k) for v,w in zip(evaluations,roots))/count/radius**k for k in ORDERS]
                exp = [sum(x*(2*mp.euler)**(i-j)/mp.factorial(i-j) for j,x in enumerate(raw[:i+1])) for i in range(len(raw))]
                out[key][gid] = {"complex_raw": [[mp.nstr(z.real,28),mp.nstr(z.imag,28)] for z in raw],
                                 "raw": [mp.nstr(2*z.real,28) for z in raw], "exp": [mp.nstr(2*z.real,28) for z in exp]}
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Use a fresh output path")
    write(args.out, calculate())
