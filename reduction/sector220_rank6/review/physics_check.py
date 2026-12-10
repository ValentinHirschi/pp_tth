"""Recompute the physics numbers quoted in the handoff from the stored complex series (review code).

Raw finite Born interference = 2 Im S_0 / ((16 pi^2)^2 m_t) with binary64 m_t = 173.3; exponential finite term from
exp(2 gamma_E eps) convolved with the five orders. Compares block (60 words), 578 'new', public 518 'new'.
usage: python3 -B physics_check.py OUT.json BLOCK_SIGNED.json FULL_SIGNED.json PUBLIC_BORN.json
"""
import json, sys
from decimal import Decimal as D, getcontext
from fractions import Fraction

getcontext().prec = 60
PI = D('3.141592653589793238462643383279502884197169399375105820974944')
GAMMA = D('0.577215664901532860606512090082402431042159335939923598805767')
MT = D(Fraction(173.3).numerator) / D(Fraction(173.3).denominator)
NORM = (16 * PI * PI) ** 2 * MT


def exp_coeffs(n):
    # exp(2 gamma eps) = sum_k (2 gamma)^k / k! eps^k
    out, f = [], D(1)
    for k in range(n):
        out.append((2 * GAMMA) ** k / f)
        f *= (k + 1)
    return out


def finite(series):
    im = [D(x[1]) for x in series]  # orders -4..0
    raw = 2 * im[4] / NORM
    e = exp_coeffs(5)
    exp_ = 2 * sum(e[k] * im[4 - k] for k in range(5)) / NORM
    return raw, exp_


def main():
    out, blk_p, full_p, pub_p = sys.argv[1:5]
    blk = json.load(open(blk_p))['signed']['new']
    full = json.load(open(full_p))['signed']['new']
    pub = json.load(open(pub_p))['born']['new']
    res = {}
    for col, key in (('D0937_Born', 'light'), ('D0496_Born', 'zero')):
        r = {}
        for bnd in ('s4', 's0'):
            braw, bexp = finite(blk[col][bnd])
            fraw, fexp = finite(full[col][bnd])
            praw, pexp = D(pub[key]['total'][bnd]['raw']), D(pub[key]['total'][bnd]['exp'])
            r[bnd] = {'block_raw': f'{braw:.20e}', 'block_exp': f'{bexp:.20e}',
                      'block_over_public_raw': f'{braw / praw:.3e}', 'block_over_public_exp': f'{bexp / pexp:.3e}',
                      '578_minus_518_minus_block_raw': f'{fraw - praw - braw:.3e}',
                      '578_minus_518_minus_block_exp': f'{fexp - pexp - bexp:.3e}'}
        lead_b = blk[col]['s4'][0]
        lead_f = full[col]['s4'][0]
        r['leading_pole_abs_Re_over_Im_block'] = f'{abs(D(lead_b[0]) / D(lead_b[1])):.3g}'
        r['leading_pole_abs_Re_over_Im_578'] = f'{abs(D(lead_f[0]) / D(lead_f[1])):.3g}'
        # block vs 578 per order (imaginary part, which feeds the interference)
        r['block_over_578_Im_by_order'] = [f'{D(b[1]) / D(f[1]):.2e}' for b, f in zip(blk[col]['s4'], full[col]['s4'])]
        res[col] = r
    # all 36 columns: |block|/|578| at finite order
    ratios = {}
    for col in blk:
        b = blk[col]['s4'][4]; f = full[col]['s4'][4]
        nb = (D(b[0]) ** 2 + D(b[1]) ** 2).sqrt(); nf = (D(f[0]) ** 2 + D(f[1]) ** 2).sqrt()
        ratios[col] = float(nb / nf)
    res['abs_block_over_578_finite_all_columns'] = {'min': min(ratios.values()), 'max': max(ratios.values()), 'n': len(ratios)}
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
