"""Ward reduction of the longitudinal (k_m k_n) part for all eight cross-line routes.
Difference to the pilot's amp.build_longW (which is unchanged and still used for the 'middle' case): the dressed vertex
may sit at an external end of the top line.
  middle  S(q1) lslash S(q2):            pilot formula (triangle A,C,T + bubble A,C)
  end     S_T(q) lslash v(p4):  (q+m)(q+p4)(p4-m) = (q^2-m^2)(p4-m),   lslash = sigma (qslash + p4slash)
          -> factor -i sigma (-D_T)/D_T = i sigma, T cancelled, ONE piece: bubble (A, C^{2+eps})
  start   ubar(p3) lslash S_T(q):  (p3+m)(p3-q)(q+m) = -(p3+m)(q^2-m^2), lslash = sigma (p3slash - qslash)
          -> factor -i sigma (D_T)/D_T = -i sigma, T cancelled, ONE piece: bubble (A, C^{2+eps})
Light line as in the pilot (factor i sigma_l, B cancelled).  Normalisation identical to amp.build."""
import numpy as np
import amp as AMP
import numer as N

I4 = np.eye(4, dtype=complex)


def build_longW8(route, P, m):
    b = AMP.build(route, P, m, 'long')
    R = b['raw']
    T = R['top']
    ttags = [x[1] if x[0] == 'V' else 'P' for x in T]
    j = ttags.index('nu')
    if 0 < j < len(T) - 1 and ttags[j - 1] == 'P' and ttags[j + 1] == 'P':
        W = AMP.build_longW(route, P, m)
        W['top_case'] = 'middle'
        return W
    K, aC, cC, s = R['K'], R['aC'], R['cC'], R['s']
    L = R['light']
    tags = [x[1] if x[0] == 'V' else 'P' for x in L]
    if tags == ['nu', 'P', 'mu']:
        _, aB, cB, _, _ = L[1]
        sig_l = AMP._same(aC, cC, aB, cB + K['p2'])
        case_l = 'vbar(p2) l qB, l = qB + p2'
    elif tags == ['mu', 'P', 'nu']:
        _, aB, cB, _, _ = L[1]
        sig_l = AMP._same(aC, cC, aB, cB - K['p1'])
        case_l = 'qB l u(p1), l = qB - p1'
    else:
        raise ValueError('light line pattern %s' % tags)
    if not sig_l:
        raise ValueError('light Ward momentum mismatch')
    if j == len(T) - 1 and ttags[j - 1] == 'P':
        _, aT, cT, mass, lab = T[j - 1]
        assert aT and lab == 'T_top'
        sig_t = AMP._same(aC, cC, aT, cT + K['p4'])
        top_fac = 1j * sig_t
        drop = (j - 1, j)
        case_t = 'end: S_T l v(p4), l = qT + p4'
    elif j == 0 and ttags[1] == 'P':
        _, aT, cT, mass, lab = T[1]
        assert aT and lab == 'T_top'
        sig_t = AMP._same(aC, cC, -aT, K['p3'] - cT)
        top_fac = -1j * sig_t
        drop = (0, 1)
        case_t = 'start: ubar(p3) l S_T, l = p3 - qT'
    else:
        raise ValueError('top line pattern %s' % ttags)
    if not sig_t:
        raise ValueError('top Ward momentum mismatch')
    pA = [p for p in b['props'] if p['label'] == 'A_gluon'][0]
    pC = [p for p in b['props'] if p['label'] == 'C_dressed'][0]
    props = [pA, pC]
    consts = 1.0 + 0j
    s2 = []
    for k2, it in enumerate(T):
        if k2 in drop:
            continue
        if it[0] == 'V' and it[1] == 'H':
            consts *= -1j
            s2.append(N.M(I4))
        elif it[0] == 'V' and it[1] == 'mu':
            s2.append(N.Idx('mu'))
        elif it[0] == 'P' and not it[1]:
            _, _, c, mass, _ = it
            consts *= 1j / (N.mdot(c, c) - mass * mass)
            s2.append(N.M(N.slash(c) + mass * I4))
        else:
            raise ValueError('unexpected top item %s' % (it,))
    s2 = s2 + [N.M(N.slash(K['p4']) - m * I4), N.Lab('b', AMP.born_bar(K, m)), N.M(N.slash(K['p3']) + m * I4)]
    s1 = [N.Idx('mu'), N.M(N.slash(K['p1'])), N.Lab('b', N.GAM), N.M(N.slash(K['p2']))]
    # four gluon vertices i^4 = 1; gluon propagators i*i; light Ward i sigma_l; top Ward top_fac; H and tree in consts
    consts = consts * (1j * 1j) * (1j * sig_l) * top_fac
    pref = 2 * (-1j / s) * consts * (1j / (16 * np.pi ** 2))
    piece = dict(term='bubble', props=props, s1=s1, s2=s2, pref=pref, nmono=2, labels=[p['label'] for p in props])
    return dict(pieces=[piece], sigma_light=sig_l, sigma_top=sig_t, light_case=case_l, top_case=case_t, top_tags=ttags)
