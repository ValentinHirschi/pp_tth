"""Closing matrices R_alpha (Dirac representation of the public dirac.py, lower alpha) from explicit helicity
states, for q qbar (normalisation check against the public common.Kin.Ra) and for g g (the second table).

Twin relation (code-level, see topo.twin_identity): a gg twin differs from its qq route only by the beam
vertex: the light current v(p2)bar i gamma^beta T^a u(p1) is replaced by the tree g g -> g* current
u^beta = V^{mu nu beta}(p1, p2, -q) e1_mu e2_nu with colour f^{a1 a2 a} (benchmarks/gg-factorized-top-current
kin.ggg_current, opposite-beam polarization reference = kin 'helicity' basis).  The top part (dressed 3g top
current with open alpha, colour kappa_top T^a) is identical, so with
  R^X_alpha = lam * sum_hel conj(Bcol_X(hel)) c^X_alpha(hel) (v(p4) ubar(p3))_Dirac,
  qq: c_alpha = v2bar i gamma_alpha u1, Bcol = colour-stripped s-channel Born (light colour T^a T^a, overlap 2)
  gg: c_alpha = u_alpha,             Bcol = sum_t b_t <col_t | COL_F>   (all eight Born diagrams, colour overlap)
the same kernel gives value_qq = (2 kappa_top) x kin[R^qq] and value_gg = kappa_top x kin[R^gg], kappa_top = +-(i/2) C_A T_F.
lam is fixed once by R^qq = common.Kin.Ra (checked element-wise over all 64 entries).
"""
import os, sys, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import setup as S
from dirac import GAM as GAM_D

_spec = importlib.util.spec_from_file_location('ggkin', os.path.join(S.PUB, 'benchmarks/gg-factorized-top-current/kin.py'))
ggkin = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(ggkin)

# chiral (ggkin) -> Dirac (dirac.py): gamma_D = U gamma_ch U^dagger
_I2 = np.eye(2)
U = np.block([[_I2, _I2], [-_I2, _I2]]) / np.sqrt(2)
assert max(np.abs(U @ ggkin.GAM[m] @ U.conj().T - GAM_D[m]).max() for m in range(4)) < 1e-14
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])
GG_BORN_ARCHIVED = 0.0027450736166469048    # gg-factorized-top-current summary.json, configurations.archived


def point(evn):
    ev, K = S.event(evn)
    return ggkin.custom_point(ev['P'], ev['mt'], 125.0, name=evn), K


def _vu(st):
    return np.outer(st['v'], st['ubar'])


def R_raw(evn, which):
    """unnormalised R_alpha (lam = 1), Dirac rep, lower alpha"""
    pt, K = point(evn)
    p1, p2 = pt['momenta'][:2]
    s = 2 * ggkin.mdot(p1, p2)
    R = np.zeros((4, 4, 4), complex)
    for hel in ggkin.HELICITIES:
        st = ggkin.states(pt, hel, 'helicity')
        if which == 'gg':
            terms = ggkin.born_terms(pt, st)
            Bcol = sum(np.conj(b) * ggkin.cdot(col, ggkin.COL_F) for _, col, b in terms)  # sum_t conj(b_t)<col_t|F>
            c = ggkin.lower(ggkin.ggg_current(pt, st))
            R += np.einsum('a,ij->aij', Bcol * c, U @ _vu(st) @ U.conj().T)
        else:
            h1, h2 = hel[0], hel[1]
            if h1 == h2:          # massless quark line: opposite helicities only (others vanish identically)
                pass
            u1 = ggkin.u_spinor(p1, 0.0, h1)
            v2 = ggkin._vplus(p2, h2, ggkin.helicity_2spinor(p2, -h2))
            jq = np.array([ggkin.bar(v2) @ (1j * ggkin.GAM[m]) @ u1 for m in range(4)])   # upper
            J = ggkin.chain(pt, st, ('H', 'G')) + ggkin.chain(pt, st, ('G', 'H'))          # top current, upper
            Bq = -1j * ggkin.mdot(jq, J) * (-1j / s)      # colour-stripped s-channel Born, public convention
            R += np.einsum('a,ij->aij', np.conj(Bq) * ggkin.lower(jq), U @ _vu(st) @ U.conj().T)
    return R


def gg_born2(evn):
    pt, K = point(evn)
    tot = 0.0
    for hel in ggkin.HELICITIES:
        st = ggkin.states(pt, hel, 'helicity')
        B = ggkin.born_colour_vector(ggkin.born_terms(pt, st))
        tot += np.sum(np.abs(B) ** 2)
    return float(tot)


def calibrate(evn):
    """lam with R^qq_raw * lam = common.Kin.Ra; returns lam and the worst element-wise mismatch"""
    ev, K = S.event(evn)
    Rq = R_raw(evn, 'qq')
    Ra = np.array(K.Ra)
    i = np.unravel_index(np.argmax(np.abs(Ra)), Ra.shape)
    lam = Ra[i] / Rq[i]
    return lam, float(np.abs(lam * Rq - Ra).max() / np.abs(Ra).max())


def R_gg(evn):
    lam, _ = calibrate(evn)
    return [M for M in lam * R_raw(evn, 'gg')]


if __name__ == '__main__':
    for evn in S.EVENTS:
        lam, mis = calibrate(evn)
        print(evn, 'lam', lam, 'R^qq vs common.Kin.Ra worst rel %.1e' % mis)
    b = gg_born2('archived500')
    print('gg Born^2 archived500 %.16e  public %.16e  rel %.1e' % (b, GG_BORN_ARCHIVED, abs(b / GG_BORN_ARCHIVED - 1)))


def c9_checks(evn):
    """(i) qq: 2/s^2 sum Tr[borntop R^qq] = sum_hel |B_q|^2 (colour stripped); (ii) gg: 2/s^2 sum Tr[borntop R^gg]
    = sum_hel sum_col conj(B_gg) (COL_F b_s) with b_s the s-channel Born diagrams (spinors, kin.py)"""
    ev, K = S.event(evn)
    pt, _ = point(evn)
    p1, p2 = pt['momenta'][:2]
    s = 2 * ggkin.mdot(p1, p2)
    lam, _ = calibrate(evn)
    Rg = lam * R_raw(evn, 'gg')
    tr_q = 2 / K.s ** 2 * K.heavy(K.borntop)
    tr_g = 2 / K.s ** 2 * sum(np.trace(K.borntop[a] @ Rg[a]) for a in range(4))
    sp_q = 0; sp_g = 0
    for hel in ggkin.HELICITIES:
        st = ggkin.states(pt, hel, 'helicity')
        u1 = ggkin.u_spinor(p1, 0.0, hel[0]); v2 = ggkin._vplus(p2, hel[1], ggkin.helicity_2spinor(p2, -hel[1]))
        jq = np.array([ggkin.bar(v2) @ (1j * ggkin.GAM[m]) @ u1 for m in range(4)])
        J = ggkin.chain(pt, st, ('H', 'G')) + ggkin.chain(pt, st, ('G', 'H'))
        sp_q += abs(-1j * ggkin.mdot(jq, J) * (-1j / s)) ** 2
        terms = ggkin.born_terms(pt, st)
        B = ggkin.born_colour_vector(terms)
        bs = sum(b for lab, _, b in terms if lab.startswith('s:'))
        sp_g += ggkin.cdot(B, ggkin.COL_F * bs)
    return dict(qq_trace=complex(tr_q), qq_spinor=float(sp_q), gg_trace=complex(tr_g), gg_spinor=complex(sp_g),
                born2_public_common=K.born2())
