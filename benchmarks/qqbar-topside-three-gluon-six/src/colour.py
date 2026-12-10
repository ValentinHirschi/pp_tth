"""Explicit SU(3) colour (Gell-Mann, binary64) and exact expectations."""
import numpy as np, itertools


def gellmann():
    l = np.zeros((8, 3, 3), complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1] = -1j; l[1][1, 0] = 1j
    l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2] = -1j; l[4][2, 0] = 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return l / 2


T = gellmann()
F = np.real(-2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T)))
TF = 0.5
BORN = np.einsum('aji,akl->ijkl', T, T)       # light (j <- i) x top (k <- l), born colour T^a x T^a


def qq_colour(seq, kind='3g'):
    """sum over colours of conj(Born colour) x graph colour, incl. T_F of the bubble (delta^{b b'} T_F)."""
    if kind == '3g':
        # top-line product in string order; b = dressed (d), c = undressed (u); f^{a b c}
        order = [s for s in seq if s in ('d', 'u')]
        if order == ['d', 'u']:
            top = np.einsum('abc,bkm,cml->akl', F, T, T)
        else:
            top = np.einsum('abc,ckm,bml->akl', F, T, T)
        g = TF * np.einsum('aji,akl->ijkl', T, top)
    else:
        order = [s for s in seq if s in ('d1', 'S', 'd2')]
        mats = {'d1': None, 'S': None, 'd2': None}
        acc = np.zeros((3, 3, 3, 3), complex)
        for a in range(8):
            for b in range(8):
                M = np.eye(3, dtype=complex)
                for s in order:
                    M = M @ (T[a] if s == 'S' else T[b])
                acc += TF * np.einsum('ji,kl->ijkl', T[a], M)
        g = acc
    return complex(np.sum(np.conj(BORN) * g))


def exact_qq_colour(seq):
    """f^{abc} T^b T^c = (i/2) C_A T^a; x T_F x born colour sum 2  ->  +-3i/2"""
    return (1.5j if seq.index('d') < seq.index('u') else -1.5j)
