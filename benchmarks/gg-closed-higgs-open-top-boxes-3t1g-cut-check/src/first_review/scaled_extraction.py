"""extract_poly3_4d_scaled(): verbatim copy of lines 160-203 of the first independent review's scripts/04_full_audit.py
(original sha256 2489524347f8826290603e7305fb76176962651c24b99ef9f0f5e4ceeced994c); the step = m_t probe of its post-freeze scaled table.
"""
import numpy as np


def extract_poly3_4d_scaled(S_eval, scale):
    z = np.zeros(4, dtype=np.float64)
    c0 = S_eval(z)
    e = np.eye(4, dtype=np.float64) * scale
    sp = [S_eval(e[a]) for a in range(4)]
    sm = [S_eval(-e[a]) for a in range(4)]
    s2 = [S_eval(2.0 * e[a]) for a in range(4)]
    c1 = np.zeros(4, dtype=np.complex128)
    c2 = np.zeros((4, 4), dtype=np.complex128)
    c3 = np.zeros((4, 4, 4), dtype=np.complex128)
    for a in range(4):
        c2[a, a] = (0.5 * (sp[a] + sm[a]) - c0) / (scale**2)
        odd1 = 0.5 * (sp[a] - sm[a])
        odd2 = s2[a] - c0 - 4.0 * c2[a, a] * (scale**2)
        c3[a, a, a] = ((odd2 - 2.0 * odd1) / 6.0) / (scale**3)
        c1[a] = (odd1 - c3[a, a, a] * (scale**3)) / scale
    for a in range(4):
        for b in range(a + 1, 4):
            pp = S_eval(e[a] + e[b]) - sp[a] - sp[b] + c0
            pm = S_eval(e[a] - e[b]) - sp[a] - sm[b] + c0
            mp = S_eval(-e[a] + e[b]) - sm[a] - sp[b] + c0
            mm = S_eval(-e[a] - e[b]) - sm[a] - sm[b] + c0
            c2[a, b] = c2[b, a] = (0.25 * (pp + mm)) / (scale**2)
            caab = (((pp - mm) - (pm - mp)) / 12.0) / (scale**3)
            cabb = (((pp - mm) + (pm - mp)) / 12.0) / (scale**3)
            c3[a, a, b] = c3[a, b, a] = c3[b, a, a] = caab
            c3[a, b, b] = c3[b, a, b] = c3[b, b, a] = cabb
    for a in range(4):
        for b in range(a + 1, 4):
            for c in range(b + 1, 4):
                val = (
                    S_eval(e[a] + e[b] + e[c])
                    - S_eval(e[a] + e[b]) - S_eval(e[a] + e[c]) - S_eval(e[b] + e[c])
                    + sp[a] + sp[b] + sp[c] - c0
                ) / (6.0 * (scale**3))
                for p in [(a,b,c),(a,c,b),(b,a,c),(b,c,a),(c,a,b),(c,b,a)]:
                    c3[p] = val
    # Self-verify at random scale-mt vector!
    l_t = np.array([0.73, -1.19, 0.41, -0.87]) * scale
    ex = S_eval(l_t)
    pl = c0 + np.einsum("a,a->", c1, l_t) + np.einsum("ab,a,b->", c2, l_t, l_t) + np.einsum("abc,a,b,c->", c3, l_t, l_t, l_t)
    assert abs(ex - pl) / max(abs(ex), 1e-30) < 1e-13
    return c0, c1, c2, c3

