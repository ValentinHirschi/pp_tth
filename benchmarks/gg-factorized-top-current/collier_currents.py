"""One-loop tensor implementation of the eleven independently reviewed open-top currents."""
import ctypes
import itertools
import math

import mpmath as mp
import numpy as np

import review_dirac as ind


def initialize(wrapper):
    global lib
    lib = ctypes.CDLL(str(wrapper))
    lib.cll_init.argtypes = [ctypes.c_int, ctypes.c_int]
    lib.cll_set_scales.argtypes = [ctypes.c_double]*5
    lib.cll_eval_tn.argtypes = [
        ctypes.c_int, ctypes.c_int,
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
    ]
    lib.cll_init(4, 3)


def collier_tn(r_list, m2_list, rank, mu2, del_uv=0.0, del_ir1=0.0, del_ir2=0.0):
    """Evaluate rank-zero through rank-three COLLIER tensors after shifting the first propagator to zero offset."""

    N = len(r_list)
    assert np.allclose(r_list[0], 0.0), "First propagator must have r_0 = 0"
    lib.cll_set_scales(float(mu2), float(mu2), float(del_uv), float(del_ir1), float(del_ir2))

    MomVec = np.ascontiguousarray(np.array(r_list[1:], dtype=np.complex128))
    def inv(i, j):
        # COLLIER chooses its singular branch from exact zero and on-shell invariants.
        d = r_list[i] - r_list[j]
        val = float(np.real(ind.mdot(d, d)))

        sc = max(1.0, abs(val), *(abs(float(np.real(m))) for m in m2_list))
        if abs(val) < 1e-9 * sc:
            val = 0.0
        else:
            for m in m2_list:
                mf = float(np.real(m))
                if mf > 0 and abs(val - mf) < 1e-9 * sc:
                    val = mf
                    break
        return complex(val)
    if N == 2:
        mi = [inv(1, 0)]
    elif N == 3:
        mi = [inv(1, 0), inv(2, 1), inv(2, 0)]
    elif N == 4:
        mi = [inv(1, 0), inv(2, 1), inv(3, 2), inv(3, 0), inv(2, 0), inv(3, 1)]
    else:
        raise ValueError(N)
    MomInv = np.ascontiguousarray(np.array(mi, dtype=np.complex128))
    masses2 = np.ascontiguousarray(np.array(m2_list, dtype=np.complex128))

    T0 = np.zeros(1, dtype=np.complex128)
    T1 = np.zeros(4, dtype=np.complex128)
    T2 = np.zeros((4, 4), dtype=np.complex128)
    T3 = np.zeros((4, 4, 4), dtype=np.complex128)
    T0uv = np.zeros(1, dtype=np.complex128)
    T1uv = np.zeros(4, dtype=np.complex128)
    T2uv = np.zeros((4, 4), dtype=np.complex128)
    T3uv = np.zeros((4, 4, 4), dtype=np.complex128)
    lib.cll_eval_tn(
        N, rank,
        MomVec.ctypes.data, MomInv.ctypes.data, masses2.ctypes.data,
        T0.ctypes.data, T1.ctypes.data, T2.ctypes.data, T3.ctypes.data,
        T0uv.ctypes.data, T1uv.ctypes.data, T2uv.ctypes.data, T3uv.ctypes.data,
    )
    return (T0[0], T1, T2, T3), (T0uv[0], T1uv, T2uv, T3uv)


def collier_raw_laurent(r_list, m2_list, rank, mu2):
    """Convert COLLIER UV and IR tensor poles and finite coefficients to the raw per-loop convention."""

    t_00, tuv = collier_tn(r_list, m2_list, rank, mu2, del_uv=0.0, del_ir1=0.0, del_ir2=0.0)
    t_10, _   = collier_tn(r_list, m2_list, rank, mu2, del_uv=1.0, del_ir1=0.0, del_ir2=0.0)
    t_01, _   = collier_tn(r_list, m2_list, rank, mu2, del_uv=0.0, del_ir1=1.0, del_ir2=0.0)
    t_02, _   = collier_tn(r_list, m2_list, rank, mu2, del_uv=0.0, del_ir1=0.0, del_ir2=1.0)
    gE = float(mp.euler)
    out_m2, out_m1, out_0, out_uv = [], [], [], []
    for k in range(4):
        uv_k = t_10[k] - t_00[k]
        ir1_k = t_01[k] - t_00[k]
        ir2_k = t_02[k] - t_00[k]

        assert np.max(np.abs(ir2_k)) < 1e-13 * max(1.0, float(np.max(np.abs(t_00[k])))), f"Nonzero IR2 pole: {ir2_k}"
        pole_k = uv_k + ir1_k
        fin_k = t_00[k] - gE * pole_k
        out_m2.append(ir2_k)
        out_m1.append(pole_k)
        out_0.append(fin_k)
        out_uv.append(uv_k)
    return out_m1, out_0, out_uv


def verify_collier_conventions():
    """Check the UV pole and finite part of a massive scalar bubble against an analytic integral."""
    mp.mp.dps = 40
    m = 173.3
    p = np.array([250.0, 50.0, -30.0, 100.0])
    p2 = float(ind.mdot(p, p))
    mu2 = m * m

    m1, f0, uv = collier_raw_laurent([np.zeros(4), p], [0.0, m*m], 1, mu2)
    z = complex(m*m - p2, -1e-30) / (m*m)
    an_m1 = 1.0 + 0j
    an_0 = -float(mp.euler) + 2.0 + ((m*m - p2) / p2) * np.log(z)
    print(f"COLLIER B0 check: pole diff={abs(m1[0]-an_m1):.2e}, fin diff={abs(f0[0]-an_0):.2e}")
    assert abs(m1[0] - an_m1) < 1e-14 and abs(f0[0] - an_0) < 1e-14


def contract_k_poly_with_collier(term_list, r_list, m2_list, mu2):
    """Contract momentum-space D-dimensional numerator coefficients with dimensionful COLLIER tensors, including evanescent terms."""

    N = len(r_list)

    max_rank = 0
    for coef, str_els, sc_els in term_list:
        rk = sum(1 for el in str_els if el[0] in ("P", "V") and el[1] != 0)
        rk += sum(1 for sc in sc_els if sc[0] == "VI" and sc[1] != 0)
        max_rank = max(max_rank, rk)
    assert max_rank <= 3

    T_m1, T_0, T_uv = collier_raw_laurent(r_list, m2_list, max_rank, mu2)

    e4 = [np.eye(4, dtype=complex)[mu] for mu in range(4)]

    C4 = {r: {} for r in range(max_rank + 1)}
    CH = {r: {} for r in range(2)}

    def resolve_and_contract(cf, s_part, c_part, use_kh_hat=False):
        def run_one(sp_in, cp_in, kh_4d=False):
            sp_ = list(sp_in)
            cp_ = list(cp_in)
            d_shift = 0
            c_val = cf

            if kh_4d:
                total_d = {}
                for rho in range(4):
                    sgn = ind.METRIC[rho, rho]
                    er = e4[rho]
                    sp2 = [("V", er) if (e[0] == "G" and e[1] == "KH") else e for e in sp_]
                    cp2 = []
                    for sc in cp_:
                        if sc[0] == "II" and sc[1] == "KH" and sc[2] == "KH":
                            pass
                        elif sc[0] == "II" and "KH" in (sc[1], sc[2]):
                            other = sc[2] if sc[1] == "KH" else sc[1]
                            cp2.append(("VI", er, other))
                        elif sc[0] == "VI" and sc[2] == "KH":
                            cp2.append(("C", ind.mdot(sc[1], er)))
                        else:
                            cp2.append(sc)

                    has_ii_kh = any(sc[0] == "II" and sc[1] == "KH" and sc[2] == "KH" for sc in cp_)
                    res_r = run_one(sp2, cp2, kh_4d=False)

                    fac = 1.0 if has_ii_kh else sgn
                    for dp, mat in res_r.items():
                        total_d[dp] = total_d[dp] + fac * mat if dp in total_d else fac * mat
                return total_d

            changed = True
            while changed:
                changed = False
                for idx, sc in enumerate(cp_):
                    if sc[0] == "C":
                        c_val *= sc[1]
                        del cp_[idx]
                        changed = True
                        break
                    if sc[0] == "II":
                        l1, l2 = sc[1], sc[2]
                        del cp_[idx]
                        if l1 == l2:
                            d_shift += 1
                        else:
                            sp_ = [("G", l1) if (e[0] == "G" and e[1] == l2) else e for e in sp_]
                            cp_ = [(x[0], x[1], l1 if x[2] == l2 else x[2]) if x[0] == "VI"
                                   else (("II", l1 if x[1] == l2 else x[1], l1 if x[2] == l2 else x[2]) if x[0] == "II" else x)
                                   for x in cp_]
                        changed = True
                        break
            changed = True
            while changed:
                changed = False
                for idx, sc in enumerate(cp_):
                    if sc[0] == "VI":
                        vec, lab = sc[1], sc[2]
                        del cp_[idx]
                        hit = False
                        for j, sc2 in enumerate(cp_):
                            if sc2[0] == "VI" and sc2[2] == lab:
                                c_val *= ind.mdot(vec, sc2[1])
                                del cp_[j]
                                hit = True
                                break
                        if not hit:
                            for j, el in enumerate(sp_):
                                if el[0] == "G" and el[1] == lab:
                                    sp_[j] = ("V", vec)
                                    hit = True
                                    break
                        assert hit
                        changed = True
                        break
            assert not cp_
            res = ind.contract_D_string(sp_)
            if d_shift:
                res = ind.shift_dpoly(res, d_shift)
            return {dp: c_val * mat for dp, mat in res.items()}

        if not use_kh_hat:
            return run_one(s_part, c_part, kh_4d=False)
        rD = run_one(s_part, c_part, kh_4d=False)
        r4 = run_one(s_part, c_part, kh_4d=True)
        return ind.add_dpoly(rD, r4, -1.0)

    for coef, str_els, sc_els in term_list:
        alts_s = []
        for el in str_els:
            if el[0] == "G":
                alts_s.append([(0, 0, el)])
            elif el[0] == "P":
                a, v, mass = el[1], el[2], el[3]
                al = [(0, 0, ("P", v, mass))]
                if a != 0:
                    al.append((1, 0, ("K4", a)))
                    al.append((0, 1, ("KH", a)))
                alts_s.append(al)
            elif el[0] == "V":
                a, v = el[1], el[2]
                al = [(0, 0, ("V", v))]
                if a != 0:
                    al.append((1, 0, ("K4", a)))
                    al.append((0, 1, ("KH", a)))
                alts_s.append(al)
        alts_c = []
        for sc in sc_els:
            if sc[0] == "VI":
                a, v, lab = sc[1], sc[2], sc[3]
                al = [(0, 0, ("VI", v, lab))]
                if a != 0:
                    al.append((1, 0, ("K4i", a, lab)))
                    al.append((0, 1, ("KHi", a, lab)))
                alts_c.append(al)
            elif sc[0] == "II":
                alts_c.append([(0, 0, sc)])
        for choice in itertools.product(*(alts_s + alts_c)):
            rk4 = sum(x[0] for x in choice)
            rkh = sum(x[1] for x in choice)
            if rkh not in (0, 2):
                continue
            s_raw = [x[2] for x in choice[:len(alts_s)]]
            c_raw = [x[2] for x in choice[len(alts_s):]]

            for rhos in itertools.product(range(4), repeat=rk4):
                cf = coef
                sp_, cp_ = [], []
                r_it = iter(rhos)
                for el in s_raw:
                    if el[0] == "K4":
                        cf *= el[1]
                        sp_.append(("V", e4[next(r_it)]))
                    elif el[0] == "KH":
                        cf *= el[1]
                        sp_.append(("G", "KH"))
                    else:
                        sp_.append(el)
                for sc in c_raw:
                    if sc[0] == "K4i":
                        cf *= sc[1]
                        cp_.append(("VI", e4[next(r_it)], sc[2]))
                    elif sc[0] == "KHi":
                        cf *= sc[1]
                        cp_.append(("II", sc[2], "KH"))
                    else:
                        cp_.append(sc)
                res = resolve_and_contract(cf, sp_, cp_, use_kh_hat=(rkh == 2))
                tgt = C4[rk4] if rkh == 0 else CH[rk4]
                for dp, mat in res.items():
                    if dp not in tgt:
                        tgt[dp] = np.zeros((4,) * rk4 + (4, 4), dtype=complex)
                    tgt[dp][rhos] += mat

    res_m1 = np.zeros((4, 4), dtype=complex)
    res_0 = np.zeros((4, 4), dtype=complex)
    for rk in range(max_rank + 1):
        tm1 = T_m1[rk]
        t0 = T_0[rk]
        for dp, arr in C4[rk].items():
            if rk == 0:
                v_m1 = arr * tm1
                v_0 = arr * t0
            elif rk == 1:
                v_m1 = np.einsum("a,aij->ij", tm1, arr)
                v_0 = np.einsum("a,aij->ij", t0, arr)
            elif rk == 2:
                v_m1 = np.einsum("ab,abij->ij", tm1, arr)
                v_0 = np.einsum("ab,abij->ij", t0, arr)
            elif rk == 3:
                v_m1 = np.einsum("abc,abcij->ij", tm1, arr)
                v_0 = np.einsum("abc,abcij->ij", t0, arr)
            c0_d = 4.0 ** dp
            c1_d = -2.0 * dp * (4.0 ** (dp - 1)) if dp >= 1 else 0.0
            res_m1 += c0_d * v_m1
            res_0 += c0_d * v_0 + c1_d * v_m1

    if N in (2, 3):
        if N == 2:
            p1 = r_list[1]
            p1_2 = float(np.real(ind.mdot(p1, p1)))
            int_Q = 0.5 * (m2_list[0] + m2_list[1]) - p1_2 / 6.0

            int_PQ = -p1 * (m2_list[0] / 6.0 + m2_list[1] / 3.0 - p1_2 / 12.0)
            kh_pole = {0: 0.5 * int_Q, 1: 0.5 * int_PQ}
        else:
            kh_pole = {0: 0.25, 1: -(r_list[1] + r_list[2]) / 12.0}
        for rk4 in (0, 1):
            for dp, arr in CH[rk4].items():
                c1_d = -2.0 * dp * (4.0 ** (dp - 1)) if dp >= 1 else 0.0
                if rk4 == 0:
                    res_0 += c1_d * kh_pole[0] * arr
                else:
                    res_0 += c1_d * np.einsum("a,aij->ij", kh_pole[1], arr)

    fac = 1j / (16.0 * math.pi**2)
    return {-1: res_m1 * fac, 0: res_0 * fac}


def build_all11_collier(p3, p4, p5, mt, mu2):
    """Construct the eleven open-top currents with their native SU(3) factors."""
    q = p3 + p4 + p5
    m = mt
    m2 = m * m
    p35 = p3 + p5
    mp45 = -p4 - p5
    S35 = ind.top_prop(p35, m)
    Sm45 = ind.top_prop(mp45, m)
    e4 = [np.eye(4, dtype=complex)[mu] for mu in range(4)]
    CF, CA = ind.CF, ind.CA
    currents = {}

    for w, p_int in (("tH-a~a-Gtb", p35), ("tG-a~a-Htb", mp45)):
        terms = [(-CF, [("G", "a"), ("P", 1, p_int, m), ("G", "a")], [])]
        X = contract_k_poly_with_collier(terms, [np.zeros(4), p_int], [0.0, m2], mu2)
        currents[w] = {ord_: np.array([
            ((-1j * ind.I4) @ S35 @ mat @ S35 @ (1j * ind.METRIC[mu, mu] * ind.GAM_D[mu])) if w == "tH-a~a-Gtb"
            else ((1j * ind.METRIC[mu, mu] * ind.GAM_D[mu]) @ Sm45 @ mat @ Sm45 @ (-1j * ind.I4))
            for mu in range(4)
        ]) for ord_, mat in X.items()}

    for w, pL, pR in (("ta~H~a-Gtb", p3, p35), ("tG-a~H~atb", mp45, -p4)):
        terms = [(-CF, [("G", "a"), ("P", 1, pL, m), ("P", 1, pR, m), ("G", "a")], [])]
        VH = contract_k_poly_with_collier(terms, [np.zeros(4), pL, pR], [0.0, m2, m2], mu2)
        currents[w] = {ord_: np.array([
            (mat @ S35 @ (1j * ind.METRIC[mu, mu] * ind.GAM_D[mu])) if w == "ta~H~a-Gtb"
            else ((1j * ind.METRIC[mu, mu] * ind.GAM_D[mu]) @ Sm45 @ mat)
            for mu in range(4)
        ]) for ord_, mat in VH.items()}

    for w, pL, pR in (("tH-a~G~atb", p35, -p4), ("ta~G~a-Htb", p3, mp45)):
        arr = {-1: np.zeros((4, 4, 4), dtype=complex), 0: np.zeros((4, 4, 4), dtype=complex)}
        for mu in range(4):
            terms = [(CF - CA / 2.0, [("G", "a"), ("P", 1, pL, m), ("V", 0, e4[mu]), ("P", 1, pR, m), ("G", "a")], [])]
            res = contract_k_poly_with_collier(terms, [np.zeros(4), pL, pR], [0.0, m2, m2], mu2)
            for ord_ in (-1, 0):
                arr[ord_][mu] = ((-1j * ind.I4) @ S35 @ res[ord_]) if w == "tH-a~G~atb" else (res[ord_] @ Sm45 @ (-1j * ind.I4))
        currents[w] = arr

    for w, pL in (("tH-n~ntb", p35), ("tn~n-Htb", p3)):
        arr = {-1: np.zeros((4, 4, 4), dtype=complex), 0: np.zeros((4, 4, 4), dtype=complex)}
        cf = -0.5 * CA
        for mu in range(4):
            em = e4[mu]
            terms = [
                (cf, [("V", 0, em), ("P", 1, pL, m), ("V", -1, q)], []),
                (cf, [("G", "a"), ("P", 1, pL, m), ("G", "a")], [("VI", 2, q, "mu_s"), ("VI", 0, em, "mu_s")]),
                (cf, [("V", -1, -2*q), ("P", 1, pL, m), ("V", 0, em)], []),
            ]
            res = contract_k_poly_with_collier(terms, [np.zeros(4), q, pL], [0.0, 0.0, m2], mu2)
            for ord_ in (-1, 0):
                arr[ord_][mu] = ((-1j * ind.I4) @ S35 @ res[ord_]) if w == "tH-n~ntb" else (res[ord_] @ Sm45 @ (-1j * ind.I4))
        currents[w] = arr

    arr = {-1: np.zeros((4, 4, 4), dtype=complex), 0: np.zeros((4, 4, 4), dtype=complex)}
    cf = -0.5 * CA
    for mu in range(4):
        em = e4[mu]
        terms = [
            (cf, [("V", 0, em), ("P", 1, p3, m), ("P", 1, p35, m), ("V", -1, q)], []),
            (cf, [("G", "a"), ("P", 1, p3, m), ("P", 1, p35, m), ("G", "a")], [("VI", 2, q, "mu_s"), ("VI", 0, em, "mu_s")]),
            (cf, [("V", -1, -2*q), ("P", 1, p3, m), ("P", 1, p35, m), ("V", 0, em)], []),
        ]
        res = contract_k_poly_with_collier(terms, [np.zeros(4), q, p3, p35], [0.0, 0.0, m2, m2], mu2)
        for ord_ in (-1, 0):
            arr[ord_][mu] = res[ord_]
    currents["tn~H~ntb"] = arr

    for w, order in (("ta~G~H~atb", "GH"), ("ta~H~G~atb", "HG")):
        p_mid = mp45 if order == "GH" else p35
        r_box = [np.zeros(4), p3, p_mid, -p4]
        arr = {-1: np.zeros((4, 4, 4), dtype=complex), 0: np.zeros((4, 4, 4), dtype=complex)}
        for mu in range(4):
            em = e4[mu]
            if order == "GH":
                s_els = [("G", "a"), ("P", 1, p3, m), ("V", 0, em), ("P", 1, mp45, m), ("P", 1, -p4, m), ("G", "a")]
            else:
                s_els = [("G", "a"), ("P", 1, p3, m), ("P", 1, p35, m), ("V", 0, em), ("P", 1, -p4, m), ("G", "a")]
            res = contract_k_poly_with_collier([(CF - CA / 2.0, s_els, [])], r_box, [0.0, m2, m2, m2], mu2)
            for ord_ in (-1, 0):
                arr[ord_][mu] = res[ord_]
        currents[w] = arr

    return currents
