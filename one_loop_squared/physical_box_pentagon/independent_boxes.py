"""Independent Cheng–Wu/2F1 control for the (0,0,mt,mt) boxes gg 41, 44 and 45.

After two analytic parameter integrations, evaluate the remaining smooth integrals
at finite complex epsilon and extract five Laurent coefficients by Cauchy DFT.
The physical cut appears explicitly as exp(2 pi i epsilon) in the connection formula.
This implementation uses the dedicated reviewer's independent quadrature.
"""

import argparse
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from replay import read, require


def cgamma(z):
    """Lanczos approximation to complex Gamma(z), accurate to ~1e-15 for Re(z) > 0."""
    g = 7
    p = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ]
    z = np.asarray(z, dtype=complex)
    z1 = z - 1.0
    x = np.full_like(z1, p[0], dtype=complex)
    for i in range(1, len(p)):
        x = x + p[i] / (z1 + i)
    t = z1 + g + 0.5
    return np.sqrt(2.0 * math.pi) * (t ** (z1 + 0.5)) * np.exp(-t) * x


def gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def verify_connection_identity():
    """Independently verify I(rho; eps) identity numerically at eps = -0.25 + 0.05j, rho = 0.7
    by direct complex-contour numerical integration of int_0^inf dr (1+r)^(2eps) (1 - rho r - i0)^(-1-eps)."""
    eps = -0.25 + 0.05j
    rho = 0.7
    # Direct integration using s^8 = 1 - tau so (1-tau)^(-1-eps) dtau = 8 s^(-1-8*eps) ds (Re = +1.0 -> smooth!)
    s, ws = gl01(200)
    om = s**8
    tau = 1.0 - om
    dtau = 8.0 * (s**7) * ws
    c = 1.0 + 0.35j  # Im(r) > 0 => Im(1 - rho r) = -rho Im(r) < 0 (exact -i0!)
    r = c * tau / om
    dr = c * dtau / (om * om)
    direct = np.sum(dr * ((1.0 + r) ** (2 * eps)) * ((1.0 - rho * r) ** (-1.0 - eps)))

    # Formula (with 1 - t = u^4 so (1-t)^(2*eps) dt = 4 u^(3+8*eps) du is smooth!)
    u, wu = gl01(120)
    om_t = u**4
    t = 1.0 - om_t
    dt = 4.0 * (u**3) * wu
    term1 = -np.sum(dt * (om_t ** (2 * eps)) * ((1.0 + rho * t) ** (-1.0 - eps)))
    term2 = (
        (1.0 / eps)
        * (cgamma(1 - eps) * cgamma(1 + 2 * eps) / cgamma(1 + eps))
        * np.exp(2j * math.pi * eps)
        * (rho ** (-1 - 2 * eps))
        * ((1 + rho) ** eps)
    )
    formula = term1 + term2
    return {
        "direct": [direct.real, direct.imag],
        "formula": [formula.real, formula.imag],
        "abs_diff": float(abs(direct - formula)),
    }


def eval_zztt_box_finite_eps(p02, p12, p13, p23, eps_arr, nu=96, nt=96):
    """Evaluate a (0, 0, m_t, m_t) box with p01^2 = 0, p03^2 = 1, p02^2 > 1, p12^2 < 0, p13^2 < 0, 0 < p23^2 < 4
    at complex array eps_arr (|eps| < 0.25) using exact Cheng-Wu + 2F1 connection formula + Gauss-Legendre.
    Returns complex array I_4(eps) of same shape as eps_arr."""
    kappa = p02 - 1.0
    if not (kappa > 0 and p12 < 1.0 and p13 < 1.0 and p23 < 4.0):
        raise ValueError("External invariants outside this box formula")

    u, wu = gl01(nu)

    # Smooth functions of u in [0, 1]
    C2_u = u * (1.0 - p12) + (1.0 - u) * (1.0 - p13)  # strictly > 0
    denom_u = C2_u + kappa * u  # C2 - C1, strictly > 0

    # Note: A^(-1-e) * (kappa*u/A)^(-1-2e) * (1 + kappa*u/A)^e = kappa^(-1-2e) * u^(-1-2e) * (A + kappa*u)^e
    # (the powers of A cancel identically: -1-e + 1+2e - e = 0!).
    # So g(u; e) = (1 / denom(u)) * (A(u) + kappa * u)^e, smooth at u=0 with g(0) = 1 / C2(0).
    # Use u = v^4 so u^(-1-2e) * O(u) du = 4 v^(3-8e) dv is C^2 smooth at v=0 for |e| < 0.25!
    v, wv = gl01(nu)
    u_sub = v**4
    du_sub = 4.0 * (v**3) * wv
    A_s = 1.0 - p23 * u_sub * (1.0 - u_sub)
    C2_s = u_sub * (1.0 - p12) + (1.0 - u_sub) * (1.0 - p13)
    denom_s = C2_s + kappa * u_sub
    g0 = 1.0 / (1.0 - p13)  # A(0) = 1, denom(0) = C2(0) = 1 - p13

    # For Term 2: J(A, C2; eps) = (-1/eps) C2^(-1-eps) + int_0^1 dt t^(-1-eps) [(C2 + (A - C2) t)^(-1-eps) - C2^(-1-eps)]
    # Here C2 > 0, A > 0, so C2 + (A - C2) t > 0 everywhere! Use t = s^4 substitution for t^(-eps) smoothness!
    s, ws = gl01(nt)
    t_sub = s**4
    dt_sub = 4.0 * (s**3) * ws
    U_s, T_s = np.meshgrid(u, t_sub, indexing="ij")
    W2_s = np.outer(wu, dt_sub)
    A_2s = 1.0 - p23 * U_s * (1.0 - U_s)
    C2_2s = U_s * (1.0 - p12) + (1.0 - U_s) * (1.0 - p13)
    denom_2s = C2_2s + kappa * U_s
    lin_2s = C2_2s + (A_2s - C2_2s) * T_s  # strictly > 0!

    # For Term 1A: - int_0^1 du (1/denom) A^(-1-eps) int_0^1 dt (1-t)^(2eps) (1 + rho1 t)^(-1-eps)
    # Use 1 - t = s^4 -> t = 1 - s^4, dt = 4 s^3 ds so (1-t)^(2eps) dt = 4 s^(3+8eps) ds (completely smooth!)
    om_1a = s**4
    t_1a = 1.0 - om_1a
    dt_1a = 4.0 * (s**3) * ws
    U_1a, T_1a = np.meshgrid(u, t_1a, indexing="ij")
    OM_1a = np.meshgrid(u, om_1a, indexing="ij")[1]
    W2_1a = np.outer(wu, dt_1a)
    A_1a = 1.0 - p23 * U_1a * (1.0 - U_1a)
    C2_1a = U_1a * (1.0 - p12) + (1.0 - U_1a) * (1.0 - p13)
    denom_1a = C2_1a + kappa * U_1a
    rho1_1a = kappa * U_1a / A_1a

    out = np.zeros(len(eps_arr), dtype=complex)
    for k, e in enumerate(eps_arr):
        # Term 1A
        val_1a = -np.sum(
            W2_1a
            * (1.0 / denom_1a)
            * (A_1a ** (-1.0 - e))
            * (OM_1a ** (2.0 * e))
            * ((1.0 + rho1_1a * T_1a) ** (-1.0 - e))
        )
        # Term 1B
        pref_1b = (
            (1.0 / e)
            * (cgamma(1.0 - e) * cgamma(1.0 + 2.0 * e) / cgamma(1.0 + e))
            * np.exp(2j * math.pi * e)
            * (kappa ** (-1.0 - 2.0 * e))
        )
        g_s = (1.0 / denom_s) * ((A_s + kappa * u_sub) ** e)
        int_1b = (-1.0 / (2.0 * e)) * g0 + np.sum(
            du_sub * (u_sub ** (-1.0 - 2.0 * e)) * (g_s - g0)
        )
        val_1b = pref_1b * int_1b
        # Term 2 (subtracted in I_4 = Gamma(1+e) int (J1 - J2)/denom)
        val_2_pole = (-1.0 / e) * np.sum(wu * (1.0 / denom_u) * (C2_u ** (-1.0 - e)))
        val_2_reg = np.sum(
            W2_s
            * (1.0 / denom_2s)
            * (T_s ** (-1.0 - e))
            * (lin_2s ** (-1.0 - e) - C2_2s ** (-1.0 - e))
        )
        val_2 = val_2_pole + val_2_reg
        out[k] = cgamma(1.0 + e) * (val_1a + val_1b - val_2)
    return out


def eval_zztt_laurent(p02, p12, p13, p23, radius=0.08, M=32, nu=96, nt=96):
    """Cauchy-circle DFT extraction of Laurent coefficients eps^-2..eps^2."""
    eps = radius * np.exp(2j * math.pi * (np.arange(M) + 0.5) / M)
    vals = eval_zztt_box_finite_eps(p02, p12, p13, p23, eps, nu=nu, nt=nt)
    return {p: complex(np.mean(vals * (eps ** (-p)))) for p in range(-2, 3)}


def invariants_from_def(defn, pt):
    inv = [Fraction(1), Fraction(pt["h"])] + [Fraction(c) for c in pt["coordinates"]]
    N = len(defn["masses"])
    pairs = {}
    it = iter(defn["intervals"])
    for i in range(N):
        for j in range(i + 1, N):
            pairs[(i, j)] = float(sum(Fraction(c) * x for c, x in zip(next(it), inv)))
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Compare with the original independently supplied complex results.",
    )
    args = parser.parse_args()
    records = read("records.json.gz")
    cases = {"archived": (41, 44, 45), "1tev": (44,)}
    boundaries = {
        m["column"]: m
        for f in ("freeze-1.json", "freeze-2.json")
        for m in read(f)["masters"].values()
        if m["point"] == "archived"
    }
    external = read("../fixtures/squared_masters_gg_1tev.json.gz")
    solution = read("../fixtures/squared_transport_500gev.json.gz")["channels"]["gg"][
        "solution"
    ]
    report = {
        "connection_abs_difference": verify_connection_identity()["abs_diff"],
        "boxes": {},
    }
    require(
        report["connection_abs_difference"] < 1e-8,
        "Opposite-side connection differs from contour integral",
    )
    for event, columns in cases.items():
        def_path = (
            "frozen/definitions.json"
            if event == "archived"
            else "frozen/definitions_1tev.json"
        )
        D = json.loads(records[def_path])["channels"]["gg"]
        for j in columns:
            m = D["masters"][str(j)]
            q = invariants_from_def(m, D["point"])
            require(
                m["masses"] == ["zero", "zero", "top", "top"]
                and q[0, 1] == 0
                and q[0, 3] == 1,
                "The external legs or internal masses differ from this specific box geometry",
            )
            args4 = [q[0, 2], q[1, 2], q[1, 3], q[2, 3]]
            coarse = eval_zztt_laurent(*args4, nu=64, nt=64, M=24, radius=0.10)
            fine = eval_zztt_laurent(*args4, nu=96, nt=96, M=32, radius=0.07)
            target = {}
            if event == "archived":
                for p in range(-2, 3):
                    cell = solution["values"][p - solution["first_power"]][j]
                    target[p] = complex(float(cell[0]), float(cell[1]))
                source = boundaries[j]
            else:
                src = external["master_rows"][j]
                target = {
                    a["power"]: complex(float(a["re"]), float(a["im"]))
                    for a in src["coefficients"]
                }
                source = read("freeze-1.json")["masters"][f"gg:{j}:1tev"]
            orders = {}
            for p in range(-2, 3):
                z = fine[p]
                orders[str(p)] = {
                    "Re_Im": [z.real, z.imag],
                    "quadrature_change": abs(z - coarse[p]),
                    "abs_difference_from_frozen": abs(
                        z - complex(*source["laurent"][str(p)])
                    ),
                    "abs_difference_from_transport_or_1TeV_boundary": abs(
                        z - target[p]
                    ),
                }
            report["boxes"][f"gg:{j}:{event}"] = orders
    if args.check:
        original = read("independent-boxes.json")
        for label, row in report["boxes"].items():
            for p, data in row.items():
                old = original["boxes"][label]["orders"][p]
                delta = abs(
                    complex(*data["Re_Im"]) - complex(*old["neon_analytic_quad"])
                )
                require(
                    delta < 1e-10, "Mismatch against original independent box result"
                )
                require(
                    data["abs_difference_from_transport_or_1TeV_boundary"] < 1e-10,
                    "Independent box reference differs",
                )
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
