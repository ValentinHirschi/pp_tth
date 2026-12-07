"""Compute the maximal cut of the D0937/D0939 light-quark box and two controls."""

import argparse
import json
import shutil
import subprocess
from itertools import combinations
from pathlib import Path
from time import perf_counter

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
X, Y, Z = sp.symbols("x y z")
ISPS = (X, Y, Z)
PRODUCTS = (
    "l1^2",
    "l2^2",
    "l1.l2",
    "l1.p1",
    "l1.p2",
    "l1.t",
    "l1.tbar",
    "l2.p1",
    "l2.p2",
    "l2.t",
    "l2.tbar",
)


def read(path):
    return json.loads((ROOT / path).read_text())


def external_gram(coordinates):
    h, s, t13, t14, t23, t24 = map(sp.Rational, coordinates)
    a, b, c, d = ((1 - t) / 2 for t in (t13, t14, t23, t24))
    e = (h + 2 - s - t13 - t14 - t23 - t24) / 2
    return sp.Matrix([[0, s / 2, a, b], [s / 2, 0, c, d], [a, c, 1, e], [b, d, e, 1]])


def cut_polynomial(lines, gram):
    rows, rhs = [], []
    for mass, (a, b, *shift) in lines:
        if mass not in ("zero", "top"):
            raise ValueError(f"unsupported internal mass {mass}")
        k = sp.Matrix(shift)
        rows.append(
            [a * a, b * b, 2 * a * b, *(2 * a * v for v in k), *(2 * b * v for v in k)]
        )
        rhs.append(int(mass == "top") - (k.T * gram * k)[0])
    matrix = sp.Matrix(rows)
    reduced, pivots = matrix.row_join(sp.Matrix(rhs)).rref()
    if len(pivots) != 8 or 11 in pivots:
        raise ValueError("expected eight independent cut constraints")
    free = [i for i in range(11) if i not in pivots]
    dots = dict(zip(free, ISPS))
    for n, k in enumerate(pivots):
        dots[k] = reduced[n, 11] - sum(reduced[n, j] * v for j, v in zip(free, ISPS))
    values = sp.Matrix([dots[i] for i in range(11)])
    assert (matrix * values - sp.Matrix(rhs)).applyfunc(sp.expand) == sp.zeros(8, 1)

    loop_gram = sp.Matrix([[values[0], values[2]], [values[2], values[1]]])
    mixed = sp.Matrix([list(values[3:7, 0]), list(values[7:11, 0])])
    transverse = loop_gram - mixed * gram.inv() * mixed.T
    poly = sp.Poly(transverse.det(), *ISPS)
    full = loop_gram.row_join(mixed).col_join(mixed.T.row_join(gram))
    for point in ((1, 2, 4), (-3, 5, 7), (11, -7, 2)):
        substitution = dict(zip(ISPS, point))
        assert full.subs(substitution).det() == gram.det() * poly.eval(substitution)
    return poly, [PRODUCTS[i] for i in free]


def proper_critical_points(poly, field, singular):
    """Localize the gradient at B!=0. Test degeneracy by adjoining det Hessian."""

    def coefficient(q):
        n, d = map(int, q.as_numer_denom())
        return str(n * pow(d, -1, field) % field) if field else f"({n}/{d})"

    expression = "+".join(
        "*".join([coefficient(c), *(f"{v}^{n}" for v, n in zip(ISPS, powers) if n)])
        for powers, c in poly.terms()
    )
    hessian = ",".join(f"diff(diff(B,{u}),{v})" for u in ISPS for v in ISPS)
    script = f"""
ring r={field},(x,y,z,w),dp;
poly B={expression};
ideal G=std(ideal(diff(B,x),diff(B,y),diff(B,z),w*B-1));
matrix H[3][3]={hessian};
ideal S=std(G+ideal(det(H)));
dim(G); vdim(G); dim(S); vdim(S);
quit;
"""
    run = subprocess.run(
        [singular, "-q"], input=script, text=True, capture_output=True, check=True
    )
    lines = run.stdout.splitlines()
    if len(lines) != 4 or run.stderr:
        raise RuntimeError(f"unexpected Singular result {run.stdout} {run.stderr}")
    dim, length, singular_dim, singular_length = map(int, lines)
    if dim not in (-1, 0) or singular_dim != -1 or singular_length != 0:
        raise ValueError(
            f"expected an empty or isolated nondegenerate critical locus: {lines}"
        )
    return length


def nonplanar_quartic(poly, gram):
    s = 2 * gram[0, 1]
    v = sp.Matrix([s / 2 - Z, Z, 0, gram[0, 3] + gram[1, 3]])
    quartic = sp.Poly(Z * (s / 2 - Z) * (v.T * gram.inv() * v)[0], Z)
    assert quartic.degree() == 4 and quartic.gcd(quartic.diff()).degree() == 0
    expr = poly.as_expr()
    hessian = sp.hessian(expr, (X, Y))
    assert not (hessian.free_symbols & {X, Y})
    at_origin = {X: 0, Y: 0}
    linear = sp.Matrix([expr.diff(v).subs(at_origin) for v in (X, Y)])
    stationary = expr.subs(at_origin) - (linear.T * hessian.adjugate() * linear)[0] / (
        2 * hessian.det()
    )
    assert sp.cancel(stationary + quartic.as_expr() / s) == 0
    assert sp.cancel(hessian.det() + 4 * s * quartic.as_expr() / gram.det()) == 0
    # Homogenize the quadratic in x,y at fixed z. Its rank is exactly one
    # on each exceptional fibre, including the two non-real roots of the transfer.
    pencil = hessian.row_join(linear).col_join(
        linear.T.row_join(sp.Matrix([[2 * expr.subs(at_origin)]]))
    )
    for rows in combinations(range(3), 2):
        for cols in combinations(range(3), 2):
            minor = sp.Poly(pencil.extract(rows, cols).det(), Z)
            assert minor.rem(quartic).is_zero
    common = quartic
    for entry in pencil:
        common = common.gcd(sp.Poly(entry, Z))
    assert common.degree() == 0
    return quartic.monic()


def path_moments(end, other_roots, alpha):
    # A nonzero constant phase and normalization is common to each row.
    def weight(t):
        return (t * (1 - t)) ** alpha * mp.fprod(
            (1 - t * end / r) ** alpha for r in other_roots
        )

    def moment(n):
        return mp.quad(lambda t: (end * t) ** n * weight(t), [0, mp.mpf("0.5"), 1])

    return [moment(n) for n in range(8)]


def momentum_periods(quartic, dimension):
    """Three independent intervals from 0 to the other roots, in a convergent dimension."""
    alpha_exact = (sp.Rational(dimension) - 6) / 2
    alpha = mp.mpf(int(alpha_exact.p)) / int(alpha_exact.q)
    roots = sorted(
        (
            mp.mpc(str(sp.re(v)), str(sp.im(v)))
            for v in sp.nroots(quartic, n=mp.mp.dps + 5, maxsteps=500)
        ),
        key=lambda v: (float(v.real), float(v.imag)),
    )
    origin = min(roots, key=abs)
    assert origin == 0
    coeffs = [mp.mpf(str(q.p)) / int(q.q) for q in reversed(quartic.all_coeffs())]
    rows = []
    residuals = []
    for end in (r for r in roots if r != origin):
        other_roots = [r for r in roots if r != origin and r != end]

        moments = path_moments(end, other_roots, alpha)
        scale = max(map(abs, moments[:3]))
        rows.append([v / scale for v in moments[:3]])
        for n in range(5):
            terms = [
                c * (n + (1 + alpha) * k) * moments[n + k - 1]
                for k, c in enumerate(coeffs)
                if c and n + k
            ]
            residuals.append(abs(sum(terms)) / sum(map(abs, terms)))
    determinant = abs(mp.det(mp.matrix(rows)))
    assert determinant > mp.mpf("1e-9") and max(residuals) < mp.mpf("1e-40")
    return {
        "dimension": dimension,
        "normalized_three_period_determinant_abs": mp.nstr(determinant, 14),
        "reduction_moments_checked": 15,
        "largest_relative_recurrence_residual": mp.nstr(max(residuals), 6),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--singular", default=shutil.which("Singular"), help="Singular executable"
    )
    args = parser.parse_args()
    if not args.singular:
        parser.error("supply --singular /path/to/Singular or put Singular on PATH")
    inventory = read("benchmarks/two-loop-eight-line-classification.json")
    families = {
        graph["name"]: f
        for f in inventory["eight_line_fixed_label_families"]
        for graph in f["graphs"]
    }
    assert families["D0937"] is families["D0939"]
    paper = read("benchmarks/oracle/two_loop/amplitude_points.json")["points"]["paper1"]
    events = {
        "archived_500": read("reduction/fixtures/two-loop-gg-d0409-source.json")[
            "physical_point"
        ]["coordinates"],
        "Agarwal_paper1": [
            paper["higgs_mass_squared_over_mt_squared"],
            *paper["native_chart"],
        ],
    }
    mp.mp.dps = 56
    start = perf_counter()
    results = []
    for name, coordinates in events.items():
        gram = external_gram(coordinates)
        for graph, expected in (("D0409", 0), ("D0934", 3), ("D0937", 3)):
            poly, free = cut_polynomial(families[graph]["denominators"], gram)
            fields = (0, 1000000007, 1000000009)
            dims = {
                str(p) if p else "Q": proper_critical_points(poly, p, args.singular)
                for p in fields
            }
            assert set(dims.values()) == {expected}
            row = {
                "event": name,
                "graph": graph,
                "free_dot_products": free,
                "cut_gram_polynomial_degree": int(poly.total_degree()),
                "cut_gram_monomials": len(poly.terms()),
                "nondegenerate_proper_critical_points": dims,
            }
            if graph == "D0937":
                assert free == ["l1.t", "l1.tbar", "l2.p2"]
                quartic = nonplanar_quartic(poly, gram)
                row["monic_quartic_in_ascending_powers"] = [
                    str(c) for c in reversed(quartic.all_coeffs())
                ]
                row["exceptional_fibre_homogeneous_quadratic_rank"] = [1, 1, 1, 1]
                row["period_checks"] = [
                    momentum_periods(quartic, d) for d in ("44/7", "17/3")
                ]
            results.append(row)
    print(
        json.dumps(
            {
                "graphs_sharing_nonplanar_cut": ["D0937", "D0939"],
                "events": events,
                "measure_in_z": "Q(z)^((D-6)/2) dz, up to z-independent normalization",
                "maximal_cut_basis": ["1", "l2.p2", "(l2.p2)^2"],
                "scope": "Generic dimension and nonsingular on-shell kinematics. Unit undotted cut propagators. Lower sectors and physical graph numerators enter the uncut amplitude.",
                "seconds_for_all_tests": perf_counter() - start,
                "results": results,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
