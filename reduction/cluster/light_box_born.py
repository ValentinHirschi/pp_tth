"""Recover the complex Born projector at the archived gluon event and check its spin phases."""

import csv
from fractions import Fraction as Q

import mpmath as mp
from project_d0409_reversed_pair import ROOT, read


def number(pair):
    return mp.mpc(pair["re"], pair["im"])


def interference_control(row):
    a, b, singlet = map(number, row["ordered"])
    if singlet:
        raise ValueError("Born control has a third colour component")
    return a, b, number(row["interference"]) / 2


def born_projectors(point, direct):
    if direct["point"] != point:
        raise ValueError("Born and loop events differ")
    mt = point["top_mass_GeV"]
    mixed = next(
        p
        for p in read(ROOT / "benchmarks/two-loop-complete-mixed-gg-helicities.json.gz")
        if p["point"] == "archived"
    )["helicities"]
    # The triangle record independently fixes the complex phase of the first ordered tree.
    triangles = read(ROOT / "benchmarks/two-loop-D0409-D0410-charge-conjugation.json")
    triangle = triangles["native_cartesian_reversal_check"][
        "colour_summed_Born_dagger_times_loop_factor_GeV_minus2"
    ]
    native_factor = -mp.j / ((16 * mp.pi**2) ** 2 * mt)
    with (ROOT / "benchmarks/oracle/gg_madloop.csv").open() as stream:
        madloop = {
            r["helicity"]: float(r["born"])
            for r in csv.DictReader(stream)
            if r["point"] == "archived"
        }
    projectors, spins = [], []
    residuals = {
        "tree_phase": [],
        "MadLoop_colour_summed_Born": [],
        "third_ordered_vector": [],
        "both_direct_ordered_trees": [],
    }
    determinants = []
    for index, (h, tri, tree) in enumerate(
        zip(mixed, triangle, direct["helicities"], strict=True)
    ):
        signs = h["helicities"]
        if (
            signs != [2 * ((index >> j) & 1) - 1 for j in (3, 2, 1, 0)]
            or tri["index"] != index
            or signs != tri["helicities"]
            or signs != tree["helicities"]
        ):
            raise ValueError("Born helicities are out of order")

        a, b, e = interference_control(h["bare_finite"])
        c, d, f = interference_control(h["bare_single"])
        det = a * d - b * c
        determinants.append(abs(det) / (abs(a * d) + abs(b * c)))
        if determinants[-1] < 1e-4:
            raise ValueError("degenerate ordered Born controls")
        u, v = (e * d - b * f) / det, (a * f - c * e) / det
        # u, v are the first two components of B†G. Invert the SU(3) tree Gram matrix.
        b1, b2 = (16 * u + 2 * v) / 84, (2 * u + 16 * v) / 84
        residuals["tree_phase"].append(
            abs(b1 * (21 / 4) * native_factor / number(tri["D0409"]) - 1)
        )
        hel = "".join("+" if value == 1 else "-" for value in signs)
        bsq = (b1.conjugate() * u + b2.conjugate() * v).real
        residuals["MadLoop_colour_summed_Born"].append(abs(bsq / madloop[hel] - 1))
        g, j, k = interference_control(h["hard_finite"])
        residuals["third_ordered_vector"].append(
            abs(g * u + j * v - k) / max(abs(k), abs(g * u) + abs(j * v))
        )
        # G(-6,-6,1) = (-24,-24,-24). Both tree components carry their complex conjugate.
        t1, t2 = (number(a).conjugate() for a in tree["ordered"])
        residuals["both_direct_ordered_trees"].append(
            max(abs(b1 - t1), abs(b2 - t2)) / max(abs(t1), abs(t2))
        )
        # Keep the archived binary64 tree components as exact rationals for the linear projection.
        u1, u2 = tree["ordered"]
        projectors.append(
            (-24 * (Q(u1["re"]) + Q(u2["re"])), 24 * (Q(u1["im"]) + Q(u2["im"])))
        )
        spins.append(signs)
    maxima = {k: max(v) for k, v in residuals.items()}
    if len(projectors) != 16 or max(maxima.values()) > 5e-13:
        raise ValueError(f"Born spin, phase or colour controls failed: {maxima}")
    return (
        spins,
        projectors,
        {
            "min_scaled_determinant": mp.nstr(min(determinants), 12),
            "max_relative_residuals": {k: mp.nstr(v, 12) for k, v in maxima.items()},
        },
    )
