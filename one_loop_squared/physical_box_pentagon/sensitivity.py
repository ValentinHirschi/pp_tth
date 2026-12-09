"""Differentiate the real finite square directly in colour and helicity space."""

import math

from recurrence import close, require

SCHEMES = ("bare", "renormalized")
GRAM = {
    "qqbar": ((2, 0), (0, 9)),
    "gg": ((16 / 3, -2 / 3, 4), (-2 / 3, 16 / 3, 4), (4, 4, 24)),
}


def complex_sum(terms):
    terms = list(terms)
    return complex(math.fsum(z.real for z in terms), math.fsum(z.imag for z in terms))


def inner(a, b, gram):
    return complex_sum(
        x.conjugate() * complex_sum(g * y for g, y in zip(row, b, strict=True))
        for row, x in zip(gram, a, strict=True)
    )


def measure(refs, perturbed, scheme, gram, step):
    eps1, eps2 = [], []
    for ref, new in zip(refs, perturbed[scheme], strict=True):
        old = [[complex(*z) for z in p] for p in ref[scheme]]
        c0, c1 = [
            [(complex(*v) - z) / step for v, z in zip(t, u, strict=True)]
            for t, u in zip(new, old[3:], strict=True)
        ]
        wk = 2 * inner(old[0], c0, gram)
        eps2.append(wk)
        eps1.append(2 * (inner(old[1], c0, gram) + inner(old[0], c1, gram)))
    # For z=x+iy and T=2 Re(K z), the y derivative is minus Im(2K).
    return {
        p: complex(
            math.fsum(x.real for x in values), -math.fsum(x.imag for x in values)
        )
        for p, values in ((1, eps1), (2, eps2))
    }


def cumulative_native_substitution(
    refs, columns, selected, frozen, tr, scheme, gram, step
):
    """Form all modified amplitude vectors and take their finite norm in both orders."""
    contributions = {p: [] for p in (1, 2)}
    exact_difference = []
    quadratic = []
    for hi, h in enumerate(refs):
        base = [[complex(*z) for z in row] for row in h[scheme]]
        deltas = {p: [[0j] * len(base[0]) for _ in range(5)] for p in (1, 2)}
        for j, gg in selected.items():
            J = int(j)
            new = columns[j][scheme][hi]
            weights = [
                [(complex(*v) - old) / step for v, old in zip(t, a, strict=True)]
                for t, a in zip(new, base[3:], strict=True)
            ]
            for p in (1, 2):
                t = tr["values"][p - tr["first_power"]][J]
                diff = complex(*frozen[int(gg)]["laurent"][str(p)]) - complex(
                    float(t[0]), float(t[1])
                )
                for q in range(p, 3):
                    for c, w in enumerate(weights[q - p]):
                        deltas[p][q + 2][c] += w * diff
        for p, dt in deltas.items():
            # Only the -2/+2 and -1/+1 interference changes; both orderings are included.
            contributions[p].append(
                math.fsum(
                    (
                        inner(base[k], dt[4 - k], gram)
                        + inner(dt[k], base[4 - k], gram)
                    ).real
                    for k in range(5)
                )
            )
        both = [
            [a + b for a, b in zip(u, v, strict=True)]
            for u, v in zip(deltas[1], deltas[2], strict=True)
        ]
        changed = [
            [a + w for a, w in zip(u, v, strict=True)]
            for u, v in zip(base, both, strict=True)
        ]

        def finite(series):
            return math.fsum(
                inner(series[k], series[4 - k], gram).real for k in range(5)
            )

        exact_difference.append(finite(changed) - finite(base))
        quadratic.append(finite(both))
    require(
        math.fsum(quadratic) == 0,
        "Positive-master substitutions generated a quadratic finite response",
    )
    return (
        {p: math.fsum(values) for p, values in contributions.items()},
        math.fsum(exact_difference),
        math.fsum(quadratic),
    )


def evaluate(exports, amps, transport, sensitivity, mapping, frozen, expected):
    out = {}
    for ch, cols in exports["channels"].items():
        tr = transport[ch]
        claimed = sensitivity["columns"][ch]
        require(
            set(cols)
            == set(claimed)
            == {
                str(j)
                for j, m in enumerate(tr["masters"])
                if len(m["masses"]) in (4, 5)
            },
            "Measured sensitivity set differs from the box and pentagon census",
        )
        selected = {
            str(j): str(g)
            for g, channels in mapping.items()
            for chan, j in channels
            if chan == ch
        }
        out[ch] = {}
        for scheme in SCHEMES:
            gradients, total, covered, shifts = (
                {},
                {1: 0.0, 2: 0.0},
                {1: 0.0, 2: 0.0},
                {1: 0.0, 2: 0.0},
            )
            max_diff = 0.0
            rows = {}
            for col, new in sorted(cols.items(), key=lambda c: int(c[0])):
                j = int(col)
                measured = measure(
                    amps[ch]["helicities"],
                    new,
                    scheme,
                    GRAM[ch],
                    float(exports["real_step_I1"]),
                )
                gradients[col] = measured
                for p, g in measured.items():
                    archived = complex(
                        *(claimed[col][f"dT_dI{p}_{x}_{scheme}"] for x in ("re", "im"))
                    )
                    max_diff = max(max_diff, abs(g - archived))
                    require(
                        abs(g - archived) < 6e-11,
                        f"Analytic/central-difference gradient mismatch {ch}/{col}/{p}",
                    )
                    require(
                        claimed[col]["leak_eps_le0_" + scheme] == 0,
                        "Native perturbation leaked into lower powers",
                    )
                    cell = tr["values"][p - tr["first_power"]][j]
                    sigma = float(cell[2])
                    require(
                        sigma == claimed[col][f"transport_total_abs_error_eps{p}"],
                        "Transport error column differs",
                    )
                    contribution = abs(g) * sigma
                    total[p] += contribution
                    if col not in selected:
                        continue
                    f = frozen[int(selected[col])]
                    z = complex(*f["laurent"][str(p)]) - complex(
                        float(cell[0]), float(cell[1])
                    )
                    shift = (g.conjugate() * z).real
                    covered[p] += contribution
                    shifts[p] += shift
                    rows.setdefault(col, {})[p] = {
                        "gradient_Re_Im": [g.real, g.imag],
                        "signed_replacement_shift_GeV_minus2": shift,
                        "transport_directional_model_GeV_minus2": contribution,
                        "observed_grid_spread_times_gradient_GeV_minus2": abs(g)
                        * f["numerical_uncertainty"][str(p)],
                    }
            finite = expected[f"archived_positive/{ch}/{scheme}/total/0"]
            require(
                finite
                == [
                    sensitivity["released_finite_total"][ch][scheme],
                    sensitivity["released_modelled_error"][ch][scheme],
                ],
                "Historical finite result or uncertainty differs",
            )
            require(
                expected[f"archived_positive/{ch}/{scheme}/total/1"]
                == ["incomplete", None],
                "Unexpected positive square",
            )
            independently_substituted, squared_difference, quadratic = (
                cumulative_native_substitution(
                    amps[ch]["helicities"],
                    cols,
                    selected,
                    frozen,
                    tr,
                    scheme,
                    GRAM[ch],
                    float(exports["real_step_I1"]),
                )
            )
            require(
                all(
                    close(shifts[p], independently_substituted[p], atol=2e-20)
                    for p in (1, 2)
                ),
                "Replacing all selected masters in the helicity amplitudes gives another shift",
            )
            require(
                abs(squared_difference - math.fsum(independently_substituted.values()))
                < 3e-16,
                "Difference of the two complete finite squares disagrees with the linear variation",
            )
            worst_im = max(abs(g[2].imag) for g in gradients.values())
            require(
                worst_im < 2e-11,
                "Finite square sensitive to imaginary epsilon-squared in this chart",
            )
            out[ch][scheme] = {
                "measured_box_pentagon_columns": len(cols),
                "covered_columns": len(selected),
                "finite_square_GeV_minus2": finite[0],
                "released_conditional_error_GeV_minus2": finite[1],
                "modelled_master_directions_GeV_minus2": total,
                "selected_directions_GeV_minus2": covered,
                "fraction_of_modelled_box_pentagon_eps2": covered[2] / total[2],
                "selected_eps2_divided_by_entire_finite_error": covered[2] / finite[1],
                "uncovered_box_pentagon_eps2_GeV_minus2": total[2] - covered[2],
                "signed_shift_from_all_selected_at_each_order_GeV_minus2": shifts,
                "simultaneous_positive_order_substitution_GeV_minus2": math.fsum(
                    independently_substituted.values()
                ),
                "difference_of_native_finite_squares_GeV_minus2": squared_difference,
                "finite_quadratic_response_GeV_minus2": quadratic,
                "max_native_gradient_difference_from_archived_finite_difference": max_diff,
                "max_abs_analytic_imaginary_eps2_gradient": worst_im,
                "selected_master_directions": rows,
            }
            require(
                close(
                    covered[2] / total[2],
                    {"gg": 0.98020, "qqbar": 0.98988}[ch],
                    rtol=1e-5,
                ),
                "Coverage denominator differs",
            )
    return out
