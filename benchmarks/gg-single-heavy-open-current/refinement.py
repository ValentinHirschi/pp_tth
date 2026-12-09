"""Separate the threshold bubble from the two soft open-current boxes on the physical helicity chart."""

import math

from projection import (
    ORDERS,
    T1,
    T2,
    B,
    contract,
    csum,
    encoded,
    group_sum,
    near,
    require,
    shift,
)

SOFT = {"ta~G~H~atb", "ta~H~G~atb"}


def replacements(spin, analytic, mu2):
    # On this opposite-beam CM chart epsilon1.epsilon2 is 1 for equal helicities.
    # L has only component 3, (p1-p2)^3. Include the tree cut (-i/s) g_33.
    energy = math.sqrt(analytic["s_GeV2"])
    fac = {B: 2j / energy, T1: -2 / energy, T2: 2 / energy}
    blocks = {}
    kernel_error = {}
    for word, coefficient in fac.items():
        val = analytic["factors"][word]
        powers = shift(
            [complex(*val[str(n)]) for n in (-1, 0, 1, 2)],
            math.log(mu2 / analytic["mu2_GeV2"]),
        )
        values = {}
        for lab in spin["closed"][word]["vectors"]:
            copies = [{}, {}, {}, {}]
            if lab[0] == lab[1]:
                for n, z in zip((-1, 0, 1, 2), powers, strict=True):
                    copies[3][str(n)] = [
                        float((coefficient * z).real),
                        float((coefficient * z).imag),
                    ]
            values[lab] = copies
        blocks[word] = {**spin["closed"][word], "vectors": values}
        native0 = complex(*spin["closed"][word]["vectors"]["--"][3]["0"]) / coefficient
        kernel_error[word] = abs(native0 - powers[1]) / abs(powers[1])
    native_W = (
        0.5 * complex(*spin["closed"][B]["vectors"]["--"][3]["0"])
        - 0.25j * complex(*spin["closed"][T1]["vectors"]["--"][3]["0"])
        + 0.25j * complex(*spin["closed"][T2]["vectors"]["--"][3]["0"])
    ) / (1j / energy)
    W0 = shift(
        [complex(*analytic["factors"]["sum"][str(n)]) for n in (-1, 0)],
        math.log(mu2 / analytic["mu2_GeV2"]),
    )[-1]
    kernel_error["sum"] = abs(native_W - W0) / abs(W0)
    return blocks, kernel_error


def corrected(key, spin, members, original, analytic, ext, mu2):
    closed, errors = replacements(spin, analytic, mu2)
    bubble, _ = contract({**spin, "closed": {**spin["closed"], B: closed[B]}}, members)
    both, _ = contract({**spin, "closed": closed}, members)
    original_total = group_sum(original, members)
    bubble_total = group_sum(bubble, members)
    final = group_sum(both, members)
    require(
        errors[B] < 2e-7 and max(errors[T1], errors[T2]) < 1e-11,
        "closed-loop physical form factors",
    )
    W = [complex(*analytic["factors"]["sum"][str(n)]) for n in (0, 1)]
    product_scale = 2 * math.log(mu2 / analytic["mu2_GeV2"])
    difference = {}
    for name, words in (
        ("soft_two", SOFT),
        ("other_nine", set(spin["open_colour"]) - SOFT),
    ):
        ids = [g for g, v in members.items() if v["word"].split(" x ")[1] in words]
        top = [
            [
                csum(complex(*v["open"][w]["f"][i]) for v in ext["helicities"].values())
                for i in (0, 1)
            ]
            for w in words
        ]
        expected = [
            csum(W[0] * x[0] for x in top),
            csum(W[0] * x[1] + W[1] * x[0] for x in top),
        ]
        expected[1] += product_scale * expected[0]
        local = group_sum(both, ids)
        difference[name] = [2 * (expected[i] - local[i + 3]) for i in (0, 1)]
    near(
        csum(z[0] for z in difference.values()),
        0,
        "external minus analytic-closed native-open pole",
        atol=1e-18,
    )
    near(
        difference["other_nine"][1],
        0,
        "nine nonsoft triplets after closed replacement",
        atol=4e-17,
    )
    return {
        "native_closed_finite_relative_to_analytic": errors,
        "complex_BstarM_with_analytic_closed": encoded(final),
        "signed_2Re_2Im_bubble_only_minus_native": encoded(
            [2 * (b - a) for a, b in zip(original_total, bubble_total)]
        ),
        "signed_2Re_2Im_both_minus_bubble_only": encoded(
            [2 * (b - a) for a, b in zip(bubble_total, final)]
        ),
        "external_minus_refined_triplets_2Re_2Im_order_minus1_and_0": {
            label: encoded(z) for label, z in difference.items()
        },
    }


def grid_transport_bounds(base_grid, log_factor):
    n_orders = len(ORDERS)
    return {
        key: [
            math.fsum(
                base_grid[key]["absolute_variation"][i - j]
                * abs(log_factor) ** j
                / math.factorial(j)
                for j in range(i + 1)
            )
            for i in range(n_orders)
        ]
        for key in ("raw_2Re", "raw_2Im", "exp_2Re", "exp_2Im")
    }


def bound_and_estimate(native, curves, bounds, correction, anchor):
    from checks import observables

    ds = [
        observables([complex(*v) / 2 for v in correction[key]])
        for key in (
            "signed_2Re_2Im_bubble_only_minus_native",
            "signed_2Re_2Im_both_minus_bubble_only",
        )
    ]
    refined = observables(
        [complex(*z) for z in correction["complex_BstarM_with_analytic_closed"]]
    )
    ext = observables(anchor)
    result = {}
    for col, vals in native.items():
        grid = bounds[col]
        need = [abs(x) + abs(y) for x, y in zip(ds[0][col], ds[1][col])]
        est = []
        for i, err in enumerate(grid):
            require(
                curves[col]["absolute_variation"][i] <= err + max(1e-22, err * 1e-6),
                "signed variation exceeds triangle bound",
            )
            measured = [err]
            if i in (3, 4):
                measured.append(abs(ext[col][i] - refined[col][i]))
            if "var-N52-lam6" in curves:
                measured.append(abs(curves["var-N52-lam6"][col][i]))
            est.append(max(measured) + need[i])
            if i in (3, 4):
                require(
                    abs(ext[col][i] - vals[i]) <= est[-1] + 1e-20,
                    "model omits a measured external residual",
                )
        result[col] = {
            "scale_transport_triangle_bound": grid,
            "closed_replacement_absolute_variation": need,
            "modelled_absolute_error": est,
        }
    return result
