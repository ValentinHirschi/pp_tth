"""Independent pole, colour, threshold, quadrature and scale comparisons."""

import math
from pathlib import Path

from census import read
from projection import (
    EULER,
    HELICITIES,
    T1,
    T2,
    B,
    csum,
    encoded,
    group_sum,
    near,
    require,
    shift,
)

HERE = Path(__file__).resolve().parent
LIGHT = HERE.parent / "gg-factorized-top-current/fixtures"
KEYS = {
    "500": "archived",
    "1000": "authors",
    "640": "le4",
    "700": "q5zr",
    "680": "holdout",
}


def complex_rows(records):
    return {gid: [complex(*z) for z in vals] for gid, vals in records.items()}


def observables(raw):
    return {
        "raw_2Re": [2 * z.real for z in raw],
        "raw_2Im": [2 * z.imag for z in raw],
        "exp_2Re": [2 * z.real for z in shift(raw, 2 * EULER)],
        "exp_2Im": [2 * z.imag for z in shift(raw, 2 * EULER)],
    }


def variations(data, key, members):
    start = "500" if key == "500mu1" else key
    event = data[start]
    models = event["variations"]
    first, second, *additional = models
    require(
        "N34" in first and ("lam4" in second or "lambda4" in second),
        "quadrature variation labels",
    )

    def project(records):
        require(set(records) == set(members), "variation ID coverage")
        val = group_sum(complex_rows(records), members)
        if key == "500mu1":
            val = shift(val, 2 * math.log(data[key]["mu2_GeV2"] / event["mu2_GeV2"]))
        return observables(val)

    central = project({g: r["complex_raw"] for g, r in event["graphs"].items()})
    one, two = project(models[first]), project(models[second])
    shifts = {}
    for col, values in central.items():
        d1 = [a - b for a, b in zip(values, one[col], strict=True)]
        d2 = [a - b for a, b in zip(one[col], two[col], strict=True)]
        shifts[col] = {
            "N44_minus_N34": d1,
            "N34_minus_N34_lambda4": d2,
            "absolute_variation": [abs(a) + abs(b) for a, b in zip(d1, d2)],
        }
    for col in central:
        per_id = {}
        onepart = {}
        for g, r in event["graphs"].items():
            direct, first_var, second_var = (
                [complex(*x) for x in src]
                for src in (r["complex_raw"], models[first][g], models[second][g])
            )
            val = [
                v[4]
                for v in (
                    observables(
                        shift(
                            z, 2 * math.log(data[key]["mu2_GeV2"] / event["mu2_GeV2"])
                        )
                    )[col]
                    for z in (direct, first_var, second_var)
                )
            ]
            a, b = abs(val[0] - val[1]), abs(val[1] - val[2])
            per_id[g] = a + b
            onepart[g] = max(a, b)
        shifts[col]["largest_single_graph_finite_variation"] = max(per_id.values())
        shifts[col]["largest_single_graph_finite_one_component"] = max(onepart.values())
        shifts[col]["sum_of_individual_absolute_finite_variations"] = math.fsum(
            per_id.values()
        )
    for label in additional:
        alternate = project(models[label])
        shifts[label] = {
            col: [a - b for a, b in zip(alternate[col], v)]
            for col, v in central.items()
        }
    return shifts


def comparing_scales(data, members):
    large, small = data["500"], data["500mu1"]
    log = 2 * math.log(small["mu2_GeV2"] / large["mu2_GeV2"])
    largest = 0.0
    for g in members:
        direct = [complex(*z) for z in small["graphs"][g]["complex_raw"]]
        pred = shift([complex(*z) for z in large["graphs"][g]["complex_raw"]], log)
        largest = max(largest, *(abs(a - b) for a, b in zip(pred, direct, strict=True)))
    require(largest < 5e-19, "native graph scale transport")
    return largest


def independently_reduced(key, spin, h, members, analytic, oracle, scale_log=0.0):
    ext = oracle[KEYS[key]]
    require(set(ext["helicities"]) == HELICITIES, "external tensor spin states")
    block = analytic[key]
    beta = math.sqrt(1 - 4 * block["mt_GeV"] ** 2 / block["s_GeV2"])
    phys_cut = -8 * math.pi / (32 * math.pi**2) * (beta / 4 - beta**3 / 12)
    P, T, Trev, W = (
        {int(k): complex(*v) for k, v in block["factors"][s].items()}
        for s in (B, T1, T2, "sum")
    )
    near(P[0].imag, phys_cut, "physical heavy pair cut", atol=2e-16)
    near(P[-1], -1 / (24 * math.pi**2), "signed heavy bubble UV pole", atol=2e-15)
    for k in (-1, 0, 1, 2):
        near(T[k], Trev[k], "orientation-normalized analytic triangle", atol=2e-13)
        near(W[k], P[k] + (T[k] + Trev[k]) / 2, "analytic three-vertex sum", atol=1e-17)
    near(W[-1], 0, "analytic f-colour pole", atol=5e-15)
    require(abs(P[0].imag) > 0.0001, "timelike threshold is inactive")
    words = spin["open_colour"].keys()
    by_word = {
        word: [g for g, m in members.items() if m["word"].endswith(" x " + word)]
        for word in words
    }
    result = {}
    worst_triplet, worst_graph = [0.0, 0.0], [0.0, 0.0]
    for lab, ev in ext["helicities"].items():
        near(
            ev["born"],
            spin["states"][lab]["born"],
            "independent Dirac-basis Born",
            atol=1e-18,
        )
        require(set(ev["open"]) == set(words), "external eleven open currents")
        result[lab] = {}
        for word, legs in ev["open"].items():
            J = [complex(*z) for z in legs["f"]]
            D = [complex(*z) for z in legs["d"]]
            predicted = [W[0] * J[0], W[0] * J[1] + W[1] * J[0]]
            predicted[1] += scale_log * predicted[0]
            result[lab][word] = predicted
            ids = by_word[word]
            direct = group_sum(h[lab], ids)
            for i in (0, 1):
                worst_triplet[i] = max(
                    worst_triplet[i], abs(predicted[i] - direct[i + 3])
                )
            for gid in ids:
                orient = members[gid]["word"].split(" x ")[0]
                if orient == B:
                    factor, j = P, J
                else:
                    factor = T if orient == T1 else Trev
                    sign = 1 if orient == T1 else -1
                    j = [(a + sign * 1j * b) / 2 for a, b in zip(J, D)]
                poles = [factor[-1] * j[0], factor[0] * j[0] + factor[-1] * j[1]]
                poles[1] += scale_log * poles[0]
                for i in (0, 1):
                    worst_graph[i] = max(
                        worst_graph[i], abs(poles[i] - h[lab][gid][i + 2])
                    )
    require(
        worst_triplet[0] < 3e-14 and worst_triplet[1] < 2e-13,
        "external per-helicity triplet projection",
    )
    require(
        worst_graph[0] < 2e-18 and worst_graph[1] < 2e-13,
        "external directed graph poles",
    )
    total = [csum(v[i] for r in result.values() for v in r.values()) for i in (0, 1)]
    native = [csum(row[g][k] for row in h.values() for g in members) for k in (3, 4)]
    return {
        "independent_2Re_2Im_by_order_minus1_0": encoded([2 * x for x in total]),
        "independent_minus_native_2Re_2Im": encoded(
            [2 * (x - y) for x, y in zip(total, native)]
        ),
        "largest_single_helicity_triplet_complex_abs_difference": worst_triplet,
        "largest_single_helicity_directed_complex_abs_pole_difference": worst_graph,
        "individual_poles_compared": 16 * 33 * 2,
        "triplet_coefficients_compared": 16 * 11 * 2,
    }


def closed_components(key, spin, archive, tables):
    s = archive["s_GeV2"]
    worst, scale = [0.0] * 4, [0.0] * 4
    for w, v in tables.items():
        for lab, entries in v["independent"].items():
            label = "".join("+" if int(h) > 0 else "-" for h in (lab[:2], lab[2:]))
            for mu, powers in enumerate(entries):
                seq = spin["closed"][w]["vectors"][label][mu]
                for i, k in enumerate((-1, 0, 1, 2)):
                    current = (
                        complex(*seq.get(str(k), (0, 0)))
                        * s
                        * (1 if mu == 0 else -1)
                        / (-1j)
                    )
                    ref = complex(*powers[str(k)])
                    worst[i] = max(worst[i], abs(current - ref))
                    scale[i] = max(scale[i], abs(ref))
    relative = [v / b for v, b in zip(worst, scale)]
    require(
        max(relative) < 1e-11,
        f"{key} two independent closed orientations and all Lorentz components",
    )
    return relative


def previous_vertex(key, analytic):
    source = read(
        HERE.parents[1] / "double_heavy_double_virtual/fixtures/fixed_events.json.gz"
    )["events"]
    event = next(e for e in source if e["event"] == KEYS[key])
    data = analytic[key]
    conversion = math.log(data["mu2_GeV2"] / event["mu_squared_GeV2"]) - EULER
    delta = {}
    for form, old in (("sum", "W_h"), (B, "P_h_s")):
        src = sorted(event["gg"]["open_line"][old], key=lambda e: e["power"])
        expected = shift([complex(z["re"], z["im"]) for z in src], conversion)
        vals = [complex(*data["factors"][form][str(n)]) for n in (-1, 0, 1, 2)]
        delta[form] = [abs(a - b) for a, b in zip(vals, expected, strict=True)]
        require(
            max(delta[form]) < 5e-12,
            "prior one-loop massive vertex or measure mismatch",
        )
    return delta
