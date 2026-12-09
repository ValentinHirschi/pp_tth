"""Reconstruct independent review findings from the archived colour amplitudes and integration records."""

import hashlib
import json
import math
from collections import Counter

from recurrence import POWERS, close, require
from sensitivity import GRAM, SCHEMES, inner


def model_denominators(channel, data, scheme):
    cg = 4 / 3 if channel == "qqbar" else 3
    r = -2 * cg / (16 * math.pi**2)
    v2 = abs(r) * data["spin_summed_interference_error"]["master_abs_error"][4]
    abs_gram = [[abs(x) for x in row] for row in GRAM[channel]]
    mixed, finite, pole_deviation = [], [], []

    def contract(a, b):
        return math.fsum(
            x * g * y
            for row, x in zip(abs_gram, a, strict=True)
            for g, y in zip(row, b, strict=True)
        )

    for h in data["helicities"]:
        M = [[complex(*z) for z in row] for row in h[scheme]]
        e = h["colour_master_abs_error"]
        a = [list(map(abs, x)) for x in M]
        mixed.append(
            2 * (contract(e[1], a[3]) + contract(a[1], e[3]) + contract(e[1], e[3]))
        )
        finite.append(
            contract(e[2], a[2]) + contract(a[2], e[2]) + contract(e[2], e[2])
        )
        dev = [
            abs(z - r * complex(*born)) for z, born in zip(M[0], h["born"], strict=True)
        ]
        pole_deviation.append(2 * contract(dev, a[4]))
    return {
        "born_pole_times_master_interference_error": v2,
        "colour_resolved_Mminus1_Mplus1": math.fsum(mixed),
        "all_scalar_sources": v2
        + math.fsum(mixed)
        + math.fsum(finite)
        + math.fsum(pole_deviation),
    }


def helicity_controls(ch, scheme, data, grads, tr, selection, frozen, step):
    gram = GRAM[ch]
    flipped = {p: [0.0] * len(data["helicities"]) for p in (1, 2)}
    net = {p: [] for p in (1, 2)}
    linear_light = []
    for hi, h in enumerate(data["helicities"]):
        m2, m1 = [[complex(*z) for z in row] for row in h[scheme][:2]]
        l2, l1 = [[complex(*z) for z in row] for row in h["light_" + scheme][:2]]
        for j, g in selection.items():
            inc = []
            for t, base in zip(grads[str(j)][scheme][hi], h[scheme][3:], strict=True):
                inc.append(
                    [
                        (complex(*z) - complex(*b)) / step
                        for z, b in zip(t, base, strict=True)
                    ]
                )
            c0, c1 = inc
            k = {
                1: 2 * (inner(m1, c0, gram) + inner(m2, c1, gram)),
                2: 2 * inner(m2, c0, gram),
            }
            l = {
                1: 2 * (inner(l1, c0, gram) + inner(l2, c1, gram)),
                2: 2 * inner(l2, c0, gram),
            }
            for p in (1, 2):
                t = tr["values"][p - tr["first_power"]][j]
                z = complex(float(t[0]), float(t[1]))
                delta = complex(*frozen[g]["laurent"][str(p)]) - z
                flipped[p][hi] += (k[p] * (z.conjugate() - z)).real
                net[p].append((k[p] * delta).real)
                linear_light.append((l[p] * delta).real)
    dt = math.fsum(x for p in (1, 2) for x in net[p])
    nl1 = math.fsum(linear_light)
    return {
        "conjugated_selected_eps2_spin_sum": math.fsum(flipped[2]),
        "conjugated_selected_eps2_largest_absolute_single_helicity": max(
            map(abs, flipped[2])
        ),
        "conjugated_selected_eps1_spin_sum": math.fsum(flipped[1]),
        "simultaneous_all_selected_finite_shifts": {
            "nl0": dt - 5 * nl1,
            "nl1": nl1,
            "nl2": 0.0,
            "total": dt,
        },
    }


def shared_routings(transport, independent):
    gg, qqbar = transport["gg"], transport["qqbar"]
    found = {}
    maximum_lower_difference = 0.0
    for q, geometry in enumerate(qqbar["masters"]):
        if len(geometry["masses"]) < 4:
            continue
        matches = [g for g, other in enumerate(gg["masters"]) if geometry == other]
        require(len(matches) == 1, f"Ambiguous qqbar master {q}")
        g = matches[0]
        for p in POWERS:
            left = qqbar["values"][p - qqbar["first_power"]][q]
            right = gg["values"][p - gg["first_power"]][g]
            delta = abs(
                complex(*map(float, left[:2])) - complex(*map(float, right[:2]))
            )
            if p > 0:
                require(delta == 0, "Shared positive-order complex coefficient differs")
            else:
                maximum_lower_difference = max(maximum_lower_difference, delta)
                require(delta < 1e-30, "Shared lower-order complex coefficient differs")
        found[q] = g
    reviewed = {r["qqbar_col"]: r["exact_gg_matches"][0] for r in independent}
    require(
        found == reviewed and len(found) == 13, "Complete box/pentagon routing differs"
    )
    return {
        "qqbar_to_gg": found,
        "maximum_lower_order_difference": maximum_lower_difference,
    }


def validate(
    records, packet, analytic, amps, exports, transport, all_rows, signed, mapping
):
    review = {k: json.loads(v) for k, v in packet.items()}
    info = review["neon_review_summary.json"]
    for n, expected in info["evidence_files_sha256"].items():
        if n.endswith(".json") and n != "part5_independent_analytic_spot.json":
            require(
                hashlib.sha256(packet[n].encode()).hexdigest() == expected,
                "Review record digest differs",
            )
    require(
        info["verdict"] == "PASS_WITH_CORRECTIONS", "Independent review verdict differs"
    )
    require(
        set(analytic["boxes"])
        == {"gg:41:archived", "gg:44:archived", "gg:45:archived", "gg:44:1tev"},
        "Analytic box control support differs",
    )
    analytic_errors = {}
    for k, row in analytic["boxes"].items():
        analytic_errors[k] = {}
        for p in POWERS:
            old = all_rows[k]["laurent"][str(p)]
            independent_order = row["orders"][str(p)]
            z = complex(*independent_order["neon_analytic_quad"])
            analytic_errors[k][p] = independent_order[
                "abs_diff_vs_published"
                if k.endswith(":1tev")
                else "abs_diff_vs_transport"
            ]
            require(
                close(
                    abs(z - complex(*old)),
                    row["orders"][str(p)]["abs_diff_vs_producer_indep"],
                ),
                "Independent analytic box differs from original",
            )
    frozen = {m["column"]: m for m in all_rows.values() if m["point"] == "archived"}
    sensitivity = review["part3_sensitivity_coverage.json"]["channels"]
    phase = review["part6_replay_mutations_timings.json"][
        "extended_simultaneous_and_helicity"
    ]
    out = {}
    for ch, data in amps.items():
        out[ch] = {}
        selected = {
            j: g for g, channels in mapping.items() for c, j in channels if c == ch
        }
        for scheme in SCHEMES:
            source = sensitivity[ch]["error_dissection"][scheme]
            denom = model_denominators(ch, data, scheme)
            prior = source["scalar_sources_subterms"]
            require(
                close(
                    denom["born_pole_times_master_interference_error"],
                    prior["r_times_v_master_eps2"],
                )
                and close(
                    denom["all_scalar_sources"],
                    source["breakdown"]["scalar_sources"],
                    atol=1e-18,
                ),
                "Scalar uncertainty decomposition differs",
            )
            covered = signed[ch][scheme]["selected_directions_GeV_minus2"][2]
            hel = helicity_controls(
                ch,
                scheme,
                data,
                exports["channels"][ch],
                transport[ch],
                selected,
                frozen,
                float(exports["real_step_I1"]),
            )
            old = phase[ch][scheme]
            require(
                close(
                    hel["conjugated_selected_eps2_largest_absolute_single_helicity"],
                    old["conjugate_eps2_max_single_helicity_shift"],
                    atol=1e-15,
                ),
                "Single-helicity opposite-sheet mutation differs",
            )
            require(
                close(
                    hel["conjugated_selected_eps1_spin_sum"],
                    sensitivity[ch]["simultaneous"][scheme][
                        "conj_mutation_dT_eps1_only"
                    ],
                    atol=1e-15,
                ),
                "Spin-summed epsilon-one branch change differs",
            )
            require(
                abs(hel["conjugated_selected_eps2_spin_sum"]) < 2e-15,
                "Unexpected spin-summed sensitivity to the epsilon-two phase",
            )
            for piece, delta in hel["simultaneous_all_selected_finite_shifts"].items():
                require(
                    close(
                        delta,
                        old["simultaneous_signed_shifts"]["eps1_plus_eps2"][piece],
                        atol=1e-15,
                    ),
                    "Flavour response differs",
                )
            out[ch][scheme] = {
                "denominators_GeV_minus2": denom,
                "selected_eps2_over_Born_pole_master_error": covered
                / denom["born_pole_times_master_interference_error"],
                "selected_eps2_over_all_scalar_sources": covered
                / denom["all_scalar_sources"],
                **hel,
            }
    variants = Counter()
    labels = Counter()
    for name, source in records.items():
        if name.startswith("results/raw/"):
            d = json.loads(source)
            key = (
                "evaluator_sha256_at_start"
                if "evaluator_sha256_at_start" in d
                else "evaluator_sha256"
            )
            labels[key] += 1
            variants[d[key]] += 1
    require(
        sorted(variants.values()) == [1, 4, 7, 28]
        and labels == {"evaluator_sha256": 4, "evaluator_sha256_at_start": 36},
        "Wrong historical evaluator digests or field names",
    )
    source = review["part1_routing_chronology.json"]
    routes = shared_routings(transport, source["exact_vs_perm_shared_qqbar_45"])
    final_38 = json.loads(
        records["results/postfreeze/gg-38-archived-gm_2_1e-9_2e6.json"]
    )
    rerun_delta = abs(
        complex(*final_38["laurent"]["2"]) - complex(*frozen[38]["laurent"]["2"])
    )
    deformation_only = [
        k
        for k, m in all_rows.items()
        if all(
            method.split(":")[0] == m["primary_method"].split(":")[0]
            for method in m["cross_methods"]
        )
    ]
    require(len(deformation_only) == 7, "Wrong set of deformation-only comparisons")
    return {
        "reviewed_utc": info["reviewed_utc"],
        "verdict": info["verdict"],
        "historical_evaluator_sha256_counts": dict(variants),
        "source_hash_field_counts": dict(labels),
        "all_13_qqbar_box_pentagon_to_gg": routes,
        "gg38_final_evaluator_rerun_abs_eps2_change": rerun_delta,
        "independent_analytic_box_abs_difference_from_transport_or_published_boundary": analytic_errors,
        "deformation_only_entries": sorted(deformation_only),
        "flavour_helicity_and_error_checks": out,
    }
