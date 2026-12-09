"""Independent review comparisons and the boundary shared with the native-247 release."""

from decimal import Decimal as D

from ordinary import FLAVOURS, MASTERS, ROOT, ROWS, gz, mask, require


def cross_parent(words, independent):
    path = ROOT / "reduction/sector247_feed"
    sectors = gz(path / "campaign.json.gz")["published_T1_row_sectors"]
    previous = gz(path / "daughter-checks.json.gz")["rows"]
    projected = {
        215: [i for i, s in enumerate(sectors, 1) if s & 95 == s],
        222: [i for i, s in enumerate(sectors, 1) if s & 126 == s],
    }
    shared = sorted(set(projected[215]) & set(projected[222]))
    same_top = [i for i, m in enumerate(sectors, 1) if m in (95, 126)]
    require(
        tuple(projected[222]) == ROWS and len(projected[215]) == 19 and same_top == [78, 79, 80, 81],
        "native 215/222 paper top-row aliases",
    )
    require(
        shared == independent["shared_lower_T1"] == [5, 6, 7, 8, 18, 19, 21, 45, 46],
        "cross-parent lower-row overlap",
    )
    current = {tuple(w) for w in words["daughter_inventory"] if mask(w) == 246}
    for f in FLAVOURS:
        rows = previous[f + ":total"]
        old = {tuple(record[0]) for record in rows["terms"] if mask(record[0]) == 246}
        require(
            (247 & 254) == 246 and (215 & 222) == 214 and rows["words_by_mask"]["246"] == 394,
            "native parents and common daughters",
        )
        require(
            (len(old), len(current), len(old & current), len(old | current)) == (394, 347, 62, 679),
            "the 11-slot mask-246 words do not reproduce the shared open sector",
        )
    return {
        "shared_lower_canonical_rows": shared,
        "shared_native_open_daughter": 246,
        "common_mask246_words": 62,
        "union_mask246_words": 679,
        "native_215_and_222_intersection": 214,
    }


def engine_control(summary, individual):
    science = {k: v for k, v in individual.items() if k != "seconds"}
    require(
        science
        == summary
        == {
            "targets": 394,
            "max_coefficient_bits": 7032,
            "agree_mod_4611686018427387847": 394,
            "agree_mod_2305843009213693951": 394,
        },
        "archived exact-vs-modular engine control",
    )


def audit(independent, provenance, born, quadratic, masses, close):
    engine_control(independent["historical_summary_modular_control"], provenance["individual_normal_forms"])
    changed = dict(independent["historical_summary_modular_control"])
    changed["agree_mod_2305843009213693951"] -= 1
    try:
        engine_control(changed, provenance["individual_normal_forms"])
    except ValueError as err:
        require("engine control" in str(err), "modular-engine negative control")
    else:
        raise ValueError("the altered scientific engine control was accepted")
    durations = independent["historical_stage_seconds"]
    require(
        round(sum(durations.values()), 1) == 4822.2
        and round(durations["canonical_denominator_scan"], 1) == 426.9
        and round(durations["full_contraction"], 1) == 1820.6
        and [round(independent["historical_exact_C_seconds_by_flavour"][f], 1) for f in FLAVOURS]
        == [814.9, 819.2],
        "historical stage time arithmetic",
    )
    third = independent["third_ordering"]
    require(
        tuple(map(tuple, third["default_254_masters"])) == MASTERS
        and third["top222_invariant_for_SPECIFIED_mother_basis"]
        and third["top222_CHANGES_when_mother_basis_changed_unmapped"],
        "independent third-order basis counterexample",
    )
    for f, classes in independent["independent_Born"].items():
        for cl, parts in classes.items():
            for part, boundaries in parts.items():
                for src in ("s4", "s0"):
                    ref = boundaries[src]
                    val = born[f][part + "/" + cl][src]
                    require(
                        all(
                            close(val["raw"][int(n)], D(v), D("2e-24"), D("2e-65"))
                            for n, v in ref["raw"].items()
                        )
                        and close(val["exp"], D(ref["exp"]), D("2e-24")),
                        "independent signed Born audit",
                    )
        for part, delta in independent["independent_mass_shifts"][f].items():
            values = masses["flavours"][f][part + "/total"]["s4"]
            require(
                close(values["binary64"]["raw"] - values["decimal"]["raw"], D(delta), D("6e-6")),
                "independent binary64 mass shift",
            )
    for part, s in independent["fit_shifts_independent_approximation"].items():
        for key, tag in (
            ("quadratic_part", "omitted_cprime_eps2"),
            ("full_quadratic_minus_affine", "full_P_minus_L68"),
            ("L67_minus_L68", "L67_minus_L68"),
            ("L78_minus_L68", "L78_minus_L68"),
        ):
            for dest, src in (("finite_raw", "raw0"), ("finite_exp", "exp0")):
                require(
                    close(quadratic[part]["s4"][key][dest], D(s[tag + "_" + src]), D("2e-9"), D("1e-62")),
                    "independent quadratic fit variation",
                )
    return {
        "historical_modular_control_preserved": True,
        "modular_control_mutation_detected": True,
        "historical_physics_stage_wall_seconds": sum(durations.values()),
        "third_order_unmapped_counterexample": True,
    }
