"""Isolated HV gg coefficient [epsilon^1] of 2<L|H> at the two fixed events."""

import argparse
import json
import math
from pathlib import Path

import audit
import errors
import mixed
from arithmetic import ordered_sum

SOURCE = "benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json"
EVENT_KEYS = {"archived": "archived_500gev", "authors": "authors_1tev"}
INPUT_KEYS = ("light_500", "light_1tev", "gg_heavy_released", "two_loop_gg", "heavy_fixed")
HEAVY_CLASSES = ("open_H", "compton_R1", "compton_R2", "triangle_R1", "triangle_R2", "triangle_S", "box")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def shifted(series, ell, power):
    """Coefficient in exp(epsilon*ell) times a Laurent series."""
    return ordered_sum(
        value * ell ** (power - k) / math.factorial(power - k) for k, value in series.items() if k <= power
    )


def projection(row):
    require(row["first_power"] == -2 and row["highest_master_power_used"] == 2, "native projection depth")
    values = mixed.series_from_pairs(row["2<B|.>_hv"], range(-2, 3))
    radii = dict(zip(range(-2, 3), row["abs_error"], strict=True))
    require(all(math.isfinite(r) and r >= 0 for r in radii.values()), "invalid native radius")
    require(all(abs(values[p]) <= radii[p] for p in (-2, -1)), "heavy projection has an unresolved pole")
    return values, radii


def polarized(left, right):
    """Recover both parts of 2<L|H>[1] from real norms in orthogonal SU(3) components."""
    real = (audit.norm_at(left, right, 1, 1, 1) - audit.norm_at(left, right, 1, -1, 1)) / 2
    imag = (audit.norm_at(left, right, 1, -1j, 1) - audit.norm_at(left, right, 1, 1j, 1)) / 2
    return complex(real, imag)


def check_native_vectors(native, light, x, bare_per_spin):
    """Independent path using the mass-insertion driver's undisplaced ordered heavy vectors."""
    central = native["projections"]["all:central"]
    spins = [tuple(h) for h in native["helicity_labels"]]
    rows = mixed.helicities(light["channels"]["gg"]["helicities"], "helicities")
    require(len(spins) == 16 and set(spins) == {tuple(r["helicities"]) for r in rows}, "native helicity set")
    source = dict(
        zip(
            spins,
            zip(central["per_helicity_ordered_colour"], central["per_helicity_2<B|.>"], strict=True),
            strict=True,
        )
    )
    native_born = {p: [] for p in (0, 1, 2)}
    totals = dict.fromkeys(x, 0j)
    born_residual = bare_residual = 0.0
    ell = math.log(light["kinematics"]["mu_squared"] / native["mu_squared"])
    powers = light["channels"]["gg"]["light"]["epsilon_powers"]
    for row in rows:
        spin = tuple(row["helicities"])
        colours, projected = source[spin]
        heavy_mt = {
            p: audit.components("gg", [complex(*v) for v in col])
            for p, col in zip(range(-2, 3), colours, strict=True)
            if p >= 0
        }
        # The complete heavy loop has structural zeros at negative orders.
        heavy = {
            p: tuple(shifted({i: v[j] for i, v in heavy_mt.items()}, ell, p) for j in range(3))
            for p in heavy_mt
        }
        born = audit.components("gg", [complex(*v) for v in row["born"]])
        for p, components in heavy_mt.items():
            val = 2 * ordered_sum(b.conjugate() * h for b, h in zip(born, components, strict=True))
            native_born[p].append(val)
            born_residual = max(born_residual, abs(val - complex(*projected[p + 2])))
        for scheme in totals:
            field = "light_bare" if scheme == "bare" else "light_renormalized"
            left = {
                p: audit.components("gg", [complex(*z) for z in col])
                for p, col in zip(powers, row[field], strict=True)
            }
            if scheme == "hard":
                left[-1] = tuple(a - mixed.C_LIGHT * b for a, b in zip(left[-1], born, strict=True))
            val = polarized(left, heavy)
            totals[scheme] += val
            if scheme == "bare":
                bare_residual = max(bare_residual, abs(val - bare_per_spin[spin]))
    born_residual = max(
        born_residual,
        *(abs(ordered_sum(v) - complex(*central["2<B|.>_hv"][p + 2])) for p, v in native_born.items()),
    )
    return {
        "native_colour_vs_helicity_or_summed_Born_max": born_residual,
        "bare_per_helicity_four_norm_max": bare_residual,
        "cross_four_norm": {key: abs(z - x[key]) for key, z in totals.items()},
    }


def event_result(event, native, docs):
    light = docs[mixed.EVENTS[event]["light"]]
    fixed = mixed.fixed_event(docs, event)
    km = light["kinematics"]
    born = light["channels"]["gg"]["born_spin_colour_sum"]
    require(
        km["momenta"] == native["momenta"] == fixed["momenta_GeV"]
        and km["top_mass"] == native["top_mass"] == fixed["top_mass_GeV"]
        and km["mu_squared"] == fixed["mu_squared_GeV2"]
        and math.isclose(native["mu_squared"], native["top_mass"] ** 2, rel_tol=5e-15)
        and born == native["born_spin_colour_sum"]
        and 2 in light["channels"]["gg"]["light"]["epsilon_powers"]
        and native["output_last_power"] == 2,
        "native event/depth",
    )
    cent, _ = projection(native["projections"]["all:central"])
    unit, _ = projection(native["projections"]["all:central@mu2=1"])
    log_to_one = math.log(1 / native["mu_squared"])
    scale_residual = max(abs(shifted(cent, log_to_one, p) - unit[p]) for p in cent)
    require(scale_residual <= 1e-12 * born, "native direct-scale projection")
    # A coherent mass-derivative substitution can preserve all helicity and
    # scale relations in the total. Match each order to the seven central classes.
    classes = [native["projections"][name + ":central"]["2<B|.>_hv"] for name in HEAVY_CLASSES]
    class_residual = max(abs(ordered_sum(complex(*v[p + 2]) for v in classes) - cent[p]) for p in cent)
    require(class_residual <= 1e-12 * born, "seven undisplaced heavy classes")

    # Use the projection evaluated directly at the event's scale. The authors'
    # nominal mt^2 and the light packet's printed mu^2 differ by two parts in 10^15.
    key = "all:central@mu2=1" if event == "archived" else "all:central"
    ref_mu2 = 1.0 if event == "archived" else native["mu_squared"]
    ell = math.log(km["mu_squared"] / ref_mu2)
    values, radii = projection(native["projections"][key])
    v2, dv2 = shifted(values, ell, 2), shifted(radii, abs(ell), 2)
    old = mixed.released_gg_heavy_born(docs["two_loop_gg"], event, km["mu_squared"])
    lower_residual = max(abs(shifted(values, ell, p) - old[p]) for p in (0, 1))
    require(lower_residual <= 1e-12 * born, "mixed-module lower Born projection")

    left = mixed.light_vectors(light, "gg", "light_bare")
    right = mixed.heavy_vectors(mixed.heavy_event(docs, event), "gg", "bare")
    require(
        all(set(col) >= {0, 1} and min(col) == 0 for _, cs in left + right for col in cs if col),
        "incomplete finite light or heavy vector",
    )
    gram = mixed.GRAM["gg"]
    total, per_spin = mixed.spin_colour_cross(left, right, gram, 1)
    bare = 2 * total[1]
    counterterm = mixed.C_LIGHT * v2
    x = {"bare": bare, "renormalized": bare + counterterm, "hard": bare}
    controls = check_native_vectors(native, light, x, {h: 2 * s.get(1, 0j) for h, s in per_spin})
    require(
        controls["native_colour_vs_helicity_or_summed_Born_max"] <= 1e-12 * born,
        "native colour-to-Born projection",
    )
    tol = 1e-9 * mixed.C_LIGHT**2 * born
    require(
        max(controls["bare_per_helicity_four_norm_max"], *controls["cross_four_norm"].values()) <= tol,
        "four-norm reconstruction of the oriented cross",
    )
    controls.update(
        {
            "direct_scale_all_five_native_orders_max": scale_residual,
            "seven_undisplaced_classes_all_five_native_orders_max": class_residual,
            "mixed_module_Born_orders_0_1_max": lower_residual,
            "four_norm_tolerance": tol,
            "Born_and_scale_tolerance": 1e-12 * born,
        }
    )

    model = errors.cross_budget(fixed, light, left, right, "gg", "bare", gram, (1,))
    bare_errors = {name: terms[1] for name, terms in model["complex_absolute_by_source"].items()}
    bare_errors["cross_storage_ulp"] = errors.copy_roundoff(bare)
    uv_errors = dict(bare_errors)
    uv_errors.update(
        {
            "native_Born_heavy_eps2": abs(mixed.C_LIGHT) * dv2,
            "counterterm_binary64": math.ulp(mixed.C_LIGHT) * abs(v2) + errors.copy_roundoff(counterterm),
            "final_addition_ulp": errors.copy_roundoff(x["renormalized"]),
        }
    )
    return {
        "event": event,
        "mu_squared_GeV2": km["mu_squared"],
        "native_mu_squared_GeV2": ref_mu2,
        "native_projection": key,
        "native_Born_heavy_eps2": mixed.pair(v2),
        "native_Born_heavy_eps2_conditional_radius": dv2,
        "c_times_Born_heavy_eps2": mixed.pair(counterterm),
        "oriented_cross_eps1": {k: mixed.pair(v) for k, v in x.items()},
        "conditional_absolute_by_source": {"bare_and_hard": bare_errors, "renormalized": uv_errors},
        "conditional_absolute_sum": {
            "bare_and_hard": ordered_sum(bare_errors.values()),
            "renormalized": ordered_sum(uv_errors.values()),
        },
        "absolute_control_residuals_GeV_minus2": controls,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    native = json.loads((Path(mixed.ROOT) / SOURCE).read_text())["native"]
    docs = {k: mixed.load(k) for k in INPUT_KEYS}
    report = {
        "schema": "pp_tth.mixed_light_heavy_double_virtual.gg_positive_cross/1",
        "observable": "[epsilon^1] 2<L|H>, HV physical spin and SU(3) colour sum, unit n_l n_h, GeV^-2",
        "complex_encoding": "[real (physical), imaginary (orientation diagnostic)]",
        "c_light": mixed.C_LIGHT,
        "input_paths": [mixed.INPUTS[k] for k in INPUT_KEYS] + [SOURCE],
        "events": [event_result(event, native[key], docs) for event, key in EVENT_KEYS.items()],
    }
    args.out.write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    print("HV gg epsilon^1 bare, UV and minimal-hard cross: 2 events, native Born/scale and four norms PASS")


if __name__ == "__main__":
    main()
