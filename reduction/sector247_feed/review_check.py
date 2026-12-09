"""Compare the portable mask-247 result with the independent seven-line audit."""

import json
import sys
from decimal import Decimal as D
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import feed
from field_checks import value
from triangle import mask


def close(actual, reference, label, *, floor=D("1e-45")):
    """Allow the rounding of the published audit decimal and negligible zero residues."""
    ref = D(reference)
    tol = (
        floor
        if ref.is_zero()
        else max(abs(D(1).scaleb(ref.as_tuple().exponent)) / 2, floor)
    )
    if abs(D(actual) - ref) > tol:
        raise ValueError(f"Independent {label} differs: {actual} vs {reference}")


def check_contractions(out, audit):
    for f in feed.FLAVOURS:
        ref = audit["contraction"][f]
        for c in feed.CLASSES:
            top = out["fixed_master_feed"][f][c]["T1_78_plus_79"]
            whole = out["ordering_dependent_diagnostics"]["k"][f][c][
                "whole_word_19_rows"
            ]
            for mode, result in (("top", top), ("whole", whole)):
                pin = ref[f"{mode}_{c}"]
                gaps = []
                for b in feed.BOUNDARIES:
                    for k, y in zip(feed.s95.ORDERS, result[b]["raw"], strict=True):
                        close(y, pin[b]["raw"][str(k)], f"{f}/{c}/{mode}/{b}/ε^{k}")
                    close(
                        result[b]["finite_with_exp"],
                        pin[b]["exp"],
                        f"{f}/{c}/{mode}/{b}/exp",
                    )
                for a, b in zip(result["s4"]["raw"], result["s0"]["raw"], strict=True):
                    gaps.append(abs(D(a) - D(b)))
                close(
                    max(gaps),
                    pin["s4_minus_s0_max_born"],
                    f"{f}/{c}/{mode}/maximum boundary gap",
                    floor=D("3e-35"),
                )
                close(
                    result["finite_s4_s0_abs_difference"],
                    pin["s4_minus_s0_finite_born"],
                    f"{f}/{c}/{mode}/finite gap",
                    floor=D(0),
                )
                bound = D(result["finite_primary_transport_bound"])
                if not D(result["finite_s4_s0_abs_difference"]) <= bound:
                    raise ValueError(
                        f"Finite boundary gap exceeds the reported bound for {f}/{c}/{mode}"
                    )
                if c == "direct":
                    # Audit propagates the two source-class bounds before subtraction.
                    other = (
                        out["fixed_master_feed"][f]
                        if mode == "top"
                        else out["ordering_dependent_diagnostics"]["k"][f]
                    )
                    label = "T1_78_plus_79" if mode == "top" else "whole_word_19_rows"
                    conservative = sum(
                        D(other[key][label]["finite_primary_transport_bound"])
                        for key in ("total", "induced")
                    )
                    if bound > conservative:
                        raise ValueError(
                            "Direct contraction exceeds the separate-source bound"
                        )
                    bound = conservative
                close(
                    bound,
                    pin["bound_finite_born"],
                    f"{f}/{c}/{mode}/transport",
                    floor=D(0),
                )


def check_controls(out, audit):
    fields = {
        "packed_linear": "packed_linear",
        "quadratic_term": "cprime_eps2",
        "full_quadratic_minus_L68": "full_P_minus_L68",
        "L67_minus_L68": "L67_minus_L68",
        "L78_minus_L68": "L78_minus_L68",
    }
    data = out["controls"]
    for key, subset in (
        ("top_level", "fixed_top_rows"),
        ("whole_word", "default_whole_word_diagnostic"),
    ):
        pin = audit["sensitivity"][key]
        for label, name in (
            ("D0939_minus_D0937_orientation", "orientation_D0939_minus_D0937"),
            ("D0496_route_C_minus_A", "routeC_minus_routeA"),
            ("D0496_vanishing_colour_fit", "vanishing_colour_noise"),
        ):
            for k, xx in (
                ("raw0", data[label][subset]["s4"]["raw"][-1]),
                ("exp0", data[label][subset]["s4"]["finite_with_exp"]),
            ):
                if name + "_" + k in pin:
                    close(xx, pin[name + "_" + k], label + "/" + subset, floor=D(0))
        for c in feed.CLASSES:
            for label, name in fields.items():
                value = data["D0496_spin_fit"][c][label][subset]["s4"]
                independent = pin["D0496_spin_fit"][c]
                close(
                    value["raw"][-1],
                    independent[name + "_raw0"],
                    f"{c}/{label}/{subset}/raw",
                    floor=D(0),
                )
                if name + "_exp0" in independent:
                    close(
                        value["finite_with_exp"],
                        independent[name + "_exp0"],
                        f"{c}/{label}/{subset}/exp",
                        floor=D(0),
                    )


def check_field(audit):
    proof = audit["four_plan_check"]
    p = proof["prime"]
    q = Q(proof["epsilon"])
    e = q.numerator * pow(q.denominator, -1, p) % p
    if (p, q) != (1000000087, Q(19, 61)):
        raise ValueError("Wrong four-plan field")
    if not proof["negative_control_duplicate_shared_label_detected"]:
        raise ValueError("Four-plan audit missed a duplicated shared source")
    kernels = {tuple(w): v for w, v in feed.load("cut-kernels")["kernels"]}
    projected = feed.load("coefficients")["ordering_top"]["n_l1-total-16"][0]
    matches = proof["top215_invariance_across_full_and_konly_plans"]
    if set(matches) != {
        "k_alt_vs_k_default",
        "full_default_vs_k_default",
        "full_alt_vs_k_default",
    }:
        raise ValueError("Missing four-plan comparison")
    for plan, r in matches.items():
        if not r["all_12_flavour_class_part_top215_masters_exact_match"]:
            raise ValueError(f"Failed source class or complex component in {plan}")
        # The independent audit retained both native master residues for the light total Re.
        # Convert that pair into the two public T1 coefficients before root division.
        native = {
            tuple(json.loads(w)): c
            for w, c in r["nonzero_master_coeffs_n_l1_total_re"].items()
        }
        if set(native) != set(map(tuple, proof["sector215_masters_found"])):
            raise ValueError("Native scalar master basis differs")
        for j, row in enumerate(("78", "79")):
            z = sum(c * value(kernels[w][j], e, p) for w, c in native.items()) % p
            if z != value(projected[row][1][0], e, p):
                raise ValueError(
                    f"Wrong canonical fresh-field projection for {plan}/{row}"
                )


def check_overlap(audit):
    cross = audit["cross_parent"]
    left = {
        tuple(w)
        for w, _, _ in feed.load("daughter-checks")["rows"]["n_l^1:total"]["terms"]
        if mask(w) == 246
    }
    right = set(map(tuple, audit["native254_mask246_words"]))
    if len(right) != len(audit["native254_mask246_words"]) or any(
        mask(w) != 246 for w in right
    ):
        raise ValueError("Invalid 254 daughter labels")
    counts = (len(left), len(right), len(left & right), len(left | right))
    if counts != (394, 347, 62, 679) or counts != tuple(
        cross[k]
        for k in (
            "from_247_konly_words",
            "from_254_words",
            "exact_word_intersection",
            "exact_word_union",
        )
    ):
        raise ValueError("Shared mask-246 support differs")
    rows = sorted(set(cross["rows_254"]) & feed.s95.ROWS)
    if (
        set(cross["rows_247"]) != feed.s95.ROWS
        or rows != [5, 6, 7, 8, 18, 19, 21, 45, 46]
        or rows != cross["shared_lower_rows"]
    ):
        raise ValueError("Common proper T1 rows differ")


def main():
    out = json.loads((feed.HERE / "feed.json").read_bytes())
    audit = feed.load("review")
    check_contractions(out, audit)
    check_controls(out, audit)
    check_field(audit)
    check_overlap(audit)
    print(
        "Independent signed Born, spin-fit, fresh-field and shared-support checks passed."
    )


if __name__ == "__main__":
    main()
