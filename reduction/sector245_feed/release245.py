"""Replay the signed native 247→245 projection onto T1[85] and T1[86]."""

import argparse
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mpmath as mp
from cut245 import Plan, load, parent, value
from evidence245 import parent_ordering, proper_checks, source_certificates
from field_checks import COUNTS, check_projectors, projectors
from physical245 import (
    BOUNDARIES,
    ORDERS,
    ROWS,
    bindings,
    compare_plans,
    contraction,
    d0409,
    equal,
    forms,
    jets,
    linear,
    model,
    physical,
    physical_coefficients,
    regulator_order,
    rotated,
    source_classes,
    transports,
)
from review245 import conventions, lower_overlaps
from sector213_rational import padd, pmul
from source245 import CLASSES, FLAVOURS, Source

s95 = parent.s95


def key_parts(k):
    f, c, kind = k.split("-")
    return f, int(c), kind


def check_inputs():
    for name, ref in load("inputs.json").items():
        path = parent.ROOT / ref["file"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != ref["sha256"]:
            raise ValueError(f"Input digest differs at {name}")


def scaled(a, scale):
    return [scale * x for x in a]


def verify_spin_sum(nums, factors):
    for f in FLAVOURS:
        for cl in ("total", "induced"):
            total = nums[f"{f}-16-{cl}"]
            for j in (0, 2):
                re = im = []
                for h, (a, b) in enumerate(factors[f]):
                    x, y = nums[f"{f}-{h}-{cl}"][j : j + 2]
                    re = padd(re, padd(scaled(x, a), scaled(y, -b)))
                    im = padd(im, padd(scaled(x, b), scaled(y, a)))
                if (re, im) != (total[j], total[j + 1]):
                    raise ValueError(f"Summing the 16 helicities failed on {f}/{cl}")
            # Separate D0937 and D0939 helicity-11 orientations.
            if f == "n_l1" and any(
                padd(x, y) != z
                for x, y, z in zip(
                    nums[f"{f}-17-{cl}"],
                    nums[f"{f}-18-{cl}"],
                    nums[f"{f}-11-{cl}"],
                    strict=True,
                )
            ):
                raise ValueError("The H11 orientation decomposition fails")


def verify_parent(fit):
    other = parent.load("coefficients")["ordering_top"]
    res, _ = model(fit)
    for k, (nums, den) in res.items():
        f, c, cl = key_parts(k)
        up = other[f"{f}-{cl}-{c}"][0]
        for i, row in enumerate((78, 79)):
            shifted = [Q(0)] * 3 + den
            if row == 78:
                shifted = pmul(shifted, [1, -2])
            for part in (0, 1):
                n, d = up[str(row)][1][part]
                if pmul(nums[2 * i + part], list(map(Q, d))) != pmul(
                    list(map(Q, n)), shifted
                ):
                    raise ValueError(
                        f"Independent native-215 route differs at {k}/T1[{row}]"
                    )
    return 4 * len(res)


def compare_transport(history, columns, roots, masters):
    for f in FLAVOURS:
        for c in range(16, 20):
            for kind, w in source_classes(columns, f, c).items():
                original = history["top"][f.replace("n_l", "n_l^") + f"|{c}"][kind]
                actual = physical(w, roots, masters, symbolic=False)
                for b in BOUNDARIES:
                    target = original["born_GeV_minus2_" + b]
                    for j, y in zip(ORDERS, actual[b]["raw"], strict=True):
                        x = mp.mpf(target[str(j)])
                        if abs(mp.mpf(y) - x) > max(
                            mp.mpf("1e-52"), abs(x) * mp.mpf("2e-15")
                        ):
                            raise ValueError(
                                f"Archived signed physical coefficient differs at {f}/{kind}/{c}/{b}/{j}"
                            )
                    x = mp.mpf(original["born_finite_exp_2gammaE_" + b])
                    if abs(mp.mpf(actual[b]["finite_with_exp"]) - x) > max(
                        mp.mpf("1e-44"), abs(x) * mp.mpf("2e-15")
                    ):
                        raise ValueError("Archived exponential measure differs")


def compare_controls(history, controls):
    """The producer printed spin shifts to 12 digits and route/noise checks to six."""

    def check(actual, expected, tolerance):
        error = abs(mp.mpf(actual) - mp.mpf(expected))
        if error > abs(mp.mpf(expected)) * mp.mpf(tolerance):
            raise ValueError(
                "Archived spin or independent colour/orientation variation differs"
            )

    for cl, data in controls.items():
        spin = history["spin"][cl]
        s4 = {k: v["s4"] for k, v in data.items()}
        for name in ("L67_minus_L68", "L78_minus_L68"):
            check(s4[name]["raw"][-1], spin[name + "_finite"], "6e-12")
        check(
            s4["P_minus_L68"]["raw"][-1],
            spin["full_shift_P_minus_L68_raw"]["0"],
            "6e-12",
        )
        check(
            s4["P_minus_L68"]["finite_with_exp"],
            spin["full_shift_finite_exp_2gammaE"],
            "6e-12",
        )
        fields = {
            "D0939_minus_D0937": "D0939_minus_D0937_orientation_raw_exp",
            "D0496_colour_C_minus_A": "D0496_routeC_minus_routeA_raw_exp",
            "D0496_vanishing_colour": "D0496_vanishing_colour_fit_raw_exp",
        }
        for name, key in fields.items():
            raw, exp = history["signed_controls"][cl][key]
            check(s4[name]["raw"][-1], raw, "6e-6")
            check(s4[name]["finite_with_exp"], exp, "6e-6")


def field(e=Q(19, 61), prime=1000000087, source=None, *, export=False):
    from field_checks import value as rational

    packet = load("plans.json.gz")
    source = Source() if source is None else source
    original = load("native-fits.json.gz")
    allspins = load("all-spins.json.gz")
    q = value(e, prime)
    ref = None
    source_ref = None
    for name in ("default", "alternate"):
        cut = Plan(packet, name).kernels(e, prime)
        fits = original[name]
        matrix = [
            rational([n, fits["denominators"][di]], q, prime)
            for n, di in fits["basis"]["MU"]
        ]
        if list(cut.mu) != matrix:
            raise ValueError(f"Independently routed μ differs for {name}")
        if ref is None:
            ref = cut.physical
        elif cut.physical != ref:
            raise ValueError(
                "The physical cut of an individual 245 word changes with the local ordering"
            )
        data = source.evaluate(cut.native, e, prime)
        physical_source = {}
        m0, m1 = cut.mu
        inverse = 1 / m1 if prime is None else pow(m1, -1, prime)
        for (f, col, kind), v in data.items():
            key = f"{f}-{col}-{kind}"
            beta = [t * inverse for t in v[2:]]
            forms_at_point = [v[i] - m0 * beta[i] for i in (0, 1)] + beta
            physical_source[key] = [
                z if prime is None else z % prime for z in forms_at_point
            ]
            if name == "default":
                expected = [
                    rational([n, allspins["denominator"]], q, prime)
                    for n in allspins["rows"][key]
                ]
                if v != expected:
                    raise ValueError(f"Native source field differs at {key}")
            if 16 <= col <= 19:
                expected = [
                    rational([n, fits["denominators"][di]], q, prime)
                    for n, di in fits["rows"][key]
                ]
                if v != expected:
                    raise ValueError(
                        f"Archived native-field fit differs at {name}/{key}"
                    )
        if source_ref is not None and source_ref != physical_source:
            raise ValueError(
                "Two local orderings change a signed spin or control coefficient"
            )
        source_ref = physical_source
    result = {
        "epsilon": str(e),
        "prime": prime,
        "individual_physical_word_coefficients_compared": 549 * 2,
        "all_spin_and_control_signed_native_scalars": 328,
        "archived_two_plan_source_checks": 128,
        "physical_spin_and_control_scalars_compared_between_plans": 328,
    }
    if export:
        result["component_order"] = ["UNIT Re", "UNIT Im", "MU Re", "MU Im"]
        result["word_kernels_UNIT_MU"] = [
            [w, list(map(str, v))] for w, v in sorted(ref.items())
        ]
        result["signed_source"] = {k: list(map(str, v)) for k, v in source_ref.items()}
    return result


def assemble():
    mp.mp.dps = 84
    fits = load("native-fits.json.gz")
    pack = load("all-spins.json.gz")
    raw = {k: [list(map(Q, n)) for n in v] for k, v in pack["rows"].items()}
    den = list(map(Q, pack["denominator"]))
    model_default, mu = model(fits["default"])
    model_alt, _ = model(fits["alternate"])
    compare_plans(model_default, model_alt)
    rich = {k: rotated(v, den, mu) for k, v in raw.items()}
    if any(
        [regulator_order(n) for n in nums]
        != [regulator_order(d) + shift for shift in (0, 0, -1, -1)]
        for nums, d in rich.values()
    ):
        raise ValueError("The simple pole in the raw μ coefficient changed")
    if any(not equal(rich[k], v) for k, v in model_default.items()):
        raise ValueError("Independent rational Born/control reconstruction differs")
    curv, _ = model(fits["curvature"])
    for k, v in curv.items():
        f, c, cl = key_parts(k)
        if not equal(rich[f"{f}-{c + 19}-{cl}"], v):
            raise ValueError("Independent D0496 packed or curvature column differs")
    base = parent.load("campaign")
    route = parent.route(s95, base, parent.load("scaleless"), COUNTS)
    if [m for m in COUNTS if route["sectors"][str(m)]["T1_sector"] & 215 == 215] != [
        245
    ]:
        raise ValueError(
            "Another first-generation 247 daughter can reach paper T1 sector 215"
        )
    bank = s95.data("primary")
    alt = s95.data("alternate")
    paper = load("paper-tables.json")
    if (
        bank["native_event"] != alt["native_event"]
        or bank["native_event"]["coordinates"] != load("plans.json.gz")["chart"]
        or base["published_T1_basis_sha256"] != paper["basis_sha256"]
    ):
        raise ValueError("Published tables, native identities and master chart differ")
    roots = bindings(bank, paper, route)
    masters = transports(bank, alt, paper)
    spins = s95.data("zero_packet")
    hs = check_projectors(parent.load("born_tree"), spins)
    factors = {f: projectors(spins, f == "n_l1") for f in FLAVOURS}
    verify_spin_sum(raw, factors)
    weights = {k: jets(v) for k, v in rich.items()}
    history = load("campaign.json")
    compare_transport(history, weights, roots, masters)
    result = {}
    all_h = {}
    controls = {}
    control_rows = {}
    for f in FLAVOURS:
        central = source_classes(weights, f, 16)
        result[f] = {}
        all_h[f] = []
        for cl, w in central.items():
            total = physical(w, roots, masters)
            if any(
                Q(total[b]["raw"][i]) != 0 for b in BOUNDARIES for i in range(3)
            ) or any(Q(total[b]["raw"][3]) == 0 for b in BOUNDARIES):
                raise ValueError(
                    "The projected physical source lost its leading simple pole"
                )
            result[f][cl] = {
                "T1_85_plus_86": total,
                **{f"T1_{r}": physical(w, roots, masters, selected=(r,)) for r in ROWS},
                "transport_before_published_zeros": physical(
                    w, roots, masters, symbolic=False
                ),
            }
        for h, proj in enumerate(factors[f]):
            by_class = {}
            for cl, w in source_classes(weights, f, h).items():
                val, _ = contraction(w, roots, masters)
                wp = linear([(proj, 0, w)])
                by_class[cl] = {
                    "unprojected_finite_complex": {
                        b: [s95.digits(v[-1].real), s95.digits(v[-1].imag)]
                        for b, v in zip(BOUNDARIES, val, strict=True)
                    },
                    "projected_Born": physical(wp, roots, masters),
                    "projected_Born_per_master": {
                        str(r): physical(wp, roots, masters, selected=(r,))
                        for r in ROWS
                    },
                }
            all_h[f].append(
                {
                    "helicity": hs[h],
                    "Born_projector_Re_Im": list(map(str, proj)),
                    "classes": by_class,
                }
            )
    for cl in CLASSES:

        def col(f, c, kind=cl):
            return source_classes(weights, f, c)[kind]

        simple = {
            "D0939_minus_D0937": col("n_l1", 19),
            "D0496_colour_C_minus_A": linear(
                [((1, 0), 0, col("n_l0", 17)), ((-1, 0), 0, col("n_l0", 16))]
            ),
            "D0496_vanishing_colour": col("n_l0", 18),
        }
        var = forms(col("n_l0", 19), col("n_l0", 20))
        if not any(any(x or y for x, y in row) for row in col("n_l0", 20).values()):
            raise ValueError("The separate D0496 curvature coefficient is missing")
        controls[cl] = {
            k: physical(w, roots, masters) for k, w in {**simple, **var}.items()
        }
        control_rows[cl] = {
            k: {str(r): physical(w, roots, masters, selected=(r,)) for r in ROWS}
            for k, w in {**simple, **var}.items()
        }
        controls[cl]["cprime_epsilon2_before_published_zeros"] = physical(
            var["cprime_epsilon2"], roots, masters, symbolic=False
        )
        if any(
            Q(controls[cl]["cprime_epsilon2"][b]["finite_with_exp"]) for b in BOUNDARIES
        ):
            raise ValueError(
                "A finite D0496 quadratic term survived the published zero weights"
            )
    compare_controls(history, controls)
    proper = proper_checks(
        history,
        load("proper-correction.json"),
        {n: load(f"lower-{n}.json.gz") for n in ("default", "alternate")},
        fits,
        load("plans.json.gz"),
        route,
        base["published_T1_row_sectors"],
    )
    reviewed = load("review.json")["receipts"]
    physical_checks = conventions(
        weights, roots, masters, result, all_h, factors, bank, reviewed
    )
    proper["overlapping_lower_rows"] = lower_overlaps(
        base["published_T1_row_sectors"], route, bank, alt, reviewed
    )
    return {
        "schema": "pp-tth/native247-245-T1-215/v1",
        "event": bank["native_event"],
        "mass_GeV": "1733/10",
        "raw_orders": list(ORDERS),
        "source_classes": {
            "direct": 75,
            "induced": 222,
            "total": 297,
            "245_daughter_words": 549,
        },
        "fixed_master_feed": result,
        "helicities": all_h,
        "controls": controls,
        "controls_per_master": control_rows,
        "reviewed_conventions": physical_checks,
        "D0409_physical_reference": d0409(roots, masters),
        "native215_reference_rational_functions": verify_parent(
            fits["parent_215_control"]
        ),
        "ordering_qepsilon_functions": sum(len(v[0]) for v in model_default.values()),
        "symbolic_master_zero_weights": [0, 1, 2],
        "raw_weight_regulator_orders_UNIT_Re_Im_MU_Re_Im": [0, 0, -1, -1],
        "open_proper_remainder": proper,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--rational-output",
        type=Path,
        metavar="FILE.json.gz",
        help="export all 328 α/β rational functions in the fixed physical basis",
    )
    p.add_argument("--physics-only", action="store_true")
    p.add_argument("--field-only", action="store_true")
    p.add_argument(
        "--exact-at",
        type=Q,
        metavar="EPSILON",
        help="check both native six-line plans at one exact rational regulator",
    )
    p.add_argument(
        "--field-at",
        nargs=2,
        metavar=("EPSILON", "PRIME"),
        help="check both native six-line plans at a modular regulator",
    )
    args = p.parse_args()
    if (
        sum(
            map(
                bool,
                (
                    args.physics_only,
                    args.field_only,
                    args.exact_at is not None,
                    args.field_at,
                    args.rational_output,
                ),
            )
        )
        > 1
    ):
        p.error("choose one replay mode")
    if args.rational_output and args.output:
        p.error("the rational-function export takes its output path directly")
    check_inputs()
    if args.rational_output:
        from pack import dump

        dump(
            args.rational_output,
            physical_coefficients(
                load("all-spins.json.gz"), load("native-fits.json.gz")["default"]
            ),
        )
        return
    if args.exact_at is not None or args.field_at:
        eps, prime = (
            (args.exact_at, None)
            if args.exact_at is not None
            else (Q(args.field_at[0]), int(args.field_at[1]))
        )
        result = field(eps, prime, export=bool(args.output))
        record = json.dumps(result, sort_keys=True) + "\n"
        if args.output:
            args.output.write_text(record)
        else:
            print(record, end="")
        return
    if not args.field_only:
        result = assemble()
        if args.output:
            args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        elif json.loads(json.dumps(result)) != load("feed.json"):
            raise ValueError("Signed physical output differs")
        print(
            "Both T1 directions, sixteen helicities and both physical boundaries verified."
        )
    if not args.physics_only:
        source = Source()
        report = {
            "six_line": field(source=source),
            "signed_247_source_complex_certificates": source_certificates(source),
            "upstream_247_ordering_holdout": parent_ordering(source),
        }
        if args.field_only and args.output:
            args.output.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
        print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
