"""Sector-149 audit regressions: endpoint-stable Euler periods and a once-only scalar refinement.

    endpoints OUT.json   finite-regulator masters and all 221 sector-149 Euler vectors
                         against independent representations (in-repo inputs only)
    undotted  OUT.json   replace the ~21-digit scalars of the 56 undotted words of
                         sectors 85 and 149 by the 38-digit sector fixtures in the
                         n_l^1 Born and both H11 projections, next to the archived values
    receipt   OUT.json --endpoints E --undotted U [--replay R]
                         merge the reports (and an optional production replay) into one receipt
"""

from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter
import argparse
import gzip
import hashlib
import json

import mpmath as mp
import assemble_five_to_four_amplitude as chain_assembly
from evaluate_fractional_triangle import point_charts
from evaluate_three_line_sunsets import text_pair
from light_box_born import born_projectors
from light_box_direct import fixture
from project_light_box_helicities import decode, physical, project_native
from project_light_box_pair import weighted_jets
from project_undotted_daughters import (
    MASKS,
    archived_kernels,
    decimal_contraction,
    induced_weights,
    interference,
    select_words,
)
from reduce_shared_triangle_chain import eliminate, pack, start_weights
from sector149_appell import (
    DIRECT_ENDPOINT_FLOOR,
    EulerFamily,
    Reducer,
    contour_period,
    euler_period,
    euler_vector,
    masters,
)
from shared_nonplanar_requests import mask
from shared_triangle_chain import FIVE, ROOT, SIX, chain, load_sources, path_denominator
from sunset_integrals import number

H11 = ("n_l^0_D0496", "n_l^1_D0937")


def scaled(a, b):
    return abs(a - b) / max(1, abs(a), abs(b))


def regulator(label):
    re, _, im = label.partition("+i*")
    return mp.mpc(number(Q(re)), number(Q(im or 0)))


# ------------------------------------------------------------------ endpoints
FINITE = {
    "3/11": "3/11",
    "-2/13": "-2/13",
    "1/3-1/100": "97/300",
    "1/3-1/1000": str(Q(1, 3) - Q(1, 1000)),
    "-1/2+1/1000": str(Q(-1, 2) + Q(1, 1000)),
    "1/3-10^-6": str(Q(1, 3) - Q(1, 10**6)),
    "-1/2+10^-6": str(Q(-1, 2) + Q(1, 10**6)),
    "continued 2/5+i/10": "2/5+i*1/10",
}
HOLDOUT = "3/50+i*1/25"  # 0.06+0.04i, the archived production holdout


def gauss(eps, Y):
    m0 = mp.beta(1 + 2 * eps, 1 - 3 * eps) * mp.hyp2f1(eps, 1 + 2 * eps, 2 - eps, Y)
    m1 = mp.beta(2 + 2 * eps, 1 - 3 * eps) * mp.hyp2f1(eps, 2 + 2 * eps, 3 - eps, Y)
    return m0, m1


def causal_cut(eps, X, Y, lip=1):
    """int_0^1 Phi/(1-(X+i0)u) on the real axis: principal value plus i*pi*residue.

    The subtracted principal value is integrated on [0,1/X] and [1/X,1] after the
    endpoint substitutions u = s^m/X and 1-u = (1-1/X) s^m, which make both
    endpoint powers integrable.  lip=-1 gives the unphysical X-i0 continuation.
    """
    u0 = 1 / X

    def phi(u, w):
        return u ** (2 * eps) * w ** (-3 * eps) * (1 - Y * u) ** (-eps)

    p0 = phi(u0, 1 - u0)

    def power(alpha):
        return max(1, int(mp.ceil(2 / (1 + mp.re(alpha)))))

    m0, m1 = power(2 * eps), power(-3 * eps)

    def left(s):
        u = u0 * s**m0
        return (phi(u, 1 - u) - p0) / (1 - X * u) * u0 * m0 * s ** (m0 - 1)

    def right(s):
        w = (1 - u0) * s**m1
        return (phi(1 - w, w) - p0) / (1 - X * (1 - w)) * (1 - u0) * m1 * s ** (m1 - 1)

    pv = mp.quad(left, [0, 1]) + mp.quad(right, [0, 1]) - p0 * mp.log(X - 1) / X
    return pv + lip * 1j * mp.pi * p0 / X


def _period(job):
    # Exact inputs: an mpf unpickled before the precision is raised is rounded.
    digits, label, Xq, Yq, n = job
    mp.mp.dps = digits
    return euler_period(regulator(label), number(Xq), number(Yq), n)


def sector_vectors(chart):
    from sector149_daughters import Sources, sector_words

    words, _ = sector_words()
    graph = Sources(chart)
    keys = set().union(*(graph.rule(w).keys() for w in words))
    return sorted({euler_vector(k) for k in keys})


def endpoints(args):
    start = perf_counter()
    mp.mp.dps = args.digits
    tol = mp.mpf(10) ** (8 - args.digits)
    from sector149_daughters import invariants

    charts = point_charts()
    report = {"digits": args.digits, "tolerance": mp.nstr(tol, 3), "masters": {}}
    negative = {}
    for point in ("500_GeV", "fixed_mass_paper1"):
        X, Y = map(number, invariants(charts[point]))
        rows = {}
        for label, value in FINITE.items():
            eps = regulator(value)
            m0, m1 = gauss(eps, Y)
            auto = masters(eps, X, Y)
            low = min(mp.re(2 * eps), mp.re(-3 * eps))
            stable = [euler_period(eps, X, Y, n) for n in ((0, 0, 0, 0), (1, 0, 0, 0))]
            direct = contour_period(eps, X, Y, lambda u, w: 1 / (1 - X * u))
            row = {
                "min_real_endpoint_power": mp.nstr(low, 8),
                "auto_route": "direct" if low > DIRECT_ENDPOINT_FLOOR else "subtracted",
                "gauss_vs_subtracted_contour": mp.nstr(
                    max(scaled(stable[0], m0), scaled(stable[1], m1)), 3
                ),
            }
            if 1 + low >= mp.mpf("1e-3"):
                # Independent real-axis representation with the causal i0.
                ref, lower = causal_cut(eps, X, Y), causal_cut(eps, X, Y, -1)
                row["m2_reference"] = "causal cut on the real axis"
                row["X_minus_i0_separation"] = mp.nstr(scaled(auto[2], lower), 3)
                if scaled(auto[2], lower) < mp.mpf("1e-3"):
                    raise ValueError(("lip not resolved", point, label))
            else:
                # Too close to, or beyond, the boundary for the substituted real
                # axis: the continued contour must not depend on its deformation.
                ref = euler_period(eps, X, Y, (0, 0, -1, 0), mp.mpf(4) / 5)
                row["m2_reference"] = "subtracted contour with kappa 4/5"
            gap = max(scaled(auto[0], m0), scaled(auto[1], m1), scaled(auto[2], ref))
            row["auto_masters_vs_gauss_and_m2_reference"] = mp.nstr(gap, 3)
            row["archived_direct_contour_vs_m2_reference"] = mp.nstr(scaled(direct, ref), 3)
            if max(scaled(stable[0], m0), scaled(stable[1], m1), gap) > tol:
                raise ValueError(("endpoint regression", point, label, row))
            if low < -mp.mpf(1) / 2:
                negative.setdefault(label, []).append(scaled(direct, ref) > tol)
            rows[label] = row
        report["masters"][point] = rows
    # Wherever an endpoint power lies below -1/2 the archived direct quadrature must
    # fail the same tolerance; otherwise the regression would not detect the defect.
    detected = {k: all(v) for k, v in negative.items()}
    if not all(detected.values()):
        raise ValueError(("negative control not detected", detected))
    report["negative_control_archived_direct_contour_rejected"] = detected
    refused = []
    for call in (
        lambda: masters(mp.mpf(3) / 11, X, Y, endpoint="unknown"),
        lambda: euler_period(mp.mpf(0), X, Y, (-1, 0, 0, 0)),  # pole of the continuation
    ):
        try:
            call()
        except ValueError:
            refused.append(True)
    if refused != [True, True]:
        raise ValueError("invalid endpoint requests were accepted")
    report["invalid_route_and_continuation_pole_refused"] = len(refused)
    masters_done = perf_counter()

    # All Euler vectors of the 672 kernels: IBP reduction onto the three masters
    # against a direct, analytically continued period of every vector.
    chart = charts["500_GeV"]
    Xq, Yq = invariants(chart)
    X, Y = number(Xq), number(Yq)
    vectors = sector_vectors(chart)
    family = EulerFamily(Xq, Yq)
    hold = regulator(HOLDOUT)
    skipped = [
        n for n in vectors if n[0] + 2 * hold.real <= -0.75 or n[1] - 3 * hold.real <= -0.75
    ]
    vector_checks = {}
    with ProcessPoolExecutor(args.workers) as pool:
        for label in ("3/11", "holdout " + HOLDOUT):
            eps = regulator(label.removeprefix("holdout "))
            jobs = [(args.digits, label.removeprefix("holdout "), Xq, Yq, n) for n in vectors]
            clock = perf_counter()
            direct = list(pool.map(_period, jobs, chunksize=4))
            red = Reducer(family, eps)
            mv = masters(eps, X, Y)
            reduced = [mp.fsum(a * b for a, b in zip(red.period(n), mv)) for n in vectors]
            gaps = [scaled(a, b) for a, b in zip(direct, reduced)]
            continued = sum(
                mp.re(2 * eps) + n[0] <= -1 or mp.re(-3 * eps) + n[1] <= -1 for n in vectors
            )
            bumped = list(mv[:2]) + [mv[2] * (1 + mp.mpf("1e-25"))]
            bump = max(
                scaled(d, mp.fsum(a * b for a, b in zip(red.period(n), bumped)))
                for d, n in zip(direct, vectors)
            )
            if max(gaps) > tol or bump <= tol:
                raise ValueError(("Euler-vector regression", label, mp.nstr(max(gaps), 3)))
            vector_checks[label] = {
                "euler_vectors": len(vectors),
                "with_an_endpoint_power_at_or_below_minus_1": continued,
                "skipped_by_the_archived_holdout_rule": len(skipped),
                "max_scaled_reduced_vs_direct": mp.nstr(max(gaps), 3),
                "negative_control_m2_relative_bump_1e-25_detected": mp.nstr(bump, 3),
                "wall_seconds": perf_counter() - clock,
            }
    if len(vectors) != 221 or len(skipped) != 96:
        raise ValueError("unexpected sector-149 Euler support")
    report["all_euler_vectors_500_GeV"] = vector_checks
    vectors_done = perf_counter()

    # Production domain: every archived node and holdout stays on the direct route.
    domain = []
    for radius, nodes in (("0.00042", 24), ("0.0003", 32), ("0.001", 24)):
        r = mp.mpf(radius)
        domain += [
            r * mp.expj(2 * mp.pi * (j + mp.mpf(".17")) / nodes) for j in range(nodes)
        ]
    domain += [mp.mpc("0.06", "0.04"), mp.mpc("-0.05", "0.03")]
    if any(min(mp.re(2 * e), mp.re(-3 * e)) <= DIRECT_ENDPOINT_FLOOR for e in domain):
        raise ValueError("an archived regulator value would change route")
    production = {"archived_regulator_values_on_direct_route": len(domain)}
    for label, digits, eps in (
        ("first 500_GeV contour node, 90 digits", 90, domain[0]),
        ("holdout 0.06+0.04i, 40 digits", 40, domain[-2]),
    ):
        mp.mp.dps = digits
        a = masters(eps, X, Y, endpoint="direct")[2]
        b = masters(eps, X, Y, endpoint="subtracted")[2]
        production[label] = mp.nstr(scaled(a, b), 3)
    mp.mp.dps = args.digits
    report["production_domain_direct_vs_subtracted"] = production
    report["timing_seconds"] = {
        "finite_regulator_masters": masters_done - start,
        "all_euler_vectors_two_regulators": vectors_done - masters_done,
        "production_domain": perf_counter() - vectors_done,
        "total": perf_counter() - start,
        "workers": args.workers,
    }
    args.output.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report["timing_seconds"]), flush=True)


# ------------------------------------------------------------------ undotted
def best_scalars(weights, digest, words):
    """Orders eps^-2..eps^0 of the undotted words from the 38-digit sector fixtures."""
    out, noise = {}, mp.mpf(0)
    chart = tuple(map(Q, weights["chart"]))
    for name in ("sector85-scalar-points.json.gz", "sector149-scalar-points.json.gz"):
        doc = fixture(name)["500_GeV"]
        if (
            tuple(map(Q, doc["chart"])) != chart
            or doc["source_weights_digest"] != digest
            or doc["scalar_orders"] != list(range(-4, 2))
        ):
            raise ValueError("scalar fixture at another point or weight table")
        for row in doc["words"]:
            w = tuple(row["word"])
            if w in words:
                noise = max(noise, *(abs(mp.mpc(*z)) for z in row["laurent"][:2]))
                out[w] = [tuple(map(Q, z)) for z in row["laurent"][2:5]]
    if out.keys() != words or noise > mp.mpf("1e-60"):
        raise ValueError("refined undotted scalars incomplete or deeper than eps^-2")
    return out


def null_pair_scalars(weights, digest, words):
    doc = fixture("induced-null-pair-scalar-points.json.gz")["500_GeV"]
    if doc["source_weights_digest"] != digest or doc["scalar_orders"] != list(range(-4, 2)):
        raise ValueError("unexpected null-pair scalar fixture")
    return {
        tuple(r["word"]): r["laurent"]
        for m in ("92", "156")
        for r in doc["sectors"][m]["words"]
        if tuple(r["word"]) in words
    }


def direct_jets(source, delta):
    """Exact native-weight contraction a + c*eps with a scalar change at eps^-2..eps^0."""
    out = [[Q(0), Q(0)] for _ in range(3)]
    for w, ds in delta.items():
        for order, (re, im) in enumerate(source.get(w, ())):
            for index in range(3 - order):
                c, d = ds[index]
                out[order + index][0] += re * c - im * d
                out[order + index][1] += re * d + im * c
    return out


def as_series(rationals):
    return [mp.mpc(0), mp.mpc(0), *(mp.mpc(number(a), number(b)) for a, b in rationals)]


def add(series, inc):
    return [text_pair(mp.mpc(*a) + b) for a, b in zip(series, inc, strict=True)]


def finite_raw(series, mt):
    return physical([text_pair(z) for z in series], mt)[-1]


def undotted(args):
    start = perf_counter()
    mp.mp.dps = 82
    weights, digest = induced_weights()
    words, overlap, _ = select_words(weights, digest)
    w56 = {w for w in words if mask(w) in (85, 149)}
    hist = archived_kernels("500_GeV", weights["chart"], words)
    best = best_scalars(weights, digest, w56)
    delta = {  # best minus archived, exact in the decimal inputs
        w: [tuple(y - Q(x) for x, y in zip(old, new)) for old, new in zip(hist[w], best[w])]
        for w in w56
    }
    scalar_gap = max(
        scaled(mp.mpc(*map(number, b)), mp.mpc(*map(number, map(Q, h))))
        for w in w56
        for b, h in zip(best[w], hist[w])
    )
    packed = gzip.decompress(
        (ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz").read_bytes()
    )
    packet = json.loads(packed)
    spins = decode(packet)
    individual, chart, upper, meta = load_sources()
    _, born, _ = born_projectors(packet["point"], fixture("light-box-born.json"))
    mt = packet["point"]["top_mass_GeV"]
    if chart != weights["chart"] or meta != weights["sources"]:
        raise ValueError("different chart or graph sources")
    ready = perf_counter()
    equations, daughters, _ = chain([*spins, *individual], chart, upper, (223, *SIX, *FIVE))
    seeds = {w for w, _ in equations}
    induced = {tuple(r[0]) for r in weights["four_line_induced"]}
    roots = path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    early = project_native(spins, born, seeds & spins[0].keys())
    columns = start_weights([*spins, early, *individual], seeds, roots)
    initial = set(columns)
    eliminate(columns, equations, seeds | words)
    rows = pack(columns, words, roots)
    reduced = perf_counter()

    # Direct and induced weights are disjoint: elimination starts only from five- to
    # eight-line seeds, so the native four-line coefficients of the 56 words never
    # enter the induced columns; they are integrated once in the direct term.
    native_born = project_native(spins, born, w56)
    sources = [*spins, native_born, *individual]
    direct_words = [sum(w in s for w in w56) for s in sources]
    disjoint = {
        "seed_words": len(seeds),
        "seeds_with_four_lines": sum(w in induced for w in seeds),
        "initialized_columns_outside_seeds": len(initial - seeds),
        "induced_rows_total": len(induced),
        "refined_words_with_direct_native_weight_pair_Born_D0496_D0937": [
            direct_words[0],
            direct_words[16],
            direct_words[17],
            direct_words[18],
        ],
        "refined_words_with_induced_weight": len(w56 & {r[0] for r in rows}),
        "refined_words_in_archived_undotted_labels": len(
            w56
            & {
                tuple(w)
                for m in ("85", "149")
                for w in fixture("undotted-massive-daughters.json")["new_labels_by_mask"][m]
            }
        ),
        "refined_words_with_a_dot": sum(max(w) > 1 for w in w56),
    }
    if (
        disjoint["seeds_with_four_lines"]
        or disjoint["initialized_columns_outside_seeds"]
        or direct_words[:16] != [56] * 16
        or disjoint["refined_words_with_induced_weight"] != 56
        or disjoint["refined_words_in_archived_undotted_labels"] != 56
        or disjoint["refined_words_with_a_dot"]
    ):
        raise ValueError(("direct and induced terms overlap", disjoint))
    # Native higher-sector words of the pair that no selected term integrates.
    high = {w for w in spins[0] if mask(w).bit_count() >= 5}
    t1 = fixture("shared-five-line-T1-physical.json")["points"]["500_GeV"]
    t1_words = {tuple(r["word"]) for r in t1["two_boundary_scalar_integrals"]}
    census = fixture("d0937-d0496-scaleless.json")["sectors"]
    zeros = {s["mask"] for s in census if s["scaleless_reason"]}
    open_words = high - seeds - t1_words
    ledger = {
        "native_words": len(spins[0]),
        "higher_sector_native_words": len(high),
        "in_selected_substitutions": len(high & seeds),
        "native_five_line_T1_words": len(high & t1_words),
        "open": len(open_words),
        "open_in_certified_scaleless_sectors": sum(mask(w) in zeros for w in open_words),
    }
    if ledger["open"] != 6540 or ledger["open_in_certified_scaleless_sectors"] != 690:
        raise ValueError(("open native-word ledger changed", ledger))

    # Induced part: archived reference, refinement and its exact change.
    fresh = {w: v for w, v in hist.items() if w not in overlap}
    archived_parts = decimal_contraction(rows, factors, fresh, 19)
    change_parts = decimal_contraction(rows, factors, delta, 19)
    refined_fresh = {w: (best[w] if w in w56 else v) for w, v in fresh.items()}
    refined_parts = decimal_contraction(rows, factors, refined_fresh, 19)

    def total(parts, i):
        return [mp.mpc(0), mp.mpc(0), *(mp.fsum(parts[m][i][k] for m in MASKS) for k in range(3))]

    stored = fixture("undotted-massive-daughters.json")
    stored_cols = [
        h["induced_increment"] for h in stored["n_l^1_D0937_plus_D0939"]["all_helicity_singlets"]
    ]
    stored_cols += [None] + [stored["individual_H11_singlet_induced_increment"][n] for n in H11]
    induced_old = [total(archived_parts, i) for i in range(19)]
    induced_new = [total(refined_parts, i) for i in range(19)]
    induced_change = [total(change_parts, i) for i in range(19)]
    if any(
        list(map(text_pair, induced_old[i])) != stored_cols[i] for i in range(19) if i != 16
    ) or interference(list(map(text_pair, induced_old[16])), mt) != stored[
        "n_l^1_D0937_plus_D0939"
    ]["Born_induced_increment"]:
        raise ValueError("archived undotted increment not reproduced")
    linear = max(
        scaled(a + c, b)
        for i in range(19)
        for a, b, c in zip(induced_old[i], induced_new[i], induced_change[i])
    )
    by_mask = {
        m: interference([["0", "0"]] * 2 + list(map(text_pair, change_parts[m][16])), mt)
        for m in (85, 149)
    }
    direct_change = [as_series(direct_jets(s, delta)) for s in sources]
    helicity_sum = max(
        scaled(
            change[16][k],
            mp.fsum(mp.mpc(number(u), number(v)) * change[h][k] for h, (u, v) in enumerate(born)),
        )
        for change in (direct_change, induced_change)
        for k in range(5)
    )
    if linear > mp.mpf("1e-70") or helicity_sum > mp.mpf("1e-70"):
        raise ValueError("refinement is not one linear change of the scalar table")
    contracted = perf_counter()

    # Cumulative D0937+D0939 subtotal and isolated chain, archived and refined.
    base = fixture("light-box-all-helicity-projection.json")
    last = fixture("sector149-dotted-born.json")
    archived_chain = fixture("complete-five-to-four-amplitude.json")
    base_ref, stored_ref, last_ref = deepcopy(base), deepcopy(stored), deepcopy(last)
    for h in range(16):
        d4 = base_ref["all_helicity_singlets"][h]["direct_three_four"]["4"]
        d4["laurent"] = add(d4["laurent"], direct_change[h][2:])
        row = stored_ref["n_l^1_D0937_plus_D0939"]["all_helicity_singlets"][h]
        row["induced_increment"] = add(row["induced_increment"], induced_change[h])
        cum = last_ref["n_l^1_helicities"][h]["cumulative"]
        for b in cum:
            cum[b] = add(cum[b], [x + y for x, y in zip(direct_change[h], induced_change[h])])
    d4 = base_ref["born_projected_before_IBP"]["direct_three_four"]["4"]
    d4["laurent"] = add(d4["laurent"], direct_change[16][2:])
    for b, series in last_ref["complex_Born_cumulative"].items():
        last_ref["complex_Born_cumulative"][b] = add(
            series, [x + y for x, y in zip(direct_change[16], induced_change[16])]
        )
    for i, name in enumerate(H11, 17):
        inc = stored_ref["individual_H11_singlet_induced_increment"]
        inc[name] = add(inc[name], induced_change[i])

    def assembled(last_doc, overrides):
        original = chain_assembly.fixture
        chain_assembly.fixture = lambda name: overrides.get(name) or original(name)
        try:
            return chain_assembly.assemble(last_doc)
        finally:
            chain_assembly.fixture = original

    archived = assembled(last, {})
    archived["sector149_signed_sha256"] = archived_chain["sector149_signed_sha256"]
    if json.loads(json.dumps(archived)) != archived_chain:
        raise ValueError("archived isolated chain not reproduced")
    patched = {
        "light-box-all-helicity-projection.json": base_ref,
        "undotted-massive-daughters.json": stored_ref,
    }
    refined = assembled(last_ref, patched)

    def shifted(extra):
        doc = deepcopy(last_ref)
        for b, series in doc["complex_Born_cumulative"].items():
            doc["complex_Born_cumulative"][b] = add(series, extra)
        return doc

    both = [x + y for x, y in zip(direct_change[16], induced_change[16])]
    controls = {}
    for label, doc, over in (
        ("change_added_twice_to_cumulative", shifted(both), patched),
        ("direct_change_missing_from_cumulative", shifted([-x for x in direct_change[16]]), patched),
        ("refined_cumulative_with_archived_pieces", last_ref, {}),
    ):
        try:
            assembled(doc, over)
            controls[label] = "accepted"
        except ValueError as error:
            controls[label] = "rejected: " + str(error)
    if any(v == "accepted" for v in controls.values()):
        raise ValueError(("closure controls not detected", controls))
    assembled_done = perf_counter()

    # Independent H11 control: all 1,502 massive daughters contracted directly from
    # the weight table against the best scalar fixtures, against the sum of pieces.
    table = {}
    for name in ("sector85-scalar-points.json.gz", "sector149-scalar-points.json.gz"):
        for r in fixture(name)["500_GeV"]["words"]:
            table[tuple(r["word"])] = (-4, [mp.mpc(*z) for z in r["laurent"]])
    for w, laurent in null_pair_scalars(weights, digest, induced).items():
        table[w] = (-4, [mp.mpc(*z) for z in laurent])
    massive = [r for r in weights["four_line_induced"] if mask(r[0]) in MASKS]
    if len(massive) != 1502 or {tuple(r[0]) for r in massive} != table.keys():
        raise ValueError("massive daughter scalar coverage")
    eps_factors = weights["epsilon_factors_constant_then_linear"]
    corners = fixture("five-line-dotted-null-pair-scalars.json.gz")["points"]["500_GeV"]["signed"]
    dotted = [
        fixture(n)["H11_singlet_increment"]
        for n in (
            "sector85-dotted-born.json",
            "induced-null-pair-dotted-born.json",
            "sector149-dotted-born.json",
        )
    ]
    h11 = {}
    for k, (flavour, name) in enumerate(zip(weights["flavours"], H11)):
        direct_sum = [
            mp.mpc(*z)
            for z in weighted_jets([[r[0], r[1], r[2 + k]] for r in massive], eps_factors, table)
        ]
        pieces = [
            mp.fsum(mp.mpc(*z) for z in terms)
            for terms in zip(corners[flavour], *(d[name] for d in dotted), strict=True)
        ]
        old = [p + mp.mpc(*z) for p, z in zip(pieces, stored_cols[17 + k])]
        new = [o + c for o, c in zip(old, induced_change[17 + k])]
        h11[name] = {
            "archived_pieces_vs_direct_contraction": mp.nstr(
                max(scaled(a, b) for a, b in zip(old, direct_sum)), 3
            ),
            "refined_pieces_vs_direct_contraction": mp.nstr(
                max(scaled(a, b) for a, b in zip(new, direct_sum)), 3
            ),
            "chain_finite_archived": archived_chain["separate_H11_singlets"][name][-1],
            "chain_finite_refined": refined["separate_H11_singlets"][name][-1],
            "induced_finite_change": text_pair(induced_change[17 + k][-1]),
            "induced_relative_finite_change": mp.nstr(
                abs(induced_change[17 + k][-1])
                / abs(mp.mpc(*archived_chain["separate_H11_singlets"][name][-1])),
                3,
            ),
            "direct_four_line_finite_change": text_pair(direct_change[17 + k][-1]),
        }
        # The archived pieces must fail the same tolerance (negative control).
        if max(scaled(a, b) for a, b in zip(new, direct_sum)) > mp.mpf("1e-34") or max(
            scaled(a, b) for a, b in zip(old, direct_sum)
        ) < mp.mpf("1e-34"):
            raise ValueError("refined H11 pieces do not close on the direct contraction")
    independent_done = perf_counter()

    # Error budget of the finite raw Born interference, GeV^-2.
    def born_finite(doc_series):
        return finite_raw([mp.mpc(*z) for z in doc_series], mt)

    cum_old = {b: born_finite(s) for b, s in last["complex_Born_cumulative"].items()}
    cum_new = {b: born_finite(s) for b, s in last_ref["complex_Born_cumulative"].items()}
    orientation = fixture("sector149-orientation-sensitivity.json")["results"]
    fit = mp.mpf(
        orientation["cumulative_s4"]["Born_orientation_difference"][
            "twice_real_raw_measure_GeV_minus2"
        ][-1]
    )
    # Direct four-line words still evaluated only with the ~21-digit tables.
    tables = fixture("fractional-triangle-four-line-physical.json.gz")["points"]["500_GeV"]
    stale = {tuple(r["word"]): r["laurent"] for r in tables["tensors"]}
    stale = {w: v for w, v in stale.items() if w not in w56}
    stale_born = project_native(spins, born, stale.keys() & spins[0].keys())
    stale_scale = mp.fsum(
        abs(z)
        for z in (
            physical(
                [
                    text_pair(c)
                    for c in as_series(
                        direct_jets(
                            {w: v},
                            {w: [tuple(map(Q, s)) for s in stale[w]]},
                        )
                    )
                ],
                mt,
            )[-1]
            for w, v in stale_born.items()
        )
    )
    budget = {
        "scalar_refinement_induced_chain": mp.nstr(finite_raw(induced_change[16], mt), 6),
        "scalar_refinement_direct_four_line": mp.nstr(finite_raw(direct_change[16], mt), 6),
        "scalar_refinement_cumulative": mp.nstr(cum_new["s4"] - cum_old["s4"], 6),
        "boundary_s4_minus_s0_archived": mp.nstr(cum_old["s4"] - cum_old["s0"], 6),
        "boundary_s4_minus_s0_refined": mp.nstr(cum_new["s4"] - cum_new["s0"], 6),
        "orientation_fit_difference_cumulative_s4": mp.nstr(fit, 6),
        "serialization_38_digits_of_cumulative_finite": mp.nstr(
            abs(cum_new["s4"]) * mp.mpf("5e-38"), 3
        ),
        "unrefined_direct_four_line_words_same_table": len(stale_born),
        "of_which_in_sectors_85_149": sum(mask(w) in (85, 149) for w in stale_born),
        "their_summed_absolute_finite_contribution": mp.nstr(stale_scale, 6),
        "times_largest_measured_relative_scalar_change": mp.nstr(stale_scale * scalar_gap, 3),
    }
    report = {
        "refined_words": {"85": sum(mask(w) == 85 for w in w56), "149": sum(mask(w) == 149 for w in w56)},
        "scalar_sources": {
            "archived": "fractional-triangle-four-line-physical.json.gz (60 working digits, ~21 correct)",
            "refined": ["sector85-scalar-points.json.gz", "sector149-scalar-points.json.gz"],
            "max_scaled_scalar_change_eps^-2..eps^0": mp.nstr(scalar_gap, 3),
        },
        "excluded_92_156_undotted_max_scaled_change": mp.nstr(
            max(
                scaled(mp.mpc(*map(mp.mpf, b)), mp.mpc(*map(mp.mpf, a)))
                for w, laurent in null_pair_scalars(weights, digest, words).items()
                if w not in overlap
                for a, b in zip(hist[w], laurent[2:5])
            ),
            3,
        ),
        "direct_induced_disjointness": disjoint,
        "open_native_word_ledger_D0937_plus_D0939": ledger,
        "archived_reference_reproduced": {
            "undotted_increments_19_columns": True,
            "isolated_chain_fixture": True,
        },
        "induced_change_by_mask_Born": by_mask,
        "change": {
            "induced_Born": interference(list(map(text_pair, induced_change[16])), mt),
            "direct_four_line_Born": interference(list(map(text_pair, direct_change[16])), mt),
            "largest_induced_singlet_finite_change_16_helicities": mp.nstr(
                max(abs(c[-1]) for c in induced_change[:16]), 6
            ),
            "largest_direct_singlet_finite_change_16_helicities": mp.nstr(
                max(abs(c[-1]) for c in direct_change[:16]), 6
            ),
            "max_scaled_linearity_archived_plus_change_vs_refined": mp.nstr(linear, 3),
            "max_scaled_helicity_sum_vs_Born_change": mp.nstr(helicity_sum, 3),
        },
        "cumulative_D0937_plus_D0939_Born": {
            "archived": last["n_l^1_Born_cumulative"],
            "refined": {
                b: interference(s, mt) for b, s in last_ref["complex_Born_cumulative"].items()
            },
        },
        "isolated_chain_Born": {
            "archived": archived_chain["n_l^1_D0937_plus_D0939"]["Born"],
            "refined": refined["n_l^1_D0937_plus_D0939"]["Born"],
        },
        "refined_chain_closure_against_refined_cumulative": refined[
            "largest_scaled_reassembled_cumulative_difference"
        ],
        "closure_negative_controls": controls,
        "independent_H11_all_1502_massive_daughters": h11,
        "finite_raw_Born_error_budget_GeV_minus2": budget,
        "timing_seconds": {
            "read_and_prepare": ready - start,
            "common_equations_and_elimination": reduced - ready,
            "exact_contractions_and_checks": contracted - reduced,
            "assemble_archived_refined_and_controls": assembled_done - contracted,
            "independent_H11_1502_words": independent_done - assembled_done,
            "total": perf_counter() - start,
        },
    }
    args.output.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report["timing_seconds"]), flush=True)


def receipt(args):
    doc = {
        "schema": "pp-tth-sector149-audit-refinements-v1",
        "scope": "Endpoint-stable Euler periods of sector 149 and the 56 undotted sector-85/149 scalars refined once in the bare 500 GeV D0937+D0939 n_l^1 Born and both H11 projections. Archived fixtures are unchanged.",
        "module_sha256": {
            p: hashlib.sha256((Path(__file__).parent / p).read_bytes()).hexdigest()
            for p in ("sector149_appell.py", "check_sector149_refinements.py")
        },
        "endpoints": json.loads(args.endpoints.read_bytes()),
        "undotted_refinement": json.loads(args.undotted.read_bytes()),
    }
    if args.replay:
        r = json.loads(args.replay.read_bytes())
        doc["production_replay_with_final_verifier"] = {
            "logical_sha256": r["logical_sha256"],
            "verifier_sha256": hashlib.sha256(
                (Path(__file__).parent / "verify_sector149_daughters.py").read_bytes()
            ).hexdigest(),
            "independent_comparisons": {
                n: {k: v["comparison"][k] for k in ("comparisons", "max_scaled_difference", "passed")}
                for n, v in r["independent_validation"].items()
            },
            "seconds": {
                "three_points": r["three_point_wall_seconds"],
                "signed": r["signed_process_seconds"],
                "compare_three_tables": sum(
                    v["compare_process_seconds"] for v in r["independent_validation"].values()
                ),
                "end_to_end_driver": r["end_to_end_driver_seconds"],
            },
        }
    args.output.write_text(json.dumps(doc, indent=1) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("endpoints")
    e.add_argument("output", type=Path)
    e.add_argument("--digits", type=int, default=40)
    e.add_argument("--workers", type=int, default=8)
    u = sub.add_parser("undotted")
    u.add_argument("output", type=Path)
    r = sub.add_parser("receipt")
    r.add_argument("output", type=Path)
    r.add_argument("--endpoints", type=Path, required=True)
    r.add_argument("--undotted", type=Path, required=True)
    r.add_argument("--replay", type=Path)
    args = p.parse_args()
    {"endpoints": endpoints, "undotted": undotted, "receipt": receipt}[args.cmd](args)


if __name__ == "__main__":
    main()
