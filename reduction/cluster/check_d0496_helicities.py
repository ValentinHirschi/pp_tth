"""Fast independent and negative checks of the D0496 all-helicity release.

Reads the packed numerator and the signed result written by project_d0496_helicities.py and checks:

sign       The physical phase -i/[(16 pi^2)^2 mt], the projector conj(B) G m and the exp(2 gamma_E eps)
           expansion are recomputed here without the release code, from the sixteen stored singlet
           series. Three wrong conventions (light-box colour, B instead of conj(B), +i phase) are
           evaluated to show that each moves the result far outside the tolerance.
colour     Both colour directions are re-derived from the graph records in the packet. The D0937
           control must give (-6,-6,1). The D0496 tensor must not fit the light-box direction.
           The projector is compared with 4 conj(B1+B2) read directly from the Born fixture.
symmetry   Beam (Bose) exchange of both graph colour tensors, symmetry of the colour Gram matrix,
           identical support of all sixteen helicities.
overlap    The 204 direct four-line words that are also five-to-four daughters are recounted. They
           must not be IBP seeds, so their induced weights come only from the substitutions. Their
           direct contribution is integrated separately; the remainder must add up to the stored
           direct four-line value. This contribution is the size of a dropped or double-counted overlap.
poles      Route A alone is reduced again. For every induced massive group the epsilon^-5 and deeper
           coefficients are summed per label and in total; the total must cancel.
coverage   With route A alone, the pivots that are eliminated with a nonzero weight are recorded
           independently and the open words of their rows are recounted; the result must equal the
           stored coverage. The light pair D0937+D0939 (all-helicity packet) is counted with the same
           definitions. Mutations: counting every loaded row, or the overlap without its scaleless
           words, must change the counts.
fit        The unconstrained-minus-constrained fit shift c(eps+1)(eps+2) is rebuilt here from the
           stored singlet series of the (2c,3c) and c columns and the phase above. Mutations: dropping
           c eps^2 (the earlier probe), flipping its sign, or moving it by one order instead of two
           must each change the stored full shift.
"""

import argparse
import gzip
import json
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402
from check_light_box_daughter_fits import scalar_groups  # noqa: E402
from d0496_colour import (  # noqa: E402
    GRAM,
    beam_exchange_asymmetry,
    colour_direction,
    graph_tensor,
    ordered_basis,
)
from dotted_null_pair_scalars import weight_parts  # noqa: E402
from evaluate_massless_five_line import laurent  # noqa: E402
from light_box_direct import direct_contributions, fixture, low_sector_kernels  # noqa: E402
from project_d0496_helicities import CONTROL_ID, GRAPH_ID, decode, open_coverage  # noqa: E402
from project_light_box_helicities import decode as decode_pair  # noqa: E402
from project_light_box_helicities import project_native  # noqa: E402
from project_light_box_pair import ORDERS  # noqa: E402
from reduce_shared_triangle_chain import ZERO as POLY_ZERO  # noqa: E402
from reduce_shared_triangle_chain import eliminate, pack, start_weights  # noqa: E402
from shared_nonplanar_requests import mask  # noqa: E402
from shared_triangle_chain import FIVE, SIX, chain, load_sources, path_denominator  # noqa: E402
from sunset_integrals import number  # noqa: E402

GROUPS = ("undotted_110", "sector_85", "sector_92", "sector_156", "sector_149")
PAIR = Path(__file__).resolve().parents[2] / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"


class Fired(dict):
    """Weights dict that remembers which IBP pivots are popped with a nonzero weight."""

    fired: set

    def pop(self, key, default=None):
        value = super().pop(key, default)
        if value is not None and any(v != POLY_ZERO for v in value):
            self.fired.add(key)
        return value


def fired_weights(weights):
    out = Fired(weights)
    out.fired = set()
    return out


def physical(series, mt, phase=-1):
    """2 Re[phase i / ((16 pi^2)^2 mt) * z] for each order, and the exp(2 gamma_E eps) finite part."""
    factor = mp.mpc(0, phase) / ((16 * mp.pi**2) ** 2 * mt)
    raw = [2 * mp.re(factor * z) for z in series]
    # exp(2 gamma_E eps) = sum_k (2 gamma_E)^k eps^k / k!, multiplied onto orders -4..0.
    finite = mp.fsum(
        c * (2 * mp.euler) ** (-n) / mp.factorial(-n) for c, n in zip(raw, ORDERS, strict=True)
    )
    return raw, finite


def series(text_pairs):
    return [mp.mpc(*z) for z in text_pairs]


def run(packet_path, result_path):
    mp.mp.dps = 82
    times = {}
    t = perf_counter()
    packet = json.loads(gzip.decompress(packet_path.read_bytes()))
    result = json.loads(result_path.read_bytes())
    sources = decode(packet)
    mt = packet["point"]["top_mass_GeV"]
    born = fixture("light-box-born.json")
    if born["point"] != packet["point"]:
        raise ValueError("Born and loop events differ")
    times["read"] = perf_counter() - t

    # ---------------------------------------------------------------- colour and symmetry
    t = perf_counter()
    graphs = {k: v["native_graph"] for k, v in packet["colour_graphs"].items()}
    d0496 = colour_direction(graphs[GRAPH_ID], reference=2)
    control = colour_direction(graphs[CONTROL_ID], reference=2)
    if d0496["multipliers"] != [0, 0, 1] or control["multipliers"] != [-6, -6, 1]:
        raise ValueError("colour directions differ from (0,0,1) and the D0937 control (-6,-6,1)")
    tensor = graph_tensor(graphs[GRAPH_ID]).ravel()
    light = sum(float(m) * b for m, b in zip((-6, -6, 1), ordered_basis(), strict=True)).ravel()
    fit = np.vdot(light, tensor) / np.vdot(light, light)
    light_box_residual = float(abs(tensor - fit * light).max() / abs(tensor).max())
    if light_box_residual < 0.1:
        raise ValueError("negative control failed: D0496 colour fits the light-box direction")
    direct_projector_gap = Q(0)
    for row, (u, v) in zip(born["helicities"], packet["reference_projectors_conj_B_G_m"], strict=True):
        # The ordered tree has no delta^ab component: (B1, B2, 0).
        b1, b2 = ((Q(z["re"]), Q(z["im"])) for z in row["ordered"])
        expected = (4 * (b1[0] + b2[0]), -4 * (b1[1] + b2[1]))
        direct_projector_gap = max(direct_projector_gap, abs(Q(u) - expected[0]), abs(Q(v) - expected[1]))
    if direct_projector_gap:
        raise ValueError("projector differs from 4 conj(B1 + B2)")
    gram_symmetric = all(GRAM[i][j] == GRAM[j][i] for i in range(3) for j in range(3))
    support = {frozenset(s) for s in sources[:16]}
    symmetry = {
        "beam_exchange_asymmetry_D0496_colour_tensor": beam_exchange_asymmetry(graphs[GRAPH_ID]),
        "beam_exchange_asymmetry_D0937_colour_tensor": beam_exchange_asymmetry(graphs[CONTROL_ID]),
        "colour_Gram_symmetric_exact": gram_symmetric,
        "distinct_helicity_supports": len(support),
        "helicity_support_words": len(next(iter(support))),
    }
    if (
        max(symmetry["beam_exchange_asymmetry_D0496_colour_tensor"], symmetry["beam_exchange_asymmetry_D0937_colour_tensor"]) > 1e-14
        or not gram_symmetric
        or len(support) != 1
    ):
        raise ValueError(f"symmetry check failed: {symmetry}")
    colour = {
        "D0496_multipliers": [str(x) for x in d0496["multipliers"]],
        "D0937_control_multipliers": [str(x) for x in control["multipliers"]],
        "D0496_tensor_relative_residual_on_light_box_direction": light_box_residual,
        "projector_minus_4_conj_B1_plus_B2_exact_max": str(direct_projector_gap),
    }
    times["colour_and_symmetry"] = perf_counter() - t

    # ---------------------------------------------------------------- sign and phase
    t = perf_counter()
    singlets = [series(h["singlet_cumulative_s4"]) for h in result["all_helicities"]]
    proj = [mp.mpc(number(u), number(v)) for u, v in packet["reference_projectors_conj_B_G_m"]]
    summed = [mp.fsum(p * s[n] for p, s in zip(proj, singlets, strict=True)) for n in range(5)]
    raw, finite = physical(summed, mt)
    stored = result["born_interference"]["route_A_project_before_IBP"]["cumulative_s4"]
    stored_raw = [mp.mpf(x) for x in stored["twice_real_raw_measure_GeV_minus2"]]
    stored_finite = mp.mpf(stored["finite_with_exp_2gammaE_epsilon_GeV_minus2"])
    sign_gap = max(
        max(abs(a - b) for a, b in zip(raw, stored_raw, strict=True)), abs(finite - stored_finite)
    )
    per_helicity_sum = mp.fsum(
        mp.mpf(h["born_interference_cumulative_s4"]["twice_real_raw_measure_GeV_minus2"][-1])
        for h in result["all_helicities"]
    )
    if sign_gap > mp.mpf("1e-30") or abs(per_helicity_sum - stored_raw[-1]) > mp.mpf("1e-30"):
        raise ValueError("independent sign/phase recomputation disagrees with route A")
    wrong = {}
    lightbox = [-6 * p for p in proj]
    for name, weights, phase in (
        ("light_box_colour_(-6,-6,1)", lightbox, -1),
        ("B_instead_of_conj_B", [mp.conj(p) for p in proj], -1),
        ("phase_plus_i", proj, +1),
    ):
        s = [mp.fsum(p * x[n] for p, x in zip(weights, singlets, strict=True)) for n in range(5)]
        r, f = physical(s, mt, phase)
        wrong[name] = {
            "finite_raw_GeV_minus2": mp.nstr(r[-1], 15),
            "finite_exp_GeV_minus2": mp.nstr(f, 15),
            "shift_of_finite_raw_GeV_minus2": mp.nstr(r[-1] - stored_raw[-1], 6),
        }
        if abs(r[-1] - stored_raw[-1]) < mp.mpf("1e-6"):
            raise ValueError(f"negative control {name} is not distinguished")
    sign = {
        "independent_raw_and_exp_recomputation_max_abs_gap_GeV_minus2": mp.nstr(sign_gap, 6),
        "sum_of_stored_per_helicity_finite_minus_total": mp.nstr(per_helicity_sum - stored_raw[-1], 6),
        "finite_raw_GeV_minus2": mp.nstr(raw[-1], 15),
        "finite_exp_GeV_minus2": mp.nstr(finite, 15),
        "wrong_conventions": wrong,
    }
    times["sign_and_phase"] = perf_counter() - t

    # ---------------------------------------------------------------- overlap and deeper poles
    t = perf_counter()
    projectors = [(Q(u), Q(v)) for u, v in packet["reference_projectors_conj_B_G_m"]]
    route_a = project_native(sources[:16], projectors, set().union(*sources[:16]))
    _, chart, upper, _ = load_sources((("d0496", "n_l^0"),))
    equations, daughters, _ = chain([route_a], chart, upper, (223, *SIX, *FIVE))
    roots = path_denominator(equations)
    seeds = {w for w, _ in equations}
    t1 = fixture("shared-five-line-T1-physical.json")["points"]["500_GeV"]
    t1_words = {tuple(r["word"]) for r in t1["two_boundary_scalar_integrals"]}
    four = set.union(*(daughters[m] for m in FIVE))
    zeros, kernels = low_sector_kernels(chart)
    direct4 = {w for w in route_a if mask(w).bit_count() == 4}
    overlap = direct4 & four
    if overlap & (seeds | t1_words):
        raise ValueError("an overlap word is an IBP seed and would carry its native weight twice")
    weights = fired_weights(start_weights([route_a], seeds | t1_words, roots))
    if any(w in weights for w in overlap):
        raise ValueError("an overlap word has a starting IBP weight")
    eliminate(weights, equations, seeds | four | t1_words)
    induced_nonzero = sum(1 for w in overlap if any(weights.get(w, ())))
    part = {
        "overlap": direct_contributions({w: route_a[w] for w in overlap}, zeros, kernels)[4],
        "rest": direct_contributions({w: route_a[w] for w in direct4 - overlap}, zeros, kernels)[4],
    }
    stored_direct = series(result["singlet_by_column_full"][16]["direct_four_line"]["laurent"])
    pad = [mp.mpc(0)] * 2
    split_gap = max(
        abs(mp.mpc(*a) + mp.mpc(*b) - c)
        for a, b, c in zip(part["overlap"]["laurent"], part["rest"]["laurent"], stored_direct, strict=True)
    )
    if split_gap > mp.mpf("1e-30") * max(1, *map(abs, stored_direct)):
        raise ValueError("direct four-line split does not add up to the stored value")
    overlap_raw, overlap_exp = physical(pad + series(part["overlap"]["laurent"]), mt)
    overlap_doc = {
        "direct_four_line_words": len(direct4),
        "of_which_scaleless_sector": sum(1 for w in direct4 if mask(w) in zeros),
        "five_to_four_daughters": len(four),
        "overlap_words": len(overlap),
        "overlap_by_sector_mask": {
            str(m): n for m, n in sorted(Counter(mask(w) for w in overlap).items())
        },
        "overlap_words_that_are_IBP_seeds_or_T1": 0,
        "overlap_words_with_nonzero_induced_route_A_weight": induced_nonzero,
        "direct_split_overlap_plus_rest_minus_stored_max_abs": mp.nstr(split_gap, 6),
        "route_A_direct_contribution_of_overlap_words": {
            "integrated": part["overlap"]["integrated"],
            "scaleless": part["overlap"]["scaleless"],
            "raw_GeV_minus2_orders_-4..0": [mp.nstr(x, 15) for x in overlap_raw],
            "finite_exp_GeV_minus2": mp.nstr(overlap_exp, 15),
            "meaning": "shift of the total if these direct terms were dropped (minus) or counted twice (plus)",
        },
    }
    if len(overlap) != 204:
        raise ValueError(f"expected 204 overlap words, found {len(overlap)}")
    times["overlap_recount_and_route_A_reduction"] = perf_counter() - t

    t = perf_counter()
    groups = scalar_groups(chart, True)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    present = {w for g in groups.values() for w in g if w in weights}
    packed = pack(weights, present, roots)
    poles = {}
    for name, table in groups.items():
        total, largest, deepest = {}, mp.mpf(0), 0
        for row in packed:
            word = tuple(row[0])
            if word not in table:
                continue
            first, scalar = table[word]
            re, im = [laurent(p, d, -first) for p, d in weight_parts(row, factors)]
            for j, z in enumerate(scalar, first):
                for k in re.keys() | im.keys():
                    if j + k < ORDERS[0]:
                        term = mp.mpc(number(re.get(k, 0)), number(im.get(k, 0))) * z
                        total[j + k] = total.get(j + k, 0) + term
                        largest = max(largest, abs(term))
                        deepest = min(deepest, j + k)
        scale = max(1, *(abs(mp.mpc(*z)) for z in result["singlet_by_column_full"][16][name]))
        residue = max((abs(v) for v in total.values()), default=mp.mpf(0))
        poles[name] = {
            "labels": len(table),
            "deepest_order_reached_by_single_terms": deepest,
            "largest_single_term_below_epsilon^-4": mp.nstr(largest, 6),
            "summed_below_epsilon^-4_max_abs": mp.nstr(residue, 6),
            "summed_relative_to_largest_order_-4..0_coefficient": mp.nstr(residue / scale, 6),
        }
        if residue > mp.mpf("1e-45") * scale:
            raise ValueError(f"{name}: poles below epsilon^-4 do not cancel")
    lengths = {
        k: len(v["laurent"] if isinstance(v, dict) else v)
        for k, v in result["singlet_by_column_full"][16].items()
    }
    poles["stored_series_lengths"] = lengths
    if any(n != (3 if k.startswith("direct") else 5) for k, n in lengths.items()):
        raise ValueError("unexpected Laurent depth in the stored result")
    times["deeper_poles"] = perf_counter() - t

    # ---------------------------------------------------------------- coverage recount and pair
    t = perf_counter()
    stored_cov = result["coverage"]
    retained = seeds | four | t1_words
    lines = lambda w: mask(w).bit_count()  # noqa: E731
    upper_seeds = {w for w, _ in upper}
    fired = weights.fired
    by_lines = lambda ws: dict(sorted(Counter(str(lines(w)) for w in ws).items()))  # noqa: E731
    live = lambda ws: {w for w in ws if mask(w) not in zeros}  # noqa: E731
    gen = live({k for w, row in equations if w in fired for k in row if k not in retained})
    possible = live({k for _, row in equations for k in row if k not in retained})
    native_open = live({w for w in route_a if lines(w) >= 5 and w not in retained})
    recount = {
        "upper_equations_fired_route_A_only": len(fired & upper_seeds),
        "generated_open_by_line_count": by_lines(gen),
        "open_native_excluding_scaleless_by_line_count": by_lines(native_open),
        "union_total": len(native_open | gen),
        "overlap_integrated_non_scaleless": len(live(overlap)),
    }
    expected = {
        "upper_equations_fired_route_A_only": stored_cov["upper_equations"]["fired_with_nonzero_weight"],
        "generated_open_by_line_count": stored_cov["open_integrals_generated_by_fired_substitutions"][
            "excluding_scaleless_sectors"
        ]["by_line_count"],
        "open_native_excluding_scaleless_by_line_count": stored_cov["open_native_higher_sector_words"][
            "excluding_scaleless_sectors"
        ]["by_line_count"],
        "union_total": stored_cov["open_native_or_generated_union"]["total"],
        "overlap_integrated_non_scaleless": stored_cov[
            "direct_four_line_words_that_are_also_induced_daughters"
        ]["integrated_non_scaleless"],
    }
    if recount != expected:
        raise ValueError(f"coverage recount differs: {recount} vs {expected}")
    mutations = {
        "count_rows_of_all_loaded_equations_seven_line": by_lines(possible).get("7", 0),
        "overlap_without_removing_scaleless": len(overlap),
    }
    if (
        mutations["count_rows_of_all_loaded_equations_seven_line"] == recount["generated_open_by_line_count"].get("7")
        or mutations["overlap_without_removing_scaleless"] == recount["overlap_integrated_non_scaleless"]
    ):
        raise ValueError("a coverage mutation is not detected")
    # Light pair: summed D0937+D0939 numerator of all 16 helicities, identical definitions.
    pair = decode_pair(json.loads(gzip.decompress(PAIR.read_bytes())))
    p_equations, p_daughters, _ = chain(pair, chart, upper, (223, *SIX, *FIVE))
    p_roots = path_denominator(p_equations)
    p_seeds = {w for w, _ in p_equations}
    p_four = set.union(*(p_daughters[m] for m in FIVE))
    p_weights = fired_weights(start_weights(pair, p_seeds | t1_words, p_roots))
    eliminate(p_weights, p_equations, p_seeds | p_four | t1_words)
    p_native = set().union(*pair)
    pair_doc = {
        "native_words_union_support": len(p_native),
        **open_coverage(
            p_native, p_equations, p_weights.fired, p_seeds | p_four | t1_words, zeros,
            {w for w, _ in upper},
        ),
    }
    pair_doc["direct_four_line_words_that_are_also_induced_daughters"] = {
        "total": len({w for w in p_native if lines(w) == 4} & p_four),
        "integrated_non_scaleless": len(live({w for w in p_native if lines(w) == 4} & p_four)),
    }
    coverage = {
        "D0496_recount_with_route_A_firing": recount,
        "mutations_detected": mutations,
        "light_pair_D0937_D0939_same_definitions": pair_doc,
        "pair_minus_D0496_open_native_excluding_scaleless": pair_doc[
            "open_native_higher_sector_words"
        ]["excluding_scaleless_sectors"]["total"]
        - len(native_open),
    }
    times["coverage_recount_and_light_pair"] = perf_counter() - t

    # ---------------------------------------------------------------- fit sensitivity
    t = perf_counter()
    cols = result["singlet_by_column_full"]
    fit_doc = result["fit_sensitivity_unconstrained_minus_constrained"]
    lin = series(cols[19]["cumulative_s4"])
    quad = series(cols[20]["cumulative_s4"])
    zero = mp.mpc(0)

    def moved(x, k):
        return [zero] * k + x[: len(x) - k]

    variants = {
        "full_2c_plus_3c_eps_plus_c_eps^2": [a + b for a, b in zip(lin, moved(quad, 2), strict=True)],
        "mutation_omit_c_eps^2": lin,
        "mutation_minus_c_eps^2": [a - b for a, b in zip(lin, moved(quad, 2), strict=True)],
        "mutation_c_eps^1": [a + b for a, b in zip(lin, moved(quad, 1), strict=True)],
    }
    fit = {}
    stored_full = fit_doc["full_2c_plus_3c_eps_plus_c_eps^2"]["cumulative_s4"]
    ref_raw = [mp.mpf(x) for x in stored_full["twice_real_raw_measure_GeV_minus2"]]
    ref_exp = mp.mpf(stored_full["finite_with_exp_2gammaE_epsilon_GeV_minus2"])
    for name, z in variants.items():
        r, f = physical(z, mt)
        gap = max(max(abs(a - b) for a, b in zip(r, ref_raw, strict=True)), abs(f - ref_exp))
        fit[name] = {
            "finite_raw_GeV_minus2": mp.nstr(r[-1], 8),
            "finite_exp_GeV_minus2": mp.nstr(f, 8),
            "max_abs_gap_to_stored_full_GeV_minus2": mp.nstr(gap, 6),
        }
        if (gap > mp.mpf("1e-30")) != name.startswith("mutation"):
            raise ValueError(f"fit sensitivity {name}: gap {gap}")
    central = mp.mpf(stored_raw[-1])
    fit["full_relative_to_central_raw_finite"] = mp.nstr(mp.mpf(fit["full_2c_plus_3c_eps_plus_c_eps^2"]["finite_raw_GeV_minus2"]) / central, 6)
    times["fit_sensitivity"] = perf_counter() - t
    return {
        "coverage": coverage,
        "fit_sensitivity": fit,
        "colour": colour,
        "symmetry": symmetry,
        "sign_and_phase": sign,
        "overlap_204": overlap_doc,
        "deeper_poles_route_A": poles,
        "seconds": times,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("packet", type=Path, help="packed D0496 all-helicity numerator (.json.gz)")
    p.add_argument("result", type=Path, help="signed result from project_d0496_helicities.py")
    a = p.parse_args()
    start = perf_counter()
    out = run(a.packet.resolve(), a.result.resolve())
    out["seconds"]["total_in_process"] = perf_counter() - start
    print(json.dumps(out, indent=1))
