"""Compare polarized sheets, mass conventions and lower subspace with the independent audit."""

from fractions import Fraction as Q

import mpmath as mp
from cut245 import parent
from physical245 import BOUNDARIES, ROWS, linear, physical, source_classes

s95 = parent.s95


def close(actual, reference, relative):
    a, b = mp.mpf(actual), mp.mpf(reference)
    if abs(a - b) > max(mp.mpf("1e-68"), abs(b) * mp.mpf(relative)):
        raise ValueError(f"Independent numerical check differs: {a} vs {b}")


def finite_shift(varied, central):
    return {
        b: {
            "raw": s95.digits(
                mp.mpf(varied[b]["raw"][-1]) - mp.mpf(central[b]["raw"][-1])
            ),
            "exp": s95.digits(
                mp.mpf(varied[b]["finite_with_exp"])
                - mp.mpf(central[b]["finite_with_exp"])
            ),
        }
        for b in BOUNDARIES
    }


def conventions(weights, roots, masters, central, spins, factors, bank, review):
    """Conjugate the raw integrals, with the odd root conjugated along with the T1 transport."""
    h, s, *_ = map(Q, bank["native_event"]["coordinates"])
    decimal = Q(1733, 10)
    binary = Q.from_float(173.3)
    if decimal == binary or h != Q.from_float(125**2 / 173.3**2) or s != 16 * h:
        raise ValueError("Different binary64 kinematic chart or mass normalization")
    backwards_roots = {r: mp.conj(roots[r]) for r in ROWS}
    backwards_masters = {
        r: [(mp.conj(a), mp.conj(b), da, db) for a, b, da, db in masters[r]]
        for r in ROWS
    }
    audited = review["kinematics_mu_roots_poles"]["signed_shifts_wrong_conventions"]
    mass = {
        "decimal_GeV": str(decimal),
        "binary64_GeV": str(binary),
        "fixed_chart_mH_GeV_using_decimal_mass": s95.digits(
            s95.real(decimal) * mp.sqrt(s95.real(h))
        ),
        "fixed_chart_sqrt_s_GeV_using_decimal_mass": s95.digits(
            s95.real(decimal) * mp.sqrt(s95.real(s))
        ),
    }
    sheet = {}
    for f, by_class in central.items():
        label = f.replace("n_l", "n_l^")
        mass[f] = {}
        sheet[f] = {}
        for cl, w in source_classes(weights, f, 16).items():
            nom = by_class[cl]["T1_85_plus_86"]
            changed = physical(w, roots, masters, mass=binary)
            delta = finite_shift(changed, nom)
            mass[f][cl] = {"binary64": changed, "binary64_minus_decimal": delta}
            opposite = physical(w, backwards_roots, backwards_masters)
            sheet[f][cl] = finite_shift(opposite, nom)
        for kind, actual in (("raw", "shift_raw0"), ("exp", "shift_exp0")):
            close(
                mass[f]["total"]["binary64_minus_decimal"]["s4"][kind],
                audited["binary64_mt_173.3"][label][actual],
                "7e-9",
            )
            close(
                sheet[f]["total"]["s4"][kind],
                audited["wrong_i0_conj_T1_and_sqrtD5"][label][actual],
                "7e-9",
            )
        polar = review["ibp_holdout_allspin"]["signed_all_spin_16_helicities"][label]
        shifted = []
        for i, (proj, expected) in enumerate(
            zip(factors[f], polar["per_helicity_total"], strict=True)
        ):
            central_h = spins[f][i]["classes"]["total"]["projected_Born"]
            w = linear([(proj, 0, source_classes(weights, f, i)["total"])])
            changed = physical(w, backwards_roots, backwards_masters)
            delta = finite_shift(changed, central_h)
            if i != expected["h"]:
                raise ValueError("Independent helicity labels differ")
            close(central_h["s4"]["raw"][-2], expected["born_s4_eps_m1"], "6e-13")
            close(central_h["s4"]["raw"][-1], expected["born_s4_eps_0"], "6e-13")
            close(central_h["s4"]["finite_with_exp"], expected["born_s4_exp0"], "6e-13")
            close(delta["s4"]["raw"], expected["wrong_i0_conj_shift_eps0"], "6e-9")
            shifted.append(delta)
        sheet[f]["total_per_helicity"] = shifted
        highest = max(abs(mp.mpf(z["s4"]["raw"])) for z in shifted)
        close(highest, polar["max_single_helicity_wrong_i0_shift_eps0"], "6e-6")
    return {"normalization_mass": mass, "opposite_raw_i0_minus_physical": sheet}


def lower_overlaps(row_sectors, route, primary, alternate, review):
    """Use the 111-row sector map, including the strict three- and four-line subtrees."""

    def rows_below(sector):
        return {
            i for i, s in enumerate(row_sectors, 1) if s & sector == s and s != sector
        }

    lower = rows_below(215)
    bank1 = {r["published_row"] for r in primary["canonical"]}
    bank2 = {r["published_row"] for r in alternate["canonical"]}
    if len(lower) != 24 or not lower | {1, 4} <= bank1 & bank2:
        raise ValueError("A reachable lower T1 master is missing from a transport bank")
    five = sorted(r for r in lower if row_sectors[r - 1].bit_count() == 5)
    deep = sorted(lower - set(five))
    ref = review["lower_overlaps_spins"]["T1_215_lower_tree_and_banks"]
    if five != ref["five_line_master_rows"] or deep != ref["below_5line_master_rows"]:
        raise ValueError("Traced lower bank differs from independent review")
    refs = review["lower_overlaps_spins"]["common_lower_sectors_and_masters"]
    shared = {}
    for child in (215, 231, 246, 183, 119):
        sector = route["sectors"][str(child)]["T1_sector"]
        common = sorted(lower & rows_below(sector))
        if common != refs[f"mask{child}_T1_{sector}"]["shared_T1_master_rows"]:
            raise ValueError(
                "Two parent daughter subtrees have a different lower intersection"
            )
        shared[str(child)] = common
    r254 = refs["vs_sector254_28_rows"]
    common_254 = sorted(lower & set(r254["sector254_T1_rows"]))
    if common_254 != r254["shared_with_245_strict_subsector_tree"]:
        raise ValueError("The 254 release lower intersection differs")
    return {
        "five_line_rows": five,
        "below_five_line_rows": deep,
        "shifted_sunsets_if_reached": [1, 4],
        "shared_247_daughter_rows": shared,
        "shared_with_254_fixed_bank": common_254,
    }
