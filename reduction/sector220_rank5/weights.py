"""Construct the signed weights and audit their independent word supports."""

import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from unittest.mock import patch

from common import CLUSTER, CORNERS, ROOT, read, require
from h11 import parts
from physics import kernels_for_graphs

sys.path.append(str(CLUSTER))
import sector94_158_weights as base
from project_light_box_helicities import decode as decode_light
from project_light_box_helicities import project_native
from reduce_shared_triangle_chain import eliminate, pack, start_weights
from shared_nonplanar_requests import mask
from shared_triangle_chain import SIX, chain, load_sources, path_denominator

COLUMNS = tuple(base.COLUMNS)
AUX = (
    "D0939_minus_D0937",
    "D0496_cartesian",
    "D0496_vanishing_colour",
    "D0496_packed",
    "D0496_cprime",
)


def weights36():
    with patch.multiple(base, MASKS=(220,), CORNERS={220: CORNERS}):
        return {"schema": "ttH-sector220-weights36-v1", **base.encode(base.build())}


def degree(w):
    return (sum(max(0, i - 1) for i in w), -sum(min(0, i) for i in w))


def accepted(w):
    dots, rank = degree(w)
    return dots <= 2 and rank <= 5


def support(weights, targets):
    all_rows = {tuple(r[0]): r for r in weights["rows"]}
    native = {tuple(r[0]): r for r in weights["direct_rows"]}
    chain_set = set(map(tuple, weights["daughters"]))
    only = set(map(tuple, weights["direct_only"]))
    corners = set(CORNERS)
    new = targets - corners
    require(
        len(all_rows) == len(weights["rows"]) == 580
        and all(mask(w) == 220 for w in all_rows),
        "mask census",
    )
    require(
        chain_set | native.keys() == set(all_rows)
        and only == native.keys() - chain_set,
        "inclusive union",
    )
    require(
        (len(chain_set), len(native), len(only), len(chain_set & native.keys()))
        == (542, 84, 38, 46),
        "native/induced census",
    )
    require(
        targets == {w for w in all_rows if accepted(w)} and len(targets) == 520,
        "rank or dot class",
    )
    require(
        (len(targets & chain_set), len(new & chain_set), len(new & only))
        == (482, 480, 38),
        "paid corners",
    )
    require(
        corners <= chain_set and corners & native.keys() == {CORNERS[0]},
        "native corner anchor",
    )
    require(
        {degree(w)[1] for w in set(all_rows) - targets} == {6}
        and native.keys() <= targets,
        "rank-six split",
    )

    old = read(ROOT / "reduction/fixtures/two-loop-gg-sector87-ledger.json")[
        "open_after_labels_by_mask"
    ]["220"]
    enc = [",".join(map(str, w)) for w in sorted(chain_set - corners)]
    ledger = read(ROOT / "reduction/fixtures/two-loop-gg-sector151-ledger.json")
    if (
        enc != old
        or hashlib.sha256(json.dumps(enc).encode()).hexdigest()
        != ledger["open_after_213_87_151_94_158_labels_sha256"]
        or len(enc) != 540
    ):
        raise ValueError("the historical 540-word open set differs")

    def nz(row, columns):
        return any(any(poly) for c in columns for _, poly in row[2 + c])

    result = {}
    for c, nl, helicities in [(16, "light", range(16)), (33, "zero", range(17, 33))]:
        born = {w for w, r in all_rows.items() if nz(r, [c])}
        spins = {w for w, r in all_rows.items() if nz(r, helicities)}
        direct = {w for w, r in native.items() if nz(r, helicities)}
        require(born == spins, "Born and helicity word support differ")
        result[nl] = {
            "total": len(spins),
            "rank_le_5": len(spins & targets),
            "new": len(spins & new),
            "direct_on_induced_labels": len(direct & chain_set),
            "direct_on_exclusive_labels": len(direct & only),
            "zero_words": sorted(set(all_rows) - spins),
        }
    require(
        (result["light"]["new"], result["zero"]["new"]) == (515, 518),
        "two-flavour distinct support",
    )
    return {
        "union": len(all_rows),
        "induced": len(chain_set),
        "native": len(native),
        "native_exclusive": len(only),
        "both": len(chain_set & native.keys()),
        "rank_le_5": len(targets),
        "rank_le_3": sum(degree(w)[1] <= 3 for w in all_rows),
        "covered_induced": len(targets & chain_set),
        "new": len(new),
        "new_induced": len(new & chain_set),
        "new_native_exclusive": len(new & only),
        "already_paid": list(CORNERS),
        "open_rank6_induced": len(chain_set - targets),
        "flavour": result,
    }


def for_kernels(weights, kernels, row_key="rows"):
    return {
        "rows": [r for r in weights[row_key] if tuple(r[0]) in kernels],
        "epsilon_factors_constant_then_linear": weights.get(
            "factors", weights.get("epsilon_factors_constant_then_linear")
        ),
    }


def first(poly):
    return next((i for i, v in enumerate(poly) if v), None)


def cancellation(weights, kernels):
    """Collect every potentially missing canonical weight, retaining real/imaginary word witnesses."""
    poles = {g: defaultdict(lambda: [Q(0), Q(0)]) for g in COLUMNS}
    for row in weights["rows"]:
        w = tuple(row[0])
        if w not in kernels:
            continue
        components = parts(row, weights["factors"])
        for r, (n, d) in kernels[w].items():
            a, b = first(n), first(d)
            if a is None:
                continue
            for j, (num, den) in enumerate(components):
                i = first(num)
                if i is None:
                    continue
                k = first(den)
                power = a - b + i - k
                if power < -4:
                    require(
                        (r, power) == (47, -5) and w not in CORNERS,
                        "unexpected coefficient requiring weight five",
                    )
                    poles[COLUMNS[j // 2]][w][j % 2] += Q(n[a], d[b]) * Q(
                        num[i], den[k]
                    )
    rows = {}
    for col, terms in poles.items():
        require(
            len(terms) == 100
            and all(sum(v[j] for v in terms.values()) == 0 for j in (0, 1)),
            f"uncancelled or missing row-47 residue in {col}",
        )
        rows[col] = {
            "nonzero_words": len(terms),
            "exact_Re_sum": "0",
            "exact_Im_sum": "0",
            "max_abs_component": str(max(abs(k) for v in terms.values() for k in v)),
        }
    return rows


def auxiliary(weights):
    """Reduce Born-projected orientation, colour and spin-fit controls on the same upper chain."""
    light = read(base.PACKET_D0937)
    heavy = read(base.PACKET_D0496)
    difference = read(
        ROOT / "benchmarks/two-loop-D0939-minus-D0937-all-helicity-numerator.json.gz"
    )
    h = base.decode_d0496_central(heavy) + [{}, {}, {}]
    for word, packed in heavy["words"]:
        require(len(packed) == 95, "malformed auxiliary source row")
        for j, source in enumerate(h[16:], 16):
            exponent, a, b, c, d = packed[5 * j : 5 * j + 5]
            if a or b or c or d:
                den = 1 << exponent
                source[tuple(word)] = [(Q(a, den), Q(b, den)), (Q(c, den), Q(d, den))]
    require(
        len(h) == 19
        and heavy["columns"][18].endswith("removed by the affine spin bound"),
        "heavy shift layout",
    )
    spins = decode_light(light)
    delta = decode_light(difference, orientation_difference=True)
    proj = [(Q(u), Q(v)) for u, v in weights["born"]["n_l^1_D0937+D0939"]]
    light_diff = project_native(delta, proj, set(delta[0]))
    curvature = {w: [(a / 2, b / 2), (Q(0), Q(0))] for w, ((a, b), _) in h[18].items()}
    individual, chart, upper, _ = load_sources()
    require(
        difference["chart"]
        == chart
        == heavy["chart"]
        == light["chart"]
        == weights["chart"],
        "auxiliary chart",
    )
    sources = [light_diff, *h[16:], curvature]
    eqs, daughters, _ = chain([*spins, *h[:16], *individual], chart, upper, (223, *SIX))
    selected = set(map(tuple, weights["daughters"] + weights["direct_only"]))
    require(
        {w for m in SIX for w in daughters[m] if mask(w) == 220}
        == set(map(tuple, weights["daughters"])),
        "auxiliary chain",
    )
    require(
        all({w for w in src if mask(w) == 220} <= selected for src in sources),
        "new auxiliary support",
    )
    roots = path_denominator(eqs)
    retained = selected | {w for w, _ in eqs}
    cols = start_weights(sources, retained, roots)
    eliminate(cols, eqs, retained)
    return {
        "rows": pack(cols, selected, roots),
        "factors": [[-r.numerator, r.denominator] for r, _ in roots],
    }


def direct_and_controls(weights, kernels):
    direct = kernels_for_graphs(
        for_kernels(weights, kernels, "direct_rows"), kernels, COLUMNS
    )
    aux = auxiliary(weights)
    controls = kernels_for_graphs(for_kernels(aux, kernels), kernels, AUX)
    return direct, controls
