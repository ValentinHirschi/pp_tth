"""Exact signed weights of the 571 sector-213 words in 36 columns (release).

Columns (sources reduced together through the unchanged ordinary IBP chain of
reduction/cluster/shared_triangle_chain.py: eight-line equations, sector 223 and
the six-line triangle chains 95, 159, 221):

   0..15  D0937+D0939 (n_l^1) helicity singlets, colour multipliers (-6,-6,1)
   16     D0937+D0939 Born projection conj(B) G m, applied to the native
          numerators BEFORE the IBP chain (complex projection precedes reduction)
   17..32 D0496 (n_l^0) colour-2 singlets of the 16 helicities (central columns
          0..15 of benchmarks/two-loop-D0496-all-helicity-numerator.json.gz only)
   33     D0496 Born projection conj(B) G m with the graph colour (0,0,1),
          applied BEFORE the IBP chain
   34, 35 archived H11 singlets of D0496 (n_l^0) and D0937 (n_l^1)

The three Cartesian-level sensitivity columns of the D0496 packet (route C, the
vanishing colour components, the spin-bound shift) are not read.

Recombined weights keep the direct native terms of the same word; a second
table holds the direct native terms alone.  Exact checks done here:
  * the D0496 helicity-11 colour-2 packet column equals the archived H11 D0496
    numerator, and its reduced weights equal the H11 column word by word;
  * both Born projectors: the D0496 graph projector with (-6,-6,1) reproduces the
    light-box projector used for D0937, and with (0,0,1) the stored projector;
  * projecting the 16 reduced helicity weights after the IBP reproduces the
    Born column reduced from the projected numerator, for both flavours;
  * the H11 weights equal the archived shared-chain weights (2,212 components);
  * the 18 direct-only words acquire no induced terms in any column.
"""

import gzip
import hashlib
import json
import time
from fractions import Fraction as Q

import sector213_family  # noqa: F401  (puts reduction/cluster on sys.path)
from dotted_null_pair_scalars import weight_parts
from light_box_born import born_projectors
from light_box_direct import fixture
from project_light_box_helicities import decode as decode_d0937
from project_light_box_helicities import project_native, project_reduced
from reduce_shared_triangle_chain import ZERO, convolve, eliminate, pack, start_weights
from shared_triangle_chain import SIX, chain, load_sources, path_denominator

from sector213_family import ROOT, mask

PACKET_D0937 = ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
PACKET_D0496 = ROOT / "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz"
SHARED = ROOT / "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz"
D0496_SCHEMA = "ttH-D0496-all-spin-colour-projected-numerator-v2"
D0496_GRAPH = "0506b4a19e9837e954e4db7920bb4796"
H = 16

COLUMNS = (
    [f"D0937_helicity_{h}" for h in range(H)]
    + ["D0937_Born"]
    + [f"D0496_helicity_{h}" for h in range(H)]
    + ["D0496_Born"]
    + ["n_l^0_D0496_H11", "n_l^1_D0937_H11"]
)
FLAVOURS = {
    "n_l^1_D0937+D0939": {"helicities": list(range(0, 16)), "Born": 16, "H11": 35},
    "n_l^0_D0496": {"helicities": list(range(17, 33)), "Born": 33, "H11": 34},
}
# Index of the previous (19-column) driver's columns in this layout.
OLD_COLUMN_MAP = {**{h: h for h in range(17)}, 17: 34, 18: 35}


def decode_d0496_central(packet):
    """Central colour-2 helicity columns 0..15 of the D0496 packet (mirrors
    reduction/cluster/project_d0496_helicities.decode, restricted to h < 16)."""
    if (
        packet["schema"] != D0496_SCHEMA
        or packet["regulator_degree"] != 1
        or packet["reference_colour_index"] != 2
        or packet["native_graph"] != D0496_GRAPH
        or packet["flavour"] != "n_l^0"
        or packet["columns"][:H] != [f"helicity {h}, colour 2" for h in range(H)]
    ):
        raise ValueError("unexpected D0496 packet")
    n = len(packet["columns"])
    sources = [{} for _ in range(H)]
    for word, cells in packet["words"]:
        word = tuple(word)
        if len(word) != 11 or len(cells) != 5 * n:
            raise ValueError("malformed D0496 row")
        for i, src in enumerate(sources):
            b, *ints = cells[5 * i : 5 * i + 5]
            if any(ints):
                a, c, d, e = (Q(v, 1 << b) for v in ints)
                src[word] = [(a, c), (d, e)]
    return sources


def graph_projectors(components, multipliers):
    """sum_c conj(B_h) G_c m_c (as in project_d0496_helicities.graph_projectors)."""
    return [
        (sum(p[c][0] * m for c, m in enumerate(multipliers)), sum(p[c][1] * m for c, m in enumerate(multipliers)))
        for p in components
    ]


def _nonzero(values):
    return any(v != ZERO for v in values)


def build():
    t0 = time.perf_counter()
    raw937 = gzip.decompress(PACKET_D0937.read_bytes())
    raw496 = gzip.decompress(PACKET_D0496.read_bytes())
    p937, p496 = json.loads(raw937), json.loads(raw496)
    spins937 = decode_d0937(p937)
    spins496 = decode_d0496_central(p496)
    individual, chart, upper, meta = load_sources()
    if not (chart == p937["chart"] == p496["chart"]) or p937["point"] != p496["point"]:
        raise ValueError("packets and H11 sources use different events")
    # H11 control at the numerator level.
    anchor496 = {w: v[:2] for w, v in individual[0].items()}
    if any(any(any(x) for x in v[2:]) for v in individual[0].values()) or anchor496 != spins496[11]:
        raise ValueError("D0496 helicity 11 colour 2 differs from the archived H11 numerator")
    support496 = set(spins496[0])
    if any(set(s) != support496 for s in spins496):
        raise ValueError("D0496 helicity supports differ")
    # Born projectors (complex, exact).
    labels, born937, born_checks = born_projectors(p937["point"], fixture("light-box-born.json"))
    components = [[(Q(u), Q(v)) for u, v in p] for p in p496["component_projectors_conj_B_G"]]
    if graph_projectors(components, [Q(-6), Q(-6), Q(1)]) != born937:
        raise ValueError("D0496 component projector does not reproduce the light-box projector")
    mult496 = [Q(x) for x in p496["colour_multipliers_of_reference"]]
    if mult496 != [0, 0, 1]:
        raise ValueError("unexpected D0496 colour multipliers")
    born496 = graph_projectors(components, mult496)
    if born496 != [(Q(u), Q(v)) for u, v in p496["reference_projectors_conj_B_G_m"]]:
        raise ValueError("stored D0496 projector differs")
    t1 = time.perf_counter()

    natives = [*spins937, *spins496, *individual]
    equations, daughters, counts = chain(natives, chart, upper, (223, *SIX))
    seeds = {w for w, _ in equations}
    five = set.union(*(daughters[m] for m in SIX))
    induced = {w for w in five if mask(w) == 213}
    native213 = {w for src in natives for w in src if mask(w) == 213}
    direct_only = native213 - induced
    selected = induced | native213
    if selected & seeds:
        raise ValueError("a sector-213 word is also an elimination pivot")
    roots = path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    retained = seeds | selected
    early937 = project_native(spins937, born937, retained & spins937[0].keys())
    early496 = project_native(spins496, born496, retained & support496)
    sources = [*spins937, early937, *spins496, early496, *individual]
    if len(sources) != len(COLUMNS):
        raise ValueError("column layout")
    columns = start_weights(sources, retained, roots)
    divisions = eliminate(columns, equations, retained)
    t2 = time.perf_counter()

    # Born projection after the IBP equals the reduced projected numerator.
    commuting = {}
    for name, f in FLAVOURS.items():
        lo = 2 * f["helicities"][0]
        proj = born937 if name.startswith("n_l^1") else born496
        late = project_reduced({w: columns[w][lo : lo + 2 * H] for w in selected}, proj, selected)
        b = 2 * f["Born"]
        for w in selected:
            if late[w] != columns[w][b : b + 2]:
                raise ValueError(f"{name}: Born projection and IBP do not commute at {w}")
        commuting[name] = len(selected)
    rows = pack(columns, selected, roots)
    direct = start_weights(sources, selected, roots)
    direct_rows = pack(direct, set(direct), roots) if direct else []

    # H11 controls on the reduced weights.
    h11_equal = 0
    for r in rows:
        a = weight_parts([r[0], r[1], r[2 + 17 + 11]], factors)
        b = weight_parts([r[0], r[1], r[2 + 34]], factors)
        for (n1, d1), (n2, d2) in zip(a, b, strict=True):
            if n1 != n2 or d1 != d2:
                raise ValueError(f"D0496 helicity-11 weight differs from H11 at {r[0]}")
            h11_equal += 1
    shared_raw = SHARED.read_bytes()
    shared = json.loads(gzip.decompress(shared_raw))
    old = {tuple(r[0]): r for r in shared["five_line_weights_after_95_159_221"] if mask(r[0]) == 213}
    if set(old) != induced or shared["chart"] != chart:
        raise ValueError("sector-213 daughter support differs from the archived shared chain")
    direct_map = {tuple(r[0]): r for r in direct_rows}
    checked = extra_checked = 0
    for r in rows:
        w = tuple(r[0])
        if w in direct_only:
            d = direct_map[w]
            for (a, b), (c, e) in zip(weight_parts(r, factors), weight_parts(d, factors), strict=True):
                if convolve(a, e) != convolve(b, c):
                    raise ValueError(f"direct-only word {w} acquired induced terms")
                extra_checked += 1
            continue
        new = weight_parts([w, r[1], r[2 + 34], r[2 + 35]], factors)
        ref = weight_parts(old[w], shared["epsilon_factors_constant_then_linear"])
        for (a, b), (c, d) in zip(new, ref, strict=True):
            if convolve(a, d) != convolve(b, c):
                raise ValueError(f"H11 weight of {w} differs from the archive")
            checked += 1
    t3 = time.perf_counter()

    support = flavour_support(
        rows, direct_rows, induced, direct_only, {"n_l^1_D0937+D0939": spins937, "n_l^0_D0496": spins496},
        {"n_l^0_D0496": individual[0], "n_l^1_D0937": individual[1]},
    )
    return {
        "chart": chart,
        "rows": rows,
        "daughters": sorted(induced),
        "direct_only": sorted(direct_only),
        "direct_rows": direct_rows,
        "factors": factors,
        "born": {"n_l^1_D0937+D0939": born937, "n_l^0_D0496": born496},
        "helicity_labels": labels,
        "born_checks": born_checks,
        "mt_GeV": p937["point"]["top_mass_GeV"],
        "mt_GeV_D0496": p496["point"]["top_mass_GeV"],
        "colour_multipliers": {"n_l^1_D0937+D0939": p937["colour_multipliers"], "n_l^0_D0496": p496["colour_multipliers_of_reference"]},
        "packet_logical_sha256": {
            "n_l^1_D0937+D0939": hashlib.sha256(raw937).hexdigest(),
            "n_l^0_D0496": hashlib.sha256(raw496).hexdigest(),
        },
        "shared_chain_sha256": hashlib.sha256(shared_raw).hexdigest(),
        "sources": meta,
        "support": support,
        "counts": {
            "sector213_words": len(rows),
            "daughters_of_six_line_chains": len(induced),
            "direct_only_native_words": len(direct_only),
            "direct_only_components_checked": extra_checked,
            "words_with_direct_native_terms": len(direct_rows),
            "nonzero_ordinary_divisions": divisions,
            "archived_H11_components_matched": checked,
            "D0496_helicity11_equals_H11_components": h11_equal,
            "Born_projection_IBP_commutation_words": commuting,
            "upper_equations": len(upper),
            "triangle_sectors": counts,
            "pivot_roots": len(roots),
        },
        "timing": {
            "read_packets_and_projectors_seconds": t1 - t0,
            "chain_and_36_column_elimination_seconds": t2 - t1,
            "commutation_pack_and_archive_checks_seconds": t3 - t2,
        },
    }


def flavour_support(rows, direct_rows, induced, direct_only, packets, h11):
    """Per-flavour native support, induced/direct overlap and exact cancellations."""
    out = {}
    by_word = {tuple(r[0]): r for r in rows}
    dmap = {tuple(r[0]): r for r in direct_rows}
    for name, f in FLAVOURS.items():
        cols = f["helicities"] + [f["Born"]]
        native = set(packets[name][0]) | set(next(v for k, v in h11.items() if k.split("_")[-1] in name))
        native213 = {w for w in native if mask(w) == 213}
        nonzero = {w for w, r in by_word.items() if any(_nonzero(r[2 + c]) for c in cols)}
        born_nonzero = {w for w, r in by_word.items() if _nonzero(r[2 + f["Born"]])}
        direct_nonzero = {w for w, r in dmap.items() if any(_nonzero(r[2 + c]) for c in cols)}
        out[name] = {
            "native_sector213_words": len(native213),
            "native_sector213_words_that_are_daughters": len(native213 & induced),
            "native_sector213_words_outside_daughters": len(native213 - induced),
            "direct_only_words_native_in_this_flavour": sorted(map(list, native213 & direct_only)),
            "direct_only_words_absent_in_this_flavour": sorted(map(list, direct_only - native213)),
            "words_with_nonzero_weight_any_helicity": len(nonzero),
            "daughters_with_nonzero_weight": len(nonzero & induced),
            "daughters_whose_weight_cancels_identically": sorted(map(list, induced - nonzero)),
            "direct_only_with_nonzero_weight": len(nonzero & direct_only),
            "words_with_nonzero_Born_weight": len(born_nonzero),
            "words_with_nonzero_helicity_but_zero_Born_weight": sorted(map(list, nonzero - born_nonzero)),
            "daughters_with_direct_native_terms": len(direct_nonzero & induced),
        }
    return out
