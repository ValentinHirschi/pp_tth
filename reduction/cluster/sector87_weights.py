"""Exact signed weights of the native sector-87 words in 37 columns.

Columns
  0-15  the 16 helicities of the D0937+D0939 singlet packet (n_l^1)
  16    their Born projection taken before any IBP (route A)
  17-32 the 16 helicities of the D0496 colour-projected packet (n_l^0)
  33    the D0496 Born projection before IBP (route A, graph colour (0,0,1))
  34    D0496 Cartesian-level control (Born projector applied to all 48
        helicity x colour components before scalar conversion, route C)
  35/36 the archived H11 singlets of D0496 (n_l^0) and D0937 (n_l^1)

The eight-line ordinary equations, sector 223 and the six-line triangle chains
95, 159, 221 are the unchanged ``reduction/cluster/shared_triangle_chain``
equations.  Sector-87 words keep their direct native terms ("recombined"); a
second table holds the direct native terms alone.
"""

import gzip
import hashlib
import json
import time
from fractions import Fraction as Q

import sector87_family  # noqa: F401  (puts reduction/cluster on sys.path)
from dotted_null_pair_scalars import weight_parts
from light_box_born import born_projectors
from light_box_direct import fixture
from project_d0496_helicities import colour_from_packet, decode as decode_d0496, graph_projectors
from project_light_box_helicities import decode, project_native
from reduce_shared_triangle_chain import convolve, eliminate, pack, start_weights
from shared_triangle_chain import SIX, chain, load_sources, path_denominator

from sector87_family import ROOT, SECTOR, mask

PACKET = ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
PACKET_D0496 = ROOT / "benchmarks/two-loop-D0496-all-helicity-numerator.json.gz"
SHARED = ROOT / "reduction/fixtures/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz"
COLUMNS = (
    [f"D0937+D0939_helicity_{h}" for h in range(16)]
    + ["D0937+D0939_Born"]
    + [f"D0496_helicity_{h}" for h in range(16)]
    + ["D0496_Born", "D0496_Born_cartesian_route_C", "n_l^0_D0496_H11", "n_l^1_D0937_H11"]
)
BORN = {"n_l^1": 16, "n_l^0": 33}
HELICITIES = {"n_l^1": range(0, 16), "n_l^0": range(17, 33)}
ROUTE_C = 34
H11 = {"n_l^0": 35, "n_l^1": 36}


def _sources():
    t0 = time.perf_counter()
    raw = gzip.decompress(PACKET.read_bytes())
    packet = json.loads(raw)
    spins = decode(packet)
    raw496 = gzip.decompress(PACKET_D0496.read_bytes())
    packet496 = json.loads(raw496)
    src496 = decode_d0496(packet496)
    individual, chart, upper, meta = load_sources()
    if chart != packet["chart"] or chart != packet496["chart"]:
        raise ValueError("helicity packets and H11 sources use different events")
    # D0496 helicity 11 must be the archived H11 numerator (exactly, eps^0 and eps^1).
    anchor = individual[0]
    if any(any(any(x) for x in v[2:]) for v in anchor.values()) or {
        w: v[:2] for w, v in anchor.items()
    } != src496[11]:
        raise ValueError("D0496 helicity 11 differs from the archived H11 numerator")
    if packet496["point"] != packet["point"]:
        raise ValueError("the two packets use different external states")
    labels, born, born_checks = born_projectors(packet["point"], fixture("light-box-born.json"))
    multipliers = [Q(x) for x in packet496["colour_multipliers_of_reference"]]
    colour_from_packet(packet496)
    components = [[(Q(u), Q(v)) for u, v in p] for p in packet496["component_projectors_conj_B_G"]]
    if graph_projectors(components, [Q(-6), Q(-6), Q(1)]) != born:
        raise ValueError("general projector does not reproduce the light-box projector")
    born496 = graph_projectors(components, multipliers)
    if born496 != [(Q(u), Q(v)) for u, v in packet496["reference_projectors_conj_B_G_m"]]:
        raise ValueError("stored D0496 projector differs")
    return {
        "spins": spins,
        "spins496": src496[:16],
        "route_c": src496[16],
        "individual": individual,
        "chart": chart,
        "upper": upper,
        "meta": meta,
        "born": born,
        "born496": born496,
        "labels": labels,
        "born_checks": born_checks,
        "mt": packet["point"]["top_mass_GeV"],
        "colour_multipliers": {"n_l^1": packet["colour_multipliers"], "n_l^0": packet496["colour_multipliers_of_reference"]},
        "sha": {
            "D0937_D0939_packet_logical_sha256": hashlib.sha256(raw).hexdigest(),
            "D0496_packet_logical_sha256": hashlib.sha256(raw496).hexdigest(),
        },
        "seconds": time.perf_counter() - t0,
    }


def _chain(S):
    every = [*S["spins"], *S["spins496"], S["route_c"], *S["individual"]]
    equations, daughters, counts = chain(every, S["chart"], S["upper"], (223, *SIX))
    five = set.union(*(daughters[m] for m in SIX))
    induced = {w for w in five if mask(w) == SECTOR}
    native = {w for src in every for w in src if mask(w) == SECTOR}
    return equations, daughters, counts, induced, native


def build():
    S = _sources()
    t1 = time.perf_counter()
    equations, daughters, counts, induced, native = _chain(S)
    seeds = {w for w, _ in equations}
    direct_only = native - induced
    selected = induced | native
    if selected & seeds:
        raise ValueError("a sector-87 word is also an elimination pivot")
    roots = path_denominator(equations)
    factors = [[-r.numerator, r.denominator] for r, _ in roots]
    retained = seeds | selected
    early = project_native(S["spins"], S["born"], retained & S["spins"][0].keys())
    early496 = project_native(S["spins496"], S["born496"], retained & S["spins496"][0].keys())
    sources = [*S["spins"], early, *S["spins496"], early496, S["route_c"], *S["individual"]]
    if len(sources) != len(COLUMNS):
        raise ValueError("column bookkeeping")
    columns = start_weights(sources, retained, roots)
    divisions = eliminate(columns, equations, retained)
    rows = pack(columns, selected, roots)
    direct = start_weights(sources, selected, roots)
    direct_rows = pack(direct, set(direct), roots) if direct else []
    t2 = time.perf_counter()
    # H11 columns must reproduce the archived shared-chain weights exactly.
    shared_raw = SHARED.read_bytes()
    shared = json.loads(gzip.decompress(shared_raw))
    old = {tuple(r[0]): r for r in shared["five_line_weights_after_95_159_221"] if mask(r[0]) == SECTOR}
    if set(old) != induced or shared["chart"] != S["chart"]:
        raise ValueError("sector-87 daughter support differs from the archived shared chain")
    direct_map = {tuple(r[0]): r for r in direct_rows}
    checked = extra_checked = h11_equal = 0
    for r in rows:
        w = tuple(r[0])
        if w in direct_only:
            d = direct_map[w]
            for (a, b), (c, e) in zip(weight_parts(r, factors), weight_parts(d, factors), strict=True):
                if convolve(a, e) != convolve(b, c):
                    raise ValueError(f"direct-only word {w} acquired induced terms")
                extra_checked += 1
            continue
        new = weight_parts([w, r[1], *r[2 + H11["n_l^0"] : 2 + H11["n_l^1"] + 1]], factors)
        ref = weight_parts(old[w], shared["epsilon_factors_constant_then_linear"])
        for (a, b), (c, d) in zip(new, ref, strict=True):
            if convolve(a, d) != convolve(b, c):
                raise ValueError(f"H11 weight of {w} differs from the archive")
            checked += 1
    # D0496 helicity-11 column equals its H11 column after the whole chain.
    for r in rows:
        if r[2 + 17 + 11] != r[2 + H11["n_l^0"]]:
            raise ValueError("D0496 helicity 11 and H11 weights differ after the chain")
        h11_equal += 1
    t3 = time.perf_counter()
    return {
        "chart": S["chart"],
        "rows": rows,
        "daughters": sorted(induced),
        "direct_only": sorted(direct_only),
        "direct_rows": direct_rows,
        "factors": factors,
        "born": {"n_l^1": S["born"], "n_l^0": S["born496"]},
        "helicity_labels": S["labels"],
        "born_checks": S["born_checks"],
        "mt_GeV": S["mt"],
        "colour_multipliers": S["colour_multipliers"],
        "shared_chain_sha256": hashlib.sha256(shared_raw).hexdigest(),
        **S["sha"],
        "sources": S["meta"],
        "counts": {
            "sector87_words": len(rows),
            "daughters_of_six_line_chains": len(induced),
            "direct_only_native_words": len(direct_only),
            "native_sector87_words": len(native),
            "native_words_that_are_also_daughters": len(native & induced),
            "direct_only_components_checked": extra_checked,
            "words_with_direct_native_terms": len(direct_rows),
            "nonzero_ordinary_divisions": divisions,
            "archived_H11_components_matched": checked,
            "D0496_h11_equals_H11_rows": h11_equal,
            "pivot_roots": len(roots),
            "chain_counts": {str(k): v for k, v in counts.items()},
        },
        "timing": {
            "read_decode_and_born_seconds": S["seconds"],
            "chain_reduction_and_packing_37_columns_seconds": t2 - t1,
            "archive_checks_seconds": t3 - t2,
        },
    }


def support():
    """Sector-87 words: daughters of the six-line chains and direct-only native words."""
    S = _sources()
    _, _, _, induced, native = _chain(S)
    induced = sorted(induced)
    direct_only = sorted(native - set(induced))
    digest = hashlib.sha256(json.dumps([induced, direct_only]).encode()).hexdigest()
    return {"chart": S["chart"], "daughters": induced, "direct_only": direct_only, "sha256": digest}
