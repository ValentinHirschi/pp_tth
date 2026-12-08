"""Exact signed weights of native masks 94 and 158 in 36 columns (D0937+D0939 n_l^1, D0496 n_l^0).

Same column layout and the same unchanged ordinary chain as
reduction/cluster/sector213_release_weights.py (eight-line equations, sector
223, six-line triangle chains 95, 159, 221), with the selection changed from
mask 213 to masks 94 and 158:

   0..15  D0937+D0939 helicity singlets, colour multipliers (-6,-6,1)
   16     D0937+D0939 Born projection conj(B) G m applied BEFORE the chain
   17..32 D0496 colour-2 helicity singlets (central columns 0..15 only)
   33     D0496 Born projection, colour (0,0,1), applied BEFORE the chain
   34, 35 archived H11 singlets of D0496 and D0937

Selected words = daughters of the six-line chains in masks 94/158 (induced)
plus native words in those masks that are not daughters (direct-only).
Recombined weights keep the direct native terms; a second table holds the
direct native terms alone.  Exact checks (hard failures): the D0496 helicity-11
packet column equals the archived H11 numerator; both Born projectors; Born
projection commutes with the chain on every selected word; H11 reduced weights
equal the archived shared-chain weights; direct-only words acquire no induced
terms.

usage: python -B sector94_158_weights.py OUT.json.gz [--timing T.json]
"""

import argparse
import gzip
import hashlib
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from dotted_null_pair_scalars import weight_parts  # noqa: E402
from light_box_born import born_projectors  # noqa: E402
from light_box_direct import fixture  # noqa: E402
from project_light_box_helicities import decode as decode_d0937  # noqa: E402
from project_light_box_helicities import project_native, project_reduced  # noqa: E402
from reduce_shared_triangle_chain import ZERO, convolve, eliminate, pack, start_weights  # noqa: E402
from sector213_release_weights import (  # noqa: E402
    COLUMNS, FLAVOURS, H, PACKET_D0496, PACKET_D0937, SHARED, decode_d0496_central, graph_projectors)
from shared_nonplanar_requests import mask  # noqa: E402
from shared_triangle_chain import SIX, chain, load_sources, path_denominator  # noqa: E402

MASKS = (94, 158)
# T1 corners already integrated in NONPLANAR_FIVE_LINE_T1.md (rows 49/50 and 51/52).
CORNERS = {
    94: ((0, 1, 1, 1, 1, 0, 1, 0, 0, 0, 0), (0, 1, 1, 1, 2, 0, 1, 0, 0, 0, 0)),
    158: ((0, 1, 1, 1, 1, 0, 0, 1, 0, 0, 0), (0, 1, 1, 1, 2, 0, 0, 1, 0, 0, 0)),
}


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
    anchor496 = {w: v[:2] for w, v in individual[0].items()}
    if any(any(any(x) for x in v[2:]) for v in individual[0].values()) or anchor496 != spins496[11]:
        raise ValueError("D0496 helicity 11 colour 2 differs from the archived H11 numerator")
    support496 = set(spins496[0])
    if any(set(s) != support496 for s in spins496):
        raise ValueError("D0496 helicity supports differ")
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
    induced = {w for w in five if mask(w) in MASKS}
    native_sel = {w for src in natives for w in src if mask(w) in MASKS}
    direct_only = native_sel - induced
    selected = induced | native_sel
    if selected & seeds:
        raise ValueError("a selected word is also an elimination pivot")
    for m, cs in CORNERS.items():
        if not set(cs) <= induced:
            raise ValueError(f"T1 corners of mask {m} are not daughters")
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

    commuting = {}
    for name, f in FLAVOURS.items():
        lo = 2 * f["helicities"][0]
        proj = born937 if name.startswith("n_l^1") else born496
        late = project_reduced({w: columns[w][lo: lo + 2 * H] for w in selected}, proj, selected)
        b = 2 * f["Born"]
        for w in selected:
            if late[w] != columns[w][b: b + 2]:
                raise ValueError(f"{name}: Born projection and IBP do not commute at {w}")
        commuting[name] = len(selected)
    rows = pack(columns, selected, roots)
    direct = start_weights(sources, selected, roots)
    direct_rows = pack(direct, set(direct), roots) if direct else []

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
    old = {tuple(r[0]): r for r in shared["five_line_weights_after_95_159_221"] if mask(r[0]) in MASKS}
    if set(old) != induced or shared["chart"] != chart:
        raise ValueError("mask-94/158 daughter support differs from the archived shared chain")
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

    support = {}
    by_word = {tuple(r[0]): r for r in rows}
    dmap = {tuple(r[0]): r for r in direct_rows}
    for m in MASKS:
        ind_m = {w for w in induced if mask(w) == m}
        do_m = {w for w in direct_only if mask(w) == m}
        per = {"daughters": len(ind_m), "direct_only": len(do_m),
               "native_words_that_are_daughters": len({w for w in native_sel if mask(w) == m} & ind_m)}
        for name, f in FLAVOURS.items():
            cols = f["helicities"] + [f["Born"]]
            nz = {w for w in ind_m | do_m if any(_nonzero(by_word[w][2 + c]) for c in cols)}
            bnz = {w for w in ind_m | do_m if _nonzero(by_word[w][2 + f["Born"]])}
            dnz = {w for w in dmap if mask(w) == m and any(_nonzero(dmap[w][2 + c]) for c in cols)}
            per[name] = {
                "words_nonzero_any_helicity": len(nz),
                "daughters_cancelling_identically": sorted(map(list, ind_m - nz)),
                "direct_only_zero_in_this_flavour": sorted(map(list, do_m - nz)),
                "words_nonzero_Born": len(bnz),
                "nonzero_helicity_but_zero_Born": sorted(map(list, nz - bnz)),
                "daughters_with_direct_native_terms": len(dnz & ind_m),
            }
        support[str(m)] = per
    return {
        "chart": chart,
        "rows": rows,
        "daughters": sorted(induced),
        "direct_only": sorted(direct_only),
        "direct_rows": direct_rows,
        "factors": factors,
        "born": {"n_l^1_D0937+D0939": born937, "n_l^0_D0496": born496},
        "helicity_labels": labels,
        "mt_GeV": p937["point"]["top_mass_GeV"],
        "mt_GeV_D0496": p496["point"]["top_mass_GeV"],
        "packet_logical_sha256": {"n_l^1_D0937+D0939": hashlib.sha256(raw937).hexdigest(),
                                  "n_l^0_D0496": hashlib.sha256(raw496).hexdigest()},
        "shared_chain_sha256": hashlib.sha256(shared_raw).hexdigest(),
        "support": support,
        "counts": {
            "selected_words": len(rows),
            "daughters": len(induced),
            "direct_only": len(direct_only),
            "direct_only_components_checked": extra_checked,
            "words_with_direct_native_terms": len(direct_rows),
            "nonzero_ordinary_divisions": divisions,
            "archived_H11_components_matched": checked,
            "D0496_helicity11_equals_H11_components": h11_equal,
            "Born_projection_IBP_commutation_words": commuting,
            "triangle_sectors": counts,
            "pivot_roots": len(roots),
        },
        "timing": {
            "read_packets_and_projectors_seconds": t1 - t0,
            "chain_and_36_column_elimination_seconds": t2 - t1,
            "commutation_pack_and_archive_checks_seconds": t3 - t2,
        },
    }



def encode(W):
    q = lambda p: [[str(u), str(v)] for u, v in p]
    out = {k: v for k, v in W.items() if k not in ("born", "timing")}
    out["born"] = {k: q(v) for k, v in W["born"].items()}
    out["daughters"] = [list(w) for w in W["daughters"]]
    out["direct_only"] = [list(w) for w in W["direct_only"]]
    return out


def decode(doc):
    W = dict(doc)
    W["born"] = {k: [(Q(u), Q(v)) for u, v in p] for k, p in doc["born"].items()}
    W["daughters"] = [tuple(w) for w in doc["daughters"]]
    W["direct_only"] = [tuple(w) for w in doc["direct_only"]]
    return W


def load(path):
    return decode(json.loads(gzip.decompress(Path(path).read_bytes())))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--timing", type=Path)
    a = ap.parse_args()
    t = time.perf_counter()
    W = build()
    doc = {"schema": "ttH-sector94-158-weights-v1", **encode(W)}
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    a.output.write_bytes(gzip.compress(raw, mtime=0))
    W["timing"]["total_seconds"] = time.perf_counter() - t
    if a.timing:
        a.timing.write_text(json.dumps(W["timing"], indent=1) + "\n")
    print(json.dumps({"logical_sha256": hashlib.sha256(raw).hexdigest(), "counts": W["counts"],
                      "support": W["support"], "timing": W["timing"]}, indent=1, default=str)[:6000])
