"""Sector-213 word support and the sector-213-only open-daughter ledger.

support(): the 553 native-sector-213 daughters of the six-line triangle chains
(223 -> 95/159/221) plus the 18 direct-only native sector-213 words.  The word
lists come from the unchanged ordinary chain of shared_triangle_chain.py run on
the D0937+D0939 helicity packet and the archived H11 sources (all tracked).

ledger(): every five-line daughter of the three six-line chains, by native mask,
and its status after this release.  Only sector 213 changes here; the other
masks are stated so that the remaining open labels can be validated:

    five-line daughters of 95/159/221          4,044 (nine masks)
    previously integrated, five-to-four (31/93/157)  759
    previously integrated, twelve T1 corner words     12 (two per mask)
    open before this release                   3,273
    integrated now (sector 213, new daughters)   551
    open after this release                    2,722 in masks 87,151,220,94,158

The 46 native sector-213 words that are also daughters are counted once (as
daughters, with their direct term kept in the recombined weight); the 18
direct-only words are not daughters and therefore not part of the 3,273.
"""

import gzip
import hashlib
import json
from collections import Counter

import sector213_family  # noqa: F401  (puts reduction/cluster on sys.path)
from project_light_box_helicities import decode
from shared_triangle_chain import SIX, chain, load_sources

from sector213_family import ROOT, mask

PACKET = ROOT / "benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz"
T1_PHYSICAL = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"
FIVE_TO_FOUR_MASKS = (31, 93, 157)
OPEN_MASKS = (87, 151, 220, 94, 158)
EXPECTED_OPEN = {87: 551, 151: 551, 220: 540, 94: 540, 158: 540}


def _chain():
    raw = gzip.decompress(PACKET.read_bytes())
    spins = decode(json.loads(raw))
    individual, chart, upper, _ = load_sources()
    natives = [*spins, *individual]
    equations, daughters, _ = chain(natives, chart, upper, (223, *SIX))
    return chart, natives, equations, daughters


def _split(natives, daughters):
    five = set.union(*(daughters[m] for m in SIX))
    induced = sorted(w for w in five if mask(w) == 213)
    native = {w for src in natives for w in src if mask(w) == 213}
    direct_only = sorted(native - set(induced))
    return five, induced, native, direct_only


def support():
    """Sector-213 words: daughters of the six-line chains and direct-only native words."""
    chart, natives, _, daughters = _chain()
    _, induced, _, direct_only = _split(natives, daughters)
    digest = hashlib.sha256(json.dumps([induced, direct_only]).encode()).hexdigest()
    return {"chart": chart, "daughters": induced, "direct_only": direct_only, "sha256": digest}


def encode_words(words):
    """Compact exact encoding: one string per word, slots joined by ','."""
    return [",".join(map(str, w)) for w in sorted(words)]


def ledger():
    chart, natives, _, daughters = _chain()
    five, induced, native213, direct_only = _split(natives, daughters)
    t1 = {tuple(r["word"]) for r in json.loads(T1_PHYSICAL.read_bytes())["points"]["500_GeV"]["two_boundary_scalar_integrals"]}
    known213 = {w for w in t1 if mask(w) == 213}
    if not t1 <= five or len(t1) != 12:
        raise ValueError("the twelve T1 corner words are not all five-line daughters")
    by_mask = Counter(mask(w) for w in five)
    f2f = {w for w in five if mask(w) in FIVE_TO_FOUR_MASKS}
    open_before = five - f2f - t1
    new_daughters = set(induced) - known213
    open_after = open_before - new_daughters
    per_mask = Counter(mask(w) for w in open_after)
    overlap = native213 & set(induced)
    checks = {
        "five_line_daughters": len(five) == 4044,
        "five_to_four_integrated": len(f2f) == 759,
        "open_before": len(open_before) == 3273,
        "sector213_daughters": len(induced) == 553 and len(known213) == 2 and len(new_daughters) == 551,
        "new_daughters_were_open": new_daughters <= open_before,
        "open_after": len(open_after) == 2722,
        "open_masks": tuple(sorted(per_mask)) == tuple(sorted(OPEN_MASKS)) and dict(per_mask) == EXPECTED_OPEN,
        "per_mask_sum": sum(per_mask.values()) == 2722,
        "no_sector213_left_open": not any(mask(w) == 213 for w in open_after),
        "direct_overlap_46_counted_once": len(overlap) == 46 and len(native213) == 64 and len(direct_only) == 18
        and len(set(induced) | set(direct_only)) == 571 and not (set(direct_only) & five),
        "direct_overlap_not_in_open_after": not (overlap & open_after),
        "known_corners_in_overlap": len(known213 & overlap),
    }
    bad = [k for k, v in checks.items() if v is False]
    if bad:
        raise ValueError(f"ledger checks failed: {bad}")
    return {
        "schema": "ttH-sector213-open-daughter-ledger-v1",
        "scope": (
            "Five-line daughters of the six-line triangle chains 95/159/221 (via 223) at the archived 500 GeV "
            "event, labelled by native mask, after the sector-213 release. Only sector 213 changes status here. "
            "Words are encoded as comma-joined 11-slot native exponents."
        ),
        "chart": chart,
        "five_line_daughters_by_mask": {str(m): by_mask[m] for m in sorted(by_mask)},
        "status_counts": {
            "five_line_daughters": len(five),
            "previously_integrated_five_to_four_masks_31_93_157": len(f2f),
            "previously_integrated_T1_corner_words": len(t1),
            "open_before_this_release": len(open_before),
            "integrated_now_sector213_new_daughters": len(new_daughters),
            "open_after_this_release": len(open_after),
        },
        "sector213": {
            "daughters": len(induced),
            "new_daughters": len(new_daughters),
            "known_T1_corners": len(known213),
            "native_words": len(native213),
            "native_words_that_are_daughters_counted_once": len(overlap),
            "known_corners_among_those": len(known213 & overlap),
            "direct_only_native_words": len(direct_only),
            "distinct_words_integrated": len(set(induced) | set(direct_only)),
            "new_words_added": len(new_daughters) + len(direct_only),
        },
        "open_after_by_mask": {str(m): per_mask[m] for m in OPEN_MASKS},
        "open_after_labels_by_mask": {str(m): encode_words(w for w in open_after if mask(w) == m) for m in OPEN_MASKS},
        "open_after_labels_sha256": hashlib.sha256(json.dumps(encode_words(open_after)).encode()).hexdigest(),
        "checks": {k: v for k, v in checks.items()},
    }


def main():
    import argparse
    from pathlib import Path

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    doc = ledger()
    args.output.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("status_counts", "sector213", "open_after_by_mask", "open_after_labels_sha256")}, indent=1))


if __name__ == "__main__":
    main()
