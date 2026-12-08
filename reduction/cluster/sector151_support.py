"""Sector-151 open-daughter ledger and exact support disjointness.

Stacked on the tracked sector-87 ledger (which is stacked on the sector-213
ledger) and computed from the same unchanged chain (223 -> 95/159/221) that
the 39-column weights use (``sector151_weights``: D0937+D0939 and D0496
helicities, route C, both H11 sources and the two fit columns):

    open after the sector-213 and sector-87 releases   2,171 (masks 151,220,94,158)
    integrated by this release (mask 151)                551 new daughters
    open after sectors 213, 87 and 151                 1,620 (masks 220,94,158)
    of which released at 9331fa6 (masks 94, 158)       1,080 (540 + 540)
    open after 213, 87, 151, 94, 158                     540 (mask 220 only)

Exact support checks (hard failures), all on 11-slot native exponents:
  * the 551 new daughters are exactly the mask-151 labels the sector-87 ledger
    lists as open; the 2 corners are the T1 rows 43/44 corner words and among
    the twelve archived T1 words; 46 native words that are daughters are
    counted once; the 18 direct-only words are native, not daughters;
  * every one of the 571 words has mask 151, and the 571 labels equal the
    support of the weights and the labels of the signed input;
  * disjointness, label by label, from
      - sector 213 and sector 87 (their tracked ledgers' 571 labels each),
      - masks 94 and 158 (released at 9331fa6): their supports recomputed from
        the same chain (542 daughters incl. 2 corners + 38 direct-only per
        mask, 46 native daughters, as pinned in
        two-loop-gg-sector94-158-summary.json), and their 540 new daughters
        are exactly the open mask-94/158 labels,
      - mask 220 (open, active elsewhere): its 540 open labels and its native
        words,
      - T1 sector 126 = native mask 222 (six lines): no sector-151 word has
        mask 222 and mask 151 is not a subset of 222, so no mask-222 word can
        feed down into this support;
    and no sector-151 word is an elimination pivot of the chain.
"""

import hashlib
import json
from collections import Counter

import sector151_family  # noqa: F401
from sector213_support import encode_words

import sector151_weights as W
from sector151_family import ROOT, SECTOR, mask
from sector151_masters import KNOWN

LEDGER87 = ROOT / "reduction/fixtures/two-loop-gg-sector87-ledger.json"
LEDGER213 = ROOT / "reduction/fixtures/two-loop-gg-sector213-ledger.json"
S94_158 = ROOT / "reduction/fixtures/two-loop-gg-sector94-158-summary.json"
T1_PHYSICAL = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"
OPEN_AFTER = {220: 540, 94: 540, 158: 540}
SECTOR126_NATIVE_MASK = 222


def decode_labels(labels):
    return {tuple(int(x) for x in s.split(",")) for s in labels}


def supports():
    """Daughters and native words of every five-line mask, from the 39-column chain."""
    S = W._sources()
    every = [*S["spins"], *S["spins496"], S["route_c"], *S["individual"]]
    equations, daughters, _ = W.chain(every, S["chart"], S["upper"], (223, *W.SIX))
    five = set.union(*(daughters[m] for m in W.SIX))
    natives = {w for src in every for w in src}
    seeds = {w for w, _ in equations}
    return S["chart"], five, natives, seeds


def ledger(fail=None):
    """Build the ledger; ``fail`` (a check name) is used by the mutation tests."""
    raw87, raw213, raw94 = LEDGER87.read_bytes(), LEDGER213.read_bytes(), S94_158.read_bytes()
    prev, l213, s94 = json.loads(raw87), json.loads(raw213), json.loads(raw94)
    chart, five, natives, seeds = supports()
    if prev["chart"] != chart:
        raise ValueError("sector-87 ledger belongs to another event")
    t1 = {tuple(r["word"]) for r in json.loads(T1_PHYSICAL.read_bytes())["points"]["500_GeV"]["two_boundary_scalar_integrals"]}
    by_mask = lambda ws, m: {w for w in ws if mask(w) == m}  # noqa: E731
    induced = by_mask(five, SECTOR)
    native = by_mask(natives, SECTOR)
    known = induced & t1
    new = induced - t1
    direct_only = native - induced
    words = induced | direct_only
    open87 = {m: decode_labels(v) for m, v in prev["open_after_labels_by_mask"].items()}
    open_before = set().union(*open87.values())
    open_after = open_before - new
    released_94_158 = {}
    for m in (94, 158):
        ind, nat = by_mask(five, m), by_mask(natives, m)
        released_94_158[m] = {"daughters": ind, "new_daughters": ind - t1, "direct_only": nat - ind, "native_daughters": nat & ind,
                              "words": ind | nat}
    open_final = open_after - set().union(*(v["new_daughters"] for v in released_94_158.values()))
    l87 = set().union(*(decode_labels(v) for v in prev["sector87_labels"].values() if v))
    l87 = {w for w in l87 if mask(w) == 87}
    words213 = by_mask(five, 213) | by_mask(natives, 213)
    words220 = by_mask(five, 220) | by_mask(natives, 220)
    if fail == "drop_one_new_label":
        new = set(sorted(new)[1:])
    if fail == "corner_into_new":
        new = new | set(KNOWN)
    checks = {
        "sector87_ledger_sha256_matches_its_label_list": hashlib.sha256(json.dumps(encode_words(open_before)).encode()).hexdigest()
        == prev["open_after_labels_sha256"],
        "open_before_this_release_2171": len(open_before) == 2171 and {int(m): len(v) for m, v in open87.items()} == {151: 551, **OPEN_AFTER},
        "sector151_daughters_553": len(induced) == 553 and len(known) == 2 and len(new) == 551,
        "new_daughters_equal_open_mask151_labels_of_sector87_ledger": new == open87["151"],
        "known_corners_are_rows_43_44_and_among_twelve_T1": len(t1) == 12 and known == set(KNOWN) and known <= t1,
        "no_new_word_among_twelve_T1": not ((new | direct_only) & t1),
        "all_571_words_mask_151": len(words) == 571 and all(mask(w) == SECTOR for w in words),
        "direct_overlap_46_counted_once": len(native & induced) == 46 and len(native) == 64 and len(direct_only) == 18
        and not (direct_only & five),
        "no_sector151_word_is_a_pivot": not (words & seeds),
        "open_after_1620": len(open_after) == 1620 and dict(Counter(mask(w) for w in open_after)) == OPEN_AFTER,
        "disjoint_from_sector87_ledger_labels": len(l87) == 571 and not (l87 & words),
        "disjoint_from_sector213_words": len(words213) == 571 and not (words213 & words),
        "sector213_new_daughters_not_open_in_its_ledger": not (decode_labels(sum(l213["open_after_labels_by_mask"].values(), [])) & by_mask(five, 213)),
        "masks_94_158_supports_match_their_release": all(
            len(v["daughters"]) == s94["weights"]["support"][str(m)]["daughters"] == 542
            and len(v["direct_only"]) == s94["weights"]["support"][str(m)]["direct_only"] == 38
            and len(v["native_daughters"]) == s94["weights"]["support"][str(m)]["native_words_that_are_daughters"] == 46
            and len(v["new_daughters"]) == s94["masks"][str(m)]["partition"]["new_daughters"] == 540
            for m, v in released_94_158.items()),
        "masks_94_158_new_daughters_equal_their_open_labels": all(v["new_daughters"] == open87[str(m)] for m, v in released_94_158.items()),
        "disjoint_from_masks_94_158": all(not (v["words"] & words) for v in released_94_158.values())
        and not (released_94_158[94]["words"] & released_94_158[158]["words"]),
        "disjoint_from_mask_220_open_and_native": len(open87["220"]) == 540 and not ((open87["220"] | words220) & words),
        "open_after_151_94_158_is_mask_220_only": open_final == open87["220"],
        "disjoint_from_T1_sector_126_native_mask_222": all(mask(w) != SECTOR126_NATIVE_MASK for w in words)
        and (SECTOR & ~SECTOR126_NATIVE_MASK) != 0,
    }
    bad = [k for k, v in checks.items() if v is not True]
    if bad:
        raise ValueError(f"ledger checks failed: {bad}")
    return {
        "schema": "ttH-sector151-open-daughter-ledger-v1",
        "scope": (
            "Five-line daughters of the six-line triangle chains 95/159/221 (via 223) at the archived 500 GeV event, "
            "after the sector-213 and sector-87 releases (previous ledger, pinned) and this sector-151 release, with "
            "the released masks 94/158 and the open mask 220 checked label by label. Words are comma-joined 11-slot "
            "native exponents."
        ),
        "chart": chart,
        "previous_ledger": str(LEDGER87.relative_to(ROOT)),
        "previous_ledger_sha256": hashlib.sha256(raw87).hexdigest(),
        "sector213_ledger_sha256": hashlib.sha256(raw213).hexdigest(),
        "sector94_158_summary_sha256": hashlib.sha256(raw94).hexdigest(),
        "status_counts": {
            "open_before_this_release": len(open_before),
            "integrated_now_sector151_new_daughters": len(new),
            "open_after_this_release": len(open_after),
            "released_at_9331fa6_masks_94_158_new_daughters": sum(len(v["new_daughters"]) for v in released_94_158.values()),
            "open_after_213_87_151_94_158": len(open_final),
        },
        "sector151": {
            "daughters": len(induced),
            "new_daughters": len(new),
            "known_T1_corners": len(known),
            "native_words": len(native),
            "native_words_that_are_daughters_counted_once": len(native & induced),
            "known_corners_among_those": len(known & native),
            "direct_only_native_words": len(direct_only),
            "distinct_words_integrated": len(words),
            "new_words_added": len(new) + len(direct_only),
        },
        "sector151_labels": {
            "new_daughters": encode_words(new),
            "direct_only": encode_words(direct_only),
            "known_T1_corners_not_added": encode_words(known),
            "native_words_with_direct_terms": encode_words(native),
        },
        "sector151_labels_sha256": hashlib.sha256(json.dumps(encode_words(words)).encode()).hexdigest(),
        "other_supports_sha256": {
            "sector87": hashlib.sha256(json.dumps(encode_words(l87)).encode()).hexdigest(),
            "sector213": hashlib.sha256(json.dumps(encode_words(words213)).encode()).hexdigest(),
            "mask94": hashlib.sha256(json.dumps(encode_words(released_94_158[94]["words"])).encode()).hexdigest(),
            "mask158": hashlib.sha256(json.dumps(encode_words(released_94_158[158]["words"])).encode()).hexdigest(),
            "mask220_open_and_native": hashlib.sha256(json.dumps(encode_words(open87["220"] | words220)).encode()).hexdigest(),
        },
        "open_after_by_mask": {str(m): n for m, n in OPEN_AFTER.items()},
        "open_after_labels_sha256": hashlib.sha256(json.dumps(encode_words(open_after)).encode()).hexdigest(),
        "open_after_213_87_151_94_158_labels_sha256": hashlib.sha256(json.dumps(encode_words(open_final)).encode()).hexdigest(),
        "checks": checks,
    }


def main():
    import argparse
    from pathlib import Path

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    doc = ledger()
    args.output.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("status_counts", "sector151", "open_after_by_mask")}, indent=1))


if __name__ == "__main__":
    main()
