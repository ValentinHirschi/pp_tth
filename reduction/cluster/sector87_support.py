"""Sector-87 open-daughter ledger, stacked on the tracked sector-213 ledger.

Reuses the chain and the mask bookkeeping of ``sector213_support`` (the same
unchanged ordinary chain 223 -> 95/159/221 on the D0937+D0939 helicity packet
and the archived H11 sources) and the tracked sector-213 ledger fixture:

    open after the sector-213 release           2,722 (masks 87,151,220,94,158)
    integrated by this release (mask 87)          551 new daughters
    open after sectors 213 and 87               2,171 (masks 151,220,94,158)

Hard checks: the 551 new sector-87 daughters are exactly the mask-87 labels the
sector-213 ledger lists as open; they are disjoint from the 551 sector-213
daughters and from every other mask; the two sector-87 T1 corner words are
among the twelve previously integrated T1 words; the 46 native sector-87
words that are also daughters are counted once; and the 18 direct-only words
are not five-line daughters (so they are not part of the 3,273).
The 571 labels (553 daughters + 18 direct-only) are written out in full.
"""

import hashlib
import json
from collections import Counter

import sector213_support as s213
from sector213_support import encode_words

from sector87_family import ROOT, SECTOR, mask

LEDGER213 = ROOT / "reduction/fixtures/two-loop-gg-sector213-ledger.json"
OPEN_MASKS_AFTER = (151, 220, 94, 158)
EXPECTED_OPEN_AFTER = {151: 551, 220: 540, 94: 540, 158: 540}


def ledger():
    raw213 = LEDGER213.read_bytes()
    prev = json.loads(raw213)
    chart, natives, _, daughters = s213._chain()
    if prev["chart"] != chart:
        raise ValueError("sector-213 ledger belongs to another event")
    five, _, _, _ = s213._split(natives, daughters)
    t1 = {tuple(r["word"]) for r in json.loads(s213.T1_PHYSICAL.read_bytes())["points"]["500_GeV"]["two_boundary_scalar_integrals"]}
    induced87 = {w for w in five if mask(w) == SECTOR}
    native87 = {w for src in natives for w in src if mask(w) == SECTOR}
    known87 = induced87 & t1
    new87 = induced87 - t1
    direct_only = native87 - induced87
    open213 = {tuple(int(x) for x in s.split(",")) for m in prev["open_after_labels_by_mask"].values() for s in m}
    open213_87 = {tuple(int(x) for x in s.split(",")) for s in prev["open_after_labels_by_mask"][str(SECTOR)]}
    daughters213 = {w for w in five if mask(w) == 213}
    open_after = open213 - new87
    per_mask = Counter(mask(w) for w in open_after)
    overlap = native87 & induced87
    checks = {
        "sector213_ledger_sha256_matches_its_label_list": hashlib.sha256(json.dumps(encode_words(open213)).encode()).hexdigest()
        == prev["open_after_labels_sha256"],
        "open_before_this_release_2722": len(open213) == 2722,
        "sector87_daughters_553": len(induced87) == 553 and len(known87) == 2 and len(new87) == 551,
        "new_daughters_equal_open_mask87_labels_of_sector213_ledger": new87 == open213_87,
        "known_corners_among_twelve_T1": len(t1) == 12 and known87 <= t1,
        "disjoint_from_sector213_daughters": not (induced87 & daughters213),
        "all_words_mask_87": all(mask(w) == SECTOR for w in induced87 | direct_only),
        "open_after_2171": len(open_after) == 2171,
        "open_after_masks": dict(per_mask) == EXPECTED_OPEN_AFTER,
        "no_sector87_left_open": not any(mask(w) == SECTOR for w in open_after),
        "direct_overlap_46_counted_once": len(overlap) == 46 and len(native87) == 64 and len(direct_only) == 18
        and len(induced87 | direct_only) == 571 and not (direct_only & five),
    }
    bad = [k for k, v in checks.items() if v is not True]
    if bad:
        raise ValueError(f"ledger checks failed: {bad}")
    return {
        "schema": "ttH-sector87-open-daughter-ledger-v1",
        "scope": (
            "Five-line daughters of the six-line triangle chains 95/159/221 (via 223) at the archived 500 GeV "
            "event, after the sector-213 release (previous ledger, pinned) and this sector-87 release. Only mask 87 "
            "changes status here. Words are comma-joined 11-slot native exponents."
        ),
        "chart": chart,
        "previous_ledger": str(LEDGER213.relative_to(ROOT)),
        "previous_ledger_sha256": hashlib.sha256(raw213).hexdigest(),
        "status_counts": {
            "open_before_this_release": len(open213),
            "integrated_now_sector87_new_daughters": len(new87),
            "open_after_this_release": len(open_after),
        },
        "sector87": {
            "daughters": len(induced87),
            "new_daughters": len(new87),
            "known_T1_corners": len(known87),
            "native_words": len(native87),
            "native_words_that_are_daughters_counted_once": len(overlap),
            "known_corners_among_those": len(known87 & overlap),
            "direct_only_native_words": len(direct_only),
            "distinct_words_integrated": len(induced87 | direct_only),
            "new_words_added": len(new87) + len(direct_only),
        },
        "sector87_labels": {
            "new_daughters": encode_words(new87),
            "direct_only": encode_words(direct_only),
            "known_T1_corners_not_added": encode_words(known87),
            "native_words_with_direct_terms": encode_words(native87),
        },
        "sector87_labels_sha256": hashlib.sha256(json.dumps(encode_words(induced87 | direct_only)).encode()).hexdigest(),
        "open_after_by_mask": {str(m): per_mask[m] for m in OPEN_MASKS_AFTER},
        "open_after_labels_by_mask": {str(m): encode_words(w for w in open_after if mask(w) == m) for m in OPEN_MASKS_AFTER},
        "open_after_labels_sha256": hashlib.sha256(json.dumps(encode_words(open_after)).encode()).hexdigest(),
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
    print(json.dumps({k: doc[k] for k in ("status_counts", "sector87", "open_after_by_mask", "open_after_labels_sha256")}, indent=1))


if __name__ == "__main__":
    main()
