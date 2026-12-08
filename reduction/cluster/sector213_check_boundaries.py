"""Boundary provenance and two-boundary consistency of the sector-213 scalars.

Provenance (per endpoint): the published scalar transport file is pinned by
SHA-256; its two boundary sources must be the paper-ancillary T1 benchmark
point s4 (T1/benchmarks/s4.m) and the ancillary boundary file s0
(T1/boundaries.m) at their recorded coordinates, with every physical
destination sheet checked, rank 38 and the nine T1 rows used here
(5,6,7,8,17,18,19,39,40) present at weights 0-4 for both boundaries.  The
scalar files must name the same transport SHA.

Consistency: for every word and order the s4 and s0 transports must agree
within the sum of their propagated L1 error estimates.  The two archived T1
corner words must reproduce the published kernels at the same point.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import mpmath as mp

from sector213_family import ROOT
from sector213_masters import ORDER
from sector213_tables import BANKS

PUBLISHED = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"
PUBLISHED_SHA256 = "32fcb1da9b6f6465aee559af476affc9fd45e695bdf3d2576b5abdae1aebd442"
BANK_SHA256 = {
    "500_GeV": "54cf9b888f2d9091421b1e398b5b40379e756a00bd64592d3066cc2363be3528",
    "fixed_mass_paper1": "1ba836a19a6325c1ef936fd1d5b841db53ef0a4840a2f4d53202a79035aea666",
}
ANCILLARY = {
    "s4": {"source_file": "T1/benchmarks/s4.m", "source_coordinates": ["73781", "74098", "-82315", "307009", "-76978", "29929", "15625"]},
    "s0": {"source_file": "T1/boundaries.m", "source_coordinates": ["562/11", "89/11", "-36/13", "305/3", "-52/21", "9/56", "360/197"]},
}


def provenance(point, scalars_doc):
    raw = BANKS[point].read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    bank = json.loads(raw)
    if digest != BANK_SHA256[point] or scalars_doc["T1_bank_sha256"] != digest:
        raise ValueError(f"{point}: T1 transport file differs from the pinned published transport")
    srcs = []
    for src in bank["sources"]:
        b = src["source"]
        exp = ANCILLARY[b]
        if (src["source_file"], src["source_coordinates"]) != (exp["source_file"], exp["source_coordinates"]):
            raise ValueError(f"{point} {b}: boundary is not the expected ancillary source")
        if not src["all_physical_destination_sheets_checked"] or src["rank"] != 38:
            raise ValueError(f"{point} {b}: sheets unchecked or wrong rank")
        srcs.append({k: src[k] for k in ("source", "source_file", "source_coordinates", "source_digits", "verified_digits",
                                         "positive_threshold_height", "accepted_charts", "rank", "all_physical_destination_sheets_checked")})
    if [x["source"] for x in srcs] != ["s4", "s0"]:
        raise ValueError(f"{point}: boundary order")
    rows = {r["published_row"]: r["coefficients"] for r in bank["canonical"]}
    for r in ORDER:
        co = rows.get(r)
        if co is None or [x["weight"] for x in co] != list(range(5)):
            raise ValueError(f"{point}: T1 row {r} missing or not at weights 0-4")
        if any(x[k] is None for x in co for k in ("re", "im", "alternate_re", "alternate_im", "primary_error", "alternate_error")):
            raise ValueError(f"{point}: T1 row {r} lacks a boundary value or error")
    return {
        "transport_file": str(BANKS[point].relative_to(ROOT)),
        "transport_sha256": digest,
        "native_event": bank["native_event"]["coordinates"],
        "graph_stable_id": bank["graph_stable_id"],
        "max_difference_over_combined_errors": bank["max_difference_over_combined_errors"],
        "boundaries": srcs,
        "rows_used_weights_0_4": list(ORDER),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("scalars", type=Path, nargs="+")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 50
    praw = PUBLISHED.read_bytes()
    if hashlib.sha256(praw).hexdigest() != PUBLISHED_SHA256:
        raise ValueError("published T1 kernels differ from the pinned file")
    pub = json.loads(praw)["points"]
    report = {}
    for path in args.scalars:
        doc = json.loads(gzip.decompress(path.read_bytes()))
        worst, ratio, n = mp.mpf(0), mp.mpf(0), 0
        for row in doc["words"]:
            for a, b, ea, eb in zip(
                row["s4"]["laurent"], row["s0"]["laurent"], row["s4"]["L1_transport_error"], row["s0"]["L1_transport_error"]
            ):
                gap = abs(mp.mpc(*a) - mp.mpc(*b))
                allow = mp.mpf(ea) + mp.mpf(eb) + mp.mpf("1e-38") * max(1, abs(mp.mpc(*a)))
                if gap > allow:
                    raise ValueError(f"{path}: boundaries disagree for {row['word']}")
                worst = max(worst, gap)
                ratio = max(ratio, gap / allow)
                n += 1
        prov = provenance(doc["point"], doc)
        known = {}
        ref = pub[doc["point"]]
        if ref["native_chart"] != doc["chart"]:
            raise ValueError("published kernels belong to another event")
        rows = {tuple(r["word"]): r for r in doc["words"]}
        kgap = mp.mpf(0)
        for r in ref["two_boundary_scalar_integrals"]:
            w = tuple(r["word"])
            if w not in rows:
                continue
            for b in ("s4", "s0"):
                mine = [mp.mpc(*z) for z in rows[w][b]["laurent"]]
                for k, z in zip(range(r["first_order"], r["last_order"] + 1), r[b]):
                    kgap = max(kgap, abs(mine[k + 4] - mp.mpc(*z)) / max(1, abs(mp.mpc(*z))))
            known[str(list(w))] = r["T1_row"]
        if len(known) != 2 or kgap > mp.mpf("1e-35"):
            raise ValueError(f"{path}: known T1 corner words differ ({kgap})")
        report[doc["point"]] = {
            "provenance": prov,
            "words": len(doc["words"]),
            "comparisons": n,
            "max_abs_boundary_difference": mp.nstr(worst, 6),
            "max_fraction_of_combined_estimate": mp.nstr(ratio, 6),
            "known_words_T1_rows": known,
            "known_words_max_scaled_difference": mp.nstr(kgap, 6),
        }
    report = {"published_T1_kernels": {"file": str(PUBLISHED.relative_to(ROOT)), "sha256": PUBLISHED_SHA256}, "points": report}
    print(json.dumps(report, indent=1))
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
