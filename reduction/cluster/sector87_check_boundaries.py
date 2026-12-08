"""Two-boundary consistency of the sector-87 scalar tables and the two known words.

For every word and order the s4 and s0 transports must agree within the sum
of their propagated L1 error estimates.  The two archived T1 corner words must
reproduce the published kernels at the same point.  Provenance of both
boundary transports per endpoint: sector213_check_boundaries.provenance with
the sector-87 rows.
"""

import argparse
import gzip
import json
from pathlib import Path

import mpmath as mp

import sector213_check_boundaries as provenance213
from sector87_family import ROOT
from sector87_masters import ORDER, verify_basis

# Boundary provenance is the sector-213 check (pinned published transport file,
# ancillary s4/s0 sources at their recorded coordinates, all physical sheets
# checked, rank 38), applied to the six sector-87 rows 5, 6, 20, 21, 41, 42.
provenance213.ORDER = ORDER

PUBLISHED = ROOT / "reduction/fixtures/two-loop-gg-shared-five-line-T1-physical.json"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("scalars", type=Path, nargs="+")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    mp.mp.dps = 50
    pub = json.loads(PUBLISHED.read_bytes())["points"]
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
        prov = provenance213.provenance(doc["point"], doc)
        # Measured s4 - s0 of the six T1 rows used here (the transports do differ).
        canon = {r["published_row"]: r["coefficients"] for r in json.loads(provenance213.BANKS[doc["point"]].read_bytes())["canonical"]}
        tdiff = {
            str(r): [mp.nstr(abs(mp.mpc(x["re"], x["im"]) - mp.mpc(x["alternate_re"], x["alternate_im"])), 3) for x in canon[r]]
            for r in ORDER
        }
        tmax = max(abs(mp.mpc(x["re"], x["im"]) - mp.mpc(x["alternate_re"], x["alternate_im"])) for r in ORDER for x in canon[r])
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
            "T1_rows_abs_s4_minus_s0_by_weight_0_4": tdiff,
            "T1_rows_max_abs_s4_minus_s0": mp.nstr(tmax, 3),
            "words": len(doc["words"]),
            "comparisons": n,
            "max_abs_boundary_difference": mp.nstr(worst, 6),
            "max_fraction_of_combined_estimate": mp.nstr(ratio, 6),
            "known_words_T1_rows": known,
            "known_words_max_scaled_difference": mp.nstr(kgap, 6),
        }
    report["verify_basis"] = verify_basis()
    print(json.dumps(report, indent=1))
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
