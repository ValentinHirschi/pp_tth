"""Compare the exact IBP reduction of the six-line light-triangle top sector with the frozen MB anchors.

  python -B anchors.py coeffs.json mb-anchors.json OUT.json

Order of work: mb.py wrote mb-anchors.json (with the sha256 of its prediction payload) before this
script computed any reduction; this script refuses to run if the stored payload hash does not match.
Reduction: ibp.Reducer at exact rational D on the native D096 family (sectors of the six-line top
sector, no dots, numerators up to 2), masters by compute.eval_master at s = 1, converted to the
Euclidean region:  J(s = -1) = J(s = 1) / exp(-i pi dim),  dim = D - 6 (+1 for the ISP numerator).
"""
from fractions import Fraction as Fr
import hashlib
import json
import sys
import time

import mpmath as mp

from common import file_sha, write_json
from ibp import Family, Reducer, seeds_for, subsectors
import compute

EXPECTED_PROPS = [{"k2": 1}, {"k2": -1, "p1": -1, "p2": -1}, {"k1": 1}, {"k1": 1, "k2": 1},
                  {"k1": 1, "k2": 1, "p1": 1, "p2": 1}, {"k2": 1, "p1": 1}]  # g1, g2, r+g1, r, r+q, l


def main(cpath, mbpath, outp):
    t0 = time.perf_counter()
    MB = json.load(open(mbpath))
    payload = json.dumps(MB["anchors"], sort_keys=True)
    assert hashlib.sha256(payload.encode()).hexdigest() == MB["predictions_sha256"], "MB predictions altered"
    C = json.load(open(cpath))
    r = C["graphs"]["D096"]
    props = [dict(p) for p in r["family"]["props"]]
    assert props == EXPECTED_PROPS and r["family"]["isps"][0] == 3, ("D096 family differs from the MB routing", props)
    fam = Family("D096", props, r["family"]["isps"])
    mp.mp.dps = 30
    out = {"schema": "qqbar-incoming-nonabelian-anchors/1",
           "inputs_sha256": {"coeffs": file_sha(cpath), "mb-anchors": file_sha(mbpath)},
           "mb_predictions_sha256_verified": MB["predictions_sha256"], "rows": {}}
    tim = {}
    worst = 0.0
    for Dq in (Fr(26, 5), Fr(23, 5)):
        for kind, nu in (("scalar", (1, 1, 1, 1, 1, 1, 0)), ("k1p1", (1, 1, 1, 1, 1, 1, -1))):
            ta = time.perf_counter()
            red = Reducer(fam, Dq)
            red.run(seeds_for(fam, subsectors(63, 6), 0, 2))
            expr = red.reduce({nu: Fr(1)})
            eps = (4 - mp.mpf(Dq.numerator) / Dq.denominator) / 2
            val = sum(mp.mpf(c.numerator) / c.denominator * compute.eval_master(fam, k, eps) for k, c in expr.items())
            Dm = mp.mpf(Dq.numerator) / Dq.denominator
            dim = Dm - 6 + (1 if kind == "k1p1" else 0)
            eucl = val / mp.expj(-mp.pi * dim)
            key = "%s|%s" % (Dq, kind)
            row = {"reduction_masters": {",".join(map(str, k)): str(v) for k, v in expr.items()},
                   "reduction_euclidean": [mp.nstr(mp.re(eucl), 20), float(mp.im(eucl))]}
            a = MB["anchors"].get(key)
            if a and a.get("complete"):
                hs = sorted(a["value"], key=float)
                mbv = a["value"][hs[0]][0]   # finest step
                row["mb"] = mbv
                row["mb_step_difference_rel"] = a["step_difference_rel"]
                row["rel_diff"] = float(abs(mp.re(eucl) - mbv) / abs(mbv))
                worst = max(worst, row["rel_diff"])
            else:
                row["mb"] = None
                row["note"] = "no MB anchor (a term lacks a straight contour; see mb-anchors.json)"
            out["rows"][key] = row
            tim[key] = time.perf_counter() - ta
            print(key, row["reduction_euclidean"], row.get("mb"), row.get("rel_diff"), flush=True)
    out["max_rel_diff"] = worst
    write_json(outp, out, {"per_row_seconds": tim, "total": time.perf_counter() - t0})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
