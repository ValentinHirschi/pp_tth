"""Survey of the numerator-rank-3 words of native mask 158 (selection evidence).

For every rank-3 word (stable ID = the 11-index native word, as in cert-158 / the archived map):
  * numerator content, dots, ptbar-carrying rank (d7 + k.ptbar);
  * per-entry certified degrees (cert-158, original variables) and h degree (hsurvey-158);
  * dense tensor-grid size the rank<=2 recon.py would need for this word alone (h symbolic);
  * fixed-event 500 GeV physical weight: the word's own exact Born-projection contribution
    W_{w,c} * I_w in both flavour projections, from the ARCHIVED exact 500 GeV map (all 580 words)
    and the stored T1 bank (s4).  These single-word numbers are overlaps with the existing
    fixed-chart physical contribution, used only to rank the words.
Reads only; writes OUT.json.

usage: python -B survey3.py OUT.json [MASK=158]   (mask 94: pt-carrying d8/k.pt; poly vars t13,t23)
"""

import gzip
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "five-invariant-s94-158-1ghWpD0n"
sys.path.insert(0, str(OLD / "src"))
import probe  # noqa: E402
from block import features  # noqa: E402

import sector94_158_physical as PH  # noqa: E402
from sector94_158_map import ROWS, mask  # noqa: E402
from sector94_158_weights import load as load_weights  # noqa: E402
from sector213_fast import Prepared  # noqa: E402
from sector213_rational import Laurent  # noqa: E402
from sector213_release_weights import FLAVOURS  # noqa: E402
from project_undotted_daughters import interference  # noqa: E402

M = 158


def main():
    global M
    out = sys.argv[1]
    if len(sys.argv) > 2:
        M = int(sys.argv[2])
    mp.mp.dps = 50
    Laurent.CAP = 10
    t0 = time.perf_counter()
    cert = json.loads(gzip.decompress((OLD / f"out/cert/cert-{M}.json.gz").read_bytes()))
    hs = {(tuple(w), r): d for w, r, d in json.loads((OLD / f"out/den/hsurvey-{M}.json").read_text())["entries_h_degree"]}
    ents = {}
    for w, r, ex, dg in cert["entries"]:
        ents.setdefault(tuple(w), []).append((r, ex, dict(dg, h=hs[(tuple(w), r)])))
    W = load_weights(probe.PORT / "weights.json.gz")
    chart = [Q(x) for x in W["chart"]]
    mdoc, den, mapent, rootlab, map_sha = PH.read_map(probe.PORT / f"map-{M}-500.json.gz", M)
    rows_T1 = ROWS[M]
    bank, bank_sha = PH.load_bank(chart, rows_T1)
    rootvals, _ = PH.physical_roots(chart, rootlab.values())
    rv = {r: (rootvals[lab] if lab else mp.mpc(1)) for r, lab in rootlab.items()}
    born = {f: FLAVOURS[f]["Born"] for f in FLAVOURS}
    cols = sorted(born.values())
    wrow = {tuple(r[0]): r for r in W["rows"] if mask(r[0]) == M}
    sel = []
    for w in sorted(ents):
        dots, pt, tot, num = features(w, M)
        if tot != 3:
            continue
        es = ents[w]
        mx = lambda k: max(d[k] for _, _, d in es)
        pv, rvv = (("t14", "t24"), ("t13", "t23")) if M == 158 else (("t13", "t23"), ("t14", "t24"))
        dense = (mx("eps") + 2) * (mx("h") + 2) * (mx(pv[0]) + 1) * (mx(pv[1]) + 1) * \
            (mx("s") + 2) * (mx(rvv[0]) + 2) * (mx(rvv[1]) + 2)
        rec = {"word": list(w), "dots": dots, "ptbar_rank": pt, "pt_carrying_rank": pt, "numerators": {k: v for k, v in num.items() if v},
               "entries": len(es), "rows": [r for r, _, _ in es],
               "max_degree": {k: mx(k) for k in ("eps", "h", "s", "t13", "t23", "t14", "t24", "rat", "poly", "kin", "joint1")},
               "dense_grid_points_word_alone": dense,
               "in_weights_rows": w in wrow}
        if w in wrow and w in mapent:
            S = PH.word_series({w: mapent[w]}, den, rows_T1)
            prep = Prepared(S, W["factors"], len(rows_T1))
            K, _ = PH.contract(prep, [wrow[w]], {w}, cols)
            phys = {}
            for f, c in born.items():
                Kr, Ki = K[c]
                ser = PH.signed(Kr, Ki, {"s4": bank["s4"]}, rows_T1, rv)
                mt = W["mt_GeV"] if f.startswith("n_l^1") else W["mt_GeV_D0496"]
                lau = [PH.text(z) for z in ser["s4"][0]]
                phys[f] = float(mp.mpf(interference(lau, mt)["twice_real_raw_measure_GeV_minus2"][-1]))
            rec["finite_raw_interference_500GeV_s4_GeV^-2"] = phys
        sel.append(rec)
    doc = {"schema": f"ttH-rank3-{M}-survey-v1", "mask": M, "rank3_words": len(sel),
           "archived_map_sha256": map_sha, "T1_bank_sha256": bank_sha,
           "seconds": time.perf_counter() - t0, "words": sel}
    Path(out).write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: v for k, v in doc.items() if k != "words"}))


if __name__ == "__main__":
    main()
