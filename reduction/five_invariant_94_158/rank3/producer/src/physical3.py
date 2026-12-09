"""Real master transport of the reconstructed rank-3 word(s) at the 500 GeV event.

For the selected words only (OVERLAPS with the existing fixed-chart physical contribution of
mask 158, never independent additions): object restricted to the 500 GeV chart -> exact b(eps);
Born-first kernels K_{c,r} = sum_w W_{w,c} b_{w,r} in both all-spin flavour projections
(n_l^1 = D0937+D0939 per light flavour, n_l^0 = D0496), exactly over Q, also from the archived
exact 500 GeV map (must be identical); signed series with the transported T1 rows from BOTH
stored boundaries (s4, s0) and the physical principal-sheet roots; Born interference (GeV^-2).
Sheet controls: conjugated masters, flipped root sign.  paper1: raw word integrals from the
paper1 T1 bank (s4 and s0).  Timings: object load / chart specialisation (cold, then warm
repeat in-process) / kernels / boundary-bank load / transport, separately.

usage: python -B physical3.py OUT.json OBJ1.json.gz [OBJ2 ...]
"""

import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import evalobj3  # noqa: E402
import sparse3 as S  # noqa: E402,F401
import physical_block as PB  # noqa: E402  (rank<=2 campaign, read-only)
import probe  # noqa: E402

import sector94_158_physical as PH  # noqa: E402
from sector94_158_map import ROWS, mask  # noqa: E402
from sector94_158_weights import load as load_weights  # noqa: E402
from sector213_fast import Prepared  # noqa: E402
from sector213_rational import Laurent  # noqa: E402
from sector213_release_weights import COLUMNS, FLAVOURS  # noqa: E402
from project_undotted_daughters import interference  # noqa: E402

M = S.M


def specialise(objs, chart, den):
    ent = {}
    for o in objs:
        ent.update(PB.to_map_format(o.restrict(chart[1:], chart[0]), den))
    return ent


def physical_500(objs, W, T):
    chart = [Q(x) for x in W["chart"]]
    t = time.perf_counter()
    mdoc, den, map_entries, rootlab, map_sha = PH.read_map(probe.PORT / f"map-{M}-500.json.gz", M)
    T["archived_map_read"] = time.perf_counter() - t
    t = time.perf_counter()
    obj_entries = specialise(objs, chart, den)
    T["chart_specialisation_cold"] = time.perf_counter() - t
    t = time.perf_counter()
    specialise(objs, chart, den)
    T["chart_specialisation_warm_repeat"] = time.perf_counter() - t
    block = set(obj_entries)
    same = all(obj_entries[w] == map_entries[w] for w in block)
    rows_T1 = ROWS[M]
    t = time.perf_counter()
    bank, bank_sha = PH.load_bank(chart, rows_T1)
    T["boundary_bank_load_500GeV"] = time.perf_counter() - t
    rootvals, root_report = PH.physical_roots(chart, rootlab.values())
    rv = {r: (rootvals[lab] if lab else mp.mpc(1)) for r, lab in rootlab.items()}
    wrows = [r for r in W["rows"] if mask(r[0]) == M and tuple(r[0]) in block]
    born = {f: FLAVOURS[f]["Born"] for f in FLAVOURS}
    cols = sorted(born.values())
    out = {"words": sorted(list(w) for w in block), "exact_500GeV_map_identical": same, "map_sha256": map_sha,
           "T1_bank_sha256": bank_sha, "roots": root_report,
           "note": "overlap with the existing fixed-chart physical contribution of the mask; not an increment"}
    t = time.perf_counter()
    K = {}
    for label, ent in (("object", obj_entries), ("archived_map", {w: map_entries[w] for w in block})):
        Sx = PH.word_series(ent, den, rows_T1)
        prep = Prepared(Sx, W["factors"], len(rows_T1))
        K[label], deep = PH.contract(prep, wrows, block, cols)
        if label == "object":
            out["weight5_kernel_entries"] = len(deep)
    out["kernels_identical_object_vs_archived_map"] = all(
        [s.c for s in K["object"][c][p]] == [s.c for s in K["archived_map"][c][p]] and
        [s.v for s in K["object"][c][p]] == [s.v for s in K["archived_map"][c][p]] for c in cols for p in (0, 1))
    T["kernels_both_flavours_object_and_archived"] = time.perf_counter() - t
    t = time.perf_counter()
    phys = {}
    for f, c in born.items():
        Kr, Ki = K["object"][c]
        ser = PH.signed(Kr, Ki, bank, rows_T1, rv)
        mt = W["mt_GeV"] if f.startswith("n_l^1") else W["mt_GeV_D0496"]
        lau = {b: [PH.text(z) for z in v] for b, (v, e) in ser.items()}
        inter = {b: interference(lau[b], mt) for b in bank}
        d = ser["s4"][0][-1] - ser["s0"][0][-1]
        bound = ser["s4"][1][-1] + ser["s0"][1][-1]
        phys[f] = {"column": COLUMNS[c], "laurent_orders_-4..0": lau,
                   "L1_transport_error": {b: [mp.nstr(x, 6) for x in e] for b, (v, e) in ser.items()},
                   "finite_raw_interference_GeV^-2": {b: inter[b]["twice_real_raw_measure_GeV_minus2"][-1] for b in bank},
                   "finite_exp_gammaE_interference_GeV^-2": {b: inter[b]["finite_with_exp_2gammaE_epsilon_GeV_minus2"] for b in bank},
                   "s4_minus_s0_finite_abs": mp.nstr(abs(d), 6), "combined_L1_bound_finite": mp.nstr(bound, 6),
                   "s4_s0_within_bound": bool(abs(d) <= bound)}
        conj = {"s4": {r: ([z.conjugate() for z in v[0]], v[1]) for r, v in bank["s4"].items()}}
        cz = PH.signed(Kr, Ki, conj, rows_T1, rv)["s4"][0][-1]
        ref = abs(ser["s4"][0][-1])
        rel = (lambda z: mp.nstr(abs(z - ser["s4"][0][-1]) / ref, 6)) if ref else (lambda z: "reference exactly 0; abs change " + mp.nstr(abs(z), 6))
        phys[f]["conjugated_masters_relative_change"] = rel(cz)
        if any(rootlab.values()):
            fl = {r: (-v if rootlab[r] else v) for r, v in rv.items()}
            fz = PH.signed(Kr, Ki, {"s4": bank["s4"]}, rows_T1, fl)["s4"][0][-1]
            phys[f]["root_sign_flipped_relative_change"] = rel(fz)
    T["transport_and_interference"] = time.perf_counter() - t
    out["physical_projections"] = phys
    return out


def main():
    out = sys.argv[1]
    paths = sys.argv[2:]
    mp.mp.dps = 60
    Laurent.CAP = 10
    T = {}
    t0 = time.perf_counter()
    t = time.perf_counter()
    W = load_weights(probe.PORT / "weights.json.gz")
    T["weights_load"] = time.perf_counter() - t
    t = time.perf_counter()
    objs = [evalobj3.load(p) for p in paths]
    T["object_load"] = time.perf_counter() - t
    doc = {"schema": f"ttH-rank3-{M}-physical-v1", "objects": paths, "per_word": {}, "seconds": T}
    for o in objs:
        Tw = {}
        doc["per_word"][str(list(o.word))] = {"500_GeV": physical_500([o], W, Tw), "seconds": Tw}
    if len(objs) > 1:
        Tb = {}
        doc["union_of_selected_words"] = {"500_GeV": physical_500(objs, W, Tb), "seconds": Tb}
    # paper1 raw word integrals (both boundaries); paper1_raw computes its own timings
    for o in objs:
        doc["per_word"][str(list(o.word))]["paper1"] = PB.paper1_raw(M, _HvarShim(o))
    T["total"] = time.perf_counter() - t0
    Path(out).write_text(json.dumps(doc, indent=1) + "\n")
    summ = {}
    for w, v in doc["per_word"].items():
        p = v["500_GeV"]
        summ[w] = {"map_identical": p["exact_500GeV_map_identical"], "kernels_identical": p["kernels_identical_object_vs_archived_map"],
                   "interference": {f: x["finite_raw_interference_GeV^-2"] for f, x in p["physical_projections"].items()},
                   "s4_s0_ok": all(x["s4_s0_within_bound"] for x in p["physical_projections"].values()),
                   "paper1_within_bound": v["paper1"]["all_words_within_transport_bound"]}
    if "union_of_selected_words" in doc:
        p = doc["union_of_selected_words"]["500_GeV"]
        summ["union"] = {"interference": {f: x["finite_raw_interference_GeV^-2"] for f, x in p["physical_projections"].items()},
                         "kernels_identical": p["kernels_identical_object_vs_archived_map"]}
    print(json.dumps(summ, indent=1))


class _HvarShim:
    """Adapter so the rank<=2 paper1_raw (expects .hvar and restrict(x, h)) accepts a rank-3 object."""
    hvar = True

    def __init__(self, o):
        self.o = o

    def restrict(self, x, h):
        return self.o.restrict(x, h)


if __name__ == "__main__":
    main()
