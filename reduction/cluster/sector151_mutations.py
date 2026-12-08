"""Signed recomputation and mutation tests of the sector-151 release.

Signed test (must pass).  The Born increments of both flavours and the D0496
fit series are recomputed from the *raw signed input* alone (571 labels, the
partition and the exact packed weights written by the release) contracted per
word with the 571 per-word scalar series, for every disjoint set and both
boundaries, and must equal the release (raw orders and finite with
exp(2 gamma_E eps)).  The signs of every contribution are reported.

Mutations (each must be rejected by the check named):
  signed_weight_sign_flip          one direct-only word's D0496 Born weight negated -> signed recomputation
  signed_weight_dropped            one new daughter removed from the input          -> signed recomputation
  corner_counted_as_new            a rows-43/44 corner moved into the new set       -> ledger (double counting)
  new_daughter_dropped             one new daughter dropped from the ledger         -> ledger (exact support)
  fit_c_prime_halved               column 38 halved                                 -> (2+3eps)c' = column 37 check
  fit_set_algebra                  'new' fit series of one set shifted              -> set-algebra check
  tracked_sector87_fixture_edited  one digit of the tracked sector-87 cumulative   -> pinned SHA / prior checks
  tracked_sector213_increment_edited  the D0496 213 increment changed            -> recomputation from tracked scalars

    python -B sector151_mutations.py RELEASE.json.gz SIGNED_INPUT.json.gz SCALARS_500.json.gz OUT.json [--skip-ledger]
"""

import argparse
import gzip
import json
import shutil
import sys
import tempfile
import time
from pathlib import Path

import mpmath as mp

import sector151_family  # noqa: F401
from project_light_box_pair import weighted_jets
from project_undotted_daughters import interference
from sector213_release import column_rows, mpc_text

import sector151_weights as W

FLAV_COL = {"n_l^1_D0937+D0939": 16, "n_l^0_D0496": 33}
DISJOINT = ("new_daughters", "direct_only", "known_two_T1_rows")


def signed(raw, scalars, mt, sets=DISJOINT):
    """Born interferences and fit series per disjoint set from the raw signed input + per-word scalars."""
    factors = raw["factors"]
    rows = {tuple(r[0]): r for r in raw["rows"]}
    part = {k: {tuple(w) for w in v} for k, v in raw["partition"].items()}
    out = {}
    for label in sets:
        sel = part[label]
        sub = [rows[w] for w in sorted(sel) if w in rows]
        out[label] = {}
        for b in ("s4", "s0"):
            tab = {w: scalars[w][b] for w in sel}
            jets = {c: [mp.mpc(*z) for z in weighted_jets(column_rows(sub, c), factors, tab)] for c in (*FLAV_COL.values(), W.FIT_SHIFT, W.FIT_C)}
            out[label][b] = {f: interference([mpc_text(z) for z in jets[c]], mt) for f, c in FLAV_COL.items()}
            fs = W.fit_series(jets[W.FIT_SHIFT], jets[W.FIT_C])
            out[label][b]["fit_full"] = interference([mpc_text(z) for z in fs["full_c(eps+1)(eps+2)"]], mt)
    return out


def gap(a, b):
    xs = [*a["twice_real_raw_measure_GeV_minus2"], a["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
    ys = [*b["twice_real_raw_measure_GeV_minus2"], b["finite_with_exp_2gammaE_epsilon_GeV_minus2"]]
    return max(abs(mp.mpf(x) - mp.mpf(y)) / max(mp.mpf("1e-12"), abs(mp.mpf(y))) for x, y in zip(xs, ys))


def compare(rel, mine):
    worst = mp.mpf(0)
    for label in mine:
        for b in ("s4", "s0"):
            for f in FLAV_COL:
                worst = max(worst, gap(mine[label][b][f], rel["Born_interference_GeV_minus2"][f][label][b]))
            worst = max(worst, gap(mine[label][b]["fit_full"],
                                   rel["fit_sensitivity_D0496"]["by_set"][label][b]["full_c(eps+1)(eps+2)"]["Born_interference_GeV_minus2"]))
    return worst


def rejected(fn):
    try:
        fn()
    except (ValueError, SystemExit) as e:
        return str(e)[:160]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("release", type=Path)
    ap.add_argument("signed_input", type=Path)
    ap.add_argument("scalars", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--skip-ledger", action="store_true", help="skip the two ledger mutations (each reruns the chain)")
    args = ap.parse_args()
    mp.mp.dps = 50
    t0 = time.perf_counter()
    rel = json.loads(gzip.decompress(args.release.read_bytes()))
    raw = json.loads(gzip.decompress(args.signed_input.read_bytes()))
    sdoc = json.loads(gzip.decompress(args.scalars.read_bytes()))
    scalars = {tuple(x["word"]): {b: (-4, [mp.mpc(*z) for z in x[b]["laurent"]]) for b in ("s4", "s0")} for x in sdoc["words"]}
    mt = json.loads(gzip.decompress(W.PACKET.read_bytes()))["point"]["top_mass_GeV"]
    if raw["columns"] != list(W.COLUMNS) or len(raw["labels_571"]) != 571:
        raise ValueError("signed input does not carry the 39 sector-151 columns and 571 labels")

    # ---- signed recomputation (must agree) ----
    mine = signed(raw, scalars, mt)
    worst = compare(rel, mine)
    if worst > mp.mpf("1e-25"):
        raise ValueError(f"signed recomputation from the raw input differs from the release: {worst}")
    signs = {f: {label: {"raw_finite_s4": rel["Born_interference_GeV_minus2"][f][label]["s4"]["twice_real_raw_measure_GeV_minus2"][-1],
                         "sign": "+" if mp.mpf(rel["Born_interference_GeV_minus2"][f][label]["s4"]["twice_real_raw_measure_GeV_minus2"][-1]) > 0 else "-"}
                 for label in ("new_daughters", "direct_only", "new", "new_direct_native_part", "new_induced_part", "known_two_T1_rows")}
             for f in FLAV_COL}
    report = {"signed_recomputation_max_relative_difference": mp.nstr(worst, 3), "signs_s4": signs, "mutations": {}}
    t_signed = time.perf_counter() - t0

    def mut_signed(edit, sets):
        r2 = json.loads(json.dumps(raw))
        edit(r2)
        m2 = signed(r2, scalars, mt, sets)
        w = compare(rel, m2)
        if w > mp.mpf("1e-25"):
            raise ValueError(f"signed recomputation differs: {mp.nstr(w, 3)}")

    def flip(r2):
        w0 = r2["partition"]["direct_only"][0]
        for r in r2["rows"]:
            if r[0] == w0:
                (s, re), (s2, im) = r[2 + 33]
                r[2 + 33] = [[s, [-x for x in re]], [s2, [-x for x in im]]]

    def drop(r2):
        w0 = r2["partition"]["new_daughters"][0]
        r2["rows"] = [r for r in r2["rows"] if r[0] != w0]

    report["mutations"]["signed_weight_sign_flip"] = rejected(lambda: mut_signed(flip, ("direct_only",)))
    report["mutations"]["signed_weight_dropped"] = rejected(lambda: mut_signed(drop, ("new_daughters",)))

    # ---- fit-column mutations ----
    import sector151_release as R

    def fit_mut(kind):
        res = json.loads(json.dumps(rel["results"]))
        if kind == "halve":
            for lab in res[W.COLUMNS[W.FIT_C]]:
                for b in res[W.COLUMNS[W.FIT_C]][lab]:
                    e = res[W.COLUMNS[W.FIT_C]][lab][b]
                    e["laurent"] = [[str(mp.mpf(x) / 2), str(mp.mpf(y) / 2)] for x, y in e["laurent"]]
        else:  # shift both fit columns of one set consistently (passes (2+3eps)c', breaks the set algebra)
            for col in (W.FIT_SHIFT, W.FIT_C):
                e = res[W.COLUMNS[col]]["direct_only"]["s4"]
                e["laurent"][-1] = [str(mp.mpf(e["laurent"][-1][0]) * (1 + mp.mpf("1e-3")) + mp.mpf("1e-20")), e["laurent"][-1][1]]
        R.fit_sensitivity(res, mt)

    report["mutations"]["fit_c_prime_halved"] = rejected(lambda: fit_mut("halve"))
    report["mutations"]["fit_set_algebra"] = rejected(lambda: fit_mut("algebra"))

    # ---- tracked-fixture mutations for the cumulative ----
    import sector151_release_cumulative as C

    with tempfile.TemporaryDirectory() as tmp:
        def cum_mut(which):
            saved = dict(C.CUMULATIVE)
            p = Path(tmp) / f"{which}.json"
            shutil.copy(C.CUMULATIVE[87 if which == "87" else 213], p)
            d = json.loads(p.read_text())
            fl = d["flavours"]["n_l^0_D0496"]["boundaries"]["s4"]
            if which == "87":
                x = fl["previous"]["twice_real_raw_measure_GeV_minus2"]
                x[-1] = x[-1][:-3] + ("1" if x[-1][-3] != "1" else "2") + x[-1][-2:]
            else:
                x = fl["sector213_new"]["twice_real_raw_measure_GeV_minus2"]
                x[-1] = str(mp.mpf(x[-1]) * (1 + mp.mpf("1e-9")))
            p.write_text(json.dumps(d, indent=1) + "\n")
            C.CUMULATIVE[87 if which == "87" else 213] = p
            argv = sys.argv
            sys.argv = ["x", str(args.release), str(Path(tmp) / "out.json")]
            try:
                C.main()
            finally:
                sys.argv = argv
                C.CUMULATIVE.clear()
                C.CUMULATIVE.update(saved)

        report["mutations"]["tracked_sector87_fixture_edited"] = rejected(lambda: cum_mut("87"))
        report["mutations"]["tracked_sector213_increment_edited"] = rejected(lambda: cum_mut("213"))

    # ---- ledger mutations ----
    if not args.skip_ledger:
        import sector151_support as L

        report["mutations"]["corner_counted_as_new"] = rejected(lambda: L.ledger(fail="corner_into_new"))
        report["mutations"]["new_daughter_dropped"] = rejected(lambda: L.ledger(fail="drop_one_new_label"))
    missed = [k for k, v in report["mutations"].items() if v is None]
    report["all_mutations_rejected"] = not missed
    report["seconds"] = {"signed_recomputation": t_signed, "total": time.perf_counter() - t0}
    args.output.write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "signs_s4"}, indent=1))
    if missed:
        raise ValueError(f"mutations not rejected: {missed}")


if __name__ == "__main__":
    main()
