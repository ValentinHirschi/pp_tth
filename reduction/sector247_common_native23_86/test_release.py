"""Positive and corruption tests of the native-23/86 (T1[20], T1[21]) release.

Each corruption is applied to an in-memory copy of the tracked inputs (or to a temporary copy of the package, or to one
module constant) and must be rejected: either by the replay's own checks, or because the recomputed projections differ
from the tracked projections.json.  Prints a JSON summary; exits non-zero on any failure.

    python -B -I reduction/sector247_common_native23_86/test_release.py
"""
import copy
import importlib.util
import json
import shutil
import sys
import tempfile
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("native23_86_release", HERE / "release.py")
R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)

BASE = R.load_inputs()
TRACKED = (HERE / "projections.json").read_text()


def fresh():
    return copy.deepcopy(BASE)


def rec(d, key, part="re"):
    return d["coefficients"]["records"][key][part]


def first_nonzero(xs):
    return next(k for k, x in enumerate(xs) if x != "0")


def evidence_json(d, rel, fn):
    f = d["evidence"]["files"][rel]
    s = json.loads(f["text"])
    fn(s)
    f["text"] = json.dumps(s)


def bump_digit(d):
    num = rec(d, "23|n_l^0|16|total|X23")[0]
    i = first_nonzero(num)
    num[i] = str(Fraction(num[i]) + 1)


def flip_sign(d):
    r = rec(d, "86|n_l^1|16|total|X86")
    r[0] = [str(-Fraction(x)) for x in r[0]]


def eps_shift(d):
    for p in ("re", "im"):
        rec(d, "23|n_l^0|16|total|X23", p)[0][:0] = ["0"]


def wrong_parent(d):
    d["coefficients"]["native_masters"]["23"]["chain_sources"] = ["246", "215", "119"]


def census_extra_source(d):
    evidence_json(d, f"{R.EVIDENCE_PRODUCER}/census/census.json", lambda c: c["targets"]["86"]["sources"].append(183))


def ledger_shares(d, run):
    return d["ledger"]["runs"][run]["shares"]


def double_share(d):
    sh = ledger_shares(d, "23|default")
    for k in [k for k in sh if "'from183', 'X23'" in k]:
        sh[k] = 2 * sh[k] % int(k[1:k.index(",")])


def add_215_share_again(d):
    """single-source accounting: the 215-only share counted once more on top of the complete class."""
    sh = ledger_shares(d, "86|default")
    for k in [k for k in sh if "'from215'" in k]:
        sh[k] = 2 * sh[k] % int(k[1:k.index(",")])


def shares_order_independent(d):
    d["ledger"]["runs"]["86|k_alt_ordering"]["shares"] = dict(ledger_shares(d, "86|default"))


def nonfeeding_nonzero(d):
    sh = ledger_shares(d, "23|nonfeeding_plus246")
    k = next(k for k in sh if "'from246', 'X23'" in k)
    sh[k] = 1


def pole_cancellation(d):
    keys = d["ledger"]["poles"]["poles-main-86"]["keys"]
    k = next(iter(keys))
    keys[k]["from246"]["pole_coeffs_mod_p"]["-2"] += 1


def bad_master(d):
    row = next(r for r in d["table"]["canonical"] if r["published_row"] == 21)
    w2 = next(c for c in row["coefficients"] if c["weight"] == 2)
    w2["re"] = str(R.mp.mpf(w2["re"]) * (1 + R.mp.mpf("1e-9")))


def nonzero_weight0(d):
    row = next(r for r in d["table"]["canonical"] if r["published_row"] == 21)
    w0 = next(c for c in row["coefficients"] if c["weight"] == 0)
    w0["re"] = "1e-40"


def drop_weight4(d):
    row = next(r for r in d["table"]["canonical"] if r["published_row"] == 21)
    row["coefficients"] = [c for c in row["coefficients"] if c["weight"] != 4]


def wrong_sheet_anchor(d):
    for ev in d["anchor"]["events"].values():
        for w, v in ev["T1[21]"].items():
            v[1] = str(-R.mp.mpf(v[1]))


def changed_anchor(d):
    v = d["anchor"]["events"]["paper1"]["T1[21]"]["3"]
    v[0] = str(R.mp.mpf(v[0]) * (1 + R.mp.mpf("1e-20")))


def unconverged_deformation(d):
    d["anchor"]["events"]["archived"]["T1[21]_deformation_spread_max"] = "3.6346e-12"   # the weak mu = 1/4 contour


def uncrossed_chart(d):
    d["table"]["top_crossed_paper_chart"] = list(d["table"]["native_paper_chart"])


def swap_rows(d):
    t = d["paper-tables"]["definitions"]
    t["20"], t["21"] = t["21"], t["20"]


def add_root(d):
    t = d["paper-tables"]["definitions"]
    t["20"] = t["20"].replace("Insertion[", "Insertion[sqrtG4*")


def wrong_sector(d):
    d["paper-tables"]["topologies"]["20"][2] = 1


def corrupt_cprime(d):
    num = rec(d, "86|cprime|1|total|X86")[0]
    i = first_nonzero(num)
    num[i] = str(Fraction(num[i]) * 2)


def corrupt_mid(d):
    num = rec(d, "86|n_l^1|16|induced|B214", "im")[0]
    i = first_nonzero(num)
    num[i] = str(-Fraction(num[i]))


def drop_mid_silent(d):
    d["ledger"]["drops"]["23|neg-drop55-23"]["error"] = None


def public_overlap(d):
    d["provenance"]["public_row_union"]["public_rows_at_parent"].append(20)


def privacy_leak(d):
    rel = f"{R.EVIDENCE_PRODUCER}/cluster/fetched/attempts.log"
    leak = "b" + "node017 " + "/" + "ho" + "me/someone/x"     # assembled at run time: this file must stay clean
    d["evidence"]["files"][rel]["text"] += f"\nnode={leak}\n"


def concurrent_lane_named(d):
    rel = f"{R.EVIDENCE_PRODUCER}/cluster/fetched/attempts.log"
    d["evidence"]["files"][rel]["text"] += "\nsee gg-common-native" + "148 run\n"     # assembled: file stays clean


def review_mass_entry(d):
    d["review"]["milestone_mass_entries"]["T1_21"]["n_l0_raw0_GeV_m2"] = "2.97823e-17"


def frozen_series_reinterpreted(d):
    """pretending the frozen binary64 series were computed with float(173.3)"""
    b = d["review"]["blind_born_predictions_GeV_m2"]["n_l0"]["total"]["T1_20"]
    b["binary64_mt"] = copy.deepcopy(b["decimal_mt"])


def review_split_closure(d):
    s = d["review"]["spin_precision_audit"]["T1[20]"]["D0496_spin_split"]["direct"]["P_minus_L68_full"]
    s["finite_raw"] = str(R.mp.mpf(s["finite_raw"]) * 2)


def s95_map(d):
    m = next(x for x in d["s95"]["physical"]["linear_map_from_raw_directions_to_published_T1"] if x["raw"] == "S90_5")
    m["denominator"][-1] = str(Fraction(m["denominator"][-1]) * 2)


CORRUPTIONS = {
    "changed_coefficient_digit": bump_digit, "sign_flip_of_X86": flip_sign, "eps_shift_of_X23": eps_shift,
    "wrong_parent_in_chain_sources": wrong_parent, "census_extra_source": census_extra_source,
    "doubled_183_share": double_share, "single_source_215_added_again": add_215_share_again,
    "order_independent_shares": shares_order_independent, "nonfeeding_parent_nonzero": nonfeeding_nonzero,
    "broken_eps_minus2_cancellation": pole_cancellation, "bad_master_value": bad_master,
    "nonzero_weight0_of_T1_21": nonzero_weight0, "missing_transported_weight": drop_weight4,
    "wrong_causal_sheet_of_anchor": wrong_sheet_anchor, "changed_scalar_anchor": changed_anchor, "unconverged_anchor_deformation": unconverged_deformation,
    "uncrossed_chart": uncrossed_chart, "swapped_row_definitions": swap_rows, "root_added_to_row_20": add_root,
    "wrong_T1_sector": wrong_sector, "corrupted_cprime_chain": corrupt_cprime, "corrupted_mid_function": corrupt_mid,
    "silent_drop_of_mid_55": drop_mid_silent, "public_union_overlap": public_overlap, "privacy_leak": privacy_leak, "concurrent_private_lane_named": concurrent_lane_named,
    "misread_review_mass_entry": review_mass_entry, "frozen_binary64_series_taken_as_valid": frozen_series_reinterpreted,
    "review_spin_split_not_closing": review_split_closure, "s95_linear_map_changed": s95_map,
}


def outcome(d):
    try:
        text = R.dump(R.run(d))
    except R.ReleaseError as e:
        return True, str(e)[:160]
    except Exception as e:  # an unrelated crash is not a detection
        return False, f"unexpected {type(e).__name__}: {str(e)[:160]}"
    return (text != TRACKED), ("projections differ from projections.json" if text != TRACKED else "not detected")


def expect_failure(fn):
    d = fresh()
    fn(d)
    return outcome(d)


def patched(name, value):
    old = getattr(R, name)
    setattr(R, name, value)
    try:
        return outcome(fresh())
    finally:
        setattr(R, name, old)


def wrong_exp():
    """exp(gamma_E eps) instead of exp(2 gamma_E eps)"""
    return patched("with_exp", lambda by: R.mp.fsum(c * R.mp.euler ** (-k) / R.mp.factorial(-k) for k, c in by.items() if k <= 0))


def pinned_input():
    with tempfile.TemporaryDirectory() as tmp:
        here = Path(tmp) / "pkg"
        shutil.copytree(HERE, here, ignore=shutil.ignore_patterns("__pycache__"))
        p = here / "producer.json"
        p.write_text(p.read_text().replace("-0.04539904910076492", "-0.04539904910076493", 1))
        try:
            R.load_inputs(here=here)
        except R.ReleaseError as e:
            return True, str(e)[:160]
    return False, "not detected"


def main():
    t0 = time.perf_counter()
    results = {}
    ok, detail = outcome(fresh())
    results["positive_replay"] = {"ok": not ok, "detail": "unmodified inputs reproduce projections.json" if not ok else detail}
    for name, fn in CORRUPTIONS.items():
        ok, detail = expect_failure(fn)
        results[name] = {"ok": ok, "detail": detail}
    for name, fn in (("flipped_native_phase", lambda: patched("MT_DEC", -R.MT_DEC)),
                     ("frozen_wrong_mass_as_central", lambda: patched("MT_DEC", R.MT_FROZEN_WRONG)),
                     ("wrong_exp_convention", wrong_exp), ("changed_pinned_fixture", pinned_input)):
        ok, detail = fn()
        results[name] = {"ok": ok, "detail": detail}
    failed = sorted(k for k, v in results.items() if not v["ok"])
    print(json.dumps({"tests": len(results), "failed": len(failed), "failures": failed,
                      "seconds": round(time.perf_counter() - t0, 1), "results": results}, indent=1))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
