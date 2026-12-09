"""Positive and corruption tests of the native-165 (T1[23,24]) release.

Each corruption is applied to an in-memory copy of the tracked inputs (or to a temporary copy of the package) and
must be rejected by the replay's own checks.  Prints a JSON summary; exits non-zero on any failure.

    python -B -I reduction/sector247_common_native165/test_release.py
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
spec = importlib.util.spec_from_file_location("native165_release", HERE / "release.py")
R = importlib.util.module_from_spec(spec)
spec.loader.exec_module(R)

BASE = R.load_inputs()


def fresh():
    return copy.deepcopy(BASE)


def rec(d, key, part="re"):
    return d["coefficients"]["records"][key][part]


def bump_digit(d):
    num = rec(d, "n_l^0|16|total|X165")[0]
    i = next(k for k, x in enumerate(num) if x not in ("0",))
    num[i] = str(Fraction(num[i]) + 1)


def flip_sign(d):
    r = rec(d, "n_l^1|16|total|Y165")
    r[0] = [str(-Fraction(x)) for x in r[0]]


def eps_shift(d):
    for p in ("re", "im"):
        r = rec(d, "n_l^0|16|total|X165", p)
        r[0][:] = ["0"] + r[0]


def drop_source(d):
    d["coefficients"]["chain_sources"] = ["245", "231"]


def census_extra_mask(d):
    rel = f"{R.EVIDENCE_PRODUCER}/census/census.json"
    c = json.loads(d["evidence"]["files"][rel]["text"])
    c["nf247_k"]["masks_containing_165"]["246"] = 1
    d["evidence"]["files"][rel]["text"] = json.dumps(c)


def double_share(d):
    sh = d["ledger"]["runs"]["default"]["shares"]
    for k in [k for k in sh if "'from183', 'X165'" in k]:
        p = int(k[1:k.index(",")])
        sh[k] = 2 * sh[k] % p


def add_231_share_again(d):
    """overlap: count the (mask231-matched) 231 share twice in the default ledger."""
    sh = d["ledger"]["runs"]["default"]["shares"]
    for k in [k for k in sh if "'from231'" in k]:
        p = int(k[1:k.index(",")])
        sh[k] = 2 * sh[k] % p


def shares_order_independent(d):
    runs = d["ledger"]["runs"]
    runs["k_alt_ordering"]["shares"] = dict(runs["default"]["shares"])


def bad_master(d):
    row = next(r for r in d["table"]["canonical"] if r["published_row"] == 23)
    w2 = next(c for c in row["coefficients"] if c["weight"] == 2)
    w2["re"] = str(R.mp.mpf(w2["re"]) * (1 + R.mp.mpf("1e-9")))


def drop_weight4(d):
    row = next(r for r in d["table"]["canonical"] if r["published_row"] == 24)
    row["coefficients"] = [c for c in row["coefficients"] if c["weight"] != 4]


def root_sheet(d):
    g = next(r for r in d["roots"]["roots"] if r["root"] == "sqrtG4")
    g["re"] = str(-R.mp.mpf(g["re"]))


def uncrossed_chart(d):
    d["table"]["top_crossed_paper_chart"] = list(d["table"]["native_paper_chart"])


def swap_rows(d):
    t = d["paper-tables"]["definitions"]
    t["23"], t["24"] = t["24"], t["23"]


def wrong_sector(d):
    d["paper-tables"]["topologies"]["23"][3] = 1


def corrupt_cprime(d):
    num = rec(d, "cprime|1|total|Y165")[0]
    i = next(k for k, x in enumerate(num) if x != "0")
    num[i] = str(Fraction(num[i]) * 2)


def corrupt_mid(d):
    num = rec(d, "n_l^1|16|induced|B229", "im")[0]
    i = next(k for k, x in enumerate(num) if x != "0")
    num[i] = str(-Fraction(num[i]))


def drop167_silent(d):
    d["ledger"]["runs"]["negative_drop167"]["error"] = None


def anchor_value(d):
    rel = f"{R.EVIDENCE_REVIEW}/step4_scalar_anchor.json"
    s = json.loads(d["evidence"]["files"][rel]["text"])
    w = s["events"]["paper1"]["rows"]["24"]["weights"]["3"]
    w["anchor_re"] = str(R.mp.mpf(w["anchor_re"]) * (1 + R.mp.mpf("1e-20")))
    d["evidence"]["files"][rel]["text"] = json.dumps(s)


def public_overlap(d):
    d["provenance"]["public_row_union"]["public_rows_at_parent"].append(23)


def privacy_leak(d):
    rel = f"{R.EVIDENCE_PRODUCER}/cluster/fetched/attempts.log"
    leak = "710edonb"[::-1] + " " + "x/enoemos/emoh/"[::-1]   # stored reversed: this file contains no such token
    d["evidence"]["files"][rel]["text"] += f"\nnode={leak}\n"


def zero167_reading(d):
    rel = f"{R.EVIDENCE_REVIEW}/step3b_indep_chain.json"
    s = json.loads(d["evidence"]["files"][rel]["text"])
    s["negative_controls"]["zero_mid_167"]["all:A181"]["equal"] = 0
    d["evidence"]["files"][rel]["text"] = json.dumps(s)


CORRUPTIONS = {
    "changed_coefficient_digit": bump_digit, "sign_flip_of_Y_coefficient": flip_sign, "eps_shift_of_X": eps_shift,
    "membership_dropped_source_183": drop_source, "membership_census_extra_mask": census_extra_mask,
    "membership_doubled_183_share": double_share, "overlap_231_share_added_again": add_231_share_again,
    "order_independent_shares": shares_order_independent, "bad_master_value": bad_master,
    "missing_transported_weight": drop_weight4, "wrong_root_sheet": root_sheet, "uncrossed_chart": uncrossed_chart,
    "swapped_row_definitions": swap_rows, "wrong_T1_sector": wrong_sector, "corrupted_cprime_chain": corrupt_cprime,
    "corrupted_mid_function": corrupt_mid, "silent_drop_of_mid_167": drop167_silent,
    "changed_scalar_anchor": anchor_value, "public_union_overlap": public_overlap, "privacy_leak": privacy_leak,
    "misread_zero_mid_167": zero167_reading,
}


def expect_failure(fn):
    d = fresh()
    fn(d)
    try:
        R.run(d)
    except R.ReleaseError as e:
        return True, str(e)[:160]
    except Exception as e:  # an unrelated crash is not a detection
        return False, f"unexpected {type(e).__name__}: {str(e)[:160]}"
    return False, "not detected"


def flipped_phase():
    old = R.MT
    R.MT = -old
    try:
        R.run(fresh())
    except R.ReleaseError as e:
        return True, str(e)[:160]
    finally:
        R.MT = old
    return False, "not detected"


def pinned_input():
    with tempfile.TemporaryDirectory() as tmp:
        here = Path(tmp) / "pkg"
        shutil.copytree(HERE, here, ignore=shutil.ignore_patterns("__pycache__"))
        p = here / "producer.json"
        p.write_text(p.read_text().replace("0.3203731228289699", "0.3203731228289698", 1))
        try:
            R.load_inputs(here=here)
        except R.ReleaseError as e:
            return True, str(e)[:160]
    return False, "not detected"


def main():
    t0 = time.perf_counter()
    results = {}
    R.run(fresh())
    results["positive_replay"] = {"ok": True, "detail": "unmodified inputs pass"}
    for name, fn in CORRUPTIONS.items():
        ok, detail = expect_failure(fn)
        results[name] = {"ok": ok, "detail": detail}
    for name, fn in (("flipped_native_phase", flipped_phase), ("changed_pinned_fixture", pinned_input)):
        ok, detail = fn()
        results[name] = {"ok": ok, "detail": detail}
    failed = sorted(k for k, v in results.items() if not v["ok"])
    print(json.dumps({"tests": len(results), "failed": len(failed), "failures": failed,
                      "seconds": round(time.perf_counter() - t0, 1), "results": results}, indent=1))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
