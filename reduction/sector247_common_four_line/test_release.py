"""Positive and substantive corruption tests for the common-247 four-line release.

Each corruption is applied to an in-memory copy of the tracked inputs and must be rejected by the replay's own
checks (not by a test-side comparison).  Run:  python -B -I reduction/sector247_common_four_line/test_release.py
"""
import copy
import json
import shutil
import sys
import tempfile
import time
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import anchor as A  # noqa: E402
import release as R  # noqa: E402
import replay_check as RC  # noqa: E402

BASE = R.load_inputs()


def fresh():
    return copy.deepcopy(BASE)


def rejects(fn, needle):
    try:
        fn()
    except R.ReleaseError as e:
        if needle not in str(e):
            raise AssertionError(f"rejected for the wrong reason: {e}") from None
        return str(e)
    raise AssertionError("corruption was not detected")


# ----------------------------------------------------------------------------------------------- positive
def test_full_replay_reproduces_tracked_projections():
    text = R.dump(R.run(fresh()))
    assert text == (R.HERE / "projections.json").read_text(), "replay differs from projections.json"


def test_portable_anchor_reproduces_tracked_values():
    """Recompute one event/sector of the parametric anchor from scratch (no IBP, no transport)."""
    ev = BASE["events"]["archived"]["native"]
    new = A.evaluate(ev, 228)
    old = BASE["anchor"]["events"]["archived"]["228"]
    assert new == old, "recomputed anchor differs from anchor.json"
    return "archived/228 identical to 22 digits"


# ----------------------------------------------------------------------------------------------- corruptions
def test_single_coefficient_digit_is_detected():
    """One leading digit of the imaginary Y coefficient.  (The fixture digest pin rejects any byte change on load;
    this checks the value path.  A change of the *real* Y coefficient at its lowest order can be invisible to the
    Born, because T1[19] has a purely imaginary weight-1 value and sqrtC1 is imaginary.)"""
    d = fresh()
    num = d["coefficients"]["targets"]["212"]["records"]["n_l^1|16|total|combined"]["Y_im"][0]
    i = next(j for j, x in enumerate(num) if Q(x))                   # lowest nonzero order: reaches eps^0
    lead = num[i].lstrip("-")[0]
    num[i] = num[i].replace(lead, str((int(lead) % 9) + 1), 1)     # change the leading digit of one coefficient
    return rejects(lambda: R.run(d), "producer comparison failed")


def test_extra_contributing_parent_is_detected():
    d = fresh()
    d["coefficients"]["targets"]["212"]["contributing_parents"].append(231)
    return rejects(lambda: R.certify(d), "contributing parents")


def test_dropped_mid_sector_is_detected():
    d = fresh()
    del d["coefficients"]["targets"]["212"]["mids"]["213"]
    return rejects(lambda: R.certify(d), "chain mids")


def test_wrong_T1_sector_in_mapping_is_detected():
    d = fresh()
    d["coefficients"]["targets"]["228"]["T1_sector"] = 86
    return rejects(lambda: R.certify(d), "line map gives T1 sector 150")


def test_swapped_row_definitions_are_detected():
    d = fresh()
    defs = d["tables"]["definitions"]
    defs["18"], defs["19"] = defs["19"], defs["18"]
    return rejects(lambda: R.certify(d), "dot supports differ")


def test_direction_without_eps_term_is_detected():
    """Y = (1 - 2 eps)(D7dot + D8dot) without the - eps D3dot term no longer matches the literal T1[26]."""
    d = fresh()
    y = d["coefficients"]["targets"]["228"]["directions"]["Y"]
    d["coefficients"]["targets"]["228"]["directions"]["Y"] = y[:2]
    return rejects(lambda: R.certify(d), "dot supports differ")


def test_wrong_radicand_is_detected():
    d = fresh()
    d["tables"]["radicands"]["sqrtG5"] = d["tables"]["radicands"]["sqrtG2"]
    return rejects(lambda: R.roots_check(d), "radicand differs")


def test_wrong_root_sheet_fails_anchor_and_s95():
    res, worst = R.anchor_validation(fresh(), "sheet")
    assert worst > 1, res
    cert = R.certify(fresh())
    s95, w = R.s95_control(fresh(), cert, sheet=-1)
    assert w > 1, s95
    return f"anchor {R.digits(worst, 3)}, S95 {s95['max_relative_difference']}"


def test_conjugated_canonical_master_fails_anchor():
    """T1[26] on the wrong i0 side (complex conjugate); T1[18,19] are also covered by the S95 control."""
    d = fresh()
    for r in d["canonical"]["canonical"]:
        if r["published_row"] == 26:
            for c in r["coefficients"]:
                c["im"] = str(-Q(c["im"]))
    return rejects(lambda: R.run(d), "parametric anchor validation failed")


def test_corrupted_anchor_value_is_detected():
    d = fresh()
    c = d["anchor"]["events"]["paper1"]["212"]["eps2_Y"][3]
    c[0] = str(Q(c[0]) * (1 + Q(1, 10 ** 12)))
    return rejects(lambda: R.run(d), "parametric anchor validation failed")


def test_missing_transported_weight_is_detected():
    """Dropping weight 4 of T1[25] must be reported as a needed weight beyond the transported range."""
    d = fresh()
    for r in d["canonical"]["canonical"]:
        if r["published_row"] == 25:          # T1[25] starts at eps^-4 and needs weight 4 at the finite order
            r["coefficients"] = [c for c in r["coefficients"] if c["weight"] < 4]
    cert = R.certify(d)
    return rejects(lambda: R.target_projection(d, cert, "228", R.Contractor(d, cert)),
                   "T1 weight beyond the transported range")


def test_flipped_native_phase_is_detected():
    d = fresh()
    orig = R.Contractor.__init__

    def flipped(self, *a, **k):
        orig(self, *a, **k)
        self.phase = +1
    R.Contractor.__init__ = flipped
    try:
        return rejects(lambda: R.run(d), "producer comparison failed")
    finally:
        R.Contractor.__init__ = orig


def test_failed_review_chain_receipt_is_detected():
    d = fresh()
    r = d["review"]["fresh_field_runs"]["228-kalt"][0]
    r["equal_vs_fit"] -= 1
    return rejects(lambda: R.receipt_checks(d), "disagrees with the producer fit")


def test_review_prime_overlapping_producer_is_detected():
    d = fresh()
    p = next(iter(d["producer"]["targets"]["212"]["fit"]["fresh_primes"]))
    d["review"]["fresh_field_primes"][0] = int(p)
    return rejects(lambda: R.receipt_checks(d), "overlap the producer")


def test_pinned_input_digest_is_enforced():
    with tempfile.TemporaryDirectory() as tmp:
        root, here = Path(tmp), Path(tmp) / R.PKG
        for rel in R.REPO:
            (root / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(R.ROOT / rel, root / rel)
        here.mkdir(parents=True, exist_ok=True)
        for name in (*R.LOCAL, "provenance.json", "replay-spin-manifest.json"):
            shutil.copy(R.HERE / name, here / name)
        R.load_inputs(root, here)
        alt = json.loads((root / R.ALT).read_text())
        alt["canonical"][0]["coefficients"][0]["alternate_re"] = "1.0000000000000000000001"
        (root / R.ALT).write_text(json.dumps(alt))
        return rejects(lambda: R.load_inputs(root, here), "input digest changed")


# ----------------------------------------------------------------------------------------------- numerator diagnostics
def _spin_fn(d, T, col, part, name):
    return d["spin"]["targets"][T]["functions"][f"{col}|total|{part}|all|{name}{T}"]


def test_changed_spin_function_fails_the_fresh_prime_cross_check():
    """One coefficient of the 212 packed column-19 Y function: the producer's fresh-prime engine values reject it."""
    d = fresh()
    num = _spin_fn(d, "212", "n_l^0|19", 1, "Y")[0]
    i = next(j for j, x in enumerate(num) if Q(x))
    num[i] = str(Q(num[i]) + 1)
    con = R.Contractor(d, R.certify(d))
    return rejects(lambda: R.smoke_check(d, "212"), "disagree with the fresh-prime engine values")


def test_flipped_cprime_sign_changes_P_minus_L68_and_is_detected():
    """228 has no fresh-prime smoke fixture: a sign-flipped c' must fail the comparison with the producer."""
    d = fresh()
    for part in (0, 1):
        for name in ("X", "Y"):
            num = _spin_fn(d, "228", "cp^0|1", part, name)[0]
            num[:] = [str(-Q(x)) for x in num]
    cert = R.certify(d)
    con = R.Contractor(d, cert)
    col16 = {}
    for T in sorted(d["coefficients"]["targets"]):
        for f in R.FLAVOURS:
            s4, _, rad = R.physical_numbers(con, T, d["coefficients"]["targets"][T]["records"][f"{f}|16|total|combined"])
            col16[(T, f)] = (s4, rad)
    return rejects(lambda: R.spin_diagnostics(d, con, col16), "differ from the producer's numbers")


def test_swapped_orientation_columns_are_detected():
    """Using the n_l^0 column 19 as the n_l^1 orientation (wrong column) is rejected."""
    d = fresh()
    fns = d["spin"]["targets"]["212"]["functions"]
    for k in [k for k in fns if k.startswith("n_l^1|19|total|") and k.endswith("212")]:
        fns[k] = fns["n_l^0" + k[5:]]
    d["spin"]["targets"]["212"].pop("smoke")
    cert = R.certify(d)
    con = R.Contractor(d, cert)
    col16 = {(T, f): R.physical_numbers(con, T, d["coefficients"]["targets"][T]["records"][f"{f}|16|total|combined"])[::2]
             for T in ("212", "228") for f in R.FLAVOURS}
    return rejects(lambda: R.spin_diagnostics(d, con, col16), "differ from the producer's numbers")


# ----------------------------------------------------------------------------------------------- replay final check
EVID = json.loads(__import__("gzip").decompress((R.HERE / "replay-evidence.json.gz").read_bytes()))


def _cmp(Q_, edit):
    e = copy.deepcopy(EVID)
    edit(e["targets"][Q_]["original"], e["targets"][Q_]["replay"])
    rep, fails = RC.compare(e["targets"][Q_]["original"], e["targets"][Q_]["replay"], Q_, e["canonical_basis_rows"],
                            e["convention_sha256"])
    return rep, fails


def test_corrected_final_check_passes_and_keeps_historical_failure():
    for Q_, hist in (("212", 1), ("228", 0)):
        rep, fails = _cmp(Q_, lambda o, r: None)
        assert not fails and rep["passed"], fails
        assert rep["historical_strict_same_json_exit"] == hist, rep["historical_strict_same_json_exit"]
    return "212: corrected exit 0, historical strict exit 1; 228: 0 / 0"


def _detected(Q_, edit, needle):
    _, fails = _cmp(Q_, edit)
    assert fails and any(needle in f for f in fails), fails
    return fails[0]


def test_changed_212_basis_coefficient_sign_is_detected():
    def e(o, r):
        r["physical"]["basis_rows"]["19"] = r["physical"]["basis_rows"]["19"].replace("(1 - 2*ep)", "(1 + 2*ep)")
    return _detected("212", e, "not the canonical paper basis row")


def test_changed_212_row_and_normalization_are_detected():
    def row(o, r):
        r["physical"]["basis_rows"]["25"] = r["physical"]["basis_rows"]["18"]

    def nrm(o, r):
        for x in (o, r):
            x["physical"]["basis_rows"]["18"] = x["physical"]["basis_rows"]["18"].replace("ep^3", "ep^4")
    return _detected("212", row, "canonical") + " | " + _detected("212", nrm, "canonical")


def test_changed_212_numeric_field_is_detected():
    def e(o, r):
        c = r["physical"]["columns"]["212|n_l^1|16"]["all"]["direct"]["born_GeV_minus2_s4"]
        c["0"] = c["0"][1:] if c["0"].startswith("-") else "-" + c["0"]
    return _detected("212", e, "physical columns")


def test_forged_212_metadata_is_detected():
    ins = RC.AUTHORIZED["212"]["convention_insert"]

    def conv(o, r):
        r["physical"]["convention"] = r["physical"]["convention"].replace(ins, ins.replace("sector 150", "sector 151"))

    def key(o, r):
        r["physical"]["basis_rows_note"] = "regenerated"
    return _detected("212", conv, "convention") + " | " + _detected("212", key, "physical JSON keys")


def test_change_outside_212_metadata_is_detected():
    def fn(o, r):
        k = sorted(r["functions"])[17]
        r["functions"][k] = o["functions"][sorted(o["functions"])[18]]

    def fx(o, r):
        r["fixture_sha256"] = r["fixture_sha256"][:-1] + ("0" if r["fixture_sha256"][-1] != "0" else "1")
    return _detected("212", fn, "rational function") + " | " + _detected("212", fx, "fixture bytes")


def test_tampered_full_product_receipt_is_detected():
    d = fresh()
    d["replay_check"]["targets"]["212"]["mutations"]["fixture bytes changed (outside metadata)"]["detected"] = False
    return rejects(lambda: R.replay_stage(d), "full-product receipt")


def test_self_pinning_summary_in_manifest_is_detected():
    d = fresh()
    final = d["manifest"]["milestone"]["final_sha256"]
    d["manifest"]["files"]["checks/forged/summary.json"] = {"sha256": final}
    return rejects(lambda: R.manifest_check(d), "self-referential")


def main():
    results, failed = {}, 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            t0 = time.perf_counter()
            try:
                detail = fn()
                results[name] = {"pass": True, "seconds": round(time.perf_counter() - t0, 2),
                                 **({"detected": str(detail)[:160]} if detail else {})}
            except Exception as e:  # noqa: BLE001
                failed += 1
                results[name] = {"pass": False, "error": f"{type(e).__name__}: {e}"[:300]}
    print(json.dumps({"tests": len(results), "failed": failed, "results": results}, indent=1))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
