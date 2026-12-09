"""Tests of the native-149 / native-101 replay: one positive replay and corruption controls that must fail.

Everything runs in process on an in-memory copy of the tracked bytes: no file is written, no temporary directory is
created and nothing touches the network.  A corruption counts as detected when the replay raises ReleaseError or when the
recomputed projections differ from the tracked projections.json.

    python3 -B -I reduction/sector247_common_native149_101/test_release.py
"""
import importlib.util
import json
import re
import sys
import time
from decimal import Decimal as D
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("release_149_101", HERE / "release.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)
PKG = R.PKG
FILES = R.read_files()
TRACKED = FILES[f"{PKG}/projections.json"].decode()
_PRIVACY = {}


def fresh(files=None):
    return R.parse(dict(files or FILES))


def full(data):
    """Full replay; the privacy scan (bytes only) is reused from the positive run unless the bytes changed."""
    orig = R.privacy_scan
    if data["files"] is FILES or all(data["files"].get(k) is v for k, v in FILES.items()):
        R.privacy_scan = lambda files: _PRIVACY["result"]
    try:
        return R.dump(R.run(data))
    finally:
        R.privacy_scan = orig


def detected(fn):
    try:
        out = fn()
    except R.ReleaseError as e:
        return f"raised: {str(e)[:120]}"
    if isinstance(out, str) and out != TRACKED:
        return "projections differ from the tracked file"
    raise AssertionError("corruption NOT detected")


def mutate_bytes(name, fn):
    files = dict(FILES)
    files[name] = fn(files[name])
    return files


def set_rec_coeff(data, key, part, which, i, delta):
    r = data["coefficients"]["records"][key][part]
    r[which][i] = str(Q(r[which][i]) + delta)


# ------------------------------------------------------------------------------------------------ positive
def test_positive_replay():
    man = R.verify_manifest(FILES)
    data = fresh()
    _PRIVACY["result"] = R.privacy_scan(FILES)
    out = R.dump(R.run(data))
    assert out == TRACKED, "positive replay differs from the tracked projections.json"
    return f"manifest {man['entries']} entries; projections identical"


# ------------------------------------------------------------------------------------------------ manifest
def test_manifest_corrupted_digest():
    def flip(b):
        t = b.decode()
        i = t.index("  release.py") - 1
        return (t[:i] + ("0" if t[i] != "0" else "1") + t[i + 1:]).encode()
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/MANIFEST.sha256", flip)))


def test_manifest_missing_entry():
    return detected(lambda: R.verify_manifest(mutate_bytes(
        f"{PKG}/MANIFEST.sha256", lambda b: "".join(x for x in b.decode().splitlines(True) if "ledger.json.gz" not in x).encode())))


def test_manifest_malformed_line():
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/MANIFEST.sha256", lambda b: b + b"not a manifest line\n")))


def test_manifest_unlisted_file():
    files = dict(FILES)
    files[f"{PKG}/extra.json"] = b"{}"
    return detected(lambda: R.verify_manifest(files))


def test_manifest_changed_fixture_bytes():
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/review.json", lambda b: b.replace(b"0.0197253801902325470707813940392", b"0.0197253801902325470707813940393", 1))))


def test_manifest_changed_repository_input():
    return detected(lambda: R.verify_manifest(mutate_bytes(R.INPUTS["table"], lambda b: b + b" ")))


def test_provenance_pin_of_fixture():
    files = mutate_bytes(f"{PKG}/producer.json", lambda b: b.replace(b'"0.01972538019023255"', b'"0.01972538019023256"', 1))
    return detected(lambda: R.parse(files))


# ------------------------------------------------------------------------------------------------ exact fits
def test_perturbed_fit_X149_height_gate():
    # (named ..._ledger in the first release) a 1e-30 shift of the eps^3 numerator coefficient of X149 reaches only
    # unpublished orders (weight 0 of T1[17] vanishes) and is caught by the CRT height gate of the reconstruction
    data = fresh()
    set_rec_coeff(data, "149|n_l^0|16|total|X149", "re", 0, 3, Q(1, 10 ** 30))
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]))


def test_perturbed_fit_X149_same_height_ledger():
    # numerator p/q -> (p+1)/q: the height gate passes, the fresh-field ledger must catch it
    data = fresh()
    r = data["coefficients"]["records"]["149|n_l^1|16|total|X149"]["re"]
    x = Q(r[0][3])
    r[0][3] = str(Q(x.numerator + 1, x.denominator))
    R.reconstruction(data)                      # must not raise: same height
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]))


def test_perturbed_fit_X101_projection():
    data = fresh()
    set_rec_coeff(data, "101|n_l^1|16|induced|X101", "im", 0, 2, Q(1, 10 ** 6))
    return detected(lambda: full(data))


def test_perturbed_spin_fit():
    # Numerator orders eps^n with n >= 4 contract into orders k = n + w - 3 >= 1 only, which are not published; they are
    # protected by the manifest alone. Perturb eps^2, which reaches the eps^-1 and finite orders of the spin shift.
    data = fresh()
    set_rec_coeff(data, "149|n_l^0|19|total|X149", "re", 0, 2, Q(1, 10 ** 3))
    return detected(lambda: full(data))


def test_perturbed_mid_function():
    data = fresh()
    set_rec_coeff(data, "101|n_l^0|16|total|A229", "re", 0, 1, Q(1, 7))
    return detected(lambda: R.mid_checks(data))


def test_crt_threshold():
    data = fresh()
    data["coefficients"]["fits"]["149|main"]["crt_primes"] = data["coefficients"]["fits"]["149|main"]["crt_primes"][:80]
    return detected(lambda: R.reconstruction(data))


def test_eps_shift_of_X101():
    data = fresh()
    for part in ("re", "im"):
        r = data["coefficients"]["records"]["101|n_l^0|16|total|X101"][part]
        r[1] = ["0"] + r[1]
    return detected(lambda: R.lowest_orders(data))


# ------------------------------------------------------------------------------------------------ roots, chart, row, powers
def test_flipped_root_sign_literal():
    orig = R.sqrt_q
    R.sqrt_q = lambda x: -orig(x)
    try:
        data = fresh()
        return detected(lambda: R.literal_basis(data, R.structure(data)))
    finally:
        R.sqrt_q = orig


def test_flipped_root_sign_contraction():
    orig = R.literal_basis

    def flipped(data, st):
        out, chart, c17, c17u, root = orig(data, st)
        return out, chart, c17, c17u, -root
    R.literal_basis = flipped
    try:
        return detected(lambda: full(fresh()))
    finally:
        R.literal_basis = orig


def test_uncrossed_chart():
    data = fresh()
    t = data["table"]
    t["top_crossed_paper_chart"], t["native_paper_chart"] = t["native_paper_chart"], t["top_crossed_paper_chart"]
    return detected(lambda: R.literal_basis(data, R.structure(data)))


def test_swapped_row_definitions():
    data = fresh()
    d = data["paper-tables"]["definitions"]
    d["17"], d["22"] = d["22"], d["17"]
    return detected(lambda: R.literal_basis(data, R.structure(data)))


def test_wrong_T1_sector():
    data = fresh()
    data["paper-tables"]["topologies"]["17"] = [1, 0, 1, 0, 1, 1, 1, 0, 0, 0, 0]
    return detected(lambda: R.structure(data))


def test_extra_census_source():
    data = fresh()
    data["coefficients"]["native_masters"]["149"]["chain_sources"].append("231")
    return detected(lambda: R.structure(data))


def test_eps_power_off_by_one():
    orig = dict(R.TARGETS)
    R.TARGETS["149"] = (17, 85, 2, "X149", "c17")
    try:
        return detected(lambda: full(fresh()))
    finally:
        R.TARGETS.clear()
        R.TARGETS.update(orig)


def test_flipped_native_phase():
    orig = R.Contractor.__init__

    def init(self, masters, divisors, mt=None, phase=-1, powers=None):
        orig(self, masters, divisors, mt, -phase, powers)
    R.Contractor.__init__ = init
    try:
        return detected(lambda: full(fresh()))
    finally:
        R.Contractor.__init__ = orig


def test_wrong_exp_convention():
    orig = R.GAMMA_E
    R.GAMMA_E = orig / 2                     # e^{gamma_E eps} instead of e^{2 gamma_E eps}
    try:
        return detected(lambda: full(fresh()))
    finally:
        R.GAMMA_E = orig


def test_binary64_mass_as_central_value():
    orig = R.MT_DEC
    R.MT_DEC = R.MT_BIN64
    try:
        return detected(lambda: full(fresh()))
    finally:
        R.MT_DEC = orig


# ------------------------------------------------------------------------------------------------ masters
def test_nonzero_T1_22_weight1():
    data = fresh()
    for r in data["table"]["canonical"]:
        if r["published_row"] == 22:
            r["coefficients"][1]["re"] = "1e-20"
    return detected(lambda: R.master_tables(data))


def test_missing_transported_weight():
    data = fresh()
    for r in data["alternate"]["canonical"]:
        if r["published_row"] == 17:
            r["coefficients"] = [c for c in r["coefficients"] if c["weight"] != 4]
    return detected(lambda: R.master_tables(data))


def test_bad_master_value():
    data = fresh()
    lab = {x["label"]: x for x in data["bank"]["labels"]}
    w = lab["T1[22]"]["weights"][3]
    w["re"] = str(D(w["re"]) * (1 + D("1e-20")))
    return detected(lambda: R.master_agreement(R.master_tables(data)[0]))


def test_wrong_causal_sheet():
    data = fresh()
    for row in ("T1_17_w0_to_6", "T1_22_w0_to_6"):
        data["review"]["analytic_masters_500GeV"][row] = [[re_, str(-D(im))] for re_, im in data["review"]["analytic_masters_500GeV"][row]]
    return detected(lambda: R.master_agreement(R.master_tables(data)[0]))


def test_wrong_sheet_in_d0409_anchor():
    data = fresh()
    for r in data["table"]["canonical"]:
        for c in r["coefficients"]:
            c["im"] = str(-D(c["im"]))
    return detected(lambda: full(data))


# ------------------------------------------------------------------------------------------------ ledgers, shares, poles
def test_doubled_share_in_default_ledger():
    data = fresh()
    run = data["ledger"]["runs"]["101|default"]
    for k, v in list(run["shares"].items()):
        if "'from231'" in k:
            run["shares"][k] = 2 * v
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]))


def test_order_independent_shares():
    data = fresh()
    data["ledger"]["runs"]["149|k_alt_ordering"]["shares"] = dict(data["ledger"]["runs"]["149|default"]["shares"])
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]))


def test_nonfeeding_parent_nonzero():
    data = fresh()
    run = data["ledger"]["runs"]["149|nonfeeding_plus231"]
    k = next(k for k in run["shares"] if "'from231'" in k)
    run["shares"][k] = 1
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]))


def test_dropped_mid_accepted():
    data = fresh()
    data["ledger"]["drops"]["101|neg101-drop103"]["error"] = None
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]))


def test_broken_pole_cancellation():
    data = fresh()
    data["ledger"]["poles"]["poles-main149"]["lowest_order_over_all_keys"]["all"] = -1
    return detected(lambda: R.pole_checks(data))


def test_single_share_used_as_total():
    data = fresh()
    sh = data["review"]["blind"]["kalt_single_parent_shares_analytic"]["T1_22_native101"]["n_l0"]
    sh["kalt_from231"]["raw"]["0"] = str(2 * D(sh["kalt_from231"]["raw"]["0"]))     # a share added once more
    return detected(lambda: full(data))


# ------------------------------------------------------------------------------------------------ bookkeeping
def test_coverage_overlap():
    data = fresh()
    data["provenance"]["public_row_union"]["public_rows_at_parent"].append(17)
    return detected(lambda: R.coverage(data, R.structure(data)))


def test_coverage_stale_count():
    data = fresh()
    u = data["provenance"]["public_row_union"]
    u["public_rows_at_parent"] = [r for r in u["public_rows_at_parent"] if r not in (20, 21)]
    u["public_count_at_parent"] = 26
    return detected(lambda: R.coverage(data, R.structure(data)))


def test_eps_m3_bound_unit_mixup():
    data = fresh()
    rb = data["review"]["milestone_native_101_analytic_proof"]["residual_sensitivity_eps_m3"]
    rb["D0409_s4_err_w1_propagated_Born_GeV_m2"] = dict(rb["D0409_s4_err_w1_propagated_dimensionless_raw"])
    return detected(lambda: full(data))


def test_review_split_not_closing():
    data = fresh()
    s = data["review"]["blind"]["spin_and_orientation_induced_direct_split"]["T1_22_native101"]["direct"]["D0496_P_minus_L68"]
    s["raw0"] = str(D(s["raw0"]) * 2)
    return detected(lambda: R.review_spin_split(data, json.loads(TRACKED)["spin_orientation"]))


def test_blind_prediction_mismatch():
    data = fresh()
    b = data["review"]["blind"]["blind_predictions"]["T1_17_native149"]["n_l0"]["direct"]["raw_laurent_GeV_m2_s0"]
    b["0"] = str(D(b["0"]) * (1 + D("1e-20")))
    return detected(lambda: full(data))


def test_producer_number_mismatch():
    data = fresh()
    e = data["producer"]["targets"]["101"]["born_column16"]["n_l^1|total"]
    e["born_s4"]["-2"] = str(D(e["born_s4"]["-2"]) * (1 + D("1e-12")))
    return detected(lambda: full(data))


# ------------------------------------------------------------------------------------------------ privacy and hygiene
def _leak(text):
    return detected(lambda: R.privacy_scan(mutate_bytes(f"{PKG}/README.md", lambda b: b + text.encode())))


def test_privacy_host_name():
    return _leak(R.decode("\nrun on {~seilhpti~}\n"))           # stored reversed: no such token in this file


def test_privacy_scans_its_own_source():
    # the scanner has no exemption for its own files: a host name planted in release.py itself is caught
    return detected(lambda: R.privacy_scan(mutate_bytes(f"{PKG}/release.py",
                                                       lambda b: b + R.decode("\n# {~seilhpti~}\n").encode())))


def test_privacy_provider_name():
    return _leak(R.decode("\nreviewed by {~inimeG~}\n"))


def test_privacy_absolute_path():
    return _leak(R.decode("\nsee {~elif/erehwemos/derahs/~}\n"))


def test_privacy_email():
    return _leak(R.decode("\ncontact {~gro.elpmaxe@enoemos~}\n"))


def test_privacy_private_lane():
    return _leak(R.decode("\nsee {~cba-77evitan-nommoc-gg~}\n"))


def test_privacy_token():
    return _leak(R.decode("\n{~VUTSRQPONMLKJIHGFEDCBA = nekot~}\n"))


def test_static_no_tempdir_no_network():
    bad = re.compile(r"\b(?:tempfile|mkdtemp|mkstemp|socket|urllib|http\.client|requests|subprocess)\b")
    hits = {}
    for name in ("release.py", "test_release.py"):
        code = "\n".join(line for line in (HERE / name).read_text().splitlines()
                         if line.lstrip().startswith(("import", "from")))
        if bad.search(code):
            hits[name] = bad.findall(code)
    assert not hits, f"replay or tests import temp-file / network / subprocess modules: {hits}"
    return "release.py and test_release.py import no temp-file, network or subprocess module"


def test_constants_against_mpmath():
    try:
        import mpmath as mp
    except ImportError:
        return "SKIPPED (mpmath not installed; the replay itself is stdlib-only)"
    mp.mp.dps = 70
    assert abs(D(mp.nstr(mp.pi, 65)) - R.PI) < D("1e-60") and abs(D(mp.nstr(mp.euler, 65)) - R.GAMMA_E) < D("1e-60")
    return "pi and gamma_E agree with mpmath to 1e-60"


def main():
    tests = [(n, f) for n, f in globals().items() if n.startswith("test_") and callable(f)]
    t0 = time.perf_counter()
    results, failed = {}, []
    for name, fn in tests:
        t = time.perf_counter()
        try:
            msg = fn()
            results[name] = {"status": "skipped" if str(msg).startswith("SKIPPED") else "passed", "detail": msg,
                             "seconds": round(time.perf_counter() - t, 2)}
        except Exception as e:                     # noqa: BLE001 -- report every failure, keep going
            results[name] = {"status": "FAILED", "detail": f"{type(e).__name__}: {e}"[:300]}
            failed.append(name)
        print(f"{results[name]['status']:8s} {name}: {str(results[name]['detail'])[:110]}", flush=True)
    summary = {"tests": len(tests), "passed": sum(r["status"] == "passed" for r in results.values()),
               "skipped": sum(r["status"] == "skipped" for r in results.values()), "failed": failed,
               "corruption_controls": len(tests) - 3, "wall_seconds": round(time.perf_counter() - t0, 2)}
    print(json.dumps(summary))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
