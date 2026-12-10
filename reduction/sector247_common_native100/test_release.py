"""Tests of the native-100 (T1[9], T1[10]) replay: one positive replay and corruption controls that must fail.

Everything runs in process on an in-memory copy of the tracked bytes: no file is written, no temporary directory is
created and nothing touches the network.  A control passes only when the replay fails FOR THE STATED REASON: each test
names a pattern that the ReleaseError message must match (or, where noted, the recomputed projections must differ from
the tracked projections.json).

The full replays inside the tests reuse the closed-form sunset and privacy results of the positive run (the corruptions
there do not touch the master tables or the shipped bytes); the closed form and the scanner have their own controls.

    python3 -B -I reduction/sector247_common_native100/test_release.py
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
_spec = importlib.util.spec_from_file_location("release_native100", HERE / "release.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)
PKG = R.PKG
FILES = R.read_files()
TRACKED = FILES[f"{PKG}/projections.json"].decode()
TRACKED_JSON = json.loads(TRACKED)
_CACHE = {}


def fresh(files=None):
    return R.parse(dict(files or FILES))


def full(data):
    """Full replay with the positive run's closed-form and privacy results (see the module docstring)."""
    orig = R.closed_form, R.privacy_scan
    R.closed_form = lambda masters, u, u_unc: _CACHE["closed"]
    if all(data["files"].get(k) is v for k, v in FILES.items()):
        R.privacy_scan = lambda files: _CACHE["privacy"]
    try:
        return R.dump(R.run(data))
    finally:
        R.closed_form, R.privacy_scan = orig


def detected(fn, reason):
    """reason: a regex the ReleaseError must match, or None to accept differing projections only."""
    try:
        out = fn()
    except R.ReleaseError as e:
        msg = str(e)
        if reason is None or not re.search(reason, msg):
            raise AssertionError(f"failed for another reason: {msg[:200]}")
        return f"raised: {msg[:120]}"
    if reason is None and isinstance(out, str) and out != TRACKED:
        return "projections differ from the tracked file"
    raise AssertionError("corruption NOT detected")


def mutate_bytes(name, fn):
    files = dict(FILES)
    files[name] = fn(files[name])
    return files


def stages(data):
    st, cross = R.structure(data)
    lit, u, u_unc, _ = R.literal_basis(data, st, cross)
    return st, cross, u, u_unc


def same_height_bump(r, part, i):
    x = Q(r[part][0][i])
    r[part][0][i] = str(Q(x.numerator + 1, x.denominator))


def rec(data, key):
    return data["coefficients"]["records"][key]


def recompare(data):
    """Recontract the (corrupted) coefficients and compare with the producer's numbers."""
    masters = R.master_tables(data)[0]
    con = R.Contractor(masters)
    phys, raw = R.physics(data, con)
    spin = R.spin_ledger(data, con, raw)
    return R.compare_external(data, phys, raw, spin, TRACKED_JSON["closed_form_sunset"])


# ------------------------------------------------------------------------------------------------ positive
def test_positive_replay():
    man = R.verify_manifest(FILES)
    data = fresh()
    _CACHE["privacy"] = R.privacy_scan(FILES)
    st, cross, u, u_unc = stages(data)
    _CACHE["closed"] = R.closed_form(R.master_tables(data)[0], u, u_unc)
    _CACHE["u"], _CACHE["u_unc"] = u, u_unc
    out = full(data)
    assert out == TRACKED, "positive replay differs from the tracked projections.json"
    return f"manifest {man['entries']} entries; projections identical"


# ------------------------------------------------------------------------------------------------ gate 4: named controls
def test_control_uncrossed_chart_literal():
    data = fresh()
    t = data["table"]
    t["top_crossed_paper_chart"], t["native_paper_chart"] = t["native_paper_chart"], t["top_crossed_paper_chart"]
    return detected(lambda: stages(data), r"fixture raw direction X100 differs from the literal row")


def test_control_uncrossed_chart_closed_form():
    data = fresh()
    return detected(lambda: R.closed_form(R.master_tables(data)[0], _CACHE["u_unc"], _CACHE["u"]), r"closed form vs tables")


def test_control_uncrossed_chart_virtuality():
    orig = R.evaluate_chart

    def unc(expr, env):                       # u read off the native chart while the event stays the crossed one
        return orig(expr, dict(env, v23=Q(FILES_TABLE["native_paper_chart"][1])))
    R.evaluate_chart = unc
    try:
        data = fresh()
        return detected(lambda: stages(data), r"u is not qsq \+ v23|virtuality")
    finally:
        R.evaluate_chart = orig


def test_control_flip_sign_X100():
    data = fresh()
    for f in R.FLAVOURS:
        for kind in ("total", "induced"):
            r = rec(data, f"100|{f}|16|{kind}|X100")
            for part in ("re", "im"):
                r[part][0] = [str(-Q(x)) for x in r[part][0]]
    return detected(lambda: recompare(data), r"recontraction")


def test_control_flip_sign_Y100():
    data = fresh()
    for f in R.FLAVOURS:
        for kind in ("total", "induced"):
            r = rec(data, f"100|{f}|16|{kind}|Y100")
            for part in ("re", "im"):
                r[part][0] = [str(-Q(x)) for x in r[part][0]]
    return detected(lambda: recompare(data), r"recontraction")


def test_control_flip_sign_ledger():
    data = fresh()
    r = rec(data, "100|n_l^0|16|total|X100")
    r["re"][0] = [str(-Q(x)) for x in r["re"][0]]
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"ledger .*col16:X100")


def test_control_row_swap_literal_rows():
    data = fresh()
    rows = data["paper-tables"]["rows"]
    rows["9"], rows["10"] = rows["10"], rows["9"]
    return detected(lambda: stages(data), r"T1\[9\] is not the literal basis\.m row")


def test_control_row_swap_masters():
    data = fresh()
    for src in ("table", "alternate"):
        for r in data[src]["canonical"]:
            if r["published_row"] in (9, 10):
                r["published_row"] = 19 - r["published_row"]
    return detected(lambda: R.master_tables(data), r"weight 0 of T1\[9\] must vanish")


def test_control_row_swap_contraction():
    orig = R.TARGET["rows"]
    R.TARGET["rows"] = {"X100": 10, "Y100": 9}        # X100 contracted with T1[10], Y100 with T1[9]
    try:
        return detected(lambda: recompare(fresh()), r"recontraction")
    finally:
        R.TARGET["rows"] = orig


def test_control_minus_i0_side():
    orig = R.SIDE
    R.SIDE = -orig
    try:
        data = fresh()
        return detected(lambda: R.closed_form(R.master_tables(data)[0], _CACHE["u"], _CACHE["u_unc"]), r"closed form vs tables")
    finally:
        R.SIDE = orig


def test_control_s_equals_one_minus_u():
    data = fresh()
    return detected(lambda: R.closed_form(R.master_tables(data)[0], -_CACHE["u"], _CACHE["u_unc"]), r"closed form vs tables")


def test_control_mutated_coefficient_ledger():
    data = fresh()
    same_height_bump(rec(data, "100|n_l^1|16|induced|Y100"), "im", 3)
    R.reconstruction(data)                          # same height: the reconstruction gate passes
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"ledger .*col16:Y100")


def test_control_mutated_coefficient_overlap():
    data = fresh()
    same_height_bump(rec(data, "100|n_l^0|16|total|A117"), "re", 2)
    return detected(lambda: R.overlaps(data), r"exact identity with released five_line_117 \(column 16\)")


def test_control_mutated_coefficient_contraction():
    data = fresh()
    r = rec(data, "100|n_l^0|16|total|X100")
    i = next(i for i, x in enumerate(r["im"][0]) if Q(x))           # the leading (nonzero) numerator coefficient
    r["im"][0][i] = str(Q(r["im"][0][i]) * (1 + Q(1, 10 ** 9)))
    return detected(lambda: recompare(data), r"recontraction")


# ------------------------------------------------------------------------------------------------ manifest and pins
def test_manifest_corrupted_digest():
    def flip(b):
        t = b.decode()
        i = t.index("  release.py") - 1
        return (t[:i] + ("0" if t[i] != "0" else "1") + t[i + 1:]).encode()
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/MANIFEST.sha256", flip)), r"digest mismatch")


def test_manifest_missing_entry():
    return detected(lambda: R.verify_manifest(mutate_bytes(
        f"{PKG}/MANIFEST.sha256", lambda b: "".join(x for x in b.decode().splitlines(True) if "ledger.json.gz" not in x).encode())),
        r"manifest package entries differ")


def test_manifest_malformed_line():
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/MANIFEST.sha256", lambda b: b + b"not a manifest line\n")),
                    r"malformed manifest line")


def test_manifest_unlisted_file():
    files = dict(FILES)
    files[f"{PKG}/extra.json"] = b"{}"
    return detected(lambda: R.verify_manifest(files), r"package directory content differs")


def test_manifest_changed_coefficient_fixture():
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/coefficients.json.gz", lambda b: b[:-1] + bytes([b[-1] ^ 1]))),
                    r"digest mismatch.*coefficients")


def test_manifest_changed_repository_input():
    return detected(lambda: R.verify_manifest(mutate_bytes(R.INPUTS["five_line"], lambda b: b[:-1] + bytes([b[-1] ^ 1]))),
                    r"digest mismatch")


def test_provenance_pin_of_fixture():
    files = mutate_bytes(f"{PKG}/producer.json", lambda b: b.replace(b'"schema"', b'"schema" ', 1))
    return detected(lambda: R.parse(files), r"provenance pin of producer\.json")


# ------------------------------------------------------------------------------------------------ literal basis, virtuality
def test_literal_row_text_changed():
    data = fresh()
    data["paper-tables"]["rows"]["10"] = data["paper-tables"]["rows"]["10"].replace("(2*mTsq)", "(3*mTsq)")
    return detected(lambda: stages(data), r"T1\[10\] is not the literal basis\.m row")


def test_wrong_T1_sector():
    data = fresh()
    data["paper-tables"]["rows"]["9"] = data["paper-tables"]["rows"]["9"].replace("{0, 1, 0, 0, 1, 0, 0, 1,", "{0, 1, 0, 1, 1, 0, 0, 1,")
    return detected(lambda: R.structure(data), r"topologies differ|T1 sector 146 rows")


def test_extra_chain_source():
    data = fresh()
    data["coefficients"]["native_masters"]["chain_sources"].append("215")
    return detected(lambda: R.structure(data), r"fixture chain sources differ")


def test_d0409_map_corrupted():
    data = fresh()
    for m in data["d0409_215_physical"]["linear_map_from_raw_directions_to_published_T1"]:
        if m["raw"] == "S146_58" and m["canonical"] == 10:
            m["numerator"][0] = str(-Q(m["numerator"][0]))
    return detected(lambda: stages(data), r"released D0409 map S146_58")


def test_native_event_changed():
    data = fresh()
    c = data["table"]["native_event"]["coordinates"]
    c[1] = str(Q(c[1]) + Q(1, 2 ** 40))
    data["requests"]["exact_kinematic_chart"] = list(c)
    return detected(lambda: stages(data), r"invariant convention|sunset virtuality")


def test_review_u_mismatch():
    data = fresh()
    data["review"]["C1_u_exact"] = str(Q(data["review"]["C1_u_exact"]) + Q(1, 2 ** 60))
    return detected(lambda: stages(data), r"review u differs")


# ------------------------------------------------------------------------------------------------ masters and closed form
def test_wrong_sheet_of_the_tables():
    data = fresh()
    for src, key in (("table", "im"), ("alternate", "alternate_im")):
        for r in data[src]["canonical"]:
            if r["published_row"] in (9, 10):
                for c in r["coefficients"]:
                    c[key] = str(-Q(c[key]))
    return detected(lambda: R.closed_form(R.master_tables(data)[0], _CACHE["u"], _CACHE["u_unc"]), r"closed form vs tables")


def test_closed_form_control_that_passes_is_caught():
    data = fresh()
    masters = R.master_tables(data)[0]
    # if the uncrossed chart happened to give the same virtuality, the control would not fail: the replay must refuse
    return detected(lambda: R.closed_form(masters, _CACHE["u"], _CACHE["u"]), r"control 'uncrossed chart.*does not fail")


def test_missing_transported_weight():
    data = fresh()
    for r in data["alternate"]["canonical"]:
        if r["published_row"] == 10:
            r["coefficients"] = [c for c in r["coefficients"] if c["weight"] != 4]
    return detected(lambda: R.master_tables(data), r"s0: T1\[10\] lacks a weight")


def test_bank_chart_differs():
    data = fresh()
    ch = data["bank"]["chart_v12_v23_v34_v45_v15_mt2_q2"]
    ch[1] = data["table"]["native_paper_chart"][1]
    return detected(lambda: R.master_tables(data), r"bank chart differs")


# ------------------------------------------------------------------------------------------------ exact fits
def test_crt_threshold():
    data = fresh()
    data["coefficients"]["fits"]["main"]["crt_primes"] = data["coefficients"]["fits"]["main"]["crt_primes"][:120]
    return detected(lambda: R.reconstruction(data), r"CRT modulus has")


def test_fresh_prime_reused_by_fit():
    data = fresh()
    fit = data["coefficients"]["fits"]["main"]
    run = data["ledger"]["runs"]["C1_k_default"]
    p = next(iter(run["points"]))
    fit["stability_primes"] = fit["stability_primes"] + [p]
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"a fresh prime is used by a fit")


def test_eps_shift_of_Y100():
    data = fresh()
    for f in R.FLAVOURS:
        for part in ("re", "im"):
            r = rec(data, f"100|{f}|16|total|Y100")[part]
            r[1] = ["0"] + r[1]
    return detected(lambda: R.lowest_orders(data), r"Y100 n_l\^0 total: lowest order")


# ------------------------------------------------------------------------------------------------ empty groups
def test_empty_group_overlap():
    orig = dict(R.TARGET["overlaps"])
    R.TARGET["overlaps"]["five_line_117"] = ()
    try:
        return detected(lambda: R.overlaps(fresh()), r"compared nothing")
    finally:
        R.TARGET["overlaps"].clear()
        R.TARGET["overlaps"].update(orig)


def test_empty_group_ledger():
    data = fresh()
    data["ledger"]["runs"]["C2_k_default"]["points"] = {}
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"'ledger C2_k_default.*' compared nothing")


def test_ledger_share_without_complete_cell():
    data = fresh()
    run = data["ledger"]["runs"]["C2_k_default"]
    for p in run["points"].values():
        for x in p.values():
            for k in [k for k in x if "'X100'" in k and "'all'" in k]:
                del x[k]
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"share cell without a complete-class value")


def test_empty_group_rule():
    return detected(lambda: R.group("demo", 0, 0), r"compared nothing")


# ------------------------------------------------------------------------------------------------ ledger, shares, classes
def test_doubled_share():
    data = fresh()
    run = data["ledger"]["runs"]["C1_k_default"]
    for p, by in run["points"].items():
        for x in by.values():
            for k in [k for k in x if "'from231'" in k][:1]:
                x[k] = (2 * x[k]) % int(p)
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"sum of single-source shares")


def test_order_independent_shares():
    data = fresh()
    a, b = data["ledger"]["runs"]["C1_k_default"]["points"], data["ledger"]["runs"]["C3_kalt_alternate_plans"]["points"]
    for p in b:
        for x in b[p]:
            for k in b[p][x]:
                if "'from" in k and k in a[p][x]:
                    b[p][x][k] = a[p][x][k]
    return detected(lambda: R.ledger_checks(data, R.reconstruction(data)[1]), r"do not depend on the ordering|single-source")


def test_class_removed_induced_equals_total():
    data = fresh()
    for f in R.FLAVOURS:
        for name in ("X100", "Y100"):
            rec(data, f"100|{f}|16|induced|{name}").update(json.loads(json.dumps(rec(data, f"100|{f}|16|total|{name}"))))
    # the direct class (total - induced) vanishes identically: no Born order is left
    return detected(lambda: R.physics(data, R.Contractor(R.master_tables(data)[0])), r"n_l\^0 direct: Born orders \[\]")


def test_class_removed_in_full_replay():
    data = fresh()
    for f in R.FLAVOURS:
        r = rec(data, f"100|{f}|16|induced|Y100")
        for part in ("re", "im"):
            r[part][0] = ["0"]
    return detected(lambda: full(data), r"Y100 n_l\^0 induced: lowest order 99")


# ------------------------------------------------------------------------------------------------ spin, conventions, numbers
def test_perturbed_spin_fit():
    data = fresh()
    r = rec(data, "100|n_l^0|19|total|Y100")
    r["re"][0][2] = str(Q(r["re"][0][2]) + Q(1, 10 ** 3))
    return detected(lambda: full(data), r"ledger .*col19:Y100|spin")


def test_perturbed_cprime_contraction():
    data = fresh()
    r = rec(data, "100|cprime|1|total|X100")
    r["im"][0][1] = str(Q(r["im"][0][1]) * 2)
    masters = R.master_tables(data)[0]
    con = R.Contractor(masters)
    raw = R.physics(fresh(), con)[1]
    spin = R.spin_ledger(data, con, raw)
    phys = R.physics(fresh(), con)[0]
    return detected(lambda: R.compare_external(data, phys, raw, spin, TRACKED_JSON["closed_form_sunset"]), r"spin")


def test_wrong_exp_convention():
    orig = R.GAMMA_E
    R.GAMMA_E = orig / 2                      # e^{gamma_E eps} instead of e^{2 gamma_E eps}
    try:
        return detected(lambda: recompare(fresh()), r"recontraction")
    finally:
        R.GAMMA_E = orig


def test_binary64_mass_as_central_value():
    orig = R.MT_DEC
    R.MT_DEC = Q(1733, 10) * (1 + Q(1, 10 ** 13))     # a 1e-13 change of the prefactor is visible at 16 digits
    try:
        return detected(lambda: recompare(fresh()), r"recontraction")
    finally:
        R.MT_DEC = orig


def test_producer_number_mismatch():
    data = fresh()
    e = data["producer"]["born_column16"]["n_l^1"]["direct"]
    e["born_GeV_minus2_s0"]["-2"] = str(D(e["born_GeV_minus2_s0"]["-2"]) * (1 + D("1e-12")))
    return detected(lambda: recompare(data), r"n_l\^1 direct: recontraction")


def test_producer_bound_mismatch():
    data = fresh()
    e = data["producer"]["born_column16"]["n_l^0"]["induced"]
    e["propagated_T1_bound_complex"]["-1"] = str(D(e["propagated_T1_bound_complex"]["-1"]) * 2)
    return detected(lambda: recompare(data), r"complex bound")


def test_producer_s4_minus_s0_mismatch():
    data = fresh()
    e = data["producer"]["born_column16"]["n_l^0"]["total"]
    e["s4_minus_s0_complex_max"] = str(D(e["s4_minus_s0_complex_max"]) * D("1.01"))
    return detected(lambda: recompare(data), r"complex s4 - s0")


def test_review_number_mismatch():
    data = fresh()
    r = data["review"]["C5_numbers_GeV-2"]["n_l^1_D0937+D0939"]["total"]
    r["exp_finite"] = str(D(r["exp_finite"]) * (1 + D("1e-15")))
    return detected(lambda: recompare(data), r"review")


def test_producer_control_mismatch():
    data = fresh()
    c = data["producer"]["contraction_controls"]["rowswap"]["n_l^0"]["total"]
    c["born_finite_exp_2gammaE_s4"] = str(D(c["born_finite_exp_2gammaE_s4"]) * (1 + D("1e-10")))
    masters = R.master_tables(data)[0]
    raw = R.physics(data, R.Contractor(masters))[1]
    return detected(lambda: R.negative_controls(data, masters, raw, _CACHE["u"], _CACHE["u_unc"]), r"control rowswap")


# ------------------------------------------------------------------------------------------------ bookkeeping
def test_coverage_overlap():
    data = fresh()
    u = data["provenance"]["public_row_union"]
    u["public_rows_at_parent"] = sorted(u["public_rows_at_parent"] + [9])
    return detected(lambda: R.coverage(data, R.structure(data)[0]), r"union of the package rows|already public")


def test_coverage_stale_count():
    data = fresh()
    data["provenance"]["public_row_union"]["public_count_at_parent"] = 28
    return detected(lambda: R.coverage(data, R.structure(data)[0]), r"public count at the parent")


def test_provenance_time_without_utc_label():
    data = fresh()
    data["provenance"]["cluster_jobs_utc"]["full"]["start"] = data["provenance"]["cluster_jobs_utc"]["full"]["start"].rstrip("Z")
    return detected(lambda: R.provenance_checks(data), r"without a UTC label")


# ------------------------------------------------------------------------------------------------ privacy and hygiene
def _leak(text, where="README.md"):
    return detected(lambda: R.privacy_scan(mutate_bytes(f"{PKG}/{where}", lambda b: b + text.encode())), r"privacy scan")


def test_privacy_host_name():
    return _leak(R.decode("\nrun on {~seilhpti~}\n"))             # stored reversed: no such token in this file


def test_privacy_user_name():
    return _leak(R.decode("\nowner {~ihcsrihv~}\n"))


def test_privacy_absolute_path():
    return _leak(R.decode("\nsee {~elif/erehwemos/derahs/~}\n"))


def test_privacy_provider_name():
    return _leak(R.decode("\nreviewed by {~inimeG~}\n"))


def test_privacy_model_name():
    return _leak(R.decode("\nreviewed by {~supO~} 9\n"))


def test_privacy_email():
    return _leak(R.decode("\ncontact {~gro.elpmaxe@enoemos~}\n"))


def test_privacy_token():
    return _leak(R.decode("\n{~VUTSRQPONMLKJIHGFEDCBA = nekot~}\n"))


def test_privacy_private_lane():
    return _leak(R.decode("\nsee {~cba-77evitan-nommoc-gg~}\n"))


def test_privacy_in_compressed_fixture():
    import gzip
    files = mutate_bytes(f"{PKG}/ledger.json.gz", lambda b: gzip.compress(gzip.decompress(b) + R.decode(" {~seilhpti~}").encode(), mtime=0))
    return detected(lambda: R.privacy_scan(files), r"privacy scan")


def test_privacy_scans_its_own_source():
    # no exemption for the package's own files: a host name planted in release.py itself is caught
    return _leak(R.decode("\n# {~seilhpti~}\n"), "release.py")


def test_static_no_tempdir_no_network():
    bad = re.compile(r"\b(?:tempfile|mkdtemp|mkstemp|socket|urllib|http\.client|requests|subprocess|ctypes)\b")
    hits = {}
    for name in ("release.py", "test_release.py"):
        code = "\n".join(line for line in (HERE / name).read_text().splitlines()
                         if line.lstrip().startswith(("import", "from")))
        if bad.search(code):
            hits[name] = bad.findall(code)
    assert not hits, f"replay or tests import temp-file / network / subprocess / native modules: {hits}"
    return "release.py and test_release.py import no temp-file, network, subprocess or native-binding module"


def test_constants_and_special_functions_against_mpmath():
    try:
        import mpmath as mp
    except ImportError:
        return "SKIPPED (mpmath not installed; the replay itself is stdlib-only)"
    mp.mp.dps = 70
    assert abs(D(mp.nstr(mp.pi, 65)) - R.PI) < D("1e-60") and abs(D(mp.nstr(mp.euler, 65)) - R.GAMMA_E) < D("1e-60")
    z = R.Cx("0.37", "-0.21")
    g = R.cgamma(z)
    gm = mp.gamma(mp.mpc("0.37", "-0.21"))
    assert abs(D(mp.nstr(gm.real, 60)) - g.re) < D("1e-55") and abs(D(mp.nstr(gm.imag, 60)) - g.im) < D("1e-55")
    s = D(R.Q(3682216965512563, 1125899906842624).numerator) / D(1125899906842624)
    a, b, c = R.Cx("1.1", "0.05"), R.Cx("0.6", "-0.1"), R.Cx("1.9", "-0.05")
    h = R.hyp2f1(a, b, c, s, +1)
    hm = mp.hyp2f1(mp.mpc("1.1", "0.05"), mp.mpc("0.6", "-0.1"), mp.mpc("1.9", "-0.05"), mp.mpf(str(s)) + mp.mpc(0, 1) * mp.mpf(10) ** -60)
    assert abs(D(mp.nstr(hm.real, 50)) - h.re) < D("1e-40") and abs(D(mp.nstr(hm.imag, 50)) - h.im) < D("1e-40")
    return "pi, gamma_E, complex Gamma and 2F1 above threshold (+i0) agree with mpmath"


FILES_TABLE = json.loads(FILES[R.INPUTS["table"]])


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
        if name == "test_positive_replay" and results[name]["status"] != "passed":
            break
    summary = {"tests": len(tests), "passed": sum(r["status"] == "passed" for r in results.values()),
               "skipped": sum(r["status"] == "skipped" for r in results.values()), "failed": failed,
               "corruption_controls": len(tests) - 3, "wall_seconds": round(time.perf_counter() - t0, 2)}
    print(json.dumps(summary))
    return 1 if failed or len(results) < len(tests) else 0


if __name__ == "__main__":
    sys.exit(main())
