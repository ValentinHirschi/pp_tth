"""Tests of the native-148 (T1[7], T1[8]) replay: one positive replay and corruption controls that must fail.

Everything runs in process on an in-memory copy of the tracked bytes: no file is written, no temporary directory is
created and nothing touches the network.  A control passes only when the replay fails FOR THE STATED REASON: each test
names a pattern that the ReleaseError message must match (or, where noted, the recomputed projections must differ from
the tracked projections.json).

The full replays inside the tests reuse the closed-form sunset and privacy results of the positive run (the corruptions
there do not touch the master tables or the shipped bytes); the closed form and the scanner have their own controls.

    python3 -B -I reduction/sector247_common_native148/test_release.py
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
_spec = importlib.util.spec_from_file_location("release_native148", HERE / "release.py")
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)
PKG = R.PKG
FILES = R.read_files()
TRACKED = FILES[f"{PKG}/projections.json"].decode()
TRACKED_JSON = json.loads(TRACKED)
FILES_TABLE = json.loads(FILES[R.INPUTS["table"]])
X, Y = R.TARGET["rows"]
RX, RY = R.TARGET["rows"].values()
_CACHE = {}


def fresh(files=None):
    return R.parse(dict(files or FILES))


def full(data):
    """Full replay with the positive run's closed-form and privacy results (see the module docstring)."""
    orig = R.closed_form, R.privacy_scan
    R.closed_form = lambda *a: _CACHE["closed"]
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
    lit, u, u_unc, sun = R.literal_basis(data, st, cross)
    return st, cross, u, u_unc, sun


def closed(data, u=None, u_unc=None):
    return R.closed_form(R.master_tables(data)[0], _CACHE["u"] if u is None else u,
                         _CACHE["u_unc"] if u_unc is None else u_unc, _CACHE["sun"], data["review"]["sunset_feynman"],
                         data["producer"]["closed_form_controls"])




def same_height_bump(r, part, i):
    x = Q(r[part][0][i])
    r[part][0][i] = str(Q(x.numerator + 1, x.denominator))


def rec(data, key):
    return data["coefficients"]["records"][key]


def ledger(data):
    return R.ledger_checks(data, R.reconstruction(data)[1])


def recompare(data, masters=None):
    """Recontract the (corrupted) coefficients and compare with the producer's and the reviewer's numbers."""
    masters = R.master_tables(data)[0] if masters is None else masters
    con = R.Contractor(masters)
    phys, raw = R.physics(data, con)
    spin = R.spin_ledger(data, con, raw)
    return R.compare_external(data, phys, raw, spin, TRACKED_JSON["reconstruction"], masters)


def cells(run, cls, names=(X, Y)):
    """Yield (point dict, key, name) of one class of a ledger run."""
    for pt in run["values"]:
        for k in pt:
            for n in names:
                if n in pt[k].get(cls, {}):
                    yield pt, k, n


def set_class(run, fn):
    """Replace the complete-class X/Y cells of a ledger run by fn(by_class_dict, name) mod p."""
    p = int(run["prime"])
    for pt, k, n in list(cells(run, "all")):
        pt[k]["all"][n] = fn(pt[k], n) % p


def feed_share(data, order="k"):
    """The released 215-only share (sector247_feed) rotated onto X/Y exactly, as in release.share215_anchor."""
    feed = data["sector247_feed"]
    dirs = feed["ordinary_directions"]
    (r1, _), (r2, _) = R.TARGET["d0409_raw"].items()
    u = _CACHE["u"]
    out = {}
    for f in R.FLAVOURS:
        for kind in ("total", "induced"):
            col = feed["columns"][f"{order}/{f.replace('^', '')}-{kind}-16"]["ordinary"]
            for part, pn in ((0, "re"), (1, "im")):
                c1, c2 = R.rat(col[dirs.index(r1)][part]), R.rat(col[dirs.index(r2)][part])
                b = R.rscale(c2, -1 / u)
                a = R.rscale(R.radd(c1, R.rscale(b, 2), -1), 1 / (1 + u))
                out[(f, kind, X, pn)], out[(f, kind, Y, pn)] = a, b
    return out


def as_record(r):
    return [[str(x) for x in r[0]], [str(x) for x in r[1]]]


# ------------------------------------------------------------------------------------------------ positive
def test_positive_replay():
    man = R.verify_manifest(FILES)
    data = fresh()
    _CACHE["privacy"] = R.privacy_scan(FILES)
    st, cross, u, u_unc, sun = stages(data)
    _CACHE["u"], _CACHE["u_unc"], _CACHE["sun"] = u, u_unc, sun
    _CACHE["closed"] = closed(data)
    out = full(data)
    assert out == TRACKED, "positive replay differs from the tracked projections.json"
    return f"manifest {man['entries']} entries; projections identical"


# ------------------------------------------------------------------------------------------------ the review's named controls
def test_control_flip_sign_Y148():
    data = fresh()
    for f in R.FLAVOURS:
        for kind in ("total", "induced"):
            r = rec(data, f"148|{f}|16|{kind}|{Y}")
            for part in ("re", "im"):
                r[part][0] = [str(-Q(x)) for x in r[part][0]]
    return detected(lambda: recompare(data), r"recontraction")


def test_control_flip_sign_X148():
    data = fresh()
    for f in R.FLAVOURS:
        for kind in ("total", "induced"):
            r = rec(data, f"148|{f}|16|{kind}|{X}")
            for part in ("re", "im"):
                r[part][0] = [str(-Q(x)) for x in r[part][0]]
    return detected(lambda: recompare(data), r"recontraction")


def test_control_flip_sign_ledger():
    data = fresh()
    r = rec(data, f"148|n_l^0|16|total|{Y}")
    r["re"][0] = [str(-Q(x)) for x in r["re"][0]]
    return detected(lambda: ledger(data), r"'ledger \S+'")


def test_control_uncrossed_v34_literal():
    data = fresh()
    t = data["table"]
    t["top_crossed_paper_chart"], t["native_paper_chart"] = t["native_paper_chart"], t["top_crossed_paper_chart"]
    return detected(lambda: stages(data), rf"fixture raw direction {X} differs from the literal row")


def test_control_uncrossed_v34_virtuality():
    orig = R.evaluate_chart

    def unc(expr, env):                       # v34 read off the native chart while the event stays the crossed one
        return orig(expr, dict(env, v34=Q(FILES_TABLE["native_paper_chart"][2])))
    R.evaluate_chart = unc
    try:
        data = fresh()
        return detected(lambda: stages(data), r"u is not v34 on the crossed chart")
    finally:
        R.evaluate_chart = orig


def test_control_uncrossed_v34_closed_form():
    return detected(lambda: closed(fresh(), u=_CACHE["u_unc"], u_unc=_CACHE["u"]), r"closed form vs tables")


def test_control_uncrossed_v34_s95():
    data = fresh()
    masters = R.master_tables(data)[0]
    return detected(lambda: R.s95_control(data, masters, _CACHE["u_unc"], _CACHE["u"]), r"S95 control crossed")


def test_control_eps_power_off_by_one_contraction():
    orig = R.TARGET["eps_power"]
    R.TARGET["eps_power"] = orig + 1               # X148 = T1[7]/eps^3 instead of T1[7]/eps^2
    try:
        return detected(lambda: recompare(fresh()), r"recontraction|weight 5 beyond the available range")
    finally:
        R.TARGET["eps_power"] = orig


def test_control_eps_power_off_by_one_coefficients():
    data = fresh()
    for f in R.FLAVOURS:
        for part in ("re", "im"):
            r = rec(data, f"148|{f}|16|total|{Y}")[part]
            r[1] = ["0"] + r[1]
    return detected(lambda: R.lowest_orders(data), rf"{Y} n_l\^0 total: lowest order")


def test_control_eps_power_off_by_one_literal_row():
    data = fresh()
    data["paper-tables"]["rows"][str(RX)] = data["paper-tables"]["rows"][str(RX)].replace("ep^2", "ep^3")
    orig = dict(R.TARGET["row_text"])
    R.TARGET["row_text"][RX] = data["paper-tables"]["rows"][str(RX)]
    try:
        return detected(lambda: stages(data), rf"T1\[{RX}\]: eps power 3")
    finally:
        R.TARGET["row_text"].update(orig)


def test_control_row_swap_literal_rows():
    data = fresh()
    rows = data["paper-tables"]["rows"]
    rows[str(RX)], rows[str(RY)] = rows[str(RY)], rows[str(RX)]
    return detected(lambda: stages(data), rf"T1\[{RX}\] is not the literal basis\.m row")


def test_control_row_swap_masters():
    data = fresh()
    for src in ("table", "alternate"):
        for r in data[src]["canonical"]:
            if r["published_row"] in (RX, RY):
                r["published_row"] = RX + RY - r["published_row"]
    return detected(lambda: R.master_tables(data), rf"weight 0 of T1\[{RX}\] must vanish")


def test_control_row_swap_contraction():
    data = fresh()
    masters = R.master_tables(data)[0]
    orig = R.TARGET["rows"]
    R.TARGET["rows"] = {X: RY, Y: RX}             # X148 contracted with T1[8], Y148 with T1[7]
    try:
        return detected(lambda: recompare(data, masters), r"recontraction")
    finally:
        R.TARGET["rows"] = orig


def test_control_corrupted_master_weight():
    data = fresh()
    for r in data["table"]["canonical"]:
        if r["published_row"] == RX:
            c = next(c for c in r["coefficients"] if c["weight"] == 2)
            c["re"] = str(Q(c["re"]) * (1 + Q(1, 10 ** 12)))
    return detected(lambda: closed(data), r"closed form vs tables")


def test_control_corrupted_master_weight_contraction():
    data = fresh()
    for r in data["table"]["canonical"]:
        if r["published_row"] == RY:
            c = next(c for c in r["coefficients"] if c["weight"] == 3)
            c["re"] = str(Q(c["re"]) * (1 + Q(1, 10 ** 12)))
    return detected(lambda: recompare(data), r"recontraction|review")


def test_control_s95_corruption_that_agrees_is_caught():
    data = fresh()
    data["review"]["s95_anchor"]["rows_swapped"]["max_rel"] = "3.3"
    masters = R.master_tables(data)[0]
    return detected(lambda: R.s95_control(data, masters, _CACHE["u"], _CACHE["u_unc"]), r"S95 corruption rows_swapped")


# ------------------------------------------------------------------------------------------------ parents and shares
def test_control_doubled_parent_ledger():
    data = fresh()
    run = data["ledger"]["runs"]["def-p60-sh"]
    set_class(run, lambda by, n: by["all"][n] + by["from246"][n])
    return detected(lambda: ledger(data), r"'ledger def-p60-sh'")


def test_control_omitted_parent_ledger():
    data = fresh()
    run = data["ledger"]["runs"]["kalt-p60-sh"]
    set_class(run, lambda by, n: by["all"][n] - by["from183"][n])
    return detected(lambda: ledger(data), r"'ledger kalt-p60-sh'")


def test_control_single_share_as_total_ledger():
    data = fresh()
    run = data["ledger"]["runs"]["def-p60-sh"]
    set_class(run, lambda by, n: by["from215"][n])
    return detected(lambda: ledger(data), r"'ledger def-p60-sh'")


def test_control_mixed_ordering_shares_ledger():
    data = fresh()
    L = data["ledger"]["runs"]
    a, b = L["def-p60-sh"], L["kalt-p60-sh"]
    p = int(a["prime"])
    for pa, pb in zip(a["values"], b["values"]):
        for k in pa:
            for n in (X, Y):
                pa[k]["all"][n] = (pa[k]["from246"][n] + pa[k]["from245"][n] + pb[k]["from215"][n] + pb[k]["from183"][n]) % p
    return detected(lambda: ledger(data), r"'ledger def-p60-sh'")


def test_control_negative_control_that_agrees_is_caught():
    data = fresh()
    run = data["ledger"]["runs"]["def-p60-sh"]
    p = int(run["prime"])
    for pt in run["values"]:
        for k in pt:
            for n in pt[k]["from246"]:
                pt[k]["from183"][n] = (pt[k]["from183"][n] + pt[k]["from246"][n]) % p   # the sum of the shares is kept
                pt[k]["from246"][n] = 0
    return detected(lambda: ledger(data), r"negative control double246 \(default\): \d+/\d+ cells still equal")


def test_control_share_ordering_independent_is_caught():
    data = fresh()
    L = data["ledger"]["runs"]
    p = int(L["kalt-p60-sh"]["prime"])
    for pa, pb in zip(L["def-p60-sh"]["values"], L["kalt-p60-sh"]["values"]):
        for k in pa:
            for n in pb[k]["from215"]:                   # the sum of the shares is kept
                pb[k]["from183"][n] = (pb[k]["from183"][n] + pb[k]["from215"][n] - pa[k]["from215"][n]) % p
                pb[k]["from215"][n] = pa[k]["from215"][n]
    return detected(lambda: ledger(data), r"'ledger kalt-p60-sh'|does not depend on the 247 ordering")


def test_control_doubled_share_sum():
    data = fresh()
    run = data["ledger"]["runs"]["kalt-p60-sh"]
    p = int(run["prime"])
    for pt in run["values"]:
        for k in pt:
            for n in pt[k]["from183"]:
                pt[k]["from183"][n] = 2 * pt[k]["from183"][n] % p
    return detected(lambda: ledger(data), r"sum of the four single-parent shares")


def test_control_215_only_share_used_as_class_contraction():
    data = fresh()
    for (f, kind, name, part), r in feed_share(data).items():
        rec(data, f"148|{f}|16|{kind}|{name}")[part] = as_record(r)
    return detected(lambda: recompare(data), r"recontraction|Born orders")


def test_control_share_added_to_class_contraction():
    data = fresh()
    for (f, kind, name, part), r in feed_share(data).items():
        own = rec(data, f"148|{f}|16|{kind}|{name}")
        own[part] = as_record(R.radd(R.rat(own[part]), r))
    return detected(lambda: recompare(data), r"recontraction")


def test_share215_anchor_feed_perturbed():
    data = fresh()
    col = data["sector247_feed"]["columns"]["kalt/n_l1-induced-16"]["ordinary"]
    i = data["sector247_feed"]["ordinary_directions"].index("S84_57")
    col[i][1][0][3] = str(Q(col[i][1][0][3]) + 1)
    return detected(lambda: R.share215_anchor(data, _CACHE["u"]), r"sector247_feed 215 share vs review kalt-p60-sh")


def test_share215_anchor_equal_to_class_is_caught():
    data = fresh()
    for (f, kind, name, part), r in feed_share(data).items():
        rec(data, f"148|{f}|16|{kind}|{name}")[part] = as_record(r)
    return detected(lambda: R.share215_anchor(data, _CACHE["u"]), r"215-only share equals the complete class")


# ------------------------------------------------------------------------------------------------ the cross-check argument list
def _xcheck(argv, data=None):
    return R.xcheck(data or fresh(), argv, R.reconstruction(fresh())[1])


def test_xcheck_missing_mutate_slot_is_fatal():
    # the cluster job line: FIT CFG OUT 1210039931 13,901 (the empty MUTATE slot left out)
    return detected(lambda: _xcheck(["default", "1210039931", "13,901"]), r"3 argument slots given, exactly 4 required")


def test_xcheck_shifted_mutate_is_fatal():
    return detected(lambda: _xcheck(["default", "1210039931", "13,901", "13,1234567,98765431,901"]),
                    r"MUTATE '1210039931' is not a mutation")


def test_xcheck_composite_prime_is_fatal():
    return detected(lambda: _xcheck(["default", "", "901", "271828"]), r"901 is not prime \(901 = 17 \* 53\)")


def test_xcheck_eps_zero_mod_p_is_fatal():
    return detected(lambda: _xcheck(["default", "", "2305843009213693951", "2305843009213693951"]), r"is 0 mod")


def test_xcheck_unrecorded_point_is_fatal():
    return detected(lambda: _xcheck(["kalt", "", "2305843009213693951", "13"]), r"no pinned fresh-field record")


def test_xcheck_cli_exit_status_on_error():
    # the command-line entry: an error propagates as ReleaseError (exit status 1 in __main__), never as a pass
    return detected(lambda: R.main(["xcheck", "default", "1210039931", "13,901"]), r"argument slots given")


def test_xcheck_mutation_fails_and_correct_list_passes():
    data = fresh()
    run = data["ledger"]["runs"]["def-p60-sh"]
    bad = R.xcheck(data, ["default", "double246", run["prime"], ",".join(run["eps"])])
    good = R.xcheck(data, ["default", "", run["prime"], ",".join(run["eps"])])
    assert not bad["passed"] and bad["equal"] == 0 and good["passed"] and good["equal"] == good["compared"] == 304
    return f"double246 {bad['equal']}/{bad['compared']} (fails); correct list {good['equal']}/{good['compared']}"


def test_xcheck_wrong_value_fails():
    data = fresh()
    run = data["ledger"]["runs"]["alt-p60"]
    pt = run["values"][0]
    k = next(iter(pt))
    pt[k]["all"]["X149"] = (pt[k]["all"]["X149"] + 1) % int(run["prime"])
    res = R.xcheck(data, ["alt", "", run["prime"], run["eps"][0]])
    assert not res["passed"] and res["equal"] == res["compared"] - 1
    return f"one changed cell: {res['equal']}/{res['compared']}, not passed"


def test_argument_list_control_that_passes_is_caught():
    orig = R.is_prime
    R.is_prime = lambda n: True                    # a check that no longer recognises 901 as composite
    try:
        data = fresh()
        return detected(lambda: R.argument_list_controls(data, R.reconstruction(data)[1]), r"failed for another reason")
    finally:
        R.is_prime = orig


def test_disclosure_record_changed():
    data = fresh()
    data["producer"]["xchecks"]["x-kalt-defaultplans"]["primes"] = ["4611686018427387761"]
    return detected(lambda: R.disclosure_i(data), r"x-kalt-defaultplans: recorded failure differs")


def test_disclosure_negative_with_shifted_list():
    data = fresh()
    neg = next(iter(data["producer"]["negatives"].values()))
    neg["mutate"] = "1210039931"
    return detected(lambda: R.disclosure_i(data), r"ran with a shifted argument list")


# ------------------------------------------------------------------------------------------------ coverage and mass
def test_control_stale_coverage_count():
    data = fresh()
    data["provenance"]["public_row_union"]["public_count_at_parent"] = 30     # the review-time count
    return detected(lambda: R.coverage(data, R.structure(data)[0]), r"public count at the parent")


def test_control_stale_coverage_rows():
    data = fresh()
    u = data["provenance"]["public_row_union"]
    u["public_rows_at_parent"] = sorted(u["public_rows_at_parent"] + [RX])
    return detected(lambda: R.coverage(data, R.structure(data)[0]), r"union of the package rows|already public")


def test_control_coverage_counts_its_own_package():
    data = fresh()
    u = data["provenance"]["public_row_union"]
    u["packages"][f"{PKG}/projections.json"] = {"rows": [], "how": "", "blob": ""}
    return detected(lambda: R.coverage(data, R.structure(data)[0]), r"counted at its own parent")


def test_control_binary64_mass_as_central_value():
    orig = R.MT_DEC
    R.MT_DEC = R.MT_BIN64                         # a 6.6e-17 relative change: below the producer's 16 digits,
    try:                                          # caught by the reviewer's 20-digit contraction
        return detected(lambda: full(fresh()), r"review")
    finally:
        R.MT_DEC = orig


def test_control_mass_prefactor_visible_at_16_digits():
    orig = R.MT_DEC
    R.MT_DEC = Q(1733, 10) * (1 + Q(1, 10 ** 13))
    try:
        return detected(lambda: recompare(fresh()), r"recontraction")
    finally:
        R.MT_DEC = orig


# ------------------------------------------------------------------------------------------------ closed form, S95, D0409
def test_closed_form_s_equals_one_minus_u():
    return detected(lambda: closed(fresh(), u=-_CACHE["u"]), r"closed form vs tables")


def test_closed_form_control_that_passes_is_caught():
    return detected(lambda: closed(fresh(), u_unc=_CACHE["u"]), r"control 'uncrossed chart.*does not fail")


def test_closed_form_review_mismatch():
    data = fresh()
    r = data["review"]["sunset_feynman"]["scaled"]
    r[f"uncrossed|{RX}|w2"] = str(D(r[f"uncrossed|{RX}|w2"]) * D("1.05"))
    return detected(lambda: closed(data), rf"uncrossed control T1\[{RX}\]")


def test_wrong_sheet_of_the_tables():
    data = fresh()
    for src, key in (("table", "re"), ("alternate", "alternate_re")):
        for r in data[src]["canonical"]:
            if r["published_row"] == RY:
                for c in r["coefficients"]:
                    c[key] = str(-Q(c[key]))
    return detected(lambda: closed(data), r"closed form vs tables")


def test_s95_published_value_perturbed():
    data = fresh()
    for r in data["d0409_95"]["physical"]["canonical_rows"]:
        if r["canonical"] == RY:
            c = next(c for c in r["contributions"] if c["label"] == "complete" and c["epsilon"] == 0)
            c["physical"]["decimal"][0] = str(D(c["physical"]["decimal"][0]) * (1 + D("1e-25")))
    masters = R.master_tables(data)[0]
    return detected(lambda: R.s95_control(data, masters, _CACHE["u"], _CACHE["u_unc"]), r"S95 control crossed")


def test_d0409_map_corrupted():
    data = fresh()
    for m in data["d0409_95"]["physical"]["linear_map_from_raw_directions_to_published_T1"]:
        if m["raw"] == "S84_57" and m["canonical"] == RY:
            m["numerator"][0] = str(-Q(m["numerator"][0]))
    return detected(lambda: stages(data), r"released D0409 map S84_57")


# ------------------------------------------------------------------------------------------------ exact functions
def test_mutated_coefficient_ledger():
    data = fresh()
    same_height_bump(rec(data, f"148|n_l^1|16|induced|{Y}"), "im", 3)
    R.reconstruction(data)                          # same height: the reconstruction gate passes
    return detected(lambda: ledger(data), r"'ledger \S+'")


def test_mutated_mid_function_ledger_and_overlap():
    data = fresh()
    same_height_bump(rec(data, "148|n_l^0|16|total|A181"), "re", 2)
    detected(lambda: ledger(data), r"'ledger \S+'")
    return detected(lambda: R.overlaps(data), r"exact identity with released five_line_181 \(column 16\)")


def test_mutated_X149_overlap():
    data = fresh()
    same_height_bump(rec(data, "148|n_l^1|16|induced|X149"), "im", 1)
    return detected(lambda: R.overlaps(data), r"exact identity with released native149_101 \(column 16\)")


def test_X149_with_c17_factor_is_caught():
    data = fresh()
    c17 = Q(FILES_TABLE["top_crossed_paper_chart"][6]) + Q(FILES_TABLE["top_crossed_paper_chart"][0]) - _CACHE["u"]
    for f in R.FLAVOURS:
        for kind in ("total", "induced"):
            r = rec(data, f"148|{f}|16|{kind}|X149")
            for part in ("re", "im"):
                r[part] = as_record(R.rscale(R.rat(r[part]), 1 / c17))   # then X149 x c17 equals the released one
    return detected(lambda: R.overlaps(data), r"native149_101 \(column 16\)|X149 x c17 equals")


def test_mutated_source_function_spin():
    data = fresh()
    same_height_bump(rec(data, "148|n_l^1|19|total|alpha245"), "re", 1)
    return detected(lambda: R.overlaps(data), r"native84 \(spin columns\)|four-line spin")


def test_mutated_coefficient_contraction():
    data = fresh()
    r = rec(data, f"148|n_l^0|16|total|{X}")         # T1[7], T1[8] are real here: the Born value sees Im only
    i = next(i for i, x in enumerate(r["im"][0]) if Q(x))
    r["im"][0][i] = str(Q(r["im"][0][i]) * (1 + Q(1, 10 ** 9)))
    return detected(lambda: recompare(data), r"recontraction")


def test_fresh_prime_reused_by_fit():
    data = fresh()
    fit = data["coefficients"]["fits"]["main"]
    fit["stability_primes"] = fit["stability_primes"] + [data["ledger"]["runs"]["kalt-p61"]["prime"]]
    return detected(lambda: ledger(data), r"prime \d+ is not fresh")


def test_class_removed_induced_equals_total():
    data = fresh()
    for f in R.FLAVOURS:
        for name in (X, Y):
            rec(data, f"148|{f}|16|induced|{name}").update(json.loads(json.dumps(rec(data, f"148|{f}|16|total|{name}"))))
    return detected(lambda: R.physics(data, R.Contractor(R.master_tables(data)[0])), r"n_l\^0 direct: Born orders \[\]")


def test_class_removed_in_full_replay():
    data = fresh()
    for f in R.FLAVOURS:
        r = rec(data, f"148|{f}|16|induced|{Y}")
        for part in ("re", "im"):
            r[part][0] = ["0"]
    return detected(lambda: full(data), rf"{Y} n_l\^0 induced: lowest order 99")


# ------------------------------------------------------------------------------------------------ empty groups
def test_empty_group_rule():
    return detected(lambda: R.group("demo", 0, 0), r"compared nothing")


def test_empty_ledger_run():
    data = fresh()
    data["ledger"]["runs"]["def-p61-e2"]["values"] = []
    return detected(lambda: ledger(data), r"no pinned fresh-field record")


def test_empty_overlap_fixture():
    data = fresh()
    data["four_line_spin"]["targets"]["212"]["functions"] = {}
    return detected(lambda: R.overlaps(data), r"four_line_212: X212 .* missing in the released fixture")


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
    files[f"{PKG}/replay.sh"] = b"#!/bin/sh\n"
    return detected(lambda: R.verify_manifest(files), r"package directory content differs")


def test_manifest_changed_coefficient_fixture():
    return detected(lambda: R.verify_manifest(mutate_bytes(f"{PKG}/coefficients.json.gz", lambda b: b[:-1] + bytes([b[-1] ^ 1]))),
                    r"digest mismatch.*coefficients")


def test_manifest_changed_repository_input():
    return detected(lambda: R.verify_manifest(mutate_bytes(R.INPUTS["native84"], lambda b: b[:-1] + bytes([b[-1] ^ 1]))),
                    r"digest mismatch")


def test_provenance_pin_of_fixture():
    files = mutate_bytes(f"{PKG}/producer.json", lambda b: b.replace(b'"schema"', b'"schema" ', 1))
    return detected(lambda: R.parse(files), r"provenance pin of producer\.json")


def test_provenance_script_digest_differs():
    data = fresh()
    cb = data["provenance"]["code_by_product"]
    spin = next(k for k in cb if k.startswith("spin148"))
    cb[spin] = dict(cb[spin], **{"fitK.py": "0" * 64})
    return detected(lambda: R.provenance_checks(data), r"per-product script digests")


def test_provenance_requested_pin_missing():
    data = fresh()
    del data["provenance"]["chain_inputs_by_file"]["rows183-spinT.pkl"]
    return detected(lambda: R.provenance_checks(data), r"requested public pins missing: \['rows183-spinT\.pkl'\]")


def test_provenance_time_without_utc_label():
    data = fresh()
    j = data["provenance"]["cluster_jobs_utc"]["full"]
    j["start"] = j["start"].rstrip("Z")
    return detected(lambda: R.provenance_checks(data), r"without a UTC label")


# ------------------------------------------------------------------------------------------------ literal basis, structure
def test_literal_row_text_changed():
    data = fresh()
    data["paper-tables"]["rows"][str(RY)] = data["paper-tables"]["rows"][str(RY)].replace("(2*mTsq)", "(3*mTsq)")
    return detected(lambda: stages(data), rf"T1\[{RY}\] is not the literal basis\.m row")


def test_wrong_T1_sector():
    data = fresh()
    data["paper-tables"]["rows"][str(RX)] = data["paper-tables"]["rows"][str(RX)].replace("{0, 0, 1, 0, 1, 0, 1,", "{0, 0, 1, 1, 1, 0, 1,")
    return detected(lambda: R.structure(data), r"topologies differ|T1 sector 84 rows")


def test_extra_chain_source():
    data = fresh()
    data["coefficients"]["native_masters"]["chain_sources"].append("231")
    return detected(lambda: R.structure(data), r"fixture chain sources differ")


def test_chain_order_skips_a_mask():
    data = fresh()
    data["coefficients"]["native_masters"]["chain_order"].remove("182")
    return detected(lambda: R.structure(data), r"chain order does not visit every lower mask")


def test_routing_edge_missing():
    data = fresh()
    del data["producer"]["routing"]["routing148-kalt"]["212->148"]
    return detected(lambda: R.structure(data), r"routing148-kalt: adjacent routed edges differ")


def test_routing_review_statement_changed():
    data = fresh()
    c = data["review"]["checks"]
    c["routing"] = c["routing"].replace("246/245/215/183", "246/245/215/231")
    return detected(lambda: R.structure(data), r"review sources differ")


def test_native_event_changed():
    data = fresh()
    c = data["table"]["native_event"]["coordinates"]
    c[2] = str(Q(c[2]) + Q(1, 2 ** 40))              # t13: the sunset virtuality
    data["requests"]["exact_kinematic_chart"] = list(c)
    return detected(lambda: stages(data), r"invariant convention|sunset virtuality")


def test_review_virtuality_mismatch():
    data = fresh()
    r = data["review"]["sunset_feynman"]
    r["t13"] = str(Q(r["t13"]) + Q(1, 2 ** 60))
    return detected(lambda: stages(data), r"review's sunset virtuality differs")


def test_missing_transported_weight():
    data = fresh()
    for r in data["alternate"]["canonical"]:
        if r["published_row"] == RY:
            r["coefficients"] = [c for c in r["coefficients"] if c["weight"] != 4]
    return detected(lambda: R.master_tables(data), rf"s0: T1\[{RY}\] lacks a weight")


def test_bank_chart_differs():
    data = fresh()
    ch = data["bank"]["chart_v12_v23_v34_v45_v15_mt2_q2"]
    ch[2] = data["table"]["native_paper_chart"][2]
    return detected(lambda: R.master_tables(data), r"bank chart differs")


# ------------------------------------------------------------------------------------------------ exact fits, numbers
def test_crt_threshold():
    data = fresh()
    data["coefficients"]["fits"]["main"]["crt_primes"] = data["coefficients"]["fits"]["main"]["crt_primes"][:120]
    return detected(lambda: R.reconstruction(data), r"CRT modulus has")


def test_perturbed_spin_fit():
    data = fresh()
    r = rec(data, f"148|n_l^0|19|total|{Y}")
    r["im"][0] = [str(Q(x) * (1 + Q(1, 10 ** 8))) for x in r["im"][0]]      # Born sees Im here; no spin ledger
    return detected(lambda: full(data), r"spin")


def test_wrong_exp_convention():
    orig = R.GAMMA_E
    R.GAMMA_E = orig / 2                      # e^{gamma_E eps} instead of e^{2 gamma_E eps}
    try:
        return detected(lambda: recompare(fresh()), r"recontraction")
    finally:
        R.GAMMA_E = orig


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
    r = data["review"]["contraction"]["default"]["columns"]["n_l^1|total"]["s4"]
    r["finite_exp"] = str(D(r["finite_exp"]) * (1 + D("1e-16")))
    return detected(lambda: recompare(data), r"review")


def test_review_corruption_contraction_mismatch():
    data = fresh()
    r = data["review"]["contraction"]["ROWSWAP"]["columns"]["n_l^0|total"]["s4"]["born"]
    r["0"] = str(D(r["0"]) * (1 + D("1e-15")))
    return detected(lambda: recompare(data), r"review ROWSWAP n_l\^0\|total")


def test_review_spin_mismatch():
    data = fresh()
    r = data["review"]["spin"]["n_l1_orientation_col19_raw_exp"]
    r[0] = str(D(r[0]) * (1 + D("1e-9")))
    return detected(lambda: recompare(data), r"spin vs review")


def test_producer_control_mismatch():
    data = fresh()
    c = data["producer"]["contraction_controls"]["rowswap"]["n_l^0"]["total"]
    c["born_finite_exp_2gammaE_s4"] = str(D(c["born_finite_exp_2gammaE_s4"]) * (1 + D("1e-10")))
    masters = R.master_tables(data)[0]
    raw = R.physics(data, R.Contractor(masters))[1]
    return detected(lambda: R.negative_controls(data, masters, raw, _CACHE["u"], _CACHE["u_unc"]), r"control rowswap")


# ------------------------------------------------------------------------------------------------ privacy and hygiene
def _leak(text, where="README.md"):
    return detected(lambda: R.privacy_scan(mutate_bytes(f"{PKG}/{where}", lambda b: b + text.encode())), r"privacy scan")


def test_privacy_host_name():
    return _leak(R.decode("\nrun on {~seilhpti~}\n"))             # stored reversed: no such token in this file


def test_privacy_user_name():
    return _leak(R.decode("\nowner {~ihcsrihv~}\n"))


def test_privacy_absolute_path():
    return _leak(R.decode("\nsee {~elif/erehwemos/derahs/~}\n"))


def test_privacy_compute_node():
    return _leak(R.decode("\nran on {~31edonc~}\n"))


def test_privacy_scheduler_option():
    return _leak(R.decode("\n#{~lamron=soq-- HCTABS~}\n"))


def test_privacy_unlabelled_local_time():
    return _leak("\nstarted " + "2026-12-09T19" + ":27:03 (scheduler accounting)\n")


def test_privacy_provider_name():
    return _leak(R.decode("\nreviewed by {~inimeG~}\n"))


def test_privacy_model_name_outside_the_credit():
    return _leak(R.decode("\nproduced by {~supO~} 5.5\n"))


def test_privacy_altered_credit_sentence():
    return _leak("\n" + R.REVIEWER_CREDIT.replace("separate account", "account 2") + "\n")


def test_privacy_exact_credit_sentence_allowed():
    out = R.privacy_scan(mutate_bytes(f"{PKG}/README.md", lambda b: b + ("\n" + R.REVIEWER_CREDIT + "\n").encode()))
    assert out["hits"] == 0 and "README.md" in out["files_carrying_the_credit"]
    return "the exact credit sentence is the one sanctioned model name"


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
    bad = re.compile(r"\b(?:tempfile|mkdtemp|mkstemp|mktemp|socket|urllib|http\.client|requests|subprocess|ctypes)\b")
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
    a, b, c = R.Cx("1.1", "0.05"), R.Cx("0.6", "-0.1"), R.Cx("1.9", "-0.05")
    ma, mb, mc = mp.mpc("1.1", "0.05"), mp.mpc("0.6", "-0.1"), mp.mpc("1.9", "-0.05")
    s = 1 + _CACHE["u"]                                   # the physical virtuality, s < -1 (no cut)
    h = R.hyp2f1(a, b, c, R.dec(s), +1)
    hm = mp.hyp2f1(ma, mb, mc, mp.mpf(s.numerator) / s.denominator)
    assert abs(D(mp.nstr(hm.real, 50)) - h.re) < D("1e-40") and abs(D(mp.nstr(hm.imag, 50)) - h.im) < D("1e-40")
    s = 1 - _CACHE["u"]                                   # above threshold (+i0), the s = 1 - u control
    h = R.hyp2f1(a, b, c, R.dec(s), +1)
    hm = mp.hyp2f1(ma, mb, mc, mp.mpf(s.numerator) / s.denominator + mp.mpc(0, 1) * mp.mpf(10) ** -60)
    assert abs(D(mp.nstr(hm.real, 50)) - h.re) < D("1e-40") and abs(D(mp.nstr(hm.imag, 50)) - h.im) < D("1e-40")
    return "pi, gamma_E, complex Gamma, 2F1 below threshold (s = 1 + v34 < -1) and above it (+i0) agree with mpmath"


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
               "corruption_controls": sum(str(r.get("detail", "")).startswith(("raised", "projections differ"))
                                          for r in results.values()), "wall_seconds": round(time.perf_counter() - t0, 2)}
    print(json.dumps(summary))
    return 1 if failed or len(results) < len(tests) else 0


if __name__ == "__main__":
    sys.exit(main())
