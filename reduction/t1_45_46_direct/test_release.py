"""Positive and corruption tests of the T1[45,46] direct-control release (needs mpmath and numpy).

    python3 -B reduction/t1_45_46_direct/test_release.py      # prints one JSON report

Each corruption must be rejected; the unmodified inputs must pass.
"""
from __future__ import annotations

import contextlib
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

PKG = Path(__file__).resolve().parent
ROOT = PKG.parents[1]
REC = PKG / "receipts"
sys.path.insert(0, str(PKG))

import mpmath as mp  # noqa: E402

import compare_and_propagate as CP  # noqa: E402
import derive_map as DM  # noqa: E402

mp.mp.dps = 60
FROZEN = json.loads((REC / "frozen_reference.json").read_bytes())
RESULTS = json.loads((PKG / "results.json").read_bytes())
PROV = json.loads((PKG / "provenance.json").read_bytes())
TESTS = {}


def test(fn):
    TESTS[fn.__name__] = fn
    return fn


def sha(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def frozen_rows(ev):
    pf = FROZEN["charts"][ev]["primary_frozen"]
    un = FROZEN["charts"][ev]["uncertainties"]
    vals = {r: [CP.mpc_pair(p) for p in pf[f"T1_{r}_weights_0_to_4"]] for r in (45, 46)}
    unc = {r: un[f"T1_{r}_weights_0_to_5"]["method_A_primary"]["frozen_abs_uncertainty"][:5] for r in (45, 46)}
    return vals, unc


BANKS = {ev: CP.load_native_planar_bank(ev)[0] for ev in ("archived", "paper1", "fresh")}


def worst_ratio(direct, unc, bank_rows):
    """max_w |direct_w - bank_w| / (unc_w + bank_err_w)."""
    return max(float(abs(d - b["val"]) / (u + b["abs_error"])) for d, u, b in zip(direct, unc, bank_rows))


def derive_with(tables_mut=None, upstream_mut=None):
    """Run derive_map.main() on mutated copies of paper-tables / upstream lines; return True if it accepts them."""
    tmp = Path(tempfile.mkdtemp())
    try:
        tables = json.loads(DM.PAPER_TABLES_PATH.read_bytes())
        up = json.loads(DM.UPSTREAM_PATH.read_bytes())
        if tables_mut:
            tables_mut(tables)
        if upstream_mut:
            upstream_mut(up)
        (tmp / "t.json").write_text(json.dumps(tables))
        (tmp / "u.json").write_text(json.dumps(up))
        saved = DM.PAPER_TABLES_PATH, DM.UPSTREAM_PATH, DM.ARXIV_DIR, sys.argv
        DM.PAPER_TABLES_PATH, DM.UPSTREAM_PATH, DM.ARXIV_DIR = tmp / "t.json", tmp / "u.json", None
        sys.argv = ["derive_map.py", "--out", str(tmp / "map.json")]
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                DM.main()
            return (tmp / "map.json").read_bytes() == (REC / "derived_map.json").read_bytes()
        except (AssertionError, ValueError, KeyError):
            return False
        finally:
            DM.PAPER_TABLES_PATH, DM.UPSTREAM_PATH, DM.ARXIV_DIR, sys.argv = saved
    finally:
        shutil.rmtree(tmp)


@test
def map_reproduced_from_public_inputs():
    assert derive_with() is True


@test
def map_rejects_wrong_root_radicand():
    assert derive_with(lambda t: t["radicands"].__setitem__("sqrtG2", "v12^2 - 4*mTsq*qsq")) is False


@test
def map_rejects_swapped_row_definitions():
    def swap(t):
        d = t["definitions"]
        d["45"], d["46"] = d["46"], d["45"]
    assert derive_with(swap) is False


@test
def map_rejects_wrong_propagator_mass():
    def massless_rho2(u):
        u["T1_propagator_lines_82_84"][0] = u["T1_propagator_lines_82_84"][0].replace(r"(\ell_1+p_1)^2 - \mTsq", r"(\ell_1+p_1)^2")
    assert derive_with(upstream_mut=massless_rho2) is False


@test
def map_rejects_upstream_pin_mismatch():
    assert derive_with(lambda t: t.__setitem__("basis_sha256", "0" * 64)) is False


@test
def freeze_digest_detects_one_byte_change():
    raw = bytearray((REC / "frozen_reference.json").read_bytes())
    pin = (REC / "FROZEN.sha256").read_text().split()[0]
    assert sha(bytes(raw)) == pin
    i = raw.index(b"-0.22690310371767568720267720128990244")
    raw[i + 30] = ord("9") if raw[i + 30] != ord("9") else ord("8")
    assert sha(bytes(raw)) != pin


@test
def freeze_precedes_comparison_and_is_blind():
    o = PROV["original_review"]
    assert FROZEN["frozen_utc"] == o["frozen_utc"] < o["compared_utc"]
    assert FROZEN["compared_against_any_T1_bank_or_compiled_value"] is False
    assert FROZEN["derived_map_sha256"] == sha((REC / "derived_map.json").read_bytes())


@test
def direct_values_match_native_bank_all_charts_all_weights():
    for ev in BANKS:
        vals, unc = frozen_rows(ev)
        for r in (45, 46):
            assert worst_ratio(vals[r], unc[r], BANKS[ev][r]) < 1, (ev, r)


@test
def corruption_anti_causal_conjugate_rejected():
    vals, unc = frozen_rows("archived")
    for r in (45, 46):
        assert worst_ratio([mp.conj(z) for z in vals[r]], unc[r], BANKS["archived"][r]) > 1e8, r


@test
def corruption_root_sign_rejected():
    vals, unc = frozen_rows("archived")
    assert worst_ratio([-z for z in vals[45]], unc[45], BANKS["archived"][45]) > 1e8


@test
def corruption_row_interchange_rejected():
    vals, unc = frozen_rows("archived")
    assert worst_ratio(vals[46], unc[46], BANKS["archived"][45]) > 1e8
    assert worst_ratio(vals[45], unc[45], BANKS["archived"][46]) > 1e8


@test
def corruption_normalisation_drop_1_minus_2eps_rejected():
    vals, unc = frozen_rows("archived")
    # T1[45]/(1-2eps): w_k -> sum_j 2^(k-j) w_j
    div = [mp.fsum(vals[45][j] * 2 ** (k - j) for j in range(k + 1)) for k in range(5)]
    assert worst_ratio(div, unc[45], BANKS["archived"][45]) > 1e8


@test
def corruption_wrong_chart_rejected():
    for a, b in (("archived", "fresh"), ("archived", "paper1"), ("fresh", "paper1")):
        vals, unc = frozen_rows(a)
        for r in (45, 46):
            assert worst_ratio(vals[r], unc[r], BANKS[b][r]) > 1e8, (a, b, r)


@test
def receipt_negative_controls_all_detected():
    ctl = RESULTS["negative_controls_archived_500_GeV"]
    assert len(ctl) == 12
    assert all(c["detected"] and c["detection_factor_over_frozen_unc"] > 1e8 for c in ctl.values())


@test
def analytic_low_weights_at_all_charts():
    for ev, c in FROZEN["charts"].items():
        pf = c["primary_frozen"]
        assert pf["T1_45_weights_0_to_4"][0] == ["0.0", "0.0"] and pf["T1_45_weights_0_to_4"][1] == ["0.0", "0.0"], ev
        w0 = CP.mpc_pair(pf["T1_46_weights_0_to_4"][0])
        w1 = CP.mpc_pair(pf["T1_46_weights_0_to_4"][1])
        assert abs(w0 + mp.mpf(1) / 6) < 1e-30, ev
        assert abs(w1.imag + mp.pi / 2) < 1e-24, ev


@test
def dyadic_archived_versus_decimal_paper1_fresh_charts():
    ev = json.loads((ROOT / "benchmarks/oracle/native_planar/events.json").read_bytes())
    h = {e: Fraction(ev[e]["native"][0]) for e in ("archived", "paper1", "fresh")}
    den = h["archived"].denominator
    assert den & (den - 1) == 0 and den > 2 ** 40, "archived h must be the binary64 dyadic"
    exact = Fraction(125) ** 2 / Fraction(1733, 10) ** 2
    assert h["paper1"] == exact and h["fresh"] == exact
    assert RESULTS["negative_controls_archived_500_GeV"]["kinematic_decimal_h_vs_binary64_h"]["detected"]


@test
def born_coefficient_corruption_detected():
    rel = "reduction/sector247_common_five_line/coefficients.json.gz"
    data = json.loads(gzip.decompress((ROOT / rel).read_bytes()))
    rec = data["targets"]["214"]["records"]["n_l^1|16|total|combined"]["UNIT_re"][0]
    rec[0] = rec[0][:-1] + ("1" if rec[0][-1] != "1" else "2")  # change the last digit of one numerator
    blob = gzip.compress(json.dumps(data).encode(), mtime=0)
    assert sha(blob) != PROV["inputs_sha256"][rel]["sha256"]
    tmp = Path(tempfile.mkdtemp())
    try:
        (tmp / rel).parent.mkdir(parents=True)
        (tmp / rel).write_bytes(blob)
        saved, CP.ROOT = CP.ROOT, tmp
        try:
            sq = mp.mpf(FROZEN["charts"]["archived"]["primary_frozen"]["sqrtG2"])
            dmap = json.loads((REC / "derived_map.json").read_bytes())
            v = dmap["charts"]["archived"]["derived_top_crossed_paper_chart"]
            r46 = (Fraction(v["qsq"]) + Fraction(v["v23"])) * Fraction(v["v34"])
            bad, _ = CP.extract_top214_two_row_weights(sq, r46)
        finally:
            CP.ROOT = saved
        good, _ = CP.extract_top214_two_row_weights(sq, r46)
        diff = max(abs(bad["n_l^1"]["total"][0].get(k, 0) - good["n_l^1"]["total"][0].get(k, 0))
                   for k in set(good["n_l^1"]["total"][0]) | set(bad["n_l^1"]["total"][0]))
        assert diff > 0
    finally:
        shutil.rmtree(tmp)


@test
def born_effects_within_propagated_uncertainty():
    for feed, per in RESULTS["two_row_fixed_coefficient_born_effects_500_GeV"].items():
        for fl, b in per.items():
            assert abs(b["direct_A_minus_s4_raw_finite"]) <= b["propagated_modelled_unc_raw_finite"], (feed, fl)


@test
def refreeze_refuses_to_overwrite_receipts():
    env = dict(os.environ, T1_DIRECT_OUT=str(REC))
    p = subprocess.run([sys.executable, "-B", str(PKG / "direct_eval.py")], env=env, capture_output=True, text=True)
    assert p.returncode != 0 and "T1_DIRECT_OUT" in (p.stderr + p.stdout)


@test
def no_private_paths_in_package():
    bad = ("/shared/", "/home/", "checks/native-campaign", "mask244-common", "t1_box_direct/receipts")
    for f in PKG.rglob("*"):
        if f.is_file() and f.suffix in (".py", ".json", ".md", ".sha256") and f.name != "test_release.py":
            text = f.read_text()
            hits = [b for b in bad if b in text]
            assert not hits, (f.name, hits)


def main():
    results = {}
    for name, fn in TESTS.items():
        try:
            fn()
            results[name] = "pass"
        except Exception as e:  # noqa: BLE001
            results[name] = f"FAIL: {type(e).__name__}: {str(e)[:300]}"
    failed = sum(v != "pass" for v in results.values())
    print(json.dumps({"tests": len(results), "failed": failed, "results": results}, indent=1))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
