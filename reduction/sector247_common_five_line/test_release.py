"""Positive and substantive corruption tests for the common-247 five-line release.

Each corruption is applied to an in-memory copy of the tracked inputs and must be rejected by the replay's own
checks (not by a test-side comparison).  Run:  python -B -I reduction/sector247_common_five_line/test_release.py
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
import release as R  # noqa: E402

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


def project(data, T):
    return R.target_projection(data, T, data["coefficients"]["targets"][T], {})


def radd(a, b, s=1):
    (na, da), (nb, db) = ([[Q(x) for x in p] for p in r] for r in (a, b))

    def mul(x, y):
        o = [Q(0)] * (len(x) + len(y) - 1)
        for i, p in enumerate(x):
            for j, q in enumerate(y):
                o[i + j] += p * q
        return o
    n1, n2 = mul(na, db), mul(nb, da)
    n = [(n1[i] if i < len(n1) else 0) + s * (n2[i] if i < len(n2) else 0) for i in range(max(len(n1), len(n2)))]
    return [str(x) for x in n], [str(x) for x in mul(da, db)]


# ----------------------------------------------------------------------------------------------- positive
def test_full_replay_reproduces_tracked_projections():
    text = R.dump(R.run(fresh()))
    assert text == (R.HERE / "projections.json").read_text(), "replay differs from projections.json"


# ----------------------------------------------------------------------------------------------- corruptions
def test_single_coefficient_digit_is_detected():
    d = fresh()
    rec = d["coefficients"]["targets"]["244"]["records"]["n_l^1|16|total|combined"]["UNIT_re"]
    rec[0][3] = str(Q(rec[0][3]) + 1)
    return rejects(lambda: project(d, "244"), "combined != mother + second")


def test_dropped_second_source_breaks_weight_five_cancellation():
    """Publishing the mother share alone (second source dropped consistently) needs the unbanked T1 weight 5."""
    d = fresh()
    recs = d["coefficients"]["targets"]["244"]["records"]
    for f in R.FLAVOURS:
        for cl in ("total", "induced"):
            recs[f"{f}|16|{cl}|combined"] = copy.deepcopy(recs[f"{f}|16|{cl}|mother"])
            recs[f"{f}|16|{cl}|second"] = {k: [["0"], ["1"]] for k in ("UNIT_re", "UNIT_im", "DOT3_re", "DOT3_im")}
    return rejects(lambda: project(d, "244"), "coefficient has order -5")


def test_doubled_second_source_on_pair_without_weight_five_is_caught_by_values():
    """213 -> T1[39,40] has no eps^-5 in either share: a doubled 215 source passes the exact checks, so the
    comparison with the producer and the independent receipt must catch it."""
    d = fresh()
    recs = d["coefficients"]["targets"]["213"]["records"]
    for f in R.FLAVOURS:
        for cl in ("total", "induced"):
            c, m, x = (recs[f"{f}|16|{cl}|{s}"] for s in ("combined", "mother", "second"))
            for k in c:
                c[k] = radd(c[k], x[k])
                m[k] = radd(m[k], x[k])
    project(d, "213")  # exact identities still hold
    return rejects(lambda: R.run(d), "comparison failed")


def test_wrong_root_sheet_in_anchor_is_detected():
    res, worst = R.anchors(fresh(), "sheet")
    assert worst > 1 and res["per_row"]["39"] == "2.0" and res["per_row"]["54"] == "2.0", res
    return res["per_row"]


def test_conjugated_canonical_master_fails_anchor():
    """Masters transported on the wrong i0 side (complex conjugate) must fail the D0409 anchor control."""
    d = fresh()
    for r in d["canonical"]["canonical"]:
        if r["published_row"] == 54:
            for c in r["coefficients"]:
                c["im"] = str(-Q(c["im"])) if c["im"] not in ("0", "0.0") else c["im"]
    return rejects(lambda: R.run(d), "D0409 anchor control failed")


def test_swapped_row_definitions_are_detected():
    d = fresh()
    defs = d["tables"]["definitions"]
    defs["41"], defs["42"] = defs["42"], defs["41"]
    return rejects(lambda: project(d, "87"), "dot structure")


def test_wrong_T1_sector_in_mapping_is_detected():
    d = fresh()
    d["coefficients"]["targets"]["151"]["T1_sector"] = 91
    return rejects(lambda: R.mapping_checks(d), "line map gives T1 sector 93")


def test_missing_transported_weight_is_detected():
    """Dropping weight 4 of T1[73] must be reported as a needed weight beyond the transported range."""
    d = fresh()
    for r in d["canonical"]["canonical"]:
        if r["published_row"] == 73:
            r["coefficients"] = [c for c in r["coefficients"] if c["weight"] < 4]
    return rejects(lambda: project(d, "244"), "T1 weight beyond the transported range")


def test_corrupted_cprime_chain_is_detected():
    d = fresh()
    rec = d["coefficients"]["targets"]["117"]["records_cprime"]["n_l^0|cprime0|total|combined"]["DOT3_im"]
    rec[0][0] = str(Q(rec[0][0]) * 2 + 1)
    return rejects(lambda: project(d, "117"), "packed c' chain")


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


def test_pinned_input_digest_is_enforced():
    with tempfile.TemporaryDirectory() as tmp:
        root, here = Path(tmp), Path(tmp) / "reduction/sector247_common_five_line"
        for rel in (R.TABLE, R.ALT, R.BELOW, R.BELOW_COEF):
            (root / rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(R.ROOT / rel, root / rel)
        here.mkdir(parents=True, exist_ok=True)
        for name in R.LOCAL:
            shutil.copy(R.HERE / name, here / name)
        R.load_inputs(root, here)
        alt = json.loads((root / R.ALT).read_text())
        alt["canonical"][0]["coefficients"][0]["alternate_re"] = "1.0000000000000000000001"
        (root / R.ALT).write_text(json.dumps(alt))
        return rejects(lambda: R.load_inputs(root, here), "input digest changed")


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
