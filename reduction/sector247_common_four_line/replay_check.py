"""Corrected final checking stage of the producer's clean cold replay (targets 212 and 228).

The producer's ``replay.sh`` ends with ``cmp`` of the exact coefficient fixture and a strict ``same_json`` of the
physical JSON ``out/topQ.json``.  For 212 that strict check exits 1 (recorded, unchanged, as the historical result):
the frozen ``out/top212.json`` was written by an earlier ``contractL.py`` whose ``convention`` docstring and
``basis_rows`` lacked rows 25/26, while the provenance-pinned ``contractL.py`` adds them.  This stage replaces
``same_json`` by an exact comparison that never relaxes to a boolean:

  * the exact set of every reconstructed rational function (keys and every numerator/denominator coefficient);
  * the fresh primes, the fit receipt fields and the regenerated plan fields;
  * the coefficient fixture byte for byte;
  * every signed field of the physical JSON ``columns`` (string-exact, so sign, digits and exponents);
  * the metadata keys: exactly {convention, basis_rows, columns} on both sides;
  * ``basis_rows``: every row on either side equals the canonical paper basis row (arXiv:2312.08131v2
    ``anc/T1/basis.m``), common rows are identical, and the only extra rows allowed are the explicitly authorized
    ones (25, 26 for target 212; none for 228);
  * ``convention``: identical, or (212 only) equal to the frozen text with exactly the one authorized insertion,
    and then equal to the pinned convention of the provenance-hashed ``contractL.py`` (SHA-256 below).

Any other difference fails.  Two modes:

  python -B -I replay_check.py --campaign CHECKS --output replay-check.json
      full products: frozen originals vs the retained cold replays (pickled fits and plans, fixture bytes, physical
      JSON), the historical strict check, and mutations of the real products; also writes replay-evidence.json.gz
  python -B -I replay_check.py --evidence replay-evidence.json.gz
      portable: the same comparison on the tracked digests and physical JSONs (no checks/ tree needed)
"""
import argparse
import copy
import gzip
import hashlib
import json
import os
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRODUCER = "native-campaign/gg-common-lower-YCXvWH4s"
REPLAY = "native-campaign/gg-common-lower-replay-spin-1Mp07FBQ/runs"
BASIS = "oracle/two-loop/2312.08131v2/anc/T1/basis.m"
TARGETS = ("212", "228")
ROWS = {"212": ("18", "19"), "228": ("25", "26")}
# basis_rows written by the frozen original (212: earlier contractL.py) and by the pinned contractL.py (all four)
ORIGINAL_BASIS_ROWS = {"212": ["18", "19"], "228": ["18", "19", "25", "26"]}
PINNED_BASIS_ROWS = ["18", "19", "25", "26"]
META_KEYS = {"convention", "basis_rows", "columns"}
# explicitly authorized metadata differences between the frozen original and the cold replay
AUTHORIZED = {
    "212": {
        "basis_rows_extra": ["25", "26"],
        "convention_insert_after": "native 212 = D3 D5 D7 D8 -> T1 rho5 rho7 rho2 rho3 = sector 86",
        "convention_insert": (" (rows 18/19); native 228 = D3 D6 D7 D8 -> rho5 rho8 rho2 rho3 =\nsector 150 (rows 25/26: "
                              "25 = ep^3 sqrtG2/z5, 26 = same form as 19, X/Y identical)"),
    },
    "228": {"basis_rows_extra": []},
}
# sha256 of __doc__.split("Usage")[0].strip() of the provenance-pinned contractL.py (sha256 9dea660e...)
CONTRACTL_SHA = "9dea660eaa17e6409b7cc5bd76bc8e42ac642b48afdae6cc86b52a4dbaa09fb8"
PLAN_SKIP = ("seconds", "replay_two_points_seconds")
FIT_KEYS = ("schema", "columns", "functions", "fresh_primes", "fit_points_per_prime", "holdout_points_per_prime",
            "max_degrees")


class ReplayCheckError(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def norm_row(text):
    return " ".join(text.split()).rstrip(",")


def canonical_rows(basis_text):
    rows = [ln.strip() for ln in basis_text.splitlines() if "Topology[" in ln]
    return {str(i): norm_row(r) for i, r in enumerate(rows, 1)}


def fn_digest(key, val):
    num, den = val
    return sha(json.dumps([repr(key), [str(x) for x in num], [str(x) for x in den]]).encode())


def norm_sources(d, base):
    if isinstance(d, str):
        d = json.loads(d)
    out = {}
    for k, v in d.items():
        p = os.path.normpath(os.path.join(base, k)) if not os.path.isabs(k) else os.path.normpath(k)
        out[p.split("native-campaign/", 1)[-1]] = v
    return out


# ------------------------------------------------------------------------------------------------ evidence
def evidence(d, Q, base, rec=None):
    """Comparable evidence of one product directory (original or replay) for target Q; relative plan sources are
    resolved against the producer directory `base` and reduced to their path below native-campaign/."""
    d = Path(d)
    plans = [f"plan{Q}"] + (["plan230"] if Q == "228" else [])
    ev = {"plans": {}, "functions": {}, "fresh_primes": None, "fit": {}, "fixture_sha256": None, "physical": None}
    for pl in plans:
        pj = json.loads((d / f"plans/{pl}.json").read_text())
        ev["plans"][pl] = {k: (norm_sources(v, str(base)) if k == "target_sources" else v)
                           for k, v in pj.items() if k not in PLAN_SKIP}
    fit = pickle.load(open(d / f"fit/fit{Q}.pkl", "rb")) if rec is None else rec
    ev["functions"] = {repr(k): fn_digest(k, v) for k, v in sorted(fit["rec"].items(), key=lambda kv: repr(kv[0]))}
    ev["fresh_primes"] = [str(p) for p in fit["fresh"]]
    fj = json.loads((d / f"fit/fit{Q}.json").read_text())
    ev["fit"] = {k: fj[k] for k in FIT_KEYS}
    ev["fit_crt_primes"] = fj["crt_primes"]
    ev["fixture_sha256"] = sha((d / f"out/top{Q}-coefficients.json.gz").read_bytes())
    ev["physical"] = json.loads((d / f"out/top{Q}.json").read_text())
    return ev, fit


# ------------------------------------------------------------------------------------------------ comparison
def leaf_diffs(a, b, path=""):
    """Every differing leaf (signed strings, numbers, keys) between two JSON values."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: key only in {'replay' if k in b else 'original'}")
            else:
                out += leaf_diffs(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [x for i, (p, q) in enumerate(zip(a, b)) for x in leaf_diffs(p, q, f"{path}[{i}]")]
    return [] if (type(a) is type(b) and a == b) else [f"{path}: {json.dumps(a)[:60]} != {json.dumps(b)[:60]}"]


def compare(orig, rep, Q, canon, convention_sha):
    """Strict comparison with explicitly authorized metadata.  Returns (report, failures)."""
    fail = []
    auth = AUTHORIZED[Q]
    r = {"target": Q}
    # plans
    pd = {pl: leaf_diffs(orig["plans"][pl], rep["plans"].get(pl)) for pl in orig["plans"]}
    if set(orig["plans"]) != set(rep["plans"]):
        fail.append(f"plan set {sorted(orig['plans'])} != {sorted(rep['plans'])}")
    for pl, d in pd.items():
        fail += [f"plan {pl}{x}" for x in d]
    r["plans_equal"] = {pl: not d for pl, d in pd.items()}
    # every rational function
    fo, fr = orig["functions"], rep["functions"]
    diff_fn = sorted(k for k in set(fo) | set(fr) if fo.get(k) != fr.get(k))
    fail += [f"rational function {k} differs or is missing" for k in diff_fn]
    r["rational_functions"] = {"original": len(fo), "replay": len(fr), "identical": len(fo) - len(diff_fn),
                               "set_sha256": sha(json.dumps(sorted(fo.items())).encode()),
                               "differing": diff_fn}
    if orig["fresh_primes"] != rep["fresh_primes"]:
        fail.append("fresh primes differ")
    fd = leaf_diffs(orig["fit"], rep["fit"])
    fail += [f"fit receipt{x}" for x in fd]
    r["fit_receipt_equal"] = not fd
    r["crt_primes"] = {"original": orig["fit_crt_primes"], "replay": rep["fit_crt_primes"],
                       "note": "stopping granularity depends on NPROC; reported, the functions must be identical"}
    # fixture bytes
    if orig["fixture_sha256"] != rep["fixture_sha256"]:
        fail.append("coefficient fixture bytes differ")
    r["fixture_sha256"] = [orig["fixture_sha256"], rep["fixture_sha256"]]
    # physical JSON
    a, b = orig["physical"], rep["physical"]
    for side, x in (("original", a), ("replay", b)):
        if set(x) != META_KEYS:
            fail.append(f"physical JSON keys of the {side}: {sorted(x)} (expected {sorted(META_KEYS)})")
    cd = leaf_diffs(a.get("columns"), b.get("columns"))
    fail += [f"physical columns{x}" for x in cd]
    r["signed_column_fields_differing"] = len(cd)
    r["signed_column_fields_compared"] = count_leaves(a.get("columns"))
    ba, bb = a.get("basis_rows", {}), b.get("basis_rows", {})
    for side, rows in (("original", ba), ("replay", bb)):
        for k, t in rows.items():
            if k not in canon or norm_row(t) != canon[k]:
                fail.append(f"basis_rows[{k}] of the {side} is not the canonical paper basis row")
    if sorted(ba) != ORIGINAL_BASIS_ROWS[Q]:
        fail.append(f"original basis rows {sorted(ba)} != the frozen record {ORIGINAL_BASIS_ROWS[Q]}")
    if sorted(bb) != PINNED_BASIS_ROWS:
        fail.append(f"replay basis rows {sorted(bb)} != those of the pinned contractL.py {PINNED_BASIS_ROWS}")
    for k in ba:
        if bb.get(k) != ba[k]:
            fail.append(f"basis_rows[{k}] differs between original and replay")
    extra = sorted(set(bb) - set(ba))
    if extra != auth["basis_rows_extra"]:
        fail.append(f"replay basis rows beyond the original {extra} are not the authorized {auth['basis_rows_extra']}")
    ca, cb = a.get("convention"), b.get("convention")
    if not isinstance(ca, str) or not isinstance(cb, str):
        fail.append("convention is not a string")
        conv = "invalid"
    elif ca == cb:
        conv = "identical"
    elif "convention_insert" in auth and ca.count(auth["convention_insert_after"]) == 1:
        i = ca.index(auth["convention_insert_after"]) + len(auth["convention_insert_after"])
        conv = "authorized insertion" if cb == ca[:i] + auth["convention_insert"] + ca[i:] else "unauthorized"
        if conv != "authorized insertion":
            fail.append("convention differs beyond the authorized insertion")
    else:
        conv = "unauthorized"
        fail.append("convention differs and no insertion is authorized for this target")
    if isinstance(cb, str) and sha(cb.encode()) != convention_sha:
        fail.append("replay convention is not the pinned contractL.py convention")
    r["metadata"] = {"keys": sorted(META_KEYS), "basis_rows_original": sorted(ba), "basis_rows_replay": sorted(bb),
                     "authorized_extra_rows": auth["basis_rows_extra"], "convention": conv,
                     "rows_equal_canonical_paper_basis": not any("canonical" in x for x in fail)}
    r["historical_strict_same_json_exit"] = 0 if a == b else 1
    r["passed"] = not fail
    r["failures"] = fail
    return r, fail


def count_leaves(x):
    if isinstance(x, dict):
        return sum(count_leaves(v) for v in x.values())
    if isinstance(x, list):
        return sum(count_leaves(v) for v in x)
    return 1


# ------------------------------------------------------------------------------------------------ mutations
def _first_leaf_path(cols):
    q, cls = next(iter(cols)), "all"
    return cols[q][cls]["total"]["born_GeV_minus2_s4"]


def mutations(Q, canon):
    """(name, function(orig, rep) -> None) that must each be detected."""
    x, y = ROWS[Q]

    def basis(row, old, new, both=False):
        def f(o, r):
            for side in ((o, r) if both else (r,)):
                t = side["physical"]["basis_rows"][row]
                assert old in t, (row, old)
                side["physical"]["basis_rows"][row] = t.replace(old, new, 1)
        return f

    def numeric(kind):
        def f(o, r):
            s = _first_leaf_path(r["physical"]["columns"])
            v = s["0"]
            s["0"] = (v[1:] if v.startswith("-") else "-" + v) if kind == "sign" else v[:-1] + ("1" if v[-1] != "1" else "2")
        return f

    def conv(edit):
        def f(o, r):
            r["physical"]["convention"] = edit(r["physical"]["convention"])
        return f

    def fn(o, r):
        k = sorted(r["functions"])[0]
        r["functions"][k] = sha(b"forged")

    def fn_drop(o, r):
        r["functions"].pop(sorted(r["functions"])[-1])

    def fixture(o, r):
        r["fixture_sha256"] = sha(b"other bytes")

    def prime(o, r):
        r["fresh_primes"][0] = str(int(r["fresh_primes"][0]) + 2)

    def plan(o, r):
        r["plans"][f"plan{Q}"]["pruned_equations"] += 1

    def extra_key(o, r):
        r["physical"]["note"] = "replayed"

    def extra_row(o, r):
        r["physical"]["basis_rows"]["27"] = canon["27"] + ","      # canonical text, but not authorized

    def wrong_row(o, r):
        if Q == "212":
            r["physical"]["basis_rows"]["25"] = r["physical"]["basis_rows"]["18"]
        else:
            r["physical"]["basis_rows"]["25"] = r["physical"]["basis_rows"]["26"]

    def drop_row(o, r):
        r["physical"]["basis_rows"].pop(x)

    def stale_228(o, r):
        o["physical"]["convention"] = o["physical"]["convention"].replace(
            AUTHORIZED["212"]["convention_insert"], "", 1)

    m = [("basis coefficient sign (1 - 2*ep) -> (1 + 2*ep) in the replay", basis(y, "(1 - 2*ep)", "(1 + 2*ep)")),
         ("basis coefficient sign, forged consistently on both sides", basis(y, "(1 - 2*ep)", "(1 + 2*ep)", both=True)),
         ("basis normalization ep^3 -> ep^2", basis(x, "ep^3", "ep^2")),
         ("basis root sqrt swapped", basis(x, "sqrtG5" if Q == "212" else "sqrtG2", "sqrtG2" if Q == "212" else "sqrtG5")),
         ("wrong row under an authorized label", wrong_row),
         ("unauthorized extra canonical row 27", extra_row),
         ("dropped target row", drop_row),
         ("numeric field sign flip", numeric("sign")),
         ("numeric field last digit", numeric("digit")),
         ("forged convention text", conv(lambda c: c.replace("principal physical roots", "principal roots"))),
         ("forged extra metadata key", extra_key),
         ("one rational function changed (outside metadata)", fn),
         ("one rational function dropped (outside metadata)", fn_drop),
         ("fixture bytes changed (outside metadata)", fixture),
         ("fresh prime changed (outside metadata)", prime),
         ("plan field changed (outside metadata)", plan)]
    if Q == "228":
        m.append(("212-style stale convention on 228 (not authorized)", stale_228))
    return m


def run_mutations(orig, rep, Q, canon, convention_sha):
    out = {}
    for name, f in mutations(Q, canon):
        o, r = copy.deepcopy(orig), copy.deepcopy(rep)
        f(o, r)
        rep_, fails = compare(o, r, Q, canon, convention_sha)
        out[name] = {"detected": bool(fails), "first_failure": fails[0] if fails else None}
        if not fails:
            raise ReplayCheckError(f"target {Q}: mutation '{name}' was not detected")
    return out


# ------------------------------------------------------------------------------------------------ modes
def run_evidence(path):
    ev = json.loads(gzip.decompress(Path(path).read_bytes()))
    canon = ev["canonical_basis_rows"]
    check_canon(canon, ev["canonical_basis_sha256"])
    res = {"mode": "portable (tracked evidence)", "targets": {}}
    for Q in TARGETS:
        rep, fails = compare(ev["targets"][Q]["original"], ev["targets"][Q]["replay"], Q, canon, ev["convention_sha256"])
        if fails:
            raise ReplayCheckError(f"target {Q}: " + "; ".join(fails[:5]))
        rep["mutations"] = run_mutations(ev["targets"][Q]["original"], ev["targets"][Q]["replay"], Q, canon,
                                         ev["convention_sha256"])
        res["targets"][Q] = rep
    res["exit"] = 0
    return res


def check_canon(canon, digest):
    if sha(json.dumps(canon, sort_keys=True).encode()) != digest:
        raise ReplayCheckError("canonical basis rows in the evidence do not match their digest")


def run_campaign(camp, out, evidence_out):
    camp = Path(camp).resolve()
    basis_bytes = (camp / BASIS).read_bytes()
    canon_all = canonical_rows(basis_bytes.decode())
    canon = {k: canon_all[k] for k in map(str, range(17, 29))}     # the four-line neighbourhood, rows 17-28
    src = (camp / PRODUCER / "contractL.py").read_bytes()
    if sha(src) != CONTRACTL_SHA:
        raise ReplayCheckError("contractL.py is not the provenance-pinned version")
    import ast
    conv = ast.get_docstring(ast.parse(src.decode()), clean=False).split("Usage")[0].strip()
    conv_sha = sha(conv.encode())
    doc = {"schema": "ttH-common247-four-line-replay-check-v1",
           "stage": "corrected final checking stage of replay.sh (replaces the strict same_json of out/topQ.json)",
           "basis": {"path": f"checks/{BASIS}", "sha256": sha(basis_bytes)},
           "contractL_py_sha256": CONTRACTL_SHA, "convention_sha256": conv_sha, "targets": {}}
    evd = {"schema": "ttH-common247-four-line-replay-evidence-v1",
           "note": ("Digests of every reconstructed rational function, fixture SHA-256, fit/plan receipt fields and the "
                    "full physical JSONs of the frozen originals and the retained cold replays; consumed by "
                    "replay_check.py --evidence"),
           "canonical_basis_rows": canon, "canonical_basis_sha256": sha(json.dumps(canon, sort_keys=True).encode()),
           "convention_sha256": conv_sha, "targets": {}}
    for Q in TARGETS:
        od, rd = camp / PRODUCER, camp / REPLAY / f"replay{Q}-np4"
        eo, fo = evidence(od, Q, od)
        er, fr = evidence(rd, Q, od)
        rep, fails = compare(eo, er, Q, canon, conv_sha)
        # exact (not digest) comparison of every rational function and of the plan pickles
        exact = fo["rec"] == fr["rec"]
        if not exact:
            fails.append("rational functions differ in the exact comparison")
        plan_pkl = {}
        for pl in eo["plans"]:
            pa, pb = pickle.load(open(od / f"plans/{pl}.pkl", "rb")), pickle.load(open(rd / f"plans/{pl}.pkl", "rb"))
            plan_pkl[pl] = all(pa[k] == pb[k] for k in pa if k != "info") and set(pa) == set(pb)
            if not plan_pkl[pl]:
                fails.append(f"plan pickle {pl} differs logically")
        cmp_bytes = (od / f"out/top{Q}-coefficients.json.gz").read_bytes() == (rd / f"out/top{Q}-coefficients.json.gz").read_bytes()
        if not cmp_bytes:
            fails.append("fixture cmp failed")
        rep["rational_functions"]["exact_fraction_comparison_equal"] = exact
        rep["plan_pickles_logically_equal"] = plan_pkl
        rep["fixture_cmp_equal"] = cmp_bytes
        # real-product mutations: a changed Fraction coefficient and a changed fixture byte
        k0 = sorted(fr["rec"], key=repr)[0]
        num, den = fr["rec"][k0]
        mutated = {**fr["rec"], k0: ([num[0] + 1] + list(num[1:]), den)}
        e_mut, _ = evidence(rd, Q, od, rec={**fr, "rec": mutated})
        _, f1 = compare(eo, e_mut, Q, canon, conv_sha)
        fx = bytearray((rd / f"out/top{Q}-coefficients.json.gz").read_bytes())
        fx[len(fx) // 2] ^= 1
        e_fx = {**er, "fixture_sha256": sha(bytes(fx))}
        _, f2 = compare(eo, e_fx, Q, canon, conv_sha)
        if not (f1 and f2):
            raise ReplayCheckError(f"target {Q}: real-product mutation not detected")
        rep["real_product_mutations"] = {"numerator coefficient + 1 in one replayed function": f1[0],
                                         "one flipped bit in the replayed fixture": f2[0]}
        rep["mutations"] = run_mutations(eo, er, Q, canon, conv_sha)
        rep["passed"] = not fails
        rep["failures"] = fails
        rep["paths"] = {"original": f"checks/{PRODUCER}", "replay": f"checks/{REPLAY}/replay{Q}-np4"}
        rc_file = camp / REPLAY.rsplit("/", 1)[0] / f"logs/replay{Q}np4.rc"
        rep["historical_replay_sh_rc"] = int(rc_file.read_text().strip())
        doc["targets"][Q] = rep
        evd["targets"][Q] = {"original": eo, "replay": er}
        if fails:
            raise ReplayCheckError(f"target {Q}: " + "; ".join(fails[:5]))
    doc["exit"] = 0
    Path(out).write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    Path(evidence_out).write_bytes(gzip.compress(json.dumps(evd, sort_keys=True, separators=(",", ":")).encode(), 9, mtime=0))
    return doc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--campaign", type=Path, help="untracked checks/ directory (full products)")
    g.add_argument("--evidence", type=Path, help="tracked replay-evidence.json.gz (portable)")
    ap.add_argument("--output", type=Path, default=HERE / "replay-check.json")
    ap.add_argument("--evidence-output", type=Path, default=HERE / "replay-evidence.json.gz")
    a = ap.parse_args(argv)
    if a.campaign:
        doc = run_campaign(a.campaign, a.output, a.evidence_output)
    else:
        doc = run_evidence(a.evidence)
    print(json.dumps({Q: {"passed": t["passed"], "rational_functions": t["rational_functions"]["identical"],
                          "historical_strict_same_json_exit": t["historical_strict_same_json_exit"],
                          "convention": t["metadata"]["convention"],
                          "mutations_detected": f"{sum(m['detected'] for m in t['mutations'].values())}/{len(t['mutations'])}"}
                      for Q, t in doc["targets"].items()} | {"exit": doc["exit"]}, indent=1))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ReplayCheckError as e:
        print(f"FAIL: {e}", file=sys.stderr)
        sys.exit(1)
