"""Verification of the package (standard library only).

  python3 -B verify.py                 quick: pins, manifest, stored verdicts, small exact self-checks
  python3 -B verify.py --warm          regenerate census/results/anchors from the stored exact forms (temp dir), byte-compare
  python3 -B verify.py --cold OUTDIR   clean replica in OUTDIR (only pinned public inputs + package sources, no generated
                                       data), full derivation from the native graphs, byte-compare every generated file
  python3 -B verify.py --self-test     adverse mutations (each must be detected) + exact integral/IBP tests
  ... --report PATH                    write the (timed) report out of tree; the package never stores timings

manifest.json pins every source, fixture and generated file of the package except itself (it is not
self-referential and is never written by verify.py).
"""
import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as Fr
from pathlib import Path

import common as K

SOURCES = ["README.md", "run.sh", "common.py", "exact.py", "integrals.py", "feynman.py", "census.py", "derive.py",
           "born.py", "analyse.py", "anchors.py", "verify.py",
           "fixtures/literature.json", "fixtures/reviewer-exact.json", "fixtures/producer-blocks.json"]
GENERATED = [("census.py", "census.json"), ("derive.py", "forms.json"), ("analyse.py", "results.json"), ("anchors.py", "anchors.json")]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def manifest_check():
    m = json.loads((K.HERE / "manifest.json").read_text())
    bad = [f for f, h in m["files"].items() if not (K.HERE / f).exists() or sha(K.HERE / f) != h]
    missing = [f for f in SOURCES + [g for _, g in GENERATED] if f not in m["files"]]
    return {"files": len(m["files"]), "mismatch": bad, "not_pinned": missing, "ok": not bad and not missing,
            "public_inputs_match_common_PINS": m.get("public_inputs") == K.PINS}


def write_manifest():
    files = {f: sha(K.HERE / f) for f in SOURCES + [g for _, g in GENERATED]}
    m = {"schema": "qqbar-light-gluon-polarization14-manifest/1",
         "note": "sha256 of every package file except manifest.json itself; public inputs are pinned in common.PINS (repeated here)",
         "files": files, "public_inputs": K.PINS}
    (K.HERE / "manifest.json").write_text(json.dumps(m, indent=1, sort_keys=True) + "\n")


# ------------------------------------------------------------------------------------------- quick
def quick():
    out = {"pins": all(r["ok"] for r in K.check_pins()), "manifest": manifest_check()}
    c = K.load_json(K.HERE / "census.json")
    f = K.load_json(K.HERE / "forms.json")
    r = K.load_json(K.HERE / "results.json")
    a = K.load_json(K.HERE / "anchors.json")
    out["census"] = c["current_self_energies"] == 14 and c["five_flavour_copy_count"] == 70 and \
        c["ledger_checks"]["duplicates"] == 0 and c["ledger_checks"]["missing_routes"] == 0
    out["forms_checks"] = all(f["checks"].values())
    out["identity_all14"] = r["identity_all14_eq_CF_projection_plus_new_CA_max_rel"] < 1e-15
    out["old_vs_new"] = r["old_vs_new"]["fields_outside_comparison_radius"] == 0 and r["old_vs_new"]["fields_compared"] == 768
    d = r["old_error_model_diagnostic"]
    out["old_model_reproduced"] = d["model"]["ratio_gt_1"] == 50 and d["model"]["blocks"] == 56 and \
        d["model"]["max"]["ratio"] == 9.013699436740785 and d["model"]["max"]["chart"] == "authors1tev|mu2=1|raw"
    out["observed_old_4_of_56_new_0"] = d["observed"]["old_ratio_gt_1"] == 4 and d["observed"]["new_ratio_gt_1"] == 0
    out["anchors"] = a["all_pass"]
    # small exact self-checks
    import exact as X
    import integrals as I
    g = I.G((1, 1, 1, 1, 1))
    ser = None
    for sig, r_ in g.items():
        s_ = X.rat_series(r_, 2) * X.gamma_signature_series({Fr(c): e for c, e in sig}, 6)
        ser = s_ if ser is None else ser + s_
    out["kite G(1,1,1,1,1) = 6 zeta3 + O(eps)"] = ser.coef(0) == X.ZPoly.sym("z3") * 6 and all(ser.coef(k).iszero() for k in (-2, -1))
    cs = X.constants(70)
    out["Decimal constants vs reference digits"] = all(abs(cs[k] - X.Decimal(v)) < X.Decimal("1e-60") for k, v in X.REFERENCE_DIGITS.items())
    ok = all(v if isinstance(v, bool) else v["ok"] for v in out.values())
    return ok, out


# ------------------------------------------------------------------------------------------- warm
def warm():
    import analyse
    import anchors
    import census
    tmp = Path(tempfile.mkdtemp(prefix="lgp14-warm-"))
    t = {}
    res = {}
    try:
        for mod, name in ((census, "census.json"), (analyse, "results.json"), (anchors, "anchors.json")):
            t0 = time.time()
            mod.main(str(tmp / name))
            t[name] = time.time() - t0
            res[name] = (tmp / name).read_bytes() == (K.HERE / name).read_bytes()
        # new event cost: one chart (archived, mu = mt, raw) from the stored exact forms, all subsets and fragments
        f, forms = analyse.load_forms()
        t0 = time.time()
        analyse.compute(forms, charts=[("authors1tev", "mu=mt", "raw")])
        t["new_event_one_chart_s"] = time.time() - t0
        # scale transformation: the same event at the other scale (only (mu^2)^{2 eps} changes)
        t0 = time.time()
        analyse.compute(forms, charts=[("authors1tev", "mu2=1", "raw")])
        t["scale_transformation_one_chart_s"] = time.time() - t0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return all(res.values()), {"byte_identical": res, "seconds": t}


# ------------------------------------------------------------------------------------------- cold
def cold(outdir):
    outdir = Path(outdir).resolve()
    if K.HERE in outdir.parents or outdir == K.HERE:
        raise SystemExit("cold replay directory must be outside the package")
    outdir.mkdir(parents=True, exist_ok=True)
    rep = outdir / "repo"
    try:
        rep.mkdir()
    except FileExistsError:
        rep = Path(tempfile.mkdtemp(prefix="repo-", dir=outdir))
    for rel in K.PINS:
        dst = rep / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(K.ROOT / rel, dst)
    pkg = rep / K.HERE.relative_to(K.ROOT)
    for f in SOURCES:
        dst = pkg / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(K.HERE / f, dst)
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"), "PYTHONDONTWRITEBYTECODE": "1", "LC_ALL": "C"}
    t = {}
    res = {}
    for script, name in GENERATED:
        t0 = time.time()
        p = subprocess.run([sys.executable, "-E", "-s", "-B", script], cwd=pkg, env=env, capture_output=True, text=True)
        t[name] = time.time() - t0
        if p.returncode:
            return False, {"failed": script, "stderr": p.stderr[-3000:]}
        res[name] = (pkg / name).read_bytes() == (K.HERE / name).read_bytes()
    # with the release manifest copied in, the replica's own quick verification must pass on what it produced
    shutil.copy2(K.HERE / "manifest.json", pkg / "manifest.json")
    p = subprocess.run([sys.executable, "-E", "-s", "-B", "verify.py"], cwd=pkg, env=env, capture_output=True, text=True)
    res["replica quick verify (manifest + verdicts)"] = p.returncode == 0
    return all(res.values()), {"replica": str(pkg), "byte_identical": res, "seconds": t,
                               "python": sys.version.split()[0]}


# ------------------------------------------------------------------------------------------- self-test
def detected(block, stored):
    """True if a mutated block leaves the stored radius (or creates a nonzero at a proven zero)"""
    for comp in ("re", "im"):
        for v, s, r, z in zip(block["two_" + comp], stored["two_" + comp], stored["radius_" + comp], stored["exact_zero_" + comp]):
            if z and v != 0:
                return True
            if abs(v - s) > r:
                return True
    return False


def self_test():
    import analyse as A
    import anchors as AN
    import derive as DV
    import feynman as F
    from exact import RatE
    t0 = time.time()
    f, forms = A.load_forms()
    stored = K.load_json(K.HERE / "results.json")["charts"]
    fo = K.load_json(K.HERE / "forms.json")
    ctx = A.Ctx()

    def block(forms_, subset, chart, members=None, mt=None, mu2=None, born=None, **kw):
        e, sc, m = chart.split("|")
        b, s, mu2_ = A.chart_inputs(e, sc, mt_override=mt)
        if born is not None:
            b = born
        if mu2 is not None:
            mu2_ = mu2
        sk = {}
        for x in (members or A.SUBSETS[subset]):
            sk = A.add_sideK(sk, A.member_K(forms_, x, m))
        return A.block_json(A.evaluate_member_set(sk, b, s, mu2_, m, ctx, **kw))

    def st(subset, chart):
        return stored[chart]["subsets"][subset]

    ALL, CF6, NCA = "all14_full_colour", "published_CF_projection_of_six", "new_CA_TF_total (residual + triangles + dressed)"
    ch = "archived|mu=mt|raw"
    T = {}
    # positive controls
    T["control: exact recomputation equals stored"] = not detected(block(forms, ALL, ch), st(ALL, ch))
    import born as BN
    old = K.load_json(K.HERE / "fixtures/producer-blocks.json")["shared_upstream"]
    shared = {e: [Fr(v[k][0]) for k in (0, 1)] for e, v in ((e, old[e]["born_overlap_binary64"]) for e in old)}
    T["control: shared binary64 Born (real parts) stays inside the radius"] = not detected(
        block(forms, ALL, ch, born=shared["archived"]), st(ALL, ch))
    # mutations (each must be detected)
    M = {}
    f1 = copy.deepcopy(forms)
    for g in f1.values():
        g["K"]["raw"].pop(1, None)
    M["dropped order (eps^1 of K lost)"] = detected(block(f1, ALL, ch), st(ALL, ch))
    a = block(forms, ALL, ch)
    b = block(forms, CF6, ch)
    dbl = {k: (a[k] if not k.startswith("two_") or k.endswith("digits") else [x + y for x, y in zip(a[k], b[k])]) for k in a}
    M["double counting: all14 + public C_F six"] = detected(dbl, st(ALL, ch))
    M["double counting: full D093/D101 in the new C_A set"] = detected(
        block(forms, NCA, ch, members=[x.replace("D093:CA_TF", "D093:full").replace("D101:CA_TF", "D101:full") for x in A.SUBSETS[NCA]]),
        st(NCA, ch))
    f2 = copy.deepcopy(forms)
    f2["D031"]["w"]["CA_TF"] *= -1
    f2["D031"]["w"]["full"] *= -1
    M["colour: one triangle orientation conjugated"] = detected(block(f2, "light_triangles_4", ch), st("light_triangles_4", ch))
    f3 = copy.deepcopy(forms)
    f3["D014"]["w"]["CA_TF"] /= 2
    f3["D014"]["w"]["full"] /= 2
    M["symmetry factor 1/2 on D014 (AutG 2)"] = detected(block(f3, "dressed_gluon_loops_2", ch), st("dressed_gluon_loops_2", ch))
    M["missing fragment (-C_A T_F/2 of D101)"] = detected(
        block(forms, NCA, ch, members=[x for x in A.SUBSETS[NCA] if x != "D101:CA_TF"]), st(NCA, ch))
    M["measure: raw instead of exp"] = detected(block(forms, ALL, "archived|mu=mt|raw"), st(ALL, "archived|mu=mt|exp"))
    M["measure: e^{gE eps} applied once instead of per loop"] = detected(
        block(forms, ALL, "archived|mu=mt|exp", gE_power=1), st(ALL, "archived|mu=mt|exp"))
    M["measure: e^{-2 gE eps}"] = detected(block(forms, ALL, "archived|mu=mt|exp", gE_power=-2), st(ALL, "archived|mu=mt|exp"))
    M["sheet: (-s + i0) instead of (-s - i0)"] = detected(block(forms, ALL, ch, sheet=-1), st(ALL, ch))
    e = BN.load_event("archived")
    M["scale: mu^2 = m_t instead of m_t^2"] = detected(block(forms, ALL, ch, mu2=Fr(e["mt_GeV"])), st(ALL, ch))
    M["scale: mu^2 = 1 at the mu = m_t chart"] = detected(block(forms, ALL, ch, mu2=Fr(1)), st(ALL, ch))
    M["wrong m_t: 173.3 at the 1 TeV event"] = detected(block(forms, ALL, "authors1tev|mu=mt|raw", mt=173.3),
                                                       st(ALL, "authors1tev|mu=mt|raw"))
    # exact-level mutations
    tot, L = {}, {}
    side = "H next to t"
    for n, g in fo["graphs"].items():
        if g["born_diagram"] != side:
            continue
        y = Fr(g["phase_times_colour"]["y_CA_TF"])
        if y == 0:
            continue
        if n == "D031":
            y = -y
        cU = AN.rj(g["K_L"]["alpha^0"]["c_U"]) * RatE.const(y)
        L[n] = cU
    s_ = RatE(())
    for v in L.values():
        s_ = s_ + v
    M["colour conjugation breaks exact sum Pi_L = 0 (C_A set)"] = not s_.iszero()
    A1 = K.load_json(K.ONE)
    R = {r["name"]: r for r in A1["routes"]}
    g = F.Graph(R["D014"])
    Pg = F.reduce_scal(g.projection("g"), g._props)
    T0 = DV.ff_equal({k: (v[0] / RatE((Fr(3), Fr(-2))), v[1] / RatE((Fr(3), Fr(-2)))) for k, v in Pg.items()}, F.form_factors(g)[0])
    M["projection: g^{mu nu}/(D-1) instead of the transverse projector (D014)"] = not T0
    # literature convention: reading gluonB's xi as alpha (instead of xi_cov = 1 - alpha) must fail
    lit = K.load_json(K.HERE / "fixtures/literature.json")["RUVV_gluonB_nf_terms"]["a2"]
    totals = AN.forms_totals()[1]
    cP, cU = totals[("CA_TF", 1)]
    ours = DV.gscheme(cP, cU)
    wrong = (DV.rat_of(lit["xi*tf*nf*ca"]), DV.rat_of(lit["xi*tf*nf*ca*G10"]))
    M["gauge convention: RUVV xi read as alpha (alpha^1 of the C_A set)"] = not (ours[0] == -wrong[0] and ours[1] == -wrong[1])
    cP, cU = totals[("CF_TF", 0)]
    ours = DV.gscheme(cP, cU)
    M["sign: Pi = +gluonB (C_F set)"] = not (ours[0] == DV.rat_of(lit["tf*nf*cf"]) and ours[1] == DV.rat_of(lit["tf*nf*cf*G10"]))
    rn = AN.renormalisation(totals)
    M["gauge-parameter running omitted in the renormalisation check"] = rn["checks"]["negative control: omitting gauge-parameter running breaks locality or the finite part"]
    F5 = K.load_json(K.FIVE)
    r5 = [r for r in F5["routes"] if r["name"] == "D014"][0]
    c = K.load_json(K.HERE / "census.json")
    M["same D-label across inventories (five-flavour 'D014' is not a copy of one-flavour D014)"] = \
        r5["id"] != R["D014"]["id"] and r5["id"] not in {x["id"] for x in c["five_flavour_copies"]["D014"]}
    # integral tests
    import integrals as I
    import exact as X
    t1 = time.time()
    nid = 0
    bad = 0
    for a in __import__("itertools").product(range(-1, 3), repeat=5):
        for x in ("k", "l"):
            for v in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
                try:
                    r = I.ibp_residual(a, x, v)
                except I.Pole:
                    continue
                nid += 1
                bad += bool(r)
    T["IBP identities over Q(eps) (seeds -1..2, d/dk, d/dl . k, l, q): all exactly zero"] = bad == 0 and nid > 6000
    ok = all(T.values()) and all(M.values())
    return ok, {"controls": T, "mutations_detected": M, "ibp_identities": nid, "ibp_seconds": time.time() - t1,
                "seconds": time.time() - t0}


def main(argv):
    report = None
    if "--report" in argv:
        i = argv.index("--report")
        report = Path(argv[i + 1]).resolve()
        if K.HERE in report.parents:
            raise SystemExit("report must be written outside the package")
        argv = argv[:i] + argv[i + 2:]
    if "--write-manifest" in argv:
        write_manifest()
        print("manifest written")
        return 0
    t0 = time.time()
    out = {"schema": "qqbar-light-gluon-polarization14-verify-report/1", "mode": " ".join(argv) or "quick"}
    ok, out["quick"] = quick()
    if "--warm" in argv:
        w, out["warm"] = warm()
        ok &= w
    if "--cold" in argv:
        c, out["cold"] = cold(argv[argv.index("--cold") + 1])
        ok &= c
    if "--self-test" in argv:
        s, out["self_test"] = self_test()
        ok &= s
    out["all_ok"] = ok
    out["seconds"] = time.time() - t0
    if report:
        report.write_text(json.dumps(out, indent=1, default=str) + "\n")
    print(json.dumps(out, indent=1, default=str)[:6000])
    print("ALL OK" if ok else "FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
