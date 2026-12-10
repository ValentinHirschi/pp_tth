"""Rerun every check of this package from the package alone.

    python3 -B verify.py                 # all checks; exit status 0 only if every check passes
    python3 -B verify.py --write         # also rewrite results.json (otherwise it is compared, see below)

Requires Python >= 3.9.  numpy is optional: it is used only by C1 (explicit generators) and by the numerical check of
identity (*).  Without numpy those two are skipped with a message, every exact check (integrity, S1, S2, C2, C3,
controls, substitution test) still runs, and results.json is compared with the C1 entries left out.  About two
minutes on one core with numpy.

What is checked
  0. integrity: SHA-256 of every file listed in provenance.json; per-route SHA-256 in graphs.json/controls.json;
     graphs.json and controls.json are exactly what build.py produces from selection.json + the fixture.
  1. scaleless class (4 graphs): S1 Newton polytope of U + F is not full-dimensional and the scaling vector
     works (scaleless_newton.py); S2 all loop lines massless without external momentum (dilatation argument,
     numerator included) and the loop-by-loop integration ends in a massless tadpole (scaleless_loopwise.py).
  2. colour class (20 graphs): for every four-gluon colour structure, C1 Born projection alpha = 0 with explicit
     generators at N = 2, 3, 4 (colour_generators.py); C2 alpha(N) is the zero Laurent polynomial
     (colour_traces.py); C3 the crossed sub-vertex identity applies (describe.py).  The colour-singlet
     component beta(N) is reported: it is what remains of the graph's colour.
  3. controls (10 graphs): the same checks must report NON-zero, each for its stated reason (controls.json,
     'expected_failure'): the 8 producer controls are not scaleless with a non-vanishing scalar integral where it
     can be integrated, or have alpha != 0 in C1 and C2 for every four-gluon structure, C3 not applicable; the
     reviewer's D387 is not scaleless because its loop lines are massive (top-quark bubble; S1 full-dimensional),
     and the reviewer's D378 has alpha = 0 in one four-gluon structure only (C1 and C2 agree per structure).
  4. cross-consistency: C1 at N = 2, 3, 4 equals C2 evaluated at the same N for every graph and colour structure.
  4b. identity (*) used by C3 is checked with explicit generators at N = 2, 3, 4.
  5. substitution test: the list check is rerun with each member replaced in turn by each control of its class;
     every such corrupted list must FAIL (4 x 4 + 20 x 6 = 136 lists).  These lists carry the information of the 10
     control checks applied to every list slot; they are not 136 independent tests.
  results.json: the deterministic part of the output must equal the shipped results.json.
"""
import hashlib
import itertools
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import build  # noqa: E402
try:
    import numpy  # noqa: E402,F401
    import colour_generators as C1  # noqa: E402
    HAVE_NUMPY = True
except ImportError:          # numpy not installed: C1 and the numerical identity check are skipped
    C1 = None
    HAVE_NUMPY = False
import colour_traces as C2  # noqa: E402
import describe as C3  # noqa: E402
import scaleless_loopwise as S2  # noqa: E402
import scaleless_newton as S1  # noqa: E402
from routes import load_routes  # noqa: E402

NS = (2, 3, 4)
TOL = 1e-11
FAILS = []


def check(cond, what):
    if not cond:
        FAILS.append(what)
    return bool(cond)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def cplx(z):
    return [round(z.real, 10) + 0.0, round(z.imag, 10) + 0.0]


# ------------------------------------------------------------------ per-graph analyses
def scale_analysis(route):
    a = S1.analyse(route)
    b = S2.analyse(route)
    nested = b["nested"]["0.1"]
    return {
        "S1_newton": a,
        "S2_vacuum": b["vacuum"],
        "S2_nested": {k: ({kk: (round(vv, 9) if isinstance(vv, float) else vv) for kk, vv in v.items()})
                      for k, v in b["nested"].items()},
        "S1_scaleless": a["scaleless"] and bool(a["scaling_vector_check"]) and
                        a["scaling_vector_check"]["G(lam^w x) == lam^c G(x)"],
        "S2_scaleless": b["vacuum"]["all_massless_without_external_momentum"] and
                        all(v["verdict"].startswith("zero") for v in b["nested"].values()),
        "S2_nonzero_scalar": all(v["verdict"].startswith("non-zero") and abs(v["G_product"]) > 1e-6
                                 for v in b["nested"].values()),
        "S2_not_vacuum": not b["vacuum"]["all_massless_without_external_momentum"],
        "_verdict": nested["verdict"],
    }


def colour_analysis(route):
    nq = C2.quartic_count(route)
    out = []
    for ch in itertools.product(range(3), repeat=nq):
        alpha, beta = C2.projections(route, ch)
        num = {} if HAVE_NUMPY else None
        consistent = True if HAVE_NUMPY else None
        for N in (NS if HAVE_NUMPY else ()):
            a1, b1, res = C1.projections(route, N, ch)
            num[str(N)] = {"alpha": cplx(a1), "beta": cplx(b1), "in_two_dim_invariant_space": res < 1e-9}
            consistent &= abs(a1 - alpha.at(N)) < 1e-9 * max(1, abs(a1)) and \
                abs(b1 - beta.at(N)) < 1e-9 * max(1, abs(b1)) and res < 1e-9
        out.append({"four_gluon_structure": list(ch), "C2_alpha_N": alpha.to_json(), "C2_beta_N": beta.to_json(),
                    "C2_alpha_zero": alpha.is_zero(), "C2_beta_zero": beta.is_zero(),
                    "C1": num,
                    "C1_alpha_zero_all_N": (all(max(map(abs, num[str(N)]["alpha"])) < TOL for N in NS)
                                            if HAVE_NUMPY else None),
                    "C1_C2_consistent": bool(consistent) if HAVE_NUMPY else None})
    cs = C3.crossed_substructure(route)
    applicable = [x for x in cs if not x["consequence"].startswith("other")]
    return {"structures": out, "C3_crossed": cs, "C3_applies": bool(applicable),
            "alpha_zero": all(s["C2_alpha_zero"] and s["C1_alpha_zero_all_N"] is not False for s in out),
            "alpha_nonzero": all(not s["C2_alpha_zero"] and not s["C1_alpha_zero_all_N"] for s in out),
            "alpha_zero_per_structure": [s["C2_alpha_zero"] for s in out],
            "full_tensor_zero": all(s["C2_alpha_zero"] and s["C2_beta_zero"] for s in out),
            "consistent": all(s["C1_C2_consistent"] for s in out) if HAVE_NUMPY else None}


def without_c1(obj):
    """results.json with the numpy-only entries removed (for the comparison when numpy is not installed)"""
    if isinstance(obj, dict):
        return {k: without_c1(v) for k, v in obj.items()
                if not k.startswith("C1") and k not in ("identity_star_holds_N234", "consistent")}
    if isinstance(obj, list):
        return [without_c1(v) for v in obj]
    return obj


# ------------------------------------------------------------------ list check (used by the substitution test)
def member_passes(cls, res):
    if cls == "scaleless":
        return res["scale"]["S1_scaleless"] and res["scale"]["S2_scaleless"]
    return res["colour"]["alpha_zero"] and res["colour"]["C3_applies"]


def list_passes(entries, results):
    return all(member_passes(e["class"], results[e["id"]]) for e in entries)


def main(write):
    # 0. integrity
    prov = json.load(open(HERE / "provenance.json"))
    for rel, h in prov["package_files_sha256"].items():
        check(sha(HERE / rel) == h, "sha256 mismatch: %s" % rel)
    g_built, c_built = build.build()
    check(build.dumps(g_built) == (HERE / "graphs.json").read_text(), "graphs.json is not what build.py produces")
    check(build.dumps(c_built) == (HERE / "controls.json").read_text(), "controls.json is not what build.py produces")
    _, routes = load_routes()
    graphs = json.load(open(HERE / "graphs.json"))["graphs"]
    controls = json.load(open(HERE / "controls.json"))["controls"]
    for e in graphs + controls:
        check(build.route_sha(routes[e["id"]]) == e["route_sha256"], "route sha256 mismatch %s" % e["name"])
    check(len(graphs) == 24 and len({e["id"] for e in graphs}) == 24, "the list must have 24 distinct graphs")
    check(sum(e["class"] == "scaleless" for e in graphs) == 4, "4 scaleless graphs expected")
    check(sum(e["class"] == "colour" for e in graphs) == 20, "20 colour graphs expected")
    check(not ({e["id"] for e in graphs} & {e["id"] for e in controls}), "a control is also in the list")

    # identity (*) behind C3, with explicit generators: f^{abc} T^b T^x T^c = -(i/4) delta^{ax} 1
    identity = {}
    if HAVE_NUMPY:
        import numpy as np
        for N in NS:
            T, f = C1.algebra(N)
            W = np.einsum("abc,bij,xjk,ckl->axil", f, T, T, T)
            target = -0.25j * np.einsum("ax,il->axil", np.eye(N * N - 1), np.eye(N))
            identity[str(N)] = float(np.abs(W - target).max()) < 1e-12
        check(all(identity.values()), "identity (*) fails numerically")
    else:
        print("numpy is not installed: C1 (explicit generators) and the numerical check of identity (*) are SKIPPED; "
              "the exact checks (S1, S2, C2, C3, controls, substitution test) run")

    # 1-4. analyses (every graph gets both kinds of analysis; only the relevant one is a claim)
    results = {}
    for e in graphs + controls:
        r = routes[e["id"]]
        results[e["id"]] = {"name": e["name"], "scale": scale_analysis(r), "colour": colour_analysis(r)}
        check(results[e["id"]]["colour"]["consistent"] is not False, "C1/C2 disagree for %s" % e["name"])
    summary = {"list": [], "controls": []}
    for e in graphs:
        res = results[e["id"]]
        if e["class"] == "scaleless":
            ok1 = check(res["scale"]["S1_scaleless"], "S1 fails for %s" % e["name"])
            ok2 = check(res["scale"]["S2_scaleless"], "S2 fails for %s" % e["name"])
            row = {"S1_newton_polytope_dimension": res["scale"]["S1_newton"]["polytope_dimension"],
                   "n_denominators": res["scale"]["S1_newton"]["n_denominators"],
                   "S1": ok1, "S2": ok2, "S2_verdict": res["scale"]["_verdict"],
                   "colour_alpha_per_structure_C2": [s["C2_alpha_N"] for s in res["colour"]["structures"]],
                   "note": "colour is not zero; the graph vanishes because its integral is scaleless"}
        else:
            ok1 = (check(all(s["C1_alpha_zero_all_N"] for s in res["colour"]["structures"]), "C1 fails for %s" % e["name"])
                   if HAVE_NUMPY else None)
            ok2 = check(all(s["C2_alpha_zero"] for s in res["colour"]["structures"]), "C2 fails for %s" % e["name"])
            ok3 = check(res["colour"]["C3_applies"], "C3 fails for %s" % e["name"])
            check(not res["scale"]["S1_scaleless"], "%s is also scaleless (unexpected)" % e["name"])
            row = {"C1_alpha_zero_N234": ok1, "C2_alpha_identically_zero": ok2, "C3_crossed_identity": ok3,
                   "C3_consequence": [x["consequence"].split(":")[0] for x in res["colour"]["C3_crossed"]
                                      if not x["consequence"].startswith("other")],
                   "singlet_component_beta_N": [s["C2_beta_N"] for s in res["colour"]["structures"]],
                   "full_colour_tensor_zero": res["colour"]["full_tensor_zero"],
                   "S1_newton_polytope_dimension": res["scale"]["S1_newton"]["polytope_dimension"],
                   "n_denominators": res["scale"]["S1_newton"]["n_denominators"]}
        summary["list"].append(dict({"id": e["id"], "name": e["name"], "class": e["class"]}, **row))
    for e in controls:
        res = results[e["id"]]
        expect = e.get("expected_failure", "default")
        if e["control_for"] == "scaleless":
            ok1 = check(not res["scale"]["S1_scaleless"] and
                        res["scale"]["S1_newton"]["polytope_dimension"] == res["scale"]["S1_newton"]["n_denominators"],
                        "control %s: S1 does not report a scale" % e["name"])
            if expect == "massive-loop-line":
                massive = sorted("e%d" % x["edge"] for x in routes[e["id"]]["edges"]
                                 if (x["coeff"][0] or x["coeff"][1]) and x["mass"] != "zero")
                ok2 = check(res["scale"]["S2_not_vacuum"] and bool(massive),
                            "control %s: S2 does not find a massive loop line" % e["name"])
            else:
                massive = None
                ok2 = check(res["scale"]["S2_not_vacuum"] and res["scale"]["S2_nonzero_scalar"],
                            "control %s: S2 does not report a non-zero scalar integral" % e["name"])
            row = {"expected_failure": expect, "S1_full_dimensional": ok1, "S2_nonzero": ok2,
                   "S2_massive_loop_lines": massive, "S2_verdict": res["scale"]["_verdict"],
                   "S2_G_product_eps_0.1": res["scale"]["S2_nested"]["0.1"].get("G_product"),
                   "S2_G_product_eps_0.3": res["scale"]["S2_nested"]["0.3"].get("G_product"),
                   "would_pass_as_member": member_passes("scaleless", res)}
        else:
            sts = res["colour"]["structures"]
            if expect == "some-structure-nonzero":
                # partial zero: C2 zero in some structures but not in all; C1 agrees structure by structure
                ok2 = check(any(not s["C2_alpha_zero"] for s in sts) and any(s["C2_alpha_zero"] for s in sts),
                            "control %s: C2 does not find a partial zero" % e["name"])
                ok1 = (check(all(s["C1_alpha_zero_all_N"] == s["C2_alpha_zero"] and
                                 (s["C2_alpha_zero"] or all(max(map(abs, s["C1"][str(N)]["alpha"])) > 1e-3 for N in NS))
                                 for s in sts), "control %s: C1 does not agree per structure" % e["name"])
                       if HAVE_NUMPY else None)
            else:
                ok1 = (check(all(not s["C1_alpha_zero_all_N"] and
                                 all(max(map(abs, s["C1"][str(N)]["alpha"])) > 1e-3 for N in NS)
                                 for s in sts), "control %s: C1 alpha zero" % e["name"]) if HAVE_NUMPY else None)
                ok2 = check(res["colour"]["alpha_nonzero"], "control %s: C2 alpha zero" % e["name"])
            ok3 = check(not res["colour"]["C3_applies"], "control %s: C3 applies" % e["name"])
            row = {"expected_failure": expect, "C1_alpha_nonzero_N234": ok1,
                   "C2_alpha_N": [s["C2_alpha_N"] for s in sts],
                   "C2_alpha_zero_per_structure": [s["C2_alpha_zero"] for s in sts],
                   "C1_alpha_N3": [s["C1"]["3"]["alpha"] for s in sts] if HAVE_NUMPY else None,
                   "C2_nonzero": ok2, "C3_not_applicable": ok3,
                   "C3_found_but_not_applicable": [x for x in res["colour"]["C3_crossed"]],
                   "would_pass_as_member": member_passes("colour", res)}
        check(not row["would_pass_as_member"], "control %s would pass as a member" % e["name"])
        summary["controls"].append(dict({"id": e["id"], "name": e["name"], "control_for": e["control_for"],
                                         "source": e.get("source", "producer")}, **row))

    # 5. substitution test
    check(list_passes(graphs, results), "the shipped list does not pass")
    subs = {"tried": 0, "failed_as_required": 0, "passed_wrongly": []}
    for i, e in enumerate(graphs):
        for c in controls:
            if c["control_for"] != e["class"]:
                continue
            corrupted = graphs[:i] + [dict(e, id=c["id"], name=c["name"])] + graphs[i + 1:]
            subs["tried"] += 1
            if list_passes(corrupted, results):
                subs["passed_wrongly"].append([e["name"], c["name"]])
            else:
                subs["failed_as_required"] += 1
    check(subs["tried"] > 0 and not subs["passed_wrongly"], "substitution test: a corrupted list passed")

    out = {"schema": "qqbar-exact-zero-graphs/results/1", "summary": summary, "substitution_test": subs,
           "identity_star_holds_N234": identity,
           "per_graph": results}
    text = json.dumps(out, indent=1, sort_keys=True) + "\n"
    if write:
        if not HAVE_NUMPY:
            print("--write needs numpy (results.json carries the C1 numbers)")
            return 1
        (HERE / "results.json").write_text(text)
    elif HAVE_NUMPY:
        check((HERE / "results.json").read_text() == text, "results.json differs from this run")
    else:
        shipped = without_c1(json.loads((HERE / "results.json").read_text()))
        check(shipped == without_c1(json.loads(text)), "results.json (C1 entries left out) differs from this run")

    n_ok = sum(1 for r in summary["list"] if (r.get("S1") and r.get("S2")) or
               (r.get("C1_alpha_zero_N234") is not False and r.get("C2_alpha_identically_zero") and
                r.get("C3_crossed_identity")))
    print("list: %d/24 graphs pass every check of their class" % n_ok)
    for r in summary["list"]:
        if r["class"] == "scaleless":
            print("  %-5s scaleless  S1 polytope dim %d < %d: %s   S2: %s" % (
                r["name"], r["S1_newton_polytope_dimension"], r["n_denominators"], r["S1"], r["S2_verdict"][:60]))
        else:
            print("  %-5s colour     C1(N=2,3,4)=0: %s  C2 alpha(N)=0: %s  C3: %s  full tensor zero: %s" % (
                r["name"], r["C1_alpha_zero_N234"], r["C2_alpha_identically_zero"], r["C3_consequence"],
                r["full_colour_tensor_zero"]))
    print("controls (must be NON-zero):")
    for r in summary["controls"]:
        if r["control_for"] == "scaleless":
            print("  %-5s scale present (S1): %s  S2 (%s): %s  G(eps=0.1)=%s  massive loop lines=%s" % (
                r["name"], r["S1_full_dimensional"], r["expected_failure"], r["S2_nonzero"], r["S2_G_product_eps_0.1"],
                r["S2_massive_loop_lines"]))
        else:
            print("  %-5s alpha(N) per four-gluon structure = %s  alpha(N=3, generators) = %s  C3 not applicable: %s"
                  "  [%s]" % (r["name"], r["C2_alpha_N"], r["C1_alpha_N3"], r["C3_not_applicable"], r["expected_failure"]))
    print("identity (*) f^{abc} T^b T^x T^c = -(i/4) delta^{ax} 1 at N = 2, 3, 4:", identity or "skipped (no numpy)")
    print("substitution test: %d corrupted lists (the %d control checks applied to every list slot), %d failed as "
          "required, %d passed wrongly" % (subs["tried"], len(controls), subs["failed_as_required"],
                                           len(subs["passed_wrongly"])))
    if FAILS:
        print("FAILED CHECKS (%d):" % len(FAILS))
        for f in FAILS:
            print("  -", f)
        return 1
    print("ALL CHECKS PASSED" if HAVE_NUMPY else "ALL EXACT CHECKS PASSED (C1 and the numerical identity check skipped: "
          "numpy not installed)")
    return 0


if __name__ == "__main__":
    sys.exit(main("--write" in sys.argv[1:]))
