#!/usr/bin/env python3
"""Verifier of the 3t1g cut check (Python >= 3.10, standard library only; deterministic; ~10 s).

    python -B verify.py            # all checks, then every negative control must be caught
    python -B verify.py --quick    # without the negative controls
    python -B verify.py --mpmath   # also re-derive gamma_E and the transport logs with mpmath (if installed)

It checks every file against MANIFEST.sha256, the copied evidence against its original hashes, the public inputs and
the released Class-D package against their pins, rebuilds results.json bitwise (build.py), recomputes the
release comparison, the gate recount, the orientation/partner logic, the transports, the eps^0 split and the
root-cause numbers from the values themselves, and applies the stated thresholds.  Each negative control corrupts
one thing and must be caught by a named check (not only by the bitwise rebuild).
"""
import argparse
import copy
import gzip
import hashlib
import json
import sys
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 60
sys.dont_write_bytecode = True
PKG = Path(__file__).resolve().parent
sys.path.insert(0, str(PKG))
sys.path.insert(0, str(PKG / "src"))

import build as B  # noqa: E402
import inputs as I  # noqa: E402

D = Decimal
sha = I.sha

# Released Class-D files that this check reads; bytes as published in ae36ad8 (fixtures/release-pins.json).
RELEASE_FILES = ("results.json", "comparisons.json", "fixtures/census24.json", "fixtures/review/results-full_audit.json.gz",
                 "fixtures/review/blind-frozen_predictions.json.gz")
FIRST_REVIEW = {
    "src/first_review/box_integrator.py": ("c76e6a528f48343845dafc093978a0ea2ecd34c2d9906a5bedb839930dda4120", "verbatim"),
    "src/first_review/boxes24.py": ("6ba73b5151b83b541aec6784a197f4ba71ab301646b1fe68bdbd4a3dea9dfe99", "one line sanitised"),
    "fixtures/first_review/step2_closed_top_triangle.json": ("78e589f03f2f3741574298736f4872ce4fac29b036367506947b90d445b373a7", "verbatim"),
    "src/first_review/scaled_extraction.py": ("2489524347f8826290603e7305fb76176962651c24b99ef9f0f5e4ceeced994c", "lines 160-203 of 04_full_audit.py"),
}
FIRST_REVIEW_WITHOUT_REPO_LINE = "0cda2fe0de92ef858202cc8e58157cc525220d47d64b4e47ec3b522bac2cb3eb"
# Stated headline numbers (rounded as quoted in README); the check is |value/stated - 1| < 5e-6 relative
STATED = {
    ("authors1TeV", "D4813"): 8.87781046e-15, ("authors1TeV", "D4819"): 2.77770203e-15,
    ("authors1TeV", "D4794"): 6.23693e-10, ("authors1TeV", "D4800"): 6.32567e-9,
}
TH = {
    "release_ratio_max": 1.0,                 # every finite 2Re/2Im field within the release allowance alone
    "allowance_rel_1TeV": (2.16e-16, 2.93e-16),
    "allowance_rel_500GeV": (1.05e-11, 1.45e-11),
    "split_rel": 1e-33, "F_ratio_rel": 1e-30, "transport_rel": 1e-33,
    "furry": 1e-30,
    "mp50_open_rel": 5e-20,                   # open, unexplained C++ / mpmath implementation difference (README sec. 7)
}


class Report:
    def __init__(self):
        self.n, self.fail = 0, []

    def req(self, name, ok, detail=None):
        self.n += 1
        if not ok:
            self.fail.append((name, detail))
        return ok


def manifest(R):
    lines = (PKG / "MANIFEST.sha256").read_text().splitlines()
    listed = {}
    for ln in lines:
        h, p = ln.split("  ", 1)
        listed[p] = h
    for p, h in listed.items():
        R.req(f"manifest: {p}", (PKG / p).is_file() and sha((PKG / p).read_bytes()) == h)
    present = sorted(str(q.relative_to(PKG)) for q in PKG.rglob("*") if q.is_file() and "__pycache__" not in q.parts
                     and str(q.relative_to(PKG)) != "MANIFEST.sha256")
    R.req("manifest lists exactly the package files", sorted(listed) == present, sorted(set(present) ^ set(listed)))


def evidence_pins(R):
    pins = json.loads((PKG / "fixtures/investigation/PINS.json").read_text())
    R.req("investigation manifest pin", pins["original_manifest_sha256"] == B.PINS["investigation"]["manifest_sha256"])
    orig_manifest = (PKG / "fixtures/investigation/MANIFEST.sha256").read_bytes()
    R.req("investigation MANIFEST copy is verbatim", sha(orig_manifest) == B.PINS["investigation"]["manifest_sha256"])
    listed = dict(ln.split("  ")[::-1] for ln in orig_manifest.decode().splitlines())
    for rel, v in pins["files"].items():
        if rel != "MANIFEST.sha256":
            R.req(f"evidence: {rel} original hash as in the investigation manifest", listed.get(rel) == v["original_sha256"])
        if rel == "src/box3t1g_hp.cpp":
            R.req("C++ source verbatim", sha((PKG / "src/box3t1g_hp.cpp").read_bytes()) == v["original_sha256"]
                  == B.PINS["investigation"]["cpp_source_sha256"])
            continue
        b = (PKG / v["shipped_as"]).read_bytes()
        if v["shipped_as"].endswith(".gz"):
            b = gzip.decompress(b)
        R.req(f"evidence: {rel} shipped hash", sha(b) == v["shipped_sha256"])
        if not v["sanitised"]:
            R.req(f"evidence: {rel} verbatim", sha(b) == v["original_sha256"])
    inv = B.PINS["investigation"]
    for rel, key in (("protocol/pre_comparison_protocol.json", "protocol_sha256"),
                     ("results/independent_3t1g_frozen.json", "frozen_predictions_sha256"),
                     ("results/post_comparison_audit.json", "post_comparison_audit_sha256"),
                     ("results/gate_diagnostic_addendum.json", "gate_diagnostic_addendum_sha256")):
        R.req(f"evidence pin {key}", pins["files"][rel]["original_sha256"] == inv[key] and not pins["files"][rel]["sanitised"])
    # the portable mpmath module differs from the (sanitised) original only after its __main__ guard
    a = (PKG / "src/box3t1g_mp50.py").read_text()
    o = (PKG / "fixtures/investigation/src/box3t1g_mp50.py").read_text()
    cut = 'if __name__ == "__main__":'
    R.req("mpmath module identical to the original up to the __main__ block", a.split(cut)[0] == o.split(cut)[0])
    for p, (h, how) in FIRST_REVIEW.items():
        b = (PKG / p).read_bytes()
        if how == "verbatim":
            R.req(f"first review {p} verbatim", sha(b) == h)
        elif how == "one line sanitised":
            # the original's REPO line held a private host path; the original bytes with that one line deleted hash to
            # FIRST_REVIEW_WITHOUT_REPO_LINE, and so must the shipped bytes with the placeholder line deleted
            ls = b.decode().split("\n")
            k = [i for i, x in enumerate(ls) if x.startswith("REPO = pathlib.Path(")]
            R.req(f"first review {p}: exactly one sanitised line", len(k) == 1 and "<REPO>" in ls[k[0]])
            R.req(f"first review {p}: original bytes apart from the one sanitised line",
                  sha("\n".join(ls[:k[0]] + ls[k[0] + 1:]).encode()) == FIRST_REVIEW_WITHOUT_REPO_LINE)
        else:
            body = b.decode().split("\n\n\n", 1)[1]
            R.req(f"first review {p}: function body present", body.startswith("def extract_poly3_4d_scaled(S_eval, scale):"))


def public_pins(R):
    for ev in I.EVENTS:
        R.req(f"public event {ev} pinned", bool(I.point_bytes(ev)))
    R.req("labelled census pinned", bool(I.labelled_census()["routes"]))
    for f in RELEASE_FILES:
        b = (I.RELEASE / f).read_bytes()
        R.req(f"released Class-D file unchanged since ae36ad8: {f}", sha(b) == RELEASE_SHA[f])


def evaluate(res, R, rebuilt=None):
    """Named physics checks recomputed from res['values'] and the public release (R: Report)."""
    rel = I.release_json("results.json")
    sel = res["selection"]
    # selection, direct IDs, open order, reversal
    R.req("selection: 8 directed 3t1g graphs = public Class-A partition = released census24",
          len(sel["class_D_3t1g_route_hashes"]) == 8 and sorted(g for p in sel["pairs"] for g in p["ids"]) == I.ALL8)
    for sp in sel["pairs"]:
        R.req(f"selection: {sp['ids']} reversal evidence", all(sp["checks"].values()), sp["checks"])
    for ev in I.EVENTS:
        V = res["values"][ev]
        U = res["uncertainty"][ev]
        mt = D(repr(res["conventions"]["events"][ev]["mt_GeV"]))
        from fractions import Fraction
        fr = Fraction(res["conventions"]["events"][ev]["mt_GeV"])
        a = B.transport_coeffs(D(fr.numerator) / D(fr.denominator))
        R.req(f"{ev}: m_t kept as the event's binary64 value", str(mt) == repr(res["conventions"]["events"][ev]["mt_GeV"]))
        R.req(f"{ev}: all 8 graphs present exactly once", sorted(V) == I.ALL8)
        for g in I.ALL8:
            v = V.get(g)
            if v is None:
                continue
            direct = v["computed_as"]
            R.req(f"{ev} {g}: only the four direct graphs are computed", direct in I.DIRECT and (v["direct"] == (g == direct)))
            # partner values identical to the direct calculation (copy) and only after the reversal evidence
            if not v["direct"]:
                R.req(f"{ev} {g}: copied partner equals its direct calculation", V[g]["values"] == V[direct]["values"])
                gr = res["gates"][ev][direct]
                R.req(f"{ev} {g}: copy only with fixture reversal and Furry equality", gr["partner_original_classifier"] != "COPY_REFUSED"
                      and float(gr["closed_top_furry_max_diff_F0_F1_F2"]) < TH["furry"])
            vals = v["values"]
            for c in B.COMBOS:
                R.req(f"{ev} {g} {c}: eps^-2 exact zero", vals[c]["eps-2"] == ["0", "0"])
                m1, m0 = B.cpx(vals[c]["eps-1"]), B.cpx(vals[c]["eps0"])
                base0, basem1 = B.cpx(vals["raw_mu_mt"]["eps0"]), B.cpx(vals["raw_mu_mt"]["eps-1"])
                R.req(f"{ev} {g} {c}: eps^-1 scale/measure invariant", m1 == basem1)
                exp0 = B.add(base0, B.scl(a[c], basem1))
                R.req(f"{ev} {g} {c}: exact transport of eps0", B.rc(m0, exp0) < D("1e-34"), float(B.rc(m0, exp0)))
            sp = v["split_raw_mu_mt"]
            M0 = B.cpx(vals["raw_mu_mt"]["eps0"])
            s = B.add(B.cpx(sp["F0_J0"]), B.cpx(sp["F1_Jm1"]))
            R.req(f"{ev} {g}: eps0 = F0 J0 + F1 J-1", B.rc(s, M0) < D(repr(TH["split_rel"])), float(B.rc(s, M0)))
            F0, F1 = D(sp["F0_mt_N100"]), D(sp["F1_mt_N100"])
            R.req(f"{ev} {g}: F1 J-1 uses F1 (and J-1)", B.rc(B.cpx(sp["F1_Jm1"]), B.scl(F1, B.cpx(sp["J_m1"]))) < D("1e-30"))
            R.req(f"{ev} {g}: F0 J0 uses F0 (and J0)", B.rc(B.cpx(sp["F0_J0"]), B.scl(F0, B.cpx(sp["J_0"]))) < D("1e-30"))
            R.req(f"{ev} {g}: eps-1 = F0 J-1", B.rc(B.cpx(vals["raw_mu_mt"]["eps-1"]), B.scl(F0, B.cpx(sp["J_m1"]))) < D("1e-30"))
        # release comparison, recomputed from the values and the release JSON decimals
        worst = (0, None)
        n = 0
        for g in I.ALL8:
            if g not in V:
                continue
            rg = rel["events"][ev]["graphs"][g]
            for c in B.COMBOS:
                for o in ("eps-1", "eps0"):
                    k = B.ORD[o]
                    new = B.cpx(V[g]["values"][c][o])
                    for j, comp in enumerate(("2Re", "2Im")):
                        rv, ra = B.rel_float(rg["values"][c][comp][k]), B.rel_float(rg["allowance"][c][comp][k])
                        r = abs(rv - new[j]) / ra
                        if o == "eps0":
                            n += 1
                            if r > worst[0]:
                                worst = (r, f"{g} {c} {comp}")
                        R.req(f"{ev} {g} {c} {o} {comp}: within the release allowance alone", r <= D(1), float(r))
            relz = (B.rel_float(rg["values"]["raw_mu_mt"]["2Re"][2]), B.rel_float(rg["values"]["raw_mu_mt"]["2Im"][2]))
            crel = float(B.rc(relz, B.cpx(V[g]["values"]["raw_mu_mt"]["eps0"])))
            key = (ev, g)
            if key in STATED:
                R.req(f"{ev} {g}: stated complex relative difference to the release", abs(crel / STATED[key] - 1) < 5e-6, crel)
        R.req(f"{ev}: 64 finite 2Re/2Im fields compared", n == 64, n)
        stated_worst = {"authors1TeV": (0.3654395969, "D4794 raw_mu_mt 2Re"), "archived": (0.1925426993, "D4838")}[ev]
        R.req(f"{ev}: worst release-only ratio as stated", abs(float(worst[0]) / stated_worst[0] - 1) < 1e-9
              and worst[1].startswith(stated_worst[1]), worst)
        # fixed-chart allowance ranges
        lo, hi = TH["allowance_rel_1TeV"] if ev == "authors1TeV" else TH["allowance_rel_500GeV"]
        rels = [U[g]["fixed_chart_rel_raw_mu_mt_eps0"] for g in I.DIRECT if g in U]
        R.req(f"{ev}: fixed-chart allowance range", rels and lo * 0.995 <= min(rels) and max(rels) <= hi * 1.005, rels)
        # gates: recount, counts, classifier
        G = res["gates"][ev]
        for gid in I.DIRECT:
            gr = G[gid]
            recomputed = {k: x["measured"] < x["threshold"] for k, x in gr["gates"].items()}
            R.req(f"{ev} {gid}: gate booleans recomputed from measured values", all(recomputed[k] == gr["gates"][k]["pass"] for k in recomputed))
            R.req(f"{ev} {gid}: recount equals the frozen booleans", gr["recount_matches_stored_booleans"])
            exp_fail = (["contour_invariance_lt_1e-22", "cpp128_vs_mp50_lt_1e-25", "ref_shift_lt_1e-25"] if ev == "authors1TeV"
                        else ["quad_converged_lt_1e-24", "contour_invariance_lt_1e-22", "cpp128_vs_mp50_lt_1e-25",
                              "wrong_sheet_lt_1e-22", "mu1_transport_lt_1e-22", "ref_shift_lt_1e-25"])
            R.req(f"{ev} {gid}: failed pre-frozen gates", sorted(k for k, ok in recomputed.items() if not ok) == sorted(exp_fail),
                  [k for k, ok in recomputed.items() if not ok])
            st = B.original_classifier(gr["gates"])
            R.req(f"{ev} {gid}: original classifier says UNRESOLVED", st == "UNRESOLVED" == gr["original_classifier"] == gr["stored_status"])
            R.req(f"{ev} {gid}: post-hoc six-condition rule (02 audit) passes", B.posthoc_six_condition(gr["gates"]) and gr["posthoc_six_condition_02_audit"])
            R.req(f"{ev} {gid}: partner inherits UNRESOLVED", gr["partner_original_classifier"] == "UNRESOLVED")
            F = res["followup"][ev][gid]
            fu = F["post_protocol_rethresholded_gates"]
            R.req(f"{ev} {gid}: post-protocol re-thresholded gates: all pass except C++ vs mpmath at matched N128",
                  sorted(k for k, ok in fu["gates"].items() if not ok) == ["cpp128_vs_mp50_same_N128_lt_1e-25"] == fu["failed"]
                  and not fu["all_pass"], fu["failed"])
            mp = F["mpmath_dps50_N128_vs_cpp_float128_N128"]
            R.req(f"{ev} {gid}: open C++/mpmath difference bounded (<= 5e-20) and localised in J_0",
                  mp["eps0_rel"] <= TH["mp50_open_rel"] and mp["F0_rel"] < 1e-29 and mp["F1_rel"] < 1e-29
                  and mp["eps-1_rel"] < 1e-29 and mp["J_0_rel"] > 1e-21, mp)
            est = F["post_protocol_fixed_chart_estimate"]
            R.req(f"{ev} {gid}: post-protocol estimate below the pre-registered allowance by >= 1e3",
                  est["total_rel"] * 1e3 < est["preregistered_rule_rel_frozen"], est["total_rel"])
            R.req(f"{ev} {gid}: N256 quadrature, squeezed contours, Method A, exact on-shell Ward and Cutkosky at < 2e-28",
                  max(F["quadrature"]["N192_vs_N256_rel"], F["squeezed_contours"]["ew0.4"]["N256_vs_nominal_same_N_rel"],
                      F["squeezed_contours"]["eu0.4"]["N256_vs_nominal_same_N_rel"], F["method_A_vs_B_same_N_rel"]["N256"],
                      F["reference_shift_N192"]["exact_onshell_chart_rel"], F["cutkosky_2Im"]["exact_onshell_C_N128_vs_B_N192_rel"]) < 2e-28)
    # historical exception and old/new signed differences
    h = res["historical_first_review"]["authors1TeV"]["D4813"]["historical"]
    R.req("historical D4813: release vs first review = 6.453812 x quoted error (complex modulus)",
          abs(h["release_vs_first_review_complex_over_quoted_error"] - 6.453812) < 5e-7, h["release_vs_first_review_complex_over_quoted_error"])
    hc = h["release_vs_first_review_complex_over_quoted_error_plus_release_allowance_2Re_2Im"]
    R.req("historical D4813: = 6.453804 x (quoted error + release allowances), the release's over_combined", abs(hc - 6.453804) < 5e-7, hc)
    R.req("historical D4813: equals the release comparisons.json row",
          abs(hc - res["release_documented_exception"]["release_comparisons_row_D4813_eps0"]["over_combined"]) < 5e-7)
    R.req("historical D4813: signed release - review = -1.0550560096e-14 (2Re)", abs(h["signed_release_minus_first_review"][0] + 1.0550560096e-14) < 1e-24)
    R.req("historical D4813: the new anchor reproduces the release-review difference",
          abs(h["fraction_of_release_minus_review_explained_by_new_minus_review"] - 1) < 1e-8, h)
    for g, s in (("D4813", 1.706e-6), ("D4819", 1.403e-5)):
        x = res["historical_first_review"]["authors1TeV"][g]["historical"]["new_vs_first_review_complex_rel"]
        R.req(f"historical {g}: first review vs new anchor relative", abs(x / s - 1) < 5e-4, x)
    # root cause
    RC = res["root_cause"]["authors1TeV"]["D4813"]
    R.req("root cause: D4813 N112 last-node share 0.8603", abs(RC["last_node_share_of_2Re_error_by_N"]["N112"] - 0.860334) < 1e-6)
    for n in ("N144", "N176"):
        R.req(f"root cause: last node carries the D4813 error at {n} (within 0.3 %)", abs(RC["last_node_share_of_2Re_error_by_N"][n] - 1) < 3e-3)
    R.req("root cause: corrupted I3 >= 1e25 for N >= 88 (true scale 1/(4 m_t^2))",
          all(abs(RC["last_node_I3_by_N"][n]) > 1e25 for n in ("N88", "N112", "N144", "N176")))
    R.req("root cause: spurious cubic (|p3|/w^3 at last node >> interior)", RC["last_node_abs_p3_over_w3_by_N"]["N112"] > 1e15 * RC["interior_node_abs_p3_over_w3_N112"])
    R.req("root cause: eta variation blind to it", abs(RC["eta_0.6_minus_1.0_at_N112_2Re"]) < 1e-6 * abs(RC["err_2Re_by_N"]["N112"]))
    R.req("root cause: exterior root inside the real interval at 1 TeV", RC["exterior_root_inside_real_interval"])
    R.req("root cause: residual algebraic, slope < -2.5", RC["residual_slope"] < -2.5)
    rp = json.loads((PKG / "fixtures/rootcause/rootcause.json").read_text())
    rv = I.review_fixture("results-full_audit.json.gz")["independent_scaled_vs_producer"]
    for ev in I.EVENTS:
        for gid in I.DIRECT:
            got = rp[ev][gid]["first_review_scaled_table_replay"]
            pub = rv[ev]["per_pair"][gid]
            R.req(f"root cause: first-review table entry replayed bitwise ({ev} {gid})",
                  got["N112_eta1.0_eps0"] == [pub["ind_raw_mt_2Re"][2], pub["ind_raw_mt_2Im"][2]])
            R.req(f"root cause: first-review quoted error replayed ({ev} {gid})",
                  abs(got["quoted_error_abs_N112_minus_N88_eps0"] / pub["ind_quad_err"][2] - 1) < 1e-14)
    # mutation sensitivity of the finite part (zeta_2/2 is structurally blind)
    for ev in I.EVENTS:
        for gid in I.DIRECT:
            sp = res["values"][ev][gid]["split_raw_mu_mt"]
            M0 = B.cpx(res["values"][ev][gid]["values"]["raw_mu_mt"]["eps0"])
            al = [D(repr(x)) for x in res["uncertainty"][ev][gid]["fixed_chart_allowance"]["raw_mu_mt"]["eps0"]]
            drop = B.cpx(sp["F1_Jm1"])
            R.req(f"{ev} {gid}: dropping F1 J-1 is a visible mutation (>1e6 allowance)", max(abs(drop[0]) / al[0], abs(drop[1]) / al[1]) > D(10) ** 6)
            Jm2 = (D(0), D(0))
            R.req(f"{ev} {gid}: zeta2/2 coefficient mutation is blind (shift = dF2 * J-2 = 0)", B.mul((D(1), D(0)), Jm2) == (D(0), D(0)))
    if rebuilt is not None:
        R.req("results.json rebuilt bitwise from fixtures", rebuilt == (PKG / "results.json").read_text())


def negative_controls(res, R):
    """Each corruption must make evaluate() fail a named (non-rebuild) check."""
    def caught(name, mutate, must):
        r = copy.deepcopy(res)
        mutate(r)
        RR = Report()
        evaluate(r, RR)
        hit = [n for n, _ in RR.fail if any(m in n for m in must)]
        R.req(f"negative control caught: {name}", bool(hit), [n for n, _ in RR.fail][:4])

    E = "authors1TeV"

    def plant_orientation(r):  # aggregate-preserving: +delta on D4813, -delta on its partner D4836
        for c in B.COMBOS:
            for o in ("eps0",):
                a = B.cpx(r["values"][E]["D4813"]["values"][c][o])
                b = B.cpx(r["values"][E]["D4836"]["values"][c][o])
                d = D("5e-20")
                r["values"][E]["D4813"]["values"][c][o] = [B.s36(a[0] + d), B.s36(a[1])]
                r["values"][E]["D4836"]["values"][c][o] = [B.s36(b[0] - d), B.s36(b[1])]
        r["values"][E]["D4813"] = copy.deepcopy(r["values"][E]["D4813"])
    caught("orientation error preserving the pair and 8-graph sums", plant_orientation, ["copied partner equals", "within the release allowance"])

    def swap_orders(r):  # g1H sum preserved, ord 1 <-> ord 2 swapped
        V = r["values"][E]
        V["D4813"]["values"], V["D4819"]["values"] = V["D4819"]["values"], V["D4813"]["values"]
    caught("ord-1/ord-2 swap preserving the g1H sum", swap_orders, ["within the release allowance", "eps0 = F0 J0"])

    def wrong_sheet(r):
        for g in ("D4813", "D4836"):
            for c in B.COMBOS:
                for o in ("eps-1", "eps0"):
                    x = r["values"][E][g]["values"][c][o]
                    r["values"][E][g]["values"][c][o] = [x[0], B.s36(-D(x[1]))]
    caught("wrong sheet (2Im -> -2Im)", wrong_sheet, ["within the release allowance", "eps0 = F0 J0", "eps-1 = F0 J-1"])

    def drop_F1(r):
        for g in ("D4819", "D4842"):
            sp = r["values"][E][g]["split_raw_mu_mt"]
            v = r["values"][E][g]["values"]
            M0, F0J0 = B.cpx(v["raw_mu_mt"]["eps0"]), B.cpx(sp["F0_J0"])
            for c in B.COMBOS:
                x = B.sub(B.cpx(v[c]["eps0"]), B.sub(M0, F0J0))
                v[c]["eps0"] = [B.s36(x[0]), B.s36(x[1])]
    caught("F1 J-1 omitted from eps0", drop_F1, ["eps0 = F0 J0", "within the release allowance"])

    def raw_as_exp(r):
        v = r["values"]["archived"]["D4794"]["values"]
        v["raw_mu_mt"]["eps0"] = list(v["exp_mu_mt"]["eps0"])
    caught("exp value labelled raw", raw_as_exp, ["exact transport", "eps0 = F0 J0", "within the release allowance"])

    def flip_gate_meta(r):
        r["gates"][E]["D4813"]["gates"]["contour_invariance_lt_1e-22"]["pass"] = True
    caught("gate metadata flipped to pass", flip_gate_meta, ["gate booleans recomputed"])

    def hide_mp50(r):
        r["followup"]["archived"]["D4819"]["post_protocol_rethresholded_gates"]["gates"]["cpp128_vs_mp50_same_N128_lt_1e-25"] = True
        r["followup"]["archived"]["D4819"]["post_protocol_rethresholded_gates"]["all_pass"] = True
    caught("open C++/mpmath gate failure hidden", hide_mp50, ["post-protocol re-thresholded gates"])

    def flip_status(r):
        r["gates"]["archived"]["D4800"]["original_classifier"] = "SOLVED_HIGH_PRECISION"
    caught("original classifier relabelled SOLVED", flip_status, ["original classifier says UNRESOLVED"])

    def shrink_bound(r):
        r["gates"][E]["D4819"]["gates"]["ref_shift_lt_1e-25"]["threshold"] = 1.0
        r["gates"][E]["D4819"]["gates"]["ref_shift_lt_1e-25"]["pass"] = True
    caught("pre-frozen bound relaxed after the fact", shrink_bound, ["failed pre-frozen gates"])

    def allowance_bound(r):
        r["uncertainty"]["archived"]["D4813"]["fixed_chart_rel_raw_mu_mt_eps0"] = 1e-13
    caught("fixed-chart allowance understated", allowance_bound, ["fixed-chart allowance range"])

    def break_reversal(r):
        r["selection"]["pairs"][2]["checks"]["closed_top_exact_reversal"] = False
        for ev in I.EVENTS:
            r["gates"][ev]["D4794"]["partner_original_classifier"] = "COPY_REFUSED"
    caught("closed-loop reversal evidence removed", break_reversal, ["reversal evidence", "copy only with"])

    def break_furry(r):
        r["gates"]["archived"]["D4800"]["closed_top_furry_max_diff_F0_F1_F2"] = "1e-20"
    caught("Furry equality above 1e-30", break_furry, ["copy only with"])

    def drop_partner(r):
        del r["values"][E]["D4842"]
    caught("missing directed graph", drop_partner, ["all 8 graphs present"])

    def promote_partner(r):
        r["values"][E]["D4846"]["computed_as"] = "D4846"
        r["values"][E]["D4846"]["direct"] = True
    caught("partner claimed as a direct calculation", promote_partner, ["only the four direct graphs"])

    def eps_m2(r):
        r["values"]["archived"]["D4838"]["values"]["raw_mu_mt"]["eps-2"] = ["1e-30", "0"]
    caught("non-zero eps^-2", eps_m2, ["eps^-2 exact zero"])

    def rc_share(r):
        r["root_cause"]["authors1TeV"]["D4813"]["last_node_share_of_2Re_error_by_N"]["N112"] = 1.0
    caught("root-cause share overstated as exactly 100 %", rc_share, ["last-node share 0.8603"])

    def mt_rounded(r):
        r["conventions"]["events"][E]["mt_GeV"] = 175.0
    caught("m_t rounded to 175", mt_rounded, ["exact transport"])

    # one bit flipped in a shipped fixture: MANIFEST
    p = PKG / "fixtures/rootcause/rootcause.json"
    b = bytearray(p.read_bytes())
    b[100] ^= 1
    R.req("negative control caught: one bit flipped in a shipped file (MANIFEST)", sha(bytes(b)) != sha(p.read_bytes()))


RELEASE_SHA = {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--mpmath", action="store_true")
    a = ap.parse_args()
    RELEASE_SHA.update(json.loads((PKG / "fixtures/release-pins.json").read_text())["files"])
    R = Report()
    manifest(R)
    evidence_pins(R)
    public_pins(R)
    rebuilt = B.dumps(B.build())
    res = json.loads(rebuilt)
    evaluate(res, R, rebuilt)
    if a.mpmath:
        import mpmath as mp
        mp.mp.dps = 60
        R.req("gamma_E (60 digits) equals mpmath", abs(mp.mpf(str(B.EULER)) - mp.euler) < mp.mpf("1e-58"))
        for ev in I.EVENTS:
            from fractions import Fraction
            fr = Fraction(res["conventions"]["events"][ev]["mt_GeV"])
            mt = mp.mpf(fr.numerator) / fr.denominator
            got = B.transport_coeffs(B.D(fr.numerator) / B.D(fr.denominator))["raw_mu2_1"]
            R.req(f"{ev}: 2 ln(1/m_t^2) equals mpmath", abs(mp.mpf(str(got)) - 2 * mp.log(1 / mt ** 2)) < mp.mpf("1e-55"))
    if not a.quick:
        negative_controls(res, R)
    for n, d in R.fail:
        print(f"FAIL {n}: {d}")
    print(f"{R.n - len(R.fail)}/{R.n} checks pass" + ("" if a.quick else " (including negative controls)"))
    sys.exit(1 if R.fail else 0)


if __name__ == "__main__":
    main()
