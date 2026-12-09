#!/usr/bin/env python3
"""Standard-library verifier of the class-D release (24 directed closed-Higgs open-top boxes, bare HV gg n_h^1 n_l^0).

python -B verify.py              hash pins, rebuild results.json / comparisons.json bitwise from the shipped fixtures,
                                 constants, every release threshold, and the negative-control suite; exit 0 iff all pass
python -B verify.py --quick      the same without the negative controls
python -B verify.py --json OUT   also write the report (OUT must not exist)

No numpy, no compiled code, nothing outside this directory and the public files it pins.  The numerical calculator
(calc/, replay.py) is separate: it regenerates fixtures/runs from source (see README.md).
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analysis as A  # noqa: E402
import build as B  # noqa: E402
import compare as K  # noqa: E402

U = 2.0 ** -53


def sha(b):
    return hashlib.sha256(b).hexdigest()


class Report:
    def __init__(self):
        self.checks, self.fail = {}, []

    def req(self, name, ok, detail=None):
        self.checks[name] = {"ok": bool(ok), **({"detail": detail} if detail is not None else {})}
        if not ok:
            self.fail.append(name)


# ------------------------------------------------------------------------------------------------ thresholds
# Each is a release claim; the negative controls below show that each one can fail.
TH = {
    "fresh_transport_over_allowance": 1.0,      # fresh mu^2 = 1 GeV^2 and in-run exp vs exact maps of the central
    "furry_over_allowance": 1.0,                # Furry partners agree within the summed allowances
    "zero_dust_u": 1.0e3,                       # analytic-zero cells: |value| <= 1e3 u x graph scale
    "allowance_over_modulus": 1.0e-6,           # precision claim, every non-zero cell (raw mu = m_t); worst 1.8e-7
    "ndeg_n8": 1.0e-9,                          # n = 8 degree check, calibrated probe
    "pole_eps-2_rel": 1.0e-6,                   # soft-collinear double pole vs eikonal (1.5e-7: D2884/D2888 at 1 TeV)
    "pole_eps-1_rel": 1.0e-7,                   # soft-massive single pole vs eikonal
    "pole_controls_min": 1.0e-2,                # wrong sheet and sign flip must fail the pole check
    "direct_deformed_rel": 1.0e-5,              # direct Feynman-parameter integration (8 no-cut 2t2g graphs)
    "direct_physical_rel": 1.0e-3,
    "scaled_review_over_combined": 10.0,        # post-freeze scaled review table vs reviewer error + allowance: a finite-
                                                # precision anchor; every cell above 1 must be one of SCALED_EXCEPTIONS
    "anchor_rel_3t1g_eps0": 2.0e-5,             # independent confirmation reach of the 3t1g finite parts (modulus)
    "anchor_rel_other": 1.0e-6,                 # ... and of every other non-zero cell
    "ward": 1.0e-13,                            # closed-current Ward residual / scale (n = 40 closed-top quadrature)
    "born_rel": 1.0e-14,
}
SCALED_EXCEPTIONS = {"archived": [], "authors1TeV": [("D4813", "0")]}   # filled from the release data, see README
BENCH_BORN = 0.0027450736166469035   # public two-loop-complete-mixed-gg.json, archived point


def evaluate(res, R):
    """Release thresholds on a results dict (R: Report)."""
    for p in A.POINTS:
        ch = res["checks"][p]
        for k in ("fresh_raw_mu2_1_vs_mapped_central_over_allowance", "fresh_exp_mu2_1_vs_mapped_central_over_allowance",
                  "fresh_exp_mu_mt_vs_mapped_central_over_allowance", "fresh_ref_top_raw_mu2_1_vs_mapped_over_allowance"):
            R.req(f"{p}: {k} <= 1", ch[k][0] <= TH["fresh_transport_over_allowance"], ch[k])
        R.req(f"{p}: 12 Furry pairs (orientation partners)", ch["furry_group_sizes"] == [2] * 12, ch["furry_group_sizes"])
        R.req(f"{p}: Furry partners within allowance", ch["furry_partner_difference_over_allowance"][0] <= TH["furry_over_allowance"],
              ch["furry_partner_difference_over_allowance"])
        R.req(f"{p}: analytic-zero dust", ch["worst_zero_dust_in_u_of_graph_scale"][0] <= TH["zero_dust_u"],
              ch["worst_zero_dust_in_u_of_graph_scale"])
        R.req(f"{p}: precision (allowance / |coefficient|)",
              ch["worst_allowance_over_complex_modulus_raw_mu_mt"][0] <= TH["allowance_over_modulus"],
              ch["worst_allowance_over_complex_modulus_raw_mu_mt"])
        R.req(f"{p}: n = 8 degree check", ch["ndeg_n8"]["calibrated_worst"] <= TH["ndeg_n8"], ch["ndeg_n8"]["calibrated_worst"])
        po = ch["poles"]
        R.req(f"{p}: soft-collinear double poles", po["worst_soft_collinear_eps-2_rel"]["calibrated"] <= TH["pole_eps-2_rel"],
              po["worst_soft_collinear_eps-2_rel"])
        R.req(f"{p}: soft-massive single poles", po["worst_soft_massive_eps-1_rel"]["calibrated"] <= TH["pole_eps-1_rel"],
              po["worst_soft_massive_eps-1_rel"])
        R.req(f"{p}: pole controls fail", min(po["min_wrong_sheet_control"], po["min_sign_flip_control"]) >= TH["pole_controls_min"])
        di = ch["direct"]
        R.req(f"{p}: direct integration (deformed)", di["worst_deformed"] <= TH["direct_deformed_rel"], di["worst_deformed"])
        R.req(f"{p}: direct integration (physical)", di["worst_physical"] <= TH["direct_physical_rel"], di["worst_physical"])
        R.req(f"{p}: closed-current Ward identity", ch["closed_current"]["ward_max"] <= TH["ward"] * ch["closed_current"]["ward_scale"])
        R.req(f"{p}: doubled convention exact", ch["published_pair_is_exactly_twice_undoubled_interference"] is True)
        R.req(f"{p}: original probe reproduces the producer runs bitwise",
              all(ch["original_probe_runs_reproduce_producer_runs_bitwise"].values()), ch["original_probe_runs_reproduce_producer_runs_bitwise"])
        R.req(f"{p}: original probe reproduces the producer check files",
              ch["ndeg_n8"]["original_probe_reproduces_producer_file"] and ch["poles"]["original_probe_reproduces_producer_file"])
        sc = res["review_comparison"][p]["scaled_per_pair"]["summary"]
        w = max(x["worst_over_combined"][0] for f in sc.values() for x in f.values())
        R.req(f"{p}: scaled review table within {TH['scaled_review_over_combined']:g} x (reviewer error + allowance)",
              w <= TH["scaled_review_over_combined"], w)
        exc = res["review_comparison"][p]["scaled_per_pair"]["cells_beyond_combined"]
        R.req(f"{p}: scaled review cells beyond reviewer error + allowance are exactly the documented ones",
              sorted(tuple(e[:2]) for e in exc) == sorted(SCALED_EXCEPTIONS[p]), exc)
        for fam, d in sc.items():
            for o, x in d.items():
                lim = TH["anchor_rel_3t1g_eps0"] if (fam == "3t1g" and o == "0") else TH["anchor_rel_other"]
                R.req(f"{p}: {fam} eps^{o} agrees with the scaled review to {lim:g} (modulus)", x["worst_rel_modulus"][0] <= lim,
                      x["worst_rel_modulus"])
        # graph set and masks
        names = [g for g in res["events"][p]["graphs"]]
        R.req(f"{p}: 24 distinct directed graphs", len(names) == 24 == len(set(names)) and
              set(names) == {r["name"] for r in json.loads((HERE / "fixtures" / "census24.json").read_text())["routes"]})
        fams = {}
        for nm, g in res["events"][p]["graphs"].items():
            fams[g["family"]] = fams.get(g["family"], 0) + 1
        R.req(f"{p}: family partition 8/4/4/8", fams == {"1t3g": 8, "2t2g_div": 4, "2t2g_fin": 4, "3t1g": 8}, fams)
        # propagation law, recomputed here from the constants (independent of analysis.maps): every transported allowance
        # must be at least |M| applied to the raw mu = m_t allowance, and vanish nowhere it should not
        c = res["conventions"]["constants"]
        aa, bb = c["two_ln_mu2_over_mt2"][p], c["two_gamma_E"]

        def L(x):
            return [[1.0, 0.0, 0.0], [abs(x), 1.0, 0.0], [x * x / 2, abs(x), 1.0]]

        def mm(X, Y):
            return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        absM = {"exp_mu_mt": L(bb), "raw_mu2_1": L(aa), "exp_mu2_1": mm(L(bb), L(aa))}
        bad = []
        for nm, g in res["events"][p]["graphs"].items():
            for cb, M in absM.items():
                for cc in ("2Re", "2Im"):
                    base = g["allowance"]["raw_mu_mt"][cc]
                    need = [sum(M[i][j] * base[j] for j in range(3)) for i in range(3)]
                    have = g["allowance"][cb][cc]
                    bad += [[nm, cb, cc, i] for i in range(3) if have[i] < need[i] * (1 - 1e-12)]
        R.req(f"{p}: allowances propagated with |M| to exp and mu^2 = 1", not bad, bad[:5] or None)
    born = res["checks"]["archived"]["born_sum_h_BdagGB"]
    R.req("Born matches the public benchmark", abs(born[0] - BENCH_BORN) <= TH["born_rel"] * BENCH_BORN and born[1] == 0.0, born)


# ------------------------------------------------------------------------------------------------ pins
def check_pins(R):
    man = HERE / "MANIFEST.sha256"
    lines = [l.split("  ", 1) for l in man.read_text().splitlines() if l.strip()]
    listed = {p: h for h, p in lines}
    bad = [p for p, h in listed.items() if not (HERE / p).is_file() or sha((HERE / p).read_bytes()) != h]
    shipped = {str(p.relative_to(HERE)) for p in HERE.rglob("*") if p.is_file() and "__pycache__" not in p.parts
               and p.name != "MANIFEST.sha256"}
    R.req("MANIFEST: every listed file matches", not bad, bad[:10] or None)
    R.req("MANIFEST: no unlisted shipped file", shipped <= set(listed), sorted(shipped - set(listed))[:10] or None)
    pins = json.loads((HERE / "fixtures" / "evidence-pins.json").read_text())
    bad, n = [], 0
    for grp, sub in (("producer", "legacy"), ("review", "review")):
        for name, e in pins[grp]["files"].items():
            n += 1
            raw = gzip.decompress((HERE / "fixtures" / sub / name).read_bytes())
            if sha(raw) != e.get("shipped_sha256", e["sha256"]) or (not e.get("redacted") and len(raw) != e["bytes"]):
                bad.append(name)
    R.req(f"evidence pins: {n} shipped copies of the producer/review files match the original (or redacted) bytes",
          not bad, bad or None)
    pub = json.loads((HERE / "fixtures" / "public-pins.json").read_text())
    root = HERE.parents[1]
    bad = [p for p, h in pub["files"].items() if not (root / p).is_file() or sha((root / p).read_bytes()) != h]
    R.req("public inputs elsewhere in the repository match their pins", not bad, bad or None)


def check_constants(res, R):
    c = res["conventions"]["constants"]
    ok = abs(c["two_gamma_E"] - 2 * 0.5772156649015329) <= 4 * U * c["two_gamma_E"]
    for p, m in c["mt_GeV"].items():
        x = 2 * math.log(1.0 / (m * m))
        ok = ok and abs(c["two_ln_mu2_over_mt2"][p] - x) <= 4 * U * abs(x)
    R.req("constants agree with this libm to 4 ulp", ok)


# ------------------------------------------------------------------------------------------------ negative controls
def load_store():
    store = {}
    for f in sorted((HERE / "fixtures" / "runs").glob("*.json.gz")):
        store[f.name[:-8]] = A.gz(f)
    return store


def fails(res, names):
    R = Report()
    evaluate(res, R)
    hit = [n for n in R.fail if any(s in n for s in names)]
    return hit, R.fail


def negative_controls(base_store, consts, R):
    """Each corruption must be caught by the named check(s) (and the bitwise rebuild would catch all of them)."""
    out = {}

    def run_case(name, mutate_store=None, mutate_consts=None, patch=None, expect=()):
        st = copy.deepcopy(base_store)
        if mutate_store:
            mutate_store(st)
        cs = copy.deepcopy(consts)
        if mutate_consts:
            mutate_consts(cs)
        undo = patch() if patch else None
        try:
            try:
                res, _ = B.build(st, cs)
                hit, allf = fails(res, expect)
                out[name] = {"caught_by": hit, "all_failed": allf}
                R.req(f"negative control '{name}' is caught", bool(hit), hit or allf)
            except (KeyError, AssertionError, ValueError) as e:
                out[name] = {"caught_by": [f"{type(e).__name__}: {e}"]}
                R.req(f"negative control '{name}' is caught", True, out[name]["caught_by"])
        finally:
            if undo:
                undo()

    def swap(a, b):
        def f(st):
            for p in A.POINTS:
                st[f"production-{p}-{a}"] = st[f"production-{p}-{b}"]
        return f

    # numerator scaling: the original 1 GeV probe in place of the calibrated one (central and n = 8 check)
    run_case("scaling: original 1 GeV probe as central", swap("mt", "mt-step1"),
             expect=("fresh", "Furry", "analytic-zero", "precision"))

    def ndeg_old(st):
        for p in A.POINTS:
            st[f"ndeg-{p}-mt"] = st[f"ndeg-{p}-step1"]
    run_case("scaling: original-probe n = 8 check", ndeg_old, expect=("n = 8",))

    # radius / transport: one-loop transport (drop the a^2/2 term) and untransported radii
    orig_lmat, orig_maps = A.lmat, A.maps

    def p_oneloop():
        A.lmat = lambda a: [[1.0, 0.0, 0.0], [a, 1.0, 0.0], [0.0, a, 1.0]]
        return lambda: setattr(A, "lmat", orig_lmat)
    run_case("transport: a^2/2 term dropped", patch=p_oneloop, expect=("fresh",))

    def p_untransported():
        def maps(consts_, point):
            m = orig_maps(consts_, point)
            I = A.lmat(0.0)
            return {k: (M, I) for k, (M, _) in m.items()}
        A.maps = maps
        return lambda: setattr(A, "maps", orig_maps)
    run_case("radius: allowances not transported", patch=p_untransported, expect=("fresh", "propagated"))

    def drop_components(*comps):
        orig = A.COMPONENTS

        def p():
            A.COMPONENTS = tuple(c for c in orig if c not in comps)
            return lambda: setattr(A, "COMPONENTS", orig)
        return p
    run_case("radius: library-sensitivity components omitted (scalar_pv, numerical_stack)",
             patch=drop_components("scalar_pv", "numerical_stack"), expect=("fresh", "scaled review"))

    # wrong sheet: complex conjugate central (Im -> -Im everywhere)
    def conj(st):
        for p in A.POINTS:
            r = st[f"production-{p}-mt"]
            for g in r["graphs"].values():
                for t in ("raw", "exp"):
                    for o in A.ORD:
                        g[t][o][1] = -g[t][o][1]
    run_case("wrong sheet: conjugated central", conj, expect=("fresh", "scaled review"))

    # gauge: top-momentum reference in place of the primary opposite-beam reference
    run_case("gauge: reference swapped", swap("mt", "mt-reftop"), expect=("fresh", "scaled review"))

    # missing / duplicate graph
    orig_census = A.census

    def p_missing():
        A.census = lambda: orig_census()[:-1]
        return lambda: setattr(A, "census", orig_census)
    run_case("missing graph ID", patch=p_missing, expect=("24 distinct", "partition", "Furry pairs"))

    def p_dup():
        A.census = lambda: orig_census()[:-1] + [orig_census()[0]]
        return lambda: setattr(A, "census", orig_census)
    run_case("duplicate graph ID", patch=p_dup, expect=("24 distinct", "partition", "Furry pairs"))

    # zero mask: claim the 3t1g eps^-1 2Im is an analytic zero
    orig_rules = A.ZERO_RULES

    def p_mask():
        r = copy.deepcopy(orig_rules)
        r["3t1g"]["-1"] = (False, True)
        A.ZERO_RULES = r
        return lambda: setattr(A, "ZERO_RULES", orig_rules)
    run_case("zero mask flipped (3t1g eps^-1 2Im)", patch=p_mask, expect=("analytic-zero",))

    # tamper: one flipped bit in a shipped run must break its MANIFEST hash
    f = HERE / "fixtures" / "runs" / "production-archived-mt.json.gz"
    man = {p: h for h, p in (l.split("  ", 1) for l in (HERE / "MANIFEST.sha256").read_text().splitlines() if l.strip())}
    b = bytearray(f.read_bytes())
    b[len(b) // 2] ^= 1
    caught = sha(bytes(b)) != man[str(f.relative_to(HERE))]
    out["tamper: one bit in a shipped run"] = {"caught_by": ["MANIFEST hash"] if caught else []}
    R.req("negative control 'tamper' is caught", caught)
    return out


# ------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--json")
    a = ap.parse_args()
    t0 = time.perf_counter()
    R = Report()
    check_pins(R)
    t1 = time.perf_counter()
    store = load_store()
    res, comps = B.build(store)
    t2 = time.perf_counter()
    R.req("results.json rebuilt bitwise", B.dumps(res) == (HERE / "results.json").read_text())
    R.req("comparisons.json rebuilt bitwise", B.dumps(comps) == (HERE / "comparisons.json").read_text())
    shipped = json.loads((HERE / "results.json").read_text())
    check_constants(shipped, R)
    evaluate(shipped, R)
    t3 = time.perf_counter()
    neg = None
    if not a.quick:
        neg = negative_controls(store, res["conventions"]["constants"], R)
    t4 = time.perf_counter()
    rep = {"ok": not R.fail, "failed": R.fail, "checks": R.checks, "negative_controls": neg,
           "seconds": {"pins": t1 - t0, "rebuild": t2 - t1, "thresholds": t3 - t2, "negative_controls": t4 - t3}}
    for n, c in R.checks.items():
        print(("PASS " if c["ok"] else "FAIL ") + n)
    print(f"{len(R.checks) - len(R.fail)}/{len(R.checks)} checks pass; "
          f"{t4 - t0:.1f} s (pins {t1 - t0:.1f}, rebuild {t2 - t1:.1f}, negative controls {t4 - t3:.1f})")
    if a.json:
        p = Path(a.json)
        if p.exists():
            sys.exit(f"refusing to overwrite {p}")
        p.write_text(json.dumps(rep, indent=1) + "\n")
    sys.exit(0 if not R.fail else 1)


if __name__ == "__main__":
    main()
