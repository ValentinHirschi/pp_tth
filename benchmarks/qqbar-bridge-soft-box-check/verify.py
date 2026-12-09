"""Verifier for the independent transverse epsilon^1 check of the two 1 TeV soft boxes D125/D126
of the 11-graph q qbar light-bubble bridge x open-top-current release.

Standard library only.  From the repository root:
  python -B -I benchmarks/qqbar-bridge-soft-box-check/verify.py              # rebuild results.json, compare
  python -B -I benchmarks/qqbar-bridge-soft-box-check/verify.py --write      # (re)write results.json
  python -B -I benchmarks/qqbar-bridge-soft-box-check/verify.py --mutations  # negative controls
  python -B -I benchmarks/qqbar-bridge-soft-box-check/verify.py --fresh BUNDLE.json.gz   # check a new rerun

Inputs (all SHA-256 pinned): the frozen pre-unblinding run bundle in data/, the fresh rerun bundle in
data/, and three files of the 11-graph release as published at aca4b4de1f52 (results.json and the
production-and-refinements / external-controls fixtures).
"""
import argparse, cmath, gzip, hashlib, json, math, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REL11 = "benchmarks/qqbar-bridge-top-current"
RELEASE_11 = "aca4b4de1f528d5dcd025afe086e129dd385aac5"
PINNED = {
    f"{REL11}/results.json": "d8f009e4e7cf89048c63e99a5530d4aa69169cb43d4e1e376c83bba258a5fe37",
    f"{REL11}/fixtures/production-and-refinements.json.gz": "23c2461dc5588ad6f2a9a17399b32cdb6b076fdde0fa61a9df720a9ea9b2ea02",
    f"{REL11}/fixtures/external-controls.json.gz": "46a4480aa875405e03d1c0ec996aa0c57727789a4f57eef44e2e449996ac6d35",
    f"{REL11}/fixtures/authors-point.json": "12dc7cab48c4503f71704a456d2b8dc247d90baf7f985b815b3c431f66e0ffa7",
}
FROZEN_MILESTONE_SHA = "52ad24e50b93a0987a152779992202925d8be80fab3147f98692f64a44a50588"
BLIND_RESULTS_SHA = "ce4401360d1e3da271cdb9ea5498246d8f600f8bb8599011dae82afa995f5860"
WORDS = {"ta~G~H~atb": ("D125", "b91370a43765c42d2602d982e5751b48"),
         "ta~H~G~atb": ("D126", "7180ebeaeea5a7590ece0c6991011a5c")}
NATIVE = {"N44-prod": "authors1tev-N44-prod", "N34-prod": "authors1tev-N34-prod", "N34-lam4": "authors1tev-N34-lam4",
          "N52-lam6": "authors1tev-N52-lam6", "N44-boxu3p6": "authors1tev-N44-boxu3p6"}
CENTRAL = "1tev-mt-N160-l4"
VARIANTS = ["1tev-mt-N128-l4", "1tev-mt-N160-l5", "1tev-mt-N128-l3", "1tev-mt-N128-l4-quintic"]
COARSE = ["1tev-mt-N96-l3", "1tev-mt-N96-l4"]
FIELDS = ("two_re_raw", "two_im_raw", "two_re_exp", "two_im_exp")
GE = 0.57721566490153286060651209
ZETA = {2: math.pi ** 2 / 6, 3: 1.2020569031595942853997382, 4: math.pi ** 4 / 90, 5: 1.0369277551433699263313655}
TF, CF, KAPPA = 0.5, 4.0 / 3.0, 4.0 / 3.0 - 1.5
ACCEPT_11 = 2e-6  # per-graph relative eps^1 acceptance used by the 11-graph ledger


def sha(b):
    return hashlib.sha256(b).hexdigest()


def cz(v):
    return complex(v[0], v[1])


def gz_json(p):
    return json.loads(gzip.decompress(Path(p).read_bytes()))


class Ledger:
    def __init__(self):
        self.failures = []

    def require(self, ok, what):
        if not ok:
            self.failures.append(what)
        return ok


# ---------------------------------------------------------------- series algebra (orders as dict)
def smul(a, b, kmax):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= kmax:
                out[i + j] = out.get(i + j, 0) + x * y
    return out


def sexp(c, n):
    """exp of a power series c[1..n] (no constant term) -> coefficients 0..n."""
    out = {0: 1.0 + 0j}
    term = {0: 1.0 + 0j}
    for m in range(1, n + 1):
        term = {k: v / m for k, v in smul(term, c, n).items()}
        for k, v in term.items():
            out[k] = out.get(k, 0) + v
    return out


def log1p_series(a, n):
    """ln(1 + a eps) coefficients 1..n."""
    return {k: (-1) ** (k + 1) * a ** k / k for k in range(1, n + 1)}


def lngamma1_series(a, n):
    """ln Gamma(1 + a eps) coefficients 1..n."""
    out = {1: -GE * a}
    for k in range(2, n + 1):
        out[k] = (-1) ** k * ZETA[k] / k * a ** k
    return out


def pi_series(s, mu2, sheet=+1, n=4):
    """Pi(s) of one massless flavour, raw measure, Feynman gauge, through eps^(n-1):
       -(T_F/(2 pi^2)) Gamma(eps) Gamma(2-eps)^2/Gamma(4-2eps) (mu^2/(-s - sheet i0))^eps."""
    L = {}
    def add(d, f=1.0):
        for k, v in d.items():
            L[k] = L.get(k, 0) + f * v
    add(lngamma1_series(1.0, n))                    # Gamma(1+eps)
    add(log1p_series(-1.0, n), 2.0)                 # Gamma(2-eps)^2 = (1-eps)^2 Gamma(1-eps)^2
    add(lngamma1_series(-1.0, n), 2.0)
    add(log1p_series(-2.0 / 3.0, n), -1.0)          # Gamma(4-2eps) = 6 (1-2eps/3)(1-eps)(1-2eps) Gamma(1-2eps)
    add(log1p_series(-1.0, n), -1.0)
    add(log1p_series(-2.0, n), -1.0)
    add(lngamma1_series(-2.0, n), -1.0)
    L[1] = L.get(1, 0) + math.log(mu2 / s) + sheet * 1j * math.pi
    E = sexp(L, n)
    pref = -(TF / (2 * math.pi ** 2)) / 6.0
    return {k - 1: pref * E[k] for k in range(n + 1)}


def transport(M, L1, kmax):
    """(mu'^2/mu^2)^eps applied to a series M; L1 = ln(mu'^2/mu^2)."""
    f = {j: L1 ** j / math.factorial(j) for j in range(0, 6)}
    return smul(M, f, kmax)


def exp_scheme(M, kmax=0):
    f = {j: (2 * GE) ** j / math.factorial(j) for j in range(0, 6)}
    return smul(M, f, kmax)


def two_fields(M0raw, M0exp):
    return {"two_re_raw": 2 * M0raw.real, "two_im_raw": 2 * M0raw.imag, "two_re_exp": 2 * M0exp.real, "two_im_exp": 2 * M0exp.imag}


# ---------------------------------------------------------------- inputs
def load_inputs(L, fresh_path=None):
    pinned = {}
    for rel, h in PINNED.items():
        b = (ROOT / rel).read_bytes()
        L.require(sha(b) == h, f"pinned input {rel} changed (sha256 {sha(b)})")
        pinned[rel] = b
    prov = json.loads((HERE / "provenance.json").read_text())
    for rel, h in prov["sha256"]["package"].items():
        got = sha((HERE / rel).read_bytes())
        if rel != "data/fresh-runs.json.gz" or fresh_path is None:
            L.require(got == h, f"package file {rel} changed (sha256 {got})")
    frozen = gz_json(HERE / "data/frozen-runs.json.gz")["files"]
    fresh = gz_json(fresh_path or HERE / "data/fresh-runs.json.gz")["files"]
    for bundle, name in ((frozen, "frozen"), (fresh, "fresh")):
        for k, v in bundle.items():
            L.require(sha(v["text"].encode()) == v["sha256"], f"{name} bundle entry {k} corrupted")
    return {"results11": json.loads(pinned[f"{REL11}/results.json"]),
            "prod": json.loads(gzip.decompress(pinned[f"{REL11}/fixtures/production-and-refinements.json.gz"])),
            "ext": json.loads(gzip.decompress(pinned[f"{REL11}/fixtures/external-controls.json.gz"])),
            "frozen": frozen, "fresh": fresh, "prov": prov}


def runs_of(bundle):
    return {k[len("runs/"):-len(".json")]: json.loads(v["text"]) for k, v in bundle.items() if k.startswith("runs/")}


def m1(run, w):
    return {int(k): cz(v) for k, v in run["words"][w]["BstarM1_raw"].items()}


# ---------------------------------------------------------------- sections
def frozen_record(L, I):
    fz = I["frozen"]
    out = {}
    ms = fz["qqbar-two-soft-boxes-independent.json"]
    L.require(ms["sha256"] == FROZEN_MILESTONE_SHA, "frozen milestone hash")
    commit = json.loads(fz["blind_commit.json"]["text"])
    L.require(fz["blind_results.json"]["sha256"] == BLIND_RESULTS_SHA == commit["sha256"]["blind_results.json"], "blind results hash")
    mism = []
    for k, h in commit["sha256"].items():
        if k in fz:
            if fz[k]["sha256"] != h:
                mism.append(k)
        elif k in ("soft_box_eps1.py", "propagate.py") or k.startswith("inputs/"):
            p = HERE / k
            if sha(p.read_bytes()) != h:
                mism.append(k)
    L.require(not mism, f"frozen files differ from blind commit: {mism}")
    covered = [k for k in commit["sha256"] if k in fz or k in ("soft_box_eps1.py", "propagate.py") or k.startswith("inputs/")]
    manifest = json.loads(fz["MANIFEST.sha256.json"]["text"])
    L.require(manifest["../milestones/qqbar-two-soft-boxes-independent.json"] == FROZEN_MILESTONE_SHA, "manifest milestone hash")
    ub = json.loads(fz["unblind_comparison.json"]["text"])
    L.require(ub["blind_results_sha256"] == BLIND_RESULTS_SHA, "unblind refers to committed blind results")
    L.require(commit["utc"] < ub["utc"], "blind commit precedes unblinding")
    out.update({"blind_commit_utc": commit["utc"], "unblind_utc": ub["utc"], "blind_results_sha256": BLIND_RESULTS_SHA,
                "frozen_milestone_sha256": FROZEN_MILESTONE_SHA,
                "blind_commit_entries_rechecked": len(covered), "blind_commit_entries_total": len(commit["sha256"]),
                "blind_commit_entries_not_bundled": sorted(k for k in commit["sha256"] if k not in covered),
                "code_identical_to_blind_commit": {k: sha((HERE / k).read_bytes()) == commit["sha256"][k] for k in ("soft_box_eps1.py", "propagate.py")},
                "blindness_statement": commit["blindness_statement"],
                "seen_before_unblinding": ["11-graph per-graph finite two-loop values 2Re/2Im <B|M2>[eps^0] of D125 and D126 (published README table)",
                                           "summed Pi_-1 J^(1)(D125+D126) = +3.26e-9 + 9.83e-9 i (published README)"],
                "not_seen_before_unblinding": ["per-graph native one-loop eps^1 <B|M1>[eps^1] of D125 and D126 at 1 TeV"]})
    return out, commit


def reproducibility(L, I):
    fz, fr = runs_of(I["frozen"]), runs_of(I["fresh"])
    rows = {}
    worst = 0.0
    for n in sorted(fz):
        if n not in fr:
            L.require(False, f"fresh rerun missing {n}")
            continue
        d = max(abs(m1(fr[n], w)[k] - m1(fz[n], w)[k]) for w in WORDS for k in (-1, 0, 1))
        same_diag = all(fr[n]["words"][w]["deformation"] == fz[n]["words"][w]["deformation"] for w in WORDS)
        rows[n] = {"max_abs_diff_BstarM1": d, "bit_identical_BstarM1": d == 0.0, "deformation_diagnostics_identical": same_diag,
                   "frozen_wall_s": fz[n]["wall_s"], "fresh_wall_s": fr[n]["wall_s"], "frozen_cpu_s": fz[n]["cpu_s"], "fresh_cpu_s": fr[n]["cpu_s"],
                   "fresh_loadavg_at_end": fr[n]["provenance"]["loadavg_at_end"], "fresh_threads": fr[n]["provenance"]["threads"],
                   "fresh_versions": {k: fr[n]["provenance"][k] for k in ("python", "numpy", "sympy", "mpmath")}}
        worst = max(worst, d)
    # tolerance: a different BLAS/libm may change the last bits; accept 1e-3 of the quoted quadrature error
    qerr = quadrature(fz)
    tol = {k: 1e-3 * max(qerr[w]["abs"][k] for w in WORDS) for k in (-1, 0, 1)}
    for n in rows:
        for w in WORDS:
            for k in (-1, 0, 1):
                dd = abs(m1(fr[n], w)[k] - m1(fz[n], w)[k])
                L.require(dd <= max(tol[k], 1e-30), f"fresh {n} {w} eps^{k} differs by {dd}")
    warm = fr.get("1tev-mt-N128-l4", {}).get("warm_repeat")
    return {"runs": rows, "max_abs_diff_all": worst, "all_bit_identical": worst == 0.0,
            "tolerance_abs_by_order": {str(k): v for k, v in tol.items()},
            "tolerance_rule": "1e-3 x the quoted independent quadrature uncertainty of that order (eps^-1: exact zero)",
            "warm_repeat_N128_l4": warm}


def quadrature(runs):
    C = runs[CENTRAL]
    out = {}
    for w in WORDS:
        c = m1(C, w)
        err = {k: 0.0 for k in c}
        var = {}
        for v in VARIANTS:
            d = {k: m1(runs[v], w)[k] - c[k] for k in c}
            var[v] = {str(k): [d[k].real, d[k].imag] for k in d}
            for k in c:
                err[k] = max(err[k], abs(d[k]))
        coarse = {v: {str(k): abs(m1(runs[v], w)[k] - c[k]) for k in c} for v in COARSE}
        out[w] = {"central": c, "abs": err, "variants": var, "coarse": coarse}
    return out


def one_loop(L, I, runs, Q):
    prod, ext = I["prod"], I["ext"]
    coll = ext["collier-qq.json"]["authors1tev"]["per_word"]
    key = next(k for k in prod[NATIVE["N44-prod"]]["scales"] if abs(float(k) - 30625) < 1e-3)
    C = runs[CENTRAL]
    out = {}
    for w, (lab, gid) in WORDS.items():
        c = Q[w]["central"]
        row = {"graph": lab, "top_word": w, "two_loop_id": gid, "colour_kappa": "C_F - C_A/2 = -1/6 (included)",
               "independent_BstarM1_raw_mu_mt": {str(k): [c[k].real, c[k].imag] for k in c},
               "independent_quadrature_estimate_abs": {str(k): Q[w]["abs"][k] for k in c},
               "independent_quadrature_estimate_rel": {str(k): Q[w]["abs"][k] / abs(c[k]) for k in c},
               "variants_minus_central": Q[w]["variants"], "coarse_abs_minus_central": Q[w]["coarse"],
               "collier": {}, "native": {}}
        for k in (-1, 0):
            cv = cz(coll[w][str(k)]["collier"])
            row["collier"][str(k)] = {"collier": [cv.real, cv.imag], "independent_rel_diff": abs(c[k] - cv) / abs(cv),
                                      "native_N44_rel_diff": coll[w][str(k)]["rel_diff"]}
            L.require(abs(c[k] - cv) / abs(cv) < 1e-13, f"{lab} eps^{k} vs COLLIER")
        for n, fk in NATIVE.items():
            sc = prod[fk]["scales"][key]
            series = sc["currents"][w] if "currents" in sc else sc["per_graph_refinement"][gid]["raw_BM1"]
            row["native"][n] = {}
            for k in (-1, 0, 1):
                nv = cz(series[k + 4])
                d = nv - c[k]
                row["native"][n][str(k)] = {"native": [nv.real, nv.imag], "native_minus_independent": [d.real, d.imag],
                                            "rel_to_native": abs(d) / abs(nv),
                                            "in_units_of_independent_estimate": abs(d) / Q[w]["abs"][k] if Q[w]["abs"][k] else None,
                                            "passes_11_graph_2e-6_ledger_rule": abs(d) / abs(nv) <= ACCEPT_11}
        # native per-graph eps^1 variation (derived here from the public refinement runs; not a published error)
        nat = {n: cz((prod[fk]["scales"][key]["currents"][w] if n == "N44-prod" else prod[fk]["scales"][key]["per_graph_refinement"][gid]["raw_BM1"])[5]) for n, fk in NATIVE.items()}
        gc = abs(nat["N44-prod"] - nat["N34-prod"]) + abs(nat["N34-lam4"] - nat["N34-prod"])
        row["native_eps1_variation_derived"] = {"grid_plus_contour_abs": gc, "N52_lam6_minus_N44_abs": abs(nat["N52-lam6"] - nat["N44-prod"]),
                                                "boxu3p6_minus_N44_abs": abs(nat["N44-boxu3p6"] - nat["N44-prod"]),
                                                "N44_minus_independent_abs": abs(nat["N44-prod"] - c[1]),
                                                "N44_deviation_over_grid_plus_contour": abs(nat["N44-prod"] - c[1]) / gc,
                                                "N44_deviation_over_independent_estimate": abs(nat["N44-prod"] - c[1]) / Q[w]["abs"][1]}
        W = C["words"][w]
        row["checks"] = {"deformation": W["deformation"], "d_algebra_explicit_D468_max_rel": W["d_algebra_explicit_D468_max_rel"],
                         "eikonal_check_rel": W["eikonal_check_rel"], "Gamma0_D_dependence_rel": W["Gamma0_D_dependence_rel"]}
        L.require(W["deformation"]["bad_im_count"] == 0 and W["deformation"]["max_rel_im_violation"] <= 0.0, f"{lab} causal sheet violated")
        L.require(W["d_algebra_explicit_D468_max_rel"] < 1e-13, f"{lab} D-dim algebra")
        L.require(W["eikonal_check_rel"] < 1e-14 and W["Gamma0_D_dependence_rel"] < 1e-14, f"{lab} soft subtraction identities")
        out[w] = row
    L.require(abs(C["born_colour_summed"] - I["results11"]["events"]["authors"]["mu_mt"]["born"]) <= 1e-15 * C["born_colour_summed"], "Born")
    return out, key


def reconstruct_box(run, w, drop_triangle=False):
    """Rebuild <B|M1> eps^-1..eps^1 from the stored pieces: Gamma0 D-polynomial, soft triangle C0, c, finite remainder."""
    W = run["words"][w]
    G0D = [cz(v) for v in W["Gamma0_born_projected_D_poly"]]
    G0 = {0: 0j, 1: 0j, 2: 0j}
    for j, cj in enumerate(G0D):  # D = 4 - 2 eps
        for k in range(min(j, 2) + 1):
            G0[k] += cj * math.comb(j, k) * 4.0 ** (j - k) * (-2.0) ** k
    C0 = {k: cz(v) for k, v in zip((-1, 0, 1), run["soft_triangle"]["C0_raw_eps_-1_0_1"])}
    s = run["s_GeV2"]
    pref = 2.0 * KAPPA / (s * s * 16 * math.pi ** 2)
    c = W["c_GeV2"]
    box = {k: 0j for k in (-1, 0, 1)}
    if not drop_triangle:
        for k, v in smul(G0, C0, 1).items():
            box[k] += pref * v / c
    fin = [cz(v) for v in W["finite_remainder_eps0_eps1"]]
    box[0] += fin[0]; box[1] += fin[1]
    return transport(box, math.log(run["mu2_GeV2"]), 1)


def controls(L, I, runs, Q):
    coll = I["ext"]["collier-qq.json"]["authors1tev"]["per_word"]
    C = runs[CENTRAL]
    out = {"soft_subtraction": {}, "wrong_feynman_sheet": {}}
    for w, (lab, _) in WORDS.items():
        rb = reconstruct_box(C, w)
        rec = max(abs(rb[k] - Q[w]["central"][k]) / abs(Q[w]["central"][k]) for k in (-1, 0, 1))
        nt = reconstruct_box(C, w, drop_triangle=True)
        cm1 = cz(coll[w]["-1"]["collier"]); c0 = cz(coll[w]["0"]["collier"])
        out["soft_subtraction"][lab] = {
            "reconstruction_from_stored_pieces_max_rel": rec,
            "without_soft_triangle_addback_rel_vs_COLLIER": {"-1": abs(nt[-1] - cm1) / abs(cm1), "0": abs(nt[0] - c0) / abs(c0)},
            "soft_triangle_J0_vs_analytic_rel": C["soft_triangle"]["J0_rel_diff"],
            "eikonal_identity_rel": C["words"][w]["eikonal_check_rel"]}
        L.require(rec < 1e-12, f"{lab} reconstruction")
        L.require(abs(nt[-1] - cm1) / abs(cm1) > 0.5, f"{lab} subtraction control not detected")
        Wr = runs["1tev-mt-N96-l4-wrongsheet"]
        r = {k: abs(m1(Wr, w)[k] - cz(coll[w][str(k)]["collier"])) / abs(cz(coll[w][str(k)]["collier"])) for k in (-1, 0)}
        out["wrong_feynman_sheet"][lab] = {"rel_vs_COLLIER": {str(k): v for k, v in r.items()},
                                           "eps1_abs_shift_vs_central": abs(m1(Wr, w)[1] - Q[w]["central"][1])}
        L.require(min(r.values()) > 0.1, f"{lab} wrong sheet not detected")
    out["transverse_projection"] = {"longitudinal_projector_rel": C["longitudinal_projector_rel"],
                                    "statement": "the Born light-current projector annihilates q^mu exactly, so a q^mu-proportional piece of the current (all that the longitudinal C_A Ward identity constrains) cannot change this value, and the Ward check is blind to it"}
    L.require(C["longitudinal_projector_rel"] < 1e-14, "transverse projection")
    A, B = runs["1tev-mu2authors-N128-l4"], runs["1tev-mt-N128-l4"]
    out["mu2_30625_exact_vs_mt2_max_abs"] = max(abs(m1(A, w)[k] - m1(B, w)[k]) for w in WORDS for k in (-1, 0, 1))
    one = runs["1tev-mu2one-N128-l4"]
    Lm = math.log(1.0 / B["mu2_GeV2"])
    out["mu2_1_direct_vs_transported_M1_max_abs"] = max(abs(transport(m1(B, w), Lm, 1)[k] - m1(one, w)[k]) for w in WORDS for k in (-1, 0, 1))
    L.require(out["mu2_1_direct_vs_transported_M1_max_abs"] < 1e-15, "scale transport of the independent M1")
    return out


def validation_500(L, I, runs):
    rp = I["ext"]["radial-projective-eps1.json"]
    L.require(float(rp["mu2_GeV2"]) == 1.0, "radial/projective scale")
    lab = {"ta~G~H~atb": "BOX_B", "ta~H~G~atb": "BOX_A"}
    out = {}
    for n in ("500-mt-N128-l4", "500-mt-N96-l3"):
        R = runs[n]
        Lm = math.log(1.0 / R["mu2_GeV2"])
        out[n] = {}
        for w in WORDS:
            mm = transport(m1(R, w), Lm, 1)
            row = {}
            for k in (-1, 0, 1):
                x = 2 * mm[k] * CF / KAPPA
                rad, pro = cz(rp["rows"][lab[w]][str(k)]["radial"]), cz(rp["rows"][lab[w]][str(k)]["projective"])
                row[str(k)] = {"rel_vs_radial": abs(x - rad) / abs(rad), "rel_vs_projective": abs(x - pro) / abs(pro)}
            out[n][WORDS[w][0]] = row
    for w in ("D125", "D126"):
        L.require(out["500-mt-N128-l4"][w]["1"]["rel_vs_radial"] < 2e-7, f"500 GeV {w} eps^1 validation")
    out["published_release"] = "eight-graph C_F top-line release (radial + projective circles), mu^2 = 1 GeV^2, C_F part; D125 <-> BOX_B, D126 <-> BOX_A; colour rescaled C_F/kappa"
    return out


def propagate(I, runs, Q, frozen_prop):
    """Per-graph two-loop <B|M2> = Pi <B|M1>, both scales and measures, with the independent central and its estimate."""
    C = runs[CENTRAL]
    s, mu2 = C["s_GeV2"], C["mu2_GeV2"]
    scales = {"mu_mt": (mu2, 0.0), "mu2_1": (1.0, math.log(1.0 / mu2))}
    Pi = {sc: pi_series(s, m2) for sc, (m2, _) in scales.items()}
    Pi_wrong = pi_series(s, mu2, sheet=-1)
    fp = frozen_prop["mu_mt"]["Pi_raw"]
    pi_check = max(abs(Pi["mu_mt"][int(k)] - cz(v)) / abs(cz(v)) for k, v in fp.items())
    out = {"Pi_raw": {sc: {str(k): [v.real, v.imag] for k, v in P.items()} for sc, P in Pi.items()},
           "Pi_stdlib_vs_mpmath_max_rel": pi_check, "per_graph": {}, "sum_D125_D126": {}}
    for sc, (m2, Ls) in scales.items():
        P = Pi[sc]
        tot = {"present": {}, "dropped": {}, "wrong_Pi_sheet": {}}
        out["per_graph"][sc] = {}
        for w, (lab, _) in WORDS.items():
            M1 = transport(Q[w]["central"], Ls, 1)
            e = Q[w]["abs"]
            # abs estimate transported with the triangle inequality
            eT = {1: e[1] + abs(Ls) * e[0] + Ls * Ls / 2 * e[-1], 0: e[0] + abs(Ls) * e[-1], -1: e[-1]}
            M2 = smul(P, M1, 0)
            M2d = smul(P, {k: v for k, v in M1.items() if k != 1}, 0)
            M2w = smul(pi_series(s, m2, sheet=-1), M1, 0)
            f = two_fields(M2[0], exp_scheme(M2)[0])
            # estimate on eps^0 (raw) and through exp(2 gamma_E eps) mixing (exp), per component (same bound for Re and Im)
            er = {0: 2 * (abs(P[-1]) * eT[1] + abs(P[0]) * eT[0] + abs(P[1]) * eT[-1]),
                  -1: 2 * (abs(P[-1]) * eT[0] + abs(P[0]) * eT[-1]), -2: 2 * abs(P[-1]) * eT[-1]}
            ee = er[0] + 2 * GE * er[-1] + (2 * GE) ** 2 / 2 * er[-2]
            t1 = 2 * P[-1] * M1[1]
            out["per_graph"][sc][lab] = {"independent": f,
                                         "independent_estimate_abs": {"raw": er[0], "exp": ee},
                                         "two_Pi_m1_J1": [t1.real, t1.imag],
                                         "orders_raw_two_re_im": {str(k): [2 * M2[k].real, 2 * M2[k].imag] for k in (-2, -1, 0)}}
            for key, ser in (("present", M2), ("dropped", M2d), ("wrong_Pi_sheet", M2w)):
                for k in (-2, -1, 0):
                    tot[key][k] = tot[key].get(k, 0) + ser[k]
        t1 = sum(cz(out["per_graph"][sc][WORDS[w][0]]["two_Pi_m1_J1"]) for w in WORDS)
        out["sum_D125_D126"][sc] = {
            "two_Pi_m1_J1": [t1.real, t1.imag],
            "two_M2_eps0_raw_present": [2 * tot["present"][0].real, 2 * tot["present"][0].imag],
            "two_M2_eps0_raw_dropped_eps1": [2 * tot["dropped"][0].real, 2 * tot["dropped"][0].imag],
            "present_minus_dropped": [2 * (tot["present"][0] - tot["dropped"][0]).real, 2 * (tot["present"][0] - tot["dropped"][0]).imag],
            "two_M2_eps0_raw_wrong_Pi_sheet": [2 * tot["wrong_Pi_sheet"][0].real, 2 * tot["wrong_Pi_sheet"][0].imag],
            "orders_raw_two_re_im": {str(k): [2 * tot["present"][k].real, 2 * tot["present"][k].imag] for k in (-2, -1, 0)}}
    return out


def native_graph_series(prod, n, key, gid):
    sc = prod[NATIVE[n]]["scales"][key]
    s = sc["graphs"][gid]["raw_BM2"] if "graphs" in sc else sc["per_graph_refinement"][gid]["raw_BM2"]
    return {k - 4: cz(s[k]) for k in range(5)}


def native_total_series(prod, n, key):
    return {k - 4: cz(prod[NATIVE[n]]["scales"][key]["total"][k]) for k in range(5)}


def two_loop_comparison(L, I, P, key_mt):
    prod, R11 = I["prod"], I["results11"]
    keys = {"mu_mt": key_mt, "mu2_1": "1.0"}
    em = R11["evidence"]["error_model"]["authors"]
    out = {"per_graph": {}, "eleven_graph_total": {}, "per_graph_native_variation_derived": {}}
    mu0 = float(key_mt)
    for sc, key in keys.items():
        ev = R11["events"]["authors"][sc]
        pub_tot = {"raw": cz(ev["schemes"]["raw"]["unit_nl_2B_M2"][4]), "exp": cz(ev["schemes"]["exp"]["unit_nl_2B_M2"][4])}
        # N44 fixture total and graphs equal the published table exactly
        n44t = native_total_series(prod, "N44-prod", key)
        L.require(abs(2 * n44t[0] - pub_tot["raw"]) == 0.0, f"{sc} published raw total = N44 fixture")
        out["per_graph"][sc] = {}
        out["per_graph_native_variation_derived"][sc] = {}
        shift = {n: {f: 0.0 for f in FIELDS} for n in NATIVE}
        for w, (lab, gid) in WORDS.items():
            ind = P["per_graph"][sc][lab]["independent"]
            pub = next(g for g in ev["graphs"].values() if g["top_word"] == w)
            L.require(pub["name"] == lab, "graph label")
            row = {"published_N44": {"two_re_raw": pub["raw"][4][0], "two_im_raw": pub["raw"][4][1], "two_re_exp": pub["exp"][4][0], "two_im_exp": pub["exp"][4][1]},
                   "independent": ind, "independent_estimate_abs": P["per_graph"][sc][lab]["independent_estimate_abs"], "native_minus_independent": {}}
            ser = {}
            for n in NATIVE:
                g = native_graph_series(prod, n, key, gid)
                ser[n] = g
                nf = two_fields(g[0], exp_scheme(g)[0])
                d = {f: nf[f] - ind[f] for f in FIELDS}
                row["native_minus_independent"][n] = d
                for f in FIELDS:
                    shift[n][f] += d[f]
            # check: published per-graph raw = N44 fixture
            L.require(abs(2 * ser["N44-prod"][0] - cz(pub["raw"][4])) == 0.0, f"{lab} published = N44 fixture")
            # native per-graph variation, derived from public refinements (NOT a published per-graph error)
            var = {}
            for meas in ("raw", "exp"):
                tr = (lambda x: x) if meas == "raw" else exp_scheme
                v = {n: tr(ser[n]) for n in NATIVE}
                grid = v["N44-prod"][0] - v["N34-prod"][0]
                cont = v["N34-lam4"][0] - v["N34-prod"][0]
                n52 = v["N52-lam6"][0] - v["N44-prod"][0]
                rng = v["N44-boxu3p6"][0] - v["N44-prod"][0]
                for comp, part in (("re", lambda z: z.real), ("im", lambda z: z.imag)):
                    gc = 2 * (abs(part(grid)) + abs(part(cont)))
                    est = max(gc, 2 * abs(part(n52)), 2 * abs(part(rng)))
                    if sc == "mu2_1":  # triangle transport of the signed per-graph variation from mu = m_t
                        vm = {n: tr(native_graph_series(prod, n, key_mt, gid)) for n in NATIVE}
                        Lt = abs(2 * math.log(1.0 / mu0))
                        dg = {k: abs(part(vm["N44-prod"][k] - vm["N34-prod"][k])) + abs(part(vm["N34-lam4"][k] - vm["N34-prod"][k])) for k in range(-4, 1)}
                        tri = 2 * sum(dg[k] * Lt ** (0 - k) / math.factorial(0 - k) for k in dg)
                        est = max(est, tri)
                    else:
                        tri = None
                    dev = 2 * part(ser["N44-prod"][0] if meas == "raw" else exp_scheme(ser["N44-prod"])[0]) - ind[f"two_{comp}_{meas}"]
                    var[f"two_{comp}_{meas}"] = {"grid_plus_contour": gc, "N52_lam6": 2 * abs(part(n52)), "box_range_3p6": 2 * abs(part(rng)),
                                                 "triangle_from_mu_mt": tri, "per_graph_estimate": est,
                                                 "N44_minus_independent": dev, "ratio": abs(dev) / est,
                                                 "independent_estimate": P["per_graph"][sc][lab]["independent_estimate_abs"][meas],
                                                 "N44_deviation_over_independent_estimate": abs(dev) / P["per_graph"][sc][lab]["independent_estimate_abs"][meas]}
            out["per_graph"][sc][lab] = row
            out["per_graph_native_variation_derived"][sc][lab] = var
        tots = {}
        for n in NATIVE:
            t = native_total_series(prod, n, key)
            nt = two_fields(t[0], exp_scheme(t)[0])
            tots[n] = {"native_total_eps0": nt, "native_minus_substituted": shift[n],
                       "relative_to_total": {f: abs(shift[n][f]) / abs(nt[f]) for f in FIELDS}}
        # published modelled errors (total only)
        cmp_ = {}
        for meas in ("raw", "exp"):
            mae = em[sc][meas]["0"]["modelled_absolute_error"]
            for i, comp in enumerate(("re", "im")):
                f = f"two_{comp}_{meas}"
                d = shift["N44-prod"][f]
                ind_err = sum(P["per_graph"][sc][WORDS[w][0]]["independent_estimate_abs"][meas] for w in WORDS)
                cmp_[f] = {"published_central": pub_tot[meas].real if comp == "re" else pub_tot[meas].imag,
                           "published_modelled_absolute_error": mae[i],
                           "native_minus_substituted": d, "ratio_to_published_error": abs(d) / mae[i],
                           "substituted_total": (pub_tot[meas].real if comp == "re" else pub_tot[meas].imag) - d,
                           "independent_estimate_on_D125_plus_D126": ind_err,
                           "dominant_term_of_published_model": em[sc][meas]["0"]["dominant_term"][i],
                           "inside_published_error": abs(d) <= mae[i]}
                L.require(abs(d) <= mae[i], f"{sc} {f}: native minus substituted {d} exceeds published error {mae[i]}")
        out["eleven_graph_total"][sc] = {"by_native_run": tots, "N44_vs_published_error": cmp_}
    return out


def eps1_term_statements(P, R11):
    out = {}
    for sc in ("mu_mt", "mu2_1"):
        ev = R11["events"]["authors"][sc]["schemes"]
        t1 = cz(P["sum_D125_D126"][sc]["two_Pi_m1_J1"])
        rec = {}
        for meas in ("raw", "exp"):
            tot = cz(ev[meas]["unit_nl_2B_M2"][4])
            rec[meas] = {"eleven_graph_total": [tot.real, tot.imag],
                         "two_Pi_m1_J1_sum": [t1.real, t1.imag],
                         "ratio_re_to_abs_total_re": abs(t1.real) / abs(tot.real), "ratio_im_to_abs_total_im": abs(t1.imag) / abs(tot.imag),
                         "total_without_term": [tot.real - t1.real, tot.imag - t1.imag]}
        out[sc] = rec
    m = out["mu_mt"]["raw"]
    out["corrected_statement"] = (
        "At 1 TeV, mu = m_t, raw: the summed eps^1 term 2 Pi_-1 J^(1)(D125+D126) = +3.2613e-9 + 9.8317e-9 i GeV^-2 "
        f"is {m['ratio_re_to_abs_total_re']:.3f} times |2Re| of the 11-graph finite total (-1.8843e-9) and "
        f"{100 * m['ratio_im_to_abs_total_im']:.2f}% of its 2Im (+1.5818e-7). It is not 1,700 times the real part. "
        "Signs: term present minus term dropped = +3.2613e-9 (Re), +9.8317e-9 (Im); dropping it would move 2Re from -1.8843e-9 to -5.1456e-9.")
    return out


def timings(I):
    def tab(bundle):
        r = runs_of(bundle)
        return {n: {"wall_s": round(v["wall_s"], 1), "cpu_s": round(v["cpu_s"], 1), "points": sum(x["deformation"]["n_points"] for x in v["words"].values()),
                    "loadavg_at_end": [round(x) for x in v["provenance"]["loadavg_at_end"]]} for n, v in sorted(r.items())}
    fz, fr = runs_of(I["frozen"]), runs_of(I["fresh"])
    def span(b, a, z):
        return [b[a]["text"].strip(), b[z]["text"].strip()] if a in b and z in b else None
    return {"scope": "one shared 384-core host; each job a single Python process with OPENBLAS/OMP/MKL threads = 1; the 12 jobs run concurrently; wall times include heavy contention (load average 480-1260)",
            "frozen": tab(I["frozen"]), "fresh": tab(I["fresh"]),
            "frozen_span_utc": span(I["frozen"], "logs/production-start-utc.txt", "logs/production-end-utc.txt"),
            "fresh_span_utc": span(I["fresh"], "logs/start-utc.txt", "logs/end-utc.txt"),
            "cold_vs_warm": {"frozen": {"cold_wall_s": fz["1tev-mt-N128-l4"]["wall_s"], "warm_repeat": fz["1tev-mt-N128-l4"].get("warm_repeat")},
                             "fresh": {"cold_wall_s": fr["1tev-mt-N128-l4"]["wall_s"], "warm_repeat": fr["1tev-mt-N128-l4"].get("warm_repeat")},
                             "note": "warm = second evaluation in the same process (imports, sympy sector maps, mpmath warm); the cost is the 3-D quadrature itself, so warm ~ cold"},
            "fresh_total_cpu_s": round(sum(v["cpu_s"] for v in fr.values()), 1),
            "frozen_total_cpu_s": round(sum(v["cpu_s"] for v in fz.values()), 1),
            "central_cost": {"run": CENTRAL, "points_per_word": 2 * 160 ** 3, "frozen_wall_s": round(fz[CENTRAL]["wall_s"], 1), "fresh_wall_s": round(fr[CENTRAL]["wall_s"], 1)}}


def build(I, L):
    t0 = time.time()
    runs = runs_of(I["frozen"])
    frozen, commit = frozen_record(L, I)
    Q = quadrature(runs)
    BR = json.loads(I["frozen"]["blind_results.json"]["text"])
    for w in WORDS:  # the frozen blind numbers are reproduced by this verifier
        for k in ("-1", "0", "1"):
            L.require(cz(BR["words"][w]["central"][k]) == Q[w]["central"][int(k)], f"blind central {w} {k}")
            L.require(BR["words"][w]["quadrature_uncertainty_abs"][k] == Q[w]["abs"][int(k)], f"blind estimate {w} {k}")
    ol, key_mt = one_loop(L, I, runs, Q)
    prop = propagate(I, runs, Q, json.loads(I["frozen"]["propagated_central.json"]["text"]))
    L.require(prop["Pi_stdlib_vs_mpmath_max_rel"] < 1e-13, "Pi series")
    tl = two_loop_comparison(L, I, prop, key_mt)
    res = {
        "schema": "qqbar-bridge-soft-box-check/1",
        "scope": ("Independent transverse eps^1 of the one-loop top currents of D125 (ta~G~H~atb) and D126 (ta~H~G~atb) at the authors' 1 TeV event, "
                  "propagated through the analytic bubble into the bare 11-graph bridge release. Not a new two-loop graph and not a one-loop square."),
        "release_compared": {"commit": RELEASE_11, "package": REL11, "pinned_sha256": PINNED},
        "observable": {"one_loop": "undoubled sum_{h,c} B^* M1 per top word, colour kappa = C_F - C_A/2 included, g_s = |g_Htt| = 1, raw (mu^2)^eps d^Dl/(i pi^{D/2})/(16 pi^2), GeV^-2, HV (external s-channel index 4-dim)",
                       "two_loop": "2 sum_{h,c} B^* M2 per unit n_l, [2Re, 2Im], GeV^-2, raw and exp = raw x exp(2 gamma_E eps), as in the 11-graph release"},
        "frozen_before_unblinding": frozen,
        "reproducibility": reproducibility(L, I),
        "one_loop_per_graph": ol,
        "controls": controls(L, I, runs, Q),
        "validation_500GeV": validation_500(L, I, runs),
        "propagation": prop,
        "two_loop": tl,
        "eps1_term": eps1_term_statements(prop, I["results11"]),
        "coverage": {
            "independent_transverse_eps1_at_1TeV_graphs": 11, "of": 11,
            "by_graph": {"D125": "this package", "D126": "this package",
                         "D042, D045, D048, D127, D129, D143, D148, D155, D158": "11-graph release evidence.independent_eps1 (review / producer)"},
            "per_graph_2e-6_rule": {lab: {n: ol[w]["native"][n]["1"]["passes_11_graph_2e-6_ledger_rule"] for n in NATIVE} for w, (lab, _) in WORDS.items()},
            "statement": coverage_statement(ol, tl)},
        "timings": timings(I),
    }
    res["frozen_cross_check"] = frozen_cross_check(L, I, tl)
    return res, time.time() - t0


def coverage_statement(ol, tl):
    r = {WORDS[w][0]: ol[w]["native"]["N44-prod"]["1"]["rel_to_native"] for w in WORDS}
    q = {sc: tl["eleven_graph_total"][sc]["N44_vs_published_error"] for sc in ("mu_mt", "mu2_1")}
    return ("Every one of the 11 graphs now has an independent transverse eps^1 at 1 TeV. For D125 and D126 the native (N44) eps^1 differs from the "
            f"independent value by {r['D125']:.2e} and {r['D126']:.2e} relative. That is above the 2e-6 per-graph rule the 11-graph ledger applies to the "
            "other nine graphs, so under that rule D125/D126 do not pass; the difference is the native soft-box quadrature error, which the independent "
            "evaluation resolves (its own estimate is 1.1e-8 and 6.2e-9 relative). Propagated into the finite 11-graph total, native minus substituted is "
            f"{q['mu_mt']['two_re_raw']['ratio_to_published_error']:.3f}/{q['mu_mt']['two_im_raw']['ratio_to_published_error']:.3f} (mu = m_t raw, 2Re/2Im) and "
            f"{q['mu2_1']['two_re_raw']['ratio_to_published_error']:.3f}/{q['mu2_1']['two_im_raw']['ratio_to_published_error']:.3f} (mu^2 = 1 raw) of the published "
            "modelled errors, so the published central values and uncertainty model stand.")


def frozen_cross_check(L, I, tl):
    """This rebuild versus the frozen unblinded comparison (which used the direct mu^2 = 1 N128 run instead of transporting N160)."""
    ub = json.loads(I["frozen"]["unblind_comparison.json"]["text"])
    out = {}
    for sc in ("mu_mt", "mu2_1"):
        m = 0.0
        for n, src in (("N44-prod", "N44-prod"), ("N34-prod", "N34-prod"), ("N34-lam4", "N34-lam4"), ("N52-lam6", "N52-lam6"), ("N44-boxu3p6", "N44-boxu3p6-steward")):
            a = tl["eleven_graph_total"][sc]["by_native_run"][n]["native_minus_substituted"]
            b = ub["eleven_graph_total"][sc][src]["native_minus_with_independent_boxes"]
            m = max(m, max(abs(a[f] - b[f]) for f in FIELDS))
        out[sc] = {"max_abs_diff_native_minus_substituted": m}
    L.require(out["mu_mt"]["max_abs_diff_native_minus_substituted"] < 1e-20, "mu_mt rebuild vs frozen unblinded comparison")
    L.require(out["mu2_1"]["max_abs_diff_native_minus_substituted"] < 1e-15, "mu2_1 rebuild vs frozen unblinded comparison")
    out["note"] = ("mu = m_t agrees to rounding; at mu^2 = 1 the frozen comparison used the direct N128 run, this rebuild transports the N160 central "
                   "exactly, and the difference is the N128 vs N160 quadrature difference")
    return out


def canon(o):
    return json.dumps(o, indent=1, sort_keys=True, default=float) + "\n"


def mutations(I):
    import copy
    out = {}
    def run(name, mut):
        J = copy.deepcopy(I)
        mut(J)
        Lm = Ledger()
        try:
            r, _ = build(J, Lm)
            changed = canon(r) != (HERE / "results.json").read_text()
        except Exception as e:  # noqa: BLE001
            out[name] = f"rejected ({type(e).__name__})"
            return
        out[name] = "rejected: " + Lm.failures[0] if Lm.failures else ("changes results" if changed else "NOT DETECTED")
    def swap(J):
        r = json.loads(J["frozen"]["runs/" + CENTRAL + ".json"]["text"])
        a, b = r["words"]["ta~G~H~atb"]["BstarM1_raw"], r["words"]["ta~H~G~atb"]["BstarM1_raw"]
        r["words"]["ta~G~H~atb"]["BstarM1_raw"], r["words"]["ta~H~G~atb"]["BstarM1_raw"] = b, a
        J["frozen"]["runs/" + CENTRAL + ".json"]["text"] = json.dumps(r)
    def perturb(J):
        r = json.loads(J["frozen"]["runs/" + CENTRAL + ".json"]["text"])
        v = r["words"]["ta~G~H~atb"]["BstarM1_raw"]["1"]; v[0] *= 1 + 1e-3
        J["frozen"]["runs/" + CENTRAL + ".json"]["text"] = json.dumps(r)
    def conj_eps1(J):
        r = json.loads(J["frozen"]["runs/" + CENTRAL + ".json"]["text"])
        v = r["words"]["ta~H~G~atb"]["BstarM1_raw"]["1"]; v[1] = -v[1]
        J["frozen"]["runs/" + CENTRAL + ".json"]["text"] = json.dumps(r)
    def wrong_sheet_central(J):
        J["frozen"]["runs/" + CENTRAL + ".json"]["text"] = J["frozen"]["runs/1tev-mt-N96-l4-wrongsheet.json"]["text"]
    def shrink_err(J):
        J["results11"]["evidence"]["error_model"]["authors"]["mu_mt"]["raw"]["0"]["modelled_absolute_error"][1] = 1e-14
    def fresh_drift(J):
        r = json.loads(J["fresh"]["runs/" + CENTRAL + ".json"]["text"])
        r["words"]["ta~H~G~atb"]["BstarM1_raw"]["1"][0] += 1e-13
        J["fresh"]["runs/" + CENTRAL + ".json"]["text"] = json.dumps(r)
    def drop_triangle(J):
        r = json.loads(J["frozen"]["runs/" + CENTRAL + ".json"]["text"])
        r["soft_triangle"]["C0_raw_eps_-1_0_1"][0] = [0.0, 0.0]
        J["frozen"]["runs/" + CENTRAL + ".json"]["text"] = json.dumps(r)
    for name, f in (("swap D125/D126 independent values", swap), ("perturb D125 eps^1 by 1e-3", perturb),
                    ("conjugate D126 eps^1", conj_eps1), ("wrong-sheet run as central", wrong_sheet_central),
                    ("shrink published mu_mt raw 2Im error to 1e-14", shrink_err), ("fresh rerun drifts by 1e-13", fresh_drift),
                    ("drop soft-triangle eps^-1 piece", drop_triangle)):
        run(name, f)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--mutations", action="store_true")
    ap.add_argument("--fresh", help="check another rerun bundle (collect.py output) instead of data/fresh-runs.json.gz")
    a = ap.parse_args()
    L = Ledger()
    I = load_inputs(L, a.fresh)
    res, dt = build(I, L)
    if a.mutations:
        for k, v in mutations(I).items():
            print(f"{k:48s} {v}")
        return
    text = canon(res)
    if a.write:
        (HERE / "results.json").write_text(text)
    elif not a.fresh:
        L.require(text == (HERE / "results.json").read_text(), "results.json differs from rebuild")
    if L.failures:
        print("FAIL"); [print(" -", f) for f in L.failures]; sys.exit(1)
    t = res["two_loop"]["eleven_graph_total"]
    for sc in ("mu_mt", "mu2_1"):
        print(sc, {f: round(v["ratio_to_published_error"], 4) for f, v in t[sc]["N44_vs_published_error"].items()})
    print(res["eps1_term"]["corrected_statement"])
    print(f"OK ({dt:.2f} s)")


if __name__ == "__main__":
    main()
