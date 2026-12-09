"""Steward-side extraction of the public native-149 / native-101 (T1[17], T1[22]) fixtures from the frozen campaign.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) coefficients of the complete grouped native-247 row on the single raw direction
                           X149 = I149(D3^2) and X101 = I101(D3^2): column 16 (total and induced, both flavours), the
                           spin/orientation columns (n_l^0 and n_l^1 column 19, c' column 1; total kind), the five-line mid
                           functions A/B of 151, 181, 213 (target 149) and 117, 229 (target 101), the CRT prime lists,
                           heights and the chain configuration (private input names and their SHA-256 only)
    ledger.json.gz         fresh-field modular share ledgers of the chain (default, alternate pivoting, k-alt ordering,
                           non-feeding parent, doubled parents, truncated mid parents, dropped mids) and the modular share
                           pole files
    paper-tables.json      literal T1 propagators, all 111 basis.m topologies, rows 17 and 22, the sqrtG3 radicand
    producer.json          the producer's own numbers (comparison only)
    review.json            the independent reviewer's frozen numbers and statements (comparison / disclosure only)

were cut from the read-only campaign directories.  It needs the untracked campaign tree, passed explicitly:

    python3 -B -I reduction/sector247_common_native149_101/build.py --campaign CHECKS_DIR [--output-dir DIR]

Only numbers and short structured statements are copied; no log, receipt or script text of the private campaign is shipped.
Every copied JSON subtree is checked to keep its numeric leaves unchanged, and every shipped text must pass the privacy scan
of release.py.  Binary products (pickles) are not shipped; their digests are listed in provenance.json.
"""
import argparse
import gzip
import hashlib
import json
import pickle
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROD = "native-campaign/gg-common-native149-101-8RqVkuB4"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW = f"{PM}/gg-common-native149-101-independent-20261209T1942Z"
MILESTONES = {
    "producer": (f"{PM}/milestones/gg-common-native149-101.json",
                 "c2ba1ca30504ec9872002941cab28a75210688cc811d9735ec5f9e37fe4b4f94"),
    "cluster": (f"{PM}/milestones/gg-common-native149-101-cluster.json",
                "1f7cf9fc8e8be6eb9adce1cff1be792f3bcebec58eb0fbd0d405edbb79b07311"),
    "independent": (f"{PM}/milestones/gg-common-native149-101-independent.json",
                    "7a431d4d8b3d9347b60d7cf2ed1692c64216f9933d785ee216033c39f9c24d74"),
}
FETCHED_MANIFEST = (f"{PROD}/cluster/fetched/outputs.sha256",
                    "16701763f4231f2e7e764baae0e79396f2e2d45df586e993f222e3c7fe7f4b5e")
BLIND_PIN = "23cc2772cd8aca08829809f5b2e9af559384b7decd40d27e157e635f87c5c197"
NAMES = {"149": ("X149", "A151", "B151", "A181", "B181", "A213", "B213"), "101": ("X101", "A117", "B117", "A229", "B229")}
LEDGERS = {"149": {"default": "x-main149", "alternate_pivoting": "x-alt149", "k_alt_ordering": "x-kalt149",
                   "nonfeeding_plus231": "x-ctl231-149", "negative_double245": "neg149-double245",
                   "negative_double215": "neg149-double215", "negative_double183": "neg149-double183",
                   "negative_trunc151": "neg149-trunc151", "negative_trunc181": "neg149-trunc181",
                   "negative_trunc213": "neg149-trunc213"},
           "101": {"default": "x-main101", "alternate_pivoting": "x-alt101", "k_alt_ordering": "x-kalt101",
                   "nonfeeding_plus215": "x-ctl215-101", "negative_double245": "neg101-double245",
                   "negative_double231": "neg101-double231", "negative_double119": "neg101-double119",
                   "negative_trunc103": "neg101-trunc103", "negative_trunc117": "neg101-trunc117",
                   "negative_trunc229": "neg101-trunc229"}}
DROPS = {"149": ("neg149-drop151", "neg149-drop181", "neg149-drop213"),
         "101": ("neg101-drop103", "neg101-drop117", "neg101-drop229")}
POLES = ("poles-main149", "poles-kalt149", "poles-main101", "poles-kalt101")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frac_list(xs):
    return [str(Fraction(x)) for x in xs]


def numeric_leaves(o, out):
    if isinstance(o, dict):
        for v in o.values():
            numeric_leaves(v, out)
    elif isinstance(o, list):
        for v in o:
            numeric_leaves(v, out)
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        out.append(o)
    return out


def campaign_rel(cfg_dir, rel):
    """Normalise a chain-config input path (relative to <producer>/cfg or <producer>/fit) to checks/native-campaign/..."""
    parts = []
    for p in (Path(PROD) / cfg_dir / rel).parts:
        if p == "..":
            parts.pop()
        elif p != ".":
            parts.append(p)
    rel = "/".join(parts)
    if rel.startswith(f"{PROD}/plans/"):         # the chain's own plans were produced remotely and fetched back
        rel = rel.replace(f"{PROD}/plans/", f"{PROD}/cluster/fetched/plans/")
    return "checks/" + rel


# ---------------------------------------------------------------------------------------------- fixtures
def coefficient_fixture(camp):
    d = camp / PROD
    prov = json.loads((d / "provenance.json").read_text())["inputs"]
    rec, fits, masters = {}, {}, {}
    for q, names in NAMES.items():
        main = pickle.load(open(d / f"fit/fit{q}.pkl", "rb"))     # trusted: own frozen campaign product (plain data)
        spin = pickle.load(open(d / f"fit/spin{q}.pkl", "rb"))
        for fit, tag in ((main, "main"), (spin, "spin")):
            for (key, cls, name), (num, den) in ((k, v) for k, v in fit["rec"].items() if len(k) == 3):
                f, col, kind, part = key
                assert cls == "all" and name in names, (cls, name)
                fl = "cprime" if f == "cp^0" else f
                r = rec.setdefault(f"{q}|{fl}|{col}|{kind}|{name}", {})
                r["re" if part == 0 else "im"] = [frac_list(num), frac_list(den)]
            j = json.loads((d / f"fit/{'fit' if tag == 'main' else 'spin'}{q}.json").read_text())
            fits[f"{q}|{tag}"] = {
                "crt_primes": [str(p) for p in fit["primes"]],
                "stability_primes": [str(p) for p in j["stability_primes_beyond_crt"]],
                "fresh_primes": [str(p) for p in fit["fresh"]], "fresh_primes_pass": j["fresh_primes"],
                "columns": list(fit["cols"]), "fit_points_per_prime": fit["NFIT"], "holdout_points_per_prime": fit["NHOLD"],
                "functions": j["functions"], "recorded_crt_bits": j["crt_bits"], "recorded_max_degrees": j["max_degrees"],
                "max_height_bits_all_functions": max(max(abs(x.numerator), x.denominator).bit_length()
                                                     for nd in fit["rec"].values() for x in nd[0] + nd[1])}
        cfg = main["config"]
        inputs = {}
        for src, v in cfg["sources"].items():
            for k in ("plan", "rows"):
                rel = campaign_rel("fit", v[k])
                inputs[f"source{src}_{k}"] = {"file": rel, "sha256": prov[rel]["sha256"]}
        for mid, v in cfg["mid"].items():
            rel = campaign_rel("fit", v["plan"])
            inputs[f"mid{mid}_plan"] = {"file": rel, "sha256": prov.get(rel, {}).get("sha256") or sha(camp / rel[7:])}
        rel = campaign_rel("fit", cfg["targets"][q]["plan"])
        inputs[f"target{q}_plan"] = {"file": rel, "sha256": sha(camp / rel[7:])}
        masters[q] = {"target": [list(m) for m in main["masters"][q]],
                      "mid": {k: [list(m) for m in v] for k, v in main["mid_masters"].items()},
                      "chain_sources": list(main["sources"]),
                      "mid_routing": {k: list(v["from"]) for k, v in cfg["mid"].items()},
                      "raw_direction_X": cfg["targets"][q]["X"],
                      "chain_inputs_private_pinned": inputs}
        # the producer's own X fixture must be the same rational functions
        fx = json.loads(gzip.decompress((d / f"out/top{q}-coefficients.json.gz").read_bytes()))
        n = 0
        for key, v in fx["rows"].items():
            _, f, col, kind, cls = key.split("|")
            for part in ("re", "im"):
                a = rec[f"{q}|{f}|{col}|{kind}|X{q}"][part]
                b = v[f"X_{part}"]
                assert [[Fraction(x) for x in y] for y in a] == [[Fraction(x) for x in y] for y in b], (key, part)
                n += 1
        assert n == 8, n
    return {
        "schema": "ttH-common247-native149-101-exact-coefficients-v1",
        "convention": ("top(native q) = A_q * X_q on the fixed 500 GeV crossed paper chart (m_t = 1) with one raw direction "
                       "per target: X149 = I149(D3^2) = T1[17] / (eps^3 c17), c17 = qsq + v12 - v34 (native 149 = D1 D3 D5 "
                       "D8 = T1 sector 85) and X101 = I101(D3^2) = T1[22] / (eps^3 sqrtG3), principal positive sqrtG3 "
                       "(native 101 = D1 D3 D6 D7 = T1 sector 147). Records hold (re, im) of each coefficient as exact "
                       "[numerator, denominator] lists ascending in eps. Key target|flavour|column|kind|function; flavour "
                       "n_l^1 = D0937+D0939, n_l^0 = D0496, cprime = c' chain; column 16 = Born route A central value, 19 = "
                       "n_l^1 D0939-D0937 orientation / n_l^0 packed 2c'+3c'eps, cprime column 1 = c'. Kind total = all "
                       "weighted 247 words, induced = eight-line upper-row tails; direct = total - induced is formed exactly "
                       "by the replay (column 16 only; the spin fits are total kind). Only the complete grouped class is "
                       "shipped; A/B 151, 181, 213, 117, 229 are the five-line mid functions (UNIT/DOT3) of the same chain; "
                       "mid 103 is master-free."),
        "native_masters": masters,
        "fits": fits,
        "records": dict(sorted(rec.items())),
        "sources_private_pinned": {f"checks/{PROD}/{p}": sha(d / p) for q in NAMES for p in
                                   (f"fit/fit{q}.pkl", f"fit/spin{q}.pkl", f"out/top{q}-coefficients.json.gz")},
    }


def ledger_fixture(camp):
    d = camp / PROD / "cluster/fetched/checks"
    out = {"schema": "ttH-common247-native149-101-fresh-field-ledger-v1",
           "note": ("chain evaluations of the single-source shares at primes and regulators outside every fit; key "
                    "repr((prime, eps, ((flavour, column, kind, part), source, function)))"), "runs": {}, "drops": {},
           "poles": {}}
    for q, runs in LEDGERS.items():
        for name, stem in runs.items():
            j = json.loads((d / f"{stem}.json").read_text())
            out["runs"][f"{q}|{name}"] = {"file": f"checks/{PROD}/cluster/fetched/checks/{stem}.json",
                                         "sha256": sha(d / f"{stem}.json"), "config": Path(j["config"]).name,
                                         "mutate": j["mutate"], "primes": j["primes"], "eps": j["eps"],
                                         "groups_recorded": j["groups"], "error": j.get("error"), "shares": j["shares"]}
        for stem in DROPS[q]:
            j = json.loads((d / f"{stem}.json").read_text())
            out["drops"][f"{q}|{stem}"] = {"file": f"checks/{PROD}/cluster/fetched/checks/{stem}.json",
                                          "sha256": sha(d / f"{stem}.json"), "mutate": j["mutate"],
                                          "error": j.get("error"), "groups_recorded": j["groups"]}
    for stem in POLES:
        j = json.loads((d / f"{stem}.json").read_text())
        out["poles"][stem] = {"file": f"checks/{PROD}/cluster/fetched/checks/{stem}.json", "sha256": sha(d / f"{stem}.json"),
                              "config": Path(j["config"]).name} | {k: j[k] for k in
                                                                   ("prime", "points", "holdouts", "holdout_failures", "keys",
                                                                    "sum_of_shares_equals_all_laurent_coeffs",
                                                                    "lowest_order_over_all_keys")}
    return out


def basis_rows(text):
    return [line.strip().rstrip(",") for line in text.splitlines() if "Topology[" in line]


def paper_tables(camp):
    anc = camp / "oracle/two-loop/2312.08131v2"
    rows = basis_rows((anc / "anc/T1/basis.m").read_text())
    roots = (anc / "anc/roots.m").read_text()
    m = re.search(r"sqrtG3\s*->\s*root\[(.*?)\]", roots)
    tex = (anc / "integral_families.tex").read_text().splitlines()
    i = next(k for k, line in enumerate(tex) if "label{eq:T1props}" in line)
    return {
        "schema": "ttH-common247-native149-101-paper-tables-v1",
        "source": ("arXiv:2312.08131v2 ancillary files anc/T1/basis.m, anc/roots.m and the T1 propagator definition "
                   "eq:T1props of integral_families.tex (literal text)"),
        "basis_sha256": sha(anc / "anc/T1/basis.m"), "roots_sha256": sha(anc / "anc/roots.m"),
        "tex_sha256": sha(anc / "integral_families.tex"),
        "T1_propagators_tex": [" ".join(x.split()) for x in tex[i - 1:i + 2]],
        "T1_propagators": {"rho1": ["l1", 0], "rho2": ["l1+p1", 1], "rho3": ["l1+p1+p2", 1], "rho4": ["l1+p1+p2+p3", 0],
                           "rho5": ["l1+l2", 0], "rho6": ["l2", 0], "rho7": ["l2+p5", 0], "rho8": ["l2+p4+p5", 0]},
        "topologies": {str(k): [int(x) for x in re.search(r"Topology\[\{([^}]*)\}", r).group(1).split(",")]
                       for k, r in enumerate(rows, 1)},
        "definitions": {"17": rows[16], "22": rows[21]},
        "radicands": {"sqrtG3": " ".join(m.group(1).split())},
    }


def producer_reference(camp):
    d = camp / PROD

    def born(doc):
        out = {}
        for col, by in doc["columns"].items():
            for kind, e in by["all"].items():
                out[f"{col.split('|')[1]}|{kind}"] = {
                    k2: e[k1] for k1, k2 in (("born_GeV_minus2_s4", "born_s4"), ("born_GeV_minus2_s0", "born_s0"),
                                             ("born_finite_exp_2gammaE_s4", "finite_exp_s4"),
                                             ("born_finite_exp_2gammaE_s0", "finite_exp_s0"),
                                             ("born_bound_finite", "bound_finite"), ("born_s4_minus_s0_max", "s4_minus_s0_max"))
                    if k1 in e}
        return out

    out = {"schema": "ttH-common247-native149-101-producer-reference-v1",
           "note": "Producer's own numbers (decimal strings as printed by the producer); used only for comparison by release.py.",
           "targets": {}, "sources_private_pinned": {}}
    for q in NAMES:
        names = (f"top{q}.json", f"top{q}-bank.json", f"spin{q}.json")
        top, bank, spin = (json.loads((d / "out" / n).read_text()) for n in names)
        out["targets"][q] = {"born_column16": born(top), "born_column16_bank_masters": born(bank),
                             "spin": {k: v for k, v in spin.items() if k not in ("spin_fit", "target")}}
        out["sources_private_pinned"] |= {f"checks/{PROD}/out/{n}": sha(d / "out" / n) for n in names}
    for name, q in (("neg101-flipG3.json", "101"), ("ctl149-uncrossed.json", "149")):
        j = json.loads((d / "out" / name).read_text())
        out["targets"][q]["control_" + name.split(".")[0]] = born(j)
        out["sources_private_pinned"][f"checks/{PROD}/out/{name}"] = sha(d / "out" / name)
    a = json.loads((d / "checks/anchor-d0409-s95.json").read_text())
    out["d0409_convention_anchor"] = {"passed": a["passed"], "max_relative_difference_all": a["max_relative_difference_all"],
                                      "sources": {k: (v["max_rel_difference"] if isinstance(v, dict) else v)
                                                  for k, v in a["sources"].items()}}
    out["sources_private_pinned"][f"checks/{PROD}/checks/anchor-d0409-s95.json"] = sha(d / "checks/anchor-d0409-s95.json")
    cen = json.loads((d / "census/census.json").read_text())
    out["census"] = {q: {"parents": t["parents"], "T1_sector": t["T1_sector"],
                         "masks_containing_target": {o: t[f"nf247_{o}"]["masks_containing_target"] for o in ("k", "kalt")},
                         "mids_fed_by": {m: v["fed_by"] for m, v in t["mids"].items()}}
                     for q, t in cen["targets"].items()}
    out["sources_private_pinned"][f"checks/{PROD}/census/census.json"] = sha(d / "census/census.json")
    costs = json.loads((d / "checks/costs.json").read_text())
    out["stage_costs"] = costs["stages"]
    out["sources_private_pinned"][f"checks/{PROD}/checks/costs.json"] = sha(d / "checks/costs.json")
    return out


def review_reference(camp):
    r = camp / REVIEW
    assert sha(r / "blind_predictions.json") == BLIND_PIN
    blind = json.loads((r / "blind_predictions.json").read_text())
    hd = json.loads((r / "analytic_masters_hd.json").read_text())
    ind = json.loads((camp / MILESTONES["independent"][0]).read_text())
    unb = json.loads((r / "unblind_verification.json").read_text())
    keep_blind = ("frozen_utc", "exact_factors", "mpmath_holdout_max_rel_err", "blind_predictions",
                  "kalt_single_parent_shares_analytic", "spin_and_orientation_induced_direct_split",
                  "S95_D0409_convention_control")
    out = {"schema": "ttH-common247-native149-101-review-reference-v1",
           "note": ("Independent reviewer's frozen numbers and statements (comparison and disclosure only; nothing here is "
                    "used as an input of the published values). The blind predictions were frozen before the reviewer "
                    "read any producer output."),
           "blind": {k: blind[k] for k in keep_blind},
           "analytic_masters_500GeV": {k: v for k, v in hd["archived_500GeV"].items()},
           "milestone": {k: ind[k] for k in ("verdict", "independent_scalar_masters_and_anchors",
                                             "uncertainty_and_spin_orientation_split_GeV_m2", "real_inconsistencies_named",
                                             "portable_publication_gates", "measured_review_costs")},
           "milestone_native_101_analytic_proof": ind["mathematical_and_combinatorial_audit"]["native_101_T1_22"]["analytic_proof_w0_and_w1_vanish"],
           "milestone_contained_231_share": ind["mathematical_and_combinatorial_audit"]["native_101_T1_22"]["contained_231_only_share_kalt_GeV_m2"],
           "unblind": {k: unb[k] for k in ("blind_vs_producer_max_rel_diff", "spin_orientation_total_max_rel_diff",
                                           "kalt_single_parent_share_sums", "T1_22_w1_analytic_deq_proof",
                                           "T1_22_w1_residual_sensitivity", "alias_degree0_degree1_bias_blind_cases")},
           "sources_private_pinned": {f"checks/{REVIEW}/{n}": sha(r / n) for n in
                                      ("blind_predictions.json", "analytic_masters_hd.json", "unblind_verification.json",
                                       "REVIEW_REPORT.md", "provenance_replay_git_audit.json")}
           | {f"checks/{MILESTONES['independent'][0]}": MILESTONES["independent"][1]}}
    out["milestone"]["reviewer_role"] = ind["reviewer"]["role"]
    # numeric leaves of every copied subtree are the reviewer's own (checked)
    for src, dst in ((blind, out["blind"]), (hd["archived_500GeV"], out["analytic_masters_500GeV"])):
        assert numeric_leaves({k: src[k] for k in dst}, []) == numeric_leaves(dst, [])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path, help="the untracked checks/ directory")
    ap.add_argument("--output-dir", type=Path, default=HERE)
    a = ap.parse_args()
    camp = a.campaign.resolve()
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)
    for k, (rel, pin) in list(MILESTONES.items()) + [("fetched", FETCHED_MANIFEST)]:
        assert sha(camp / rel) == pin, f"{k} receipt changed"

    def gzdump(obj, name):
        (out / name).write_bytes(gzip.compress(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode(), 9, mtime=0))

    gzdump(coefficient_fixture(camp), "coefficients.json.gz")
    gzdump(ledger_fixture(camp), "ledger.json.gz")
    for name, obj in (("paper-tables.json", paper_tables(camp)), ("producer.json", producer_reference(camp)),
                      ("review.json", review_reference(camp))):
        (out / name).write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    names = ("coefficients.json.gz", "ledger.json.gz", "paper-tables.json", "producer.json", "review.json")
    print(json.dumps({p: sha(out / p) for p in names}, indent=1))


if __name__ == "__main__":
    main()
