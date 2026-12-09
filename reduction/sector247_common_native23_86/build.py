"""Steward-side extraction of the public native-23 / native-86 (T1[20], T1[21]) fixtures from the frozen campaign products.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) coefficients of the complete grouped native-247 row on the single raw direction of
                           native mask 23 (X23) and of native mask 86 (X86): column 16 (total and induced, both flavours),
                           the spin/orientation columns (19 and the c' column 1, total kind), the five-line mid functions
                           A/B of 87, 151 (target 23) and 87, 214 (target 86) as a cross-package control, and the CRT
                           prime lists and heights of the four fits
    ledger.json.gz         fresh-field modular share ledgers of the chain (default, alternate pivoting, k-alt ordering,
                           doubled sources, non-feeding parents, single-parent mid routing, dropped mids) and the
                           modular share pole files, used for the exact mod-p checks of release.py
    paper-tables.json      literal T1 propagators, all 111 basis.m topologies, rows 20 and 21
    producer.json          the producer's own Born numbers, spin numbers and S95 control (comparison only)
    review.json            the reviewer's frozen numbers that release.py re-scores (blind central values, the
                           raw-packet induced/direct spin split, the mass entries; comparison only)
    evidence.json.gz       sanitized copies of every producer, cluster and reviewer receipt, log and script, each
                           pinned to the SHA-256 of its immutable original

were cut from the read-only campaign directories.  It needs the untracked campaign tree, passed explicitly:

    python -B -I reduction/sector247_common_native23_86/build.py --campaign CHECKS_DIR [--output-dir DIR]

The sanitizer and the forbidden-pattern list are the public ones of reduction/sector247_common_native165/build.py
(imported read-only).  Sanitization only rewrites strings; every numeric leaf of every JSON file is checked to be
unchanged.  Binary products (pickles, gz fixtures) are not shipped; their digests are.
"""
import argparse
import gzip
import hashlib
import importlib.util
import json
import pickle
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
_spec = importlib.util.spec_from_file_location("native165_build", ROOT / "reduction/sector247_common_native165/build.py")
B165 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(B165)
privacy_hits, numeric_leaves = B165.privacy_hits, B165.numeric_leaves
# One extra rule on top of the public native-165 rules: a bare remote mount point (df output, "storage" after a
# slash) at a word end.  Further narrow rules for non-path text that the public absolute-path detector would flag:
# a division by a propagator in prose ("slash z5"), a reviewer's privacy regex listing path prefixes, a bare "tmp"
# directory in prose and a literal "wk" subdirectory substring filter in a producer script.
# Fragments written {~...~} are stored reversed and decoded at run time (B165.decode), as in native165/build.py.
# provider_model (added 2026-12-09): the reviewer's provider/model name in its own report and milestone, which the
# first release shipped in clear inside the sanitized evidence texts.
EXTRA_SANITIZE_STORED = (("remote_mount", r"(?<![\w/<])\/storage\b", "<remote-mount>"),
                         ("math_division", r"(?<=\s)\/(?=z\d\b)", "/ "),
                         ("path_prefix_regex", r"\(\?:\/{~derahs~}/\|[^)]*\)", "(?:<private-path-prefixes>)"),
                         ("tmp_prose", r"(?<=\s)\/tmp\b", "<tmp>"),
                         ("subdir_literal", r'"\/wk/"', '"<wk-subdir>"'),
                         ("provider_model", r"(?i)\b{~inimeg~}(?: [0-9.]+)?(?: [A-Z][a-z]+)?(?: \([A-Za-z]+\))?",
                          "<provider-model>"))
EXTRA_SANITIZE = tuple((name, B165.decode(rx), rep) for name, rx, rep in EXTRA_SANITIZE_STORED)


# Concurrent private lanes (other native targets still in progress) must not be published: their names, campaign
# directories, scheduler jobs and status lines.  JSON entries keyed by such a lane, and the reviewer's whole inventory
# of private milestones (status lines of unpublished lanes), are dropped (their numeric leaves go with them and are
# counted); every remaining mention is replaced by a neutral token.
# Native masks already named in public Git objects (or this release); any other "nativeN" token is a private lane.
PUBLIC_NATIVE_CORES = frozenset({"0", "23", "86", "23-86", "31", "33", "87", "165", "213", "215", "244", "247", "247-245", "254"})
NATIVE_TOKEN = r"(?:gg-common-)?native(\d+(?:-\d+(?![A-Za-z]))?)(?:-[A-Za-z0-9]+)?(?:-cluster)?(?:\.json)?"
# Scheduler jobs of concurrent private lanes, by SHA-256 of the decimal id only (the ids are not written anywhere).
CONCURRENT_JOB_SHA256 = frozenset({
    "f492973ec7b780f6b9557033dc8e00a75369859f3b65552f33e37d1429f59f83",
    "cd7493e48e462023c5028058b04a42268c40368d0435c4ee06aa1a5dd236625c",
    "c3358d782769e4204b2a718bdd9958f1c4e9eea3ccb0bf4b135ea508846bbae7",
    "64ecc8730f5810c4566a8a727f7bff1e548e0deb4610c6485209edc7eb27369a",
    "451748528df8b3d720fd4c85b334aa866a42c2d3ff4e195a0779636abe51a045",
})


def private_native(match):
    return match.group(1) not in PUBLIC_NATIVE_CORES


def concurrent_job(token):
    return hashlib.sha256(token.encode()).hexdigest() in CONCURRENT_JOB_SHA256


def drop_lane_entries(obj):
    import re
    dropped = []
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            m = re.fullmatch(NATIVE_TOKEN, k)
            if (m and private_native(m)) or k == "private_milestones_inventory":
                dropped.append(k)
                continue
            out[k], d = drop_lane_entries(v)
            dropped += d
        return out, dropped
    if isinstance(obj, list):
        res = [drop_lane_entries(v) for v in obj]
        return [r[0] for r in res], [x for r in res for x in r[1]]
    return obj, []


def redact_lanes(text, is_json):
    import re
    counts = {}
    if is_json:
        obj = json.loads(text)
        pruned, dropped = drop_lane_entries(obj)
        if dropped:
            counts["concurrent_lane_json_entries_dropped"] = len(dropped)
            text = json.dumps(pruned, indent=1) + "\n"
    n = [0, 0]

    def lane(m):
        if private_native(m):
            n[0] += 1
            return "<concurrent-private-lane>"
        return m.group(0)

    def job(m):
        if concurrent_job(m.group(0)):
            n[1] += 1
            return "<concurrent-job>"
        return m.group(0)

    text = re.sub(NATIVE_TOKEN, lane, text)
    # the rows a concurrent lane works on are part of its private status: fold "<lane> [a,b]" (any quoting) as well
    text, k = re.subn(r'<concurrent-private-lane>(`?"?:?\s*`?)\[[\d,\s]*\]`?', r"<concurrent-private-lane>\1<rows>", text)
    if k:
        counts["concurrent_lane_rows"] = k
    text = re.sub(r"\b\d{8}\b", job, text)
    for name, k in (("concurrent_lane", n[0]), ("concurrent_job", n[1])):
        if k:
            counts[name] = k
    return text, counts


def sanitize_text(text):
    import re
    text, counts = B165.sanitize_text(text)
    for name, rx, rep in EXTRA_SANITIZE:
        text, n = re.subn(rx, rep, text)
        if n:
            counts[name] = n
    return text, counts

PROD = "native-campaign/gg-common-native23-86-Sfwrqqxk"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW = f"{PM}/gg-common-native23-86-independent-20261209T1740Z"
MILESTONES = {
    "producer": (f"{PM}/milestones/gg-common-native23-86.json",
                 "770ace3ad8717ed7796cfdb101672823d0d3d4debf3b47b41c96793e31a1bb70"),
    "cluster": (f"{PM}/milestones/gg-common-native23-86-cluster.json",
                "c57d4dde3322a7aca3dd72c1e2d631eb9744e7106aa37ce49e96e48e934726c7"),
    "independent": (f"{PM}/milestones/gg-common-native23-86-independent.json",
                    "67666a072312ab6d7398a382d5c5a77bdc0551c721abcb735f7e04eb9ef05391"),
}
BLIND_PIN = "27e4097340199bd0ec5cd0f67c9598eab9dee57f6cbee2f7344c7f3944dfddb4"
UPSTREAM_SCRIPTS = ("native-campaign/gg-common-lower-YCXvWH4s/contractL.py",)
TARGETS = {"23": ("X23", "A87", "B87", "A151", "B151"), "86": ("X86", "A87", "B87", "A214", "B214")}
LEDGERS = {"23": {"default": "x-main-23", "alternate_pivoting": "x-alt-23", "k_alt_ordering": "x-kalt-23",
                  "negative_double119": "neg-double119-23", "negative_double183": "neg-double183-23",
                  "negative_double215": "neg-double215-23", "nonfeeding_plus246": "nonfeed-plus246-23",
                  "negative_mid55_from119_only": "neg-from55only119-23"},
           "86": {"default": "x-main-86", "alternate_pivoting": "x-alt-86", "k_alt_ordering": "x-kalt-86",
                  "negative_double119": "neg-double119-86", "negative_double215": "neg-double215-86",
                  "negative_double246": "neg-double246-86", "nonfeeding_plus183": "nonfeed-plus183-86",
                  "negative_mid118_from119_only": "neg-from118only119-86"}}
DROPS = {"23": ("neg-drop55-23", "neg-drop87-23", "neg-drop151-23"), "86": ("neg-drop87-86", "neg-drop118-86", "neg-drop214-86")}
POLES = ("poles-main-23", "poles-kalt-23", "poles-main-86", "poles-kalt-86")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frac_list(xs):
    return [str(Fraction(x)) for x in xs]


# ---------------------------------------------------------------------------------------------- fixtures
def coefficient_fixture(camp):
    d = camp / PROD
    rec, fits, masters = {}, {}, {}
    for q, names in TARGETS.items():
        main = pickle.load(open(d / f"fit/fit{q}.pkl", "rb"))     # trusted: own frozen campaign product (plain data)
        spin = pickle.load(open(d / f"fit/spin{q}.pkl", "rb"))
        for fit, tag in ((main, "main"), (spin, "spin")):
            for (key, cls, name), (num, den) in ((k, v) for k, v in fit["rec"].items() if len(k) == 3):
                f, col, kind, part = key
                if cls != "all" or name not in names:
                    continue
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
        masters[q] = {"target": [list(m) for m in main["masters"][q]],
                      "mid": {k: [list(m) for m in v] for k, v in main["mid_masters"].items()},
                      "chain_sources": list(main["sources"])}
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
        "schema": "ttH-common247-native23-86-exact-coefficients-v1",
        "convention": ("top(native q) = A_q * X_q on the fixed 500 GeV crossed paper chart (m_t = 1) with one raw direction "
                       "per target: X23 = (1 - 5 eps + 6 eps^2) UNIT23 = T1[20]/eps^2 (native 23 = D1 D2 D3 D5 = T1 sector "
                       "89) and X86 = c21 D3dot86 = T1[21]/eps^3 (native 86 = D2 D3 D5 D7 = T1 sector 90, D3 dotted), "
                       "c21 = qsq - v15 + v23. Records hold (re, im) of each coefficient as exact [numerator, "
                       "denominator] lists ascending in eps. Key target|flavour|column|kind|function; flavour n_l^1 = "
                       "D0937+D0939, n_l^0 = D0496, cprime = c' chain; column 16 = Born route A central value, 19 = "
                       "n_l^1 D0939-D0937 orientation / n_l^0 packed 2c'+3c'eps, cprime column 1 = c'. Kind total = all "
                       "weighted 247 words, induced = eight-line upper-row tails; direct = total - induced is formed "
                       "exactly by the replay (column 16 only; the spin fits are total kind). Only the complete grouped "
                       "class ('all') is shipped; A/B 87, 151, 214 are the five-line mid functions (UNIT/DOT3) of the "
                       "same chain."),
        "native_masters": masters,
        "fits": fits,
        "records": dict(sorted(rec.items())),
        "sources": {f"checks/{PROD}/{p}": sha(d / p) for q in TARGETS for p in
                    (f"fit/fit{q}.pkl", f"fit/spin{q}.pkl", f"out/top{q}-coefficients.json.gz")},
    }


def ledger_fixture(camp):
    d = camp / PROD / "cluster/fetched/checks"
    out = {"schema": "ttH-common247-native23-86-fresh-field-ledger-v1",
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


def paper_tables(camp):
    p = B165.paper_tables(camp)
    rows = B165.basis_rows((camp / "oracle/two-loop/2312.08131v2/anc/T1/basis.m").read_text())
    p["schema"] = "ttH-common247-native23-86-paper-tables-v1"
    p["source"] = ("arXiv:2312.08131v2 ancillary file anc/T1/basis.m and the T1 propagator definition eq:T1props of "
                   "integral_families.tex (literal text)")
    p["definitions"] = {"20": rows[19], "21": rows[20]}
    p.pop("radicands")
    p.pop("roots_sha256")
    return p


def producer_reference(camp):
    d = camp / PROD

    def born(doc):
        out = {}
        for col, by in doc["columns"].items():
            for kind, e in by["all"].items():
                out[f"{col.split('|')[1]}|{kind}"] = {
                    "born_s4": e["born_GeV_minus2_s4"], "born_s0": e["born_GeV_minus2_s0"],
                    "finite_exp_s4": e["born_finite_exp_2gammaE_s4"], "finite_exp_s0": e["born_finite_exp_2gammaE_s0"],
                    "bound_finite": e.get("born_bound_finite"), "s4_minus_s0_max": e["born_s4_minus_s0_max"]}
        return out

    out = {"schema": "ttH-common247-native23-86-producer-reference-v1",
           "note": "Producer's own numbers; used only for comparison by release.py.", "targets": {}, "sources": {}}
    for q in TARGETS:
        names = (f"top{q}.json", f"top{q}-bank.json", f"top{q}-direct.json", f"spin{q}.json")
        top, bank, direct, spin = (json.loads((d / "out" / n).read_text()) for n in names)
        out["targets"][q] = {"born_column16": born(top), "born_column16_bank_masters": born(bank),
                             "born_column16_direct_masters": born(direct),
                             "spin": {k: v for k, v in spin.items() if k not in ("spin_fit", "target")}}
        out["sources"] |= {f"checks/{PROD}/out/{n}": sha(d / "out" / n) for n in names}
    s95 = json.loads((d / "controls/s95-rows20-21.json").read_text())
    out["s95_control"] = {k: {"max_relative_difference": v["max_relative_difference"], "passed": v["passed"]}
                          for k, v in s95["variants"].items()}
    out["sources"][f"checks/{PROD}/controls/s95-rows20-21.json"] = sha(d / "controls/s95-rows20-21.json")
    ref = json.loads((d / "ref/direct.json").read_text())
    out["direct_reference"] = {"T1_20_closed_form": ref["T1_20_closed_form"], "T1_21_direct": ref["T1_21_direct"],
                               "T1_21_lambda_spread": ref["T1_21_lambda_spread"], "method": ref["method"]}
    out["sources"][f"checks/{PROD}/ref/direct.json"] = sha(d / "ref/direct.json")
    return out


def review_reference(camp):
    r = camp / REVIEW
    assert sha(r / "blind_predictions.json") == BLIND_PIN
    blind = json.loads((r / "blind_predictions.json").read_text())
    spin = json.loads((r / "spin_precision_and_extra_checks.json").read_text())
    ind = json.loads((camp / MILESTONES["independent"][0]).read_text())
    return {"schema": "ttH-common247-native23-86-review-reference-v1",
            "note": ("Reviewer's frozen numbers (comparison only). The binary64-mass entries of blind_predictions.json and "
                     "spin_precision_and_extra_checks.json were computed with a wrong constant (see release.py "
                     "mass_control); they are kept verbatim and superseded, never used as a result."),
            "blind_born_predictions_GeV_m2": blind["blind_born_predictions_GeV_m2"],
            "blind_frozen_utc": blind.get("frozen_utc"),
            "independent_analytic_masters_500GeV": blind["independent_analytic_masters_500GeV"],
            "spin_precision_audit": spin["spin_orientation_precision_audit"],
            "spin_extra": {k: spin[k] for k in spin if k != "spin_orientation_precision_audit"},
            "milestone_mass_entries": {row: ind["uncertainty_and_spin_orientation_audit"]["hierarchy_of_scales_GeV_m2_finite_raw"][row]["mt_decimal_vs_binary64"]
                                       for row in ("T1_20", "T1_21")},
            "milestone_hierarchy": ind["uncertainty_and_spin_orientation_audit"]["hierarchy_of_scales_GeV_m2_finite_raw"],
            "sources": {f"checks/{REVIEW}/{n}": sha(r / n) for n in ("blind_predictions.json", "spin_precision_and_extra_checks.json")}
            | {f"checks/{MILESTONES['independent'][0]}": MILESTONES["independent"][1]}}


def evidence_bundle(camp):
    files = {}
    rels = [v[0] for v in MILESTONES.values()]
    d = camp / PROD
    for p in sorted(d.rglob("*")):
        if p.is_file() and p.suffix not in (".pkl", ".gz") and "__pycache__" not in p.parts:
            rels.append(str(p.relative_to(camp)))
    rels += sorted(str(p.relative_to(camp)) for p in (camp / REVIEW).iterdir()
                   if p.is_file() and p.suffix in (".py", ".json", ".md", ".sha256"))
    rels += list(UPSTREAM_SCRIPTS)
    seen = {}
    for rel in rels:
        raw = (camp / rel).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if digest in seen:      # byte-identical copy (early/fetched/checks mirrors): pin it, ship the text once
            files["checks/" + sanitize_text(rel)[0]] = {"original_sha256": digest, "duplicate_of": seen[digest]}
            continue
        seen[digest] = "checks/" + sanitize_text(rel)[0]
        text = raw.decode()
        is_json = rel.endswith(".json")
        redacted, lane_counts = redact_lanes(text, is_json)
        clean, counts = sanitize_text(redacted)
        counts |= lane_counts
        entry = {"original_sha256": hashlib.sha256(raw).hexdigest(),
                 "sanitized_sha256": hashlib.sha256(clean.encode()).hexdigest(),
                 "replacements": counts, "text": clean}
        if is_json:
            a, b = drop_lane_entries(json.loads(text))[0], json.loads(clean)
            assert numeric_leaves(a, []) == numeric_leaves(b, []), f"sanitizer changed a numeric leaf in {rel}"
            entry["numeric_leaves_unchanged"] = len(numeric_leaves(a, []))
            removed = len(numeric_leaves(json.loads(text), [])) - len(numeric_leaves(a, []))
            if removed:
                entry["numeric_leaves_removed_with_concurrent_lane_entries"] = removed
        import re
        assert not any(private_native(m) for m in re.finditer(NATIVE_TOKEN, clean)), f"private lane left in {rel}"
        hits = privacy_hits(clean)
        assert not hits, (rel, hits[:3])
        files["checks/" + sanitize_text(rel)[0]] = entry
    for k, (rel, pin) in MILESTONES.items():
        assert files["checks/" + rel]["original_sha256"] == pin, f"{k} receipt is not the reviewed pin"
    binaries = {"checks/" + str(p.relative_to(camp)): sha(p) for base in (d, camp / REVIEW) for p in sorted(base.rglob("*"))
                if p.is_file() and p.suffix in (".pkl", ".gz")}
    return {"schema": "ttH-common247-native23-86-evidence-v1",
            "sanitizer": {"source": "reduction/sector247_common_native165/build.py (public, imported read-only)",
                          "rules": [[n, rx, rep] for n, rx, rep in B165.SANITIZE_STORED + EXTRA_SANITIZE_STORED],
                          "forbidden": list(B165.FORBIDDEN_STORED), "extra_forbidden": list(B165.EXTRA_FORBIDDEN_STORED),
                          "encoding": "fragments written {~...~} are stored reversed; decode() in native165/build.py restores them",
                          "concurrent_lanes": {"rules": [["private_native_token", NATIVE_TOKEN, "core not in " + ",".join(sorted(PUBLIC_NATIVE_CORES))], ["concurrent_job", "8-digit id whose SHA-256 is pinned in build.py"]],
                                               "statement": ("other native targets still in private progress are not published: "
                                                             "JSON entries keyed by such a lane and the reviewer's "
                                                             "private_milestones_inventory are dropped whole (counted per "
                                                             "file), every other mention becomes a neutral token")},
                          "statement": ("strings only, apart from the dropped concurrent-lane entries; every remaining JSON "
                                        "numeric/boolean/null leaf is unchanged (checked); original_sha256 pins the immutable "
                                        "private original")},
            "binary_products_not_shipped": binaries, "files": files}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path, help="the untracked checks/ directory")
    ap.add_argument("--output-dir", type=Path, default=HERE)
    a = ap.parse_args()
    camp = a.campaign.resolve()
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)
    for k, (rel, pin) in MILESTONES.items():
        assert sha(camp / rel) == pin, f"{k} receipt changed"

    def gzdump(obj, name):
        (out / name).write_bytes(gzip.compress(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode(), 9, mtime=0))

    gzdump(coefficient_fixture(camp), "coefficients.json.gz")
    gzdump(ledger_fixture(camp), "ledger.json.gz")
    gzdump(evidence_bundle(camp), "evidence.json.gz")
    for name, obj in (("paper-tables.json", paper_tables(camp)), ("producer.json", producer_reference(camp)),
                      ("review.json", review_reference(camp))):
        (out / name).write_text(json.dumps(obj, indent=1, sort_keys=True) + "\n")
    names = ("coefficients.json.gz", "ledger.json.gz", "evidence.json.gz", "paper-tables.json", "producer.json", "review.json")
    print(json.dumps({p: sha(out / p) for p in names}, indent=1))


if __name__ == "__main__":
    main()
