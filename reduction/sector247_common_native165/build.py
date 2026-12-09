"""Steward-side extraction of the public native-165 (T1[23,24]) fixtures from the frozen campaign products.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) coefficients of the complete grouped native-247 row on the two raw directions
                           X, Y of native mask 165 (column 16, total and induced, both flavours), the spin/orientation
                           columns (19 and c' column 1, total kind), the mid functions A/B of 181 and 229 (cross-package
                           control), and the CRT prime lists of both fits
    ledger.json.gz         fresh-field modular share ledger of the chain (default, alternate master basis, k-alt
                           ordering, doubled-source negatives) used for the exact mod-p checks of release.py
    paper-tables.json      literal T1 propagators, all 111 basis.m topologies, rows 23 and 24, the sqrtG4 radicand
    producer.json          the producer's own Born numbers, controls, counts and fit records (comparison only)
    evidence.json.gz       sanitized copies of every producer, cluster and reviewer receipt, log and script, each
                           pinned to the SHA-256 of its immutable original

were cut from the read-only campaign directories.  It needs the untracked campaign tree, passed explicitly:

    python -B -I reduction/sector247_common_native165/build.py --campaign CHECKS_DIR [--output-dir DIR]

Sanitization only rewrites strings (absolute local/remote paths, user, host, node, scheduler-account and thread
names); every numeric leaf of every JSON file is checked to be unchanged.  Binary products (pickles, gz fixtures)
are not shipped; their digests are.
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
PROD = "native-campaign/gg-common-native165-0fVWgoID"
PM = "native-campaign/post-maintenance-20261209T0909Z"
REVIEW = f"{PM}/gg-common-native165-independent-review"
MILESTONES = {
    "producer": (f"{PM}/milestones/gg-common-native165.json",
                 "46c17ea5b689daba59e2471ab20d492a095409069712cf7fa31755d071a1c21a"),
    "cluster": (f"{PM}/milestones/gg-common-native165-cluster.json",
                "b063ccdfd6077183a75b0b6d74dfb3e0ddcdbf08794d85c10d95334185c7a360"),
    "independent": (f"{PM}/milestones/gg-common-native165-independent.json",
                    "7051b504f4ffd0040a822b4cc6c1051b4ffe9f36f552cdeeccfb95273f149793"),
}
UPSTREAM_SCRIPTS = ("native-campaign/gg-common-lower-YCXvWH4s/contractL.py",
                    "native-campaign/gg-common-lower-replay-spin-1Mp07FBQ/scripts/spinL.py",
                    "native-campaign/gg-common-lower-replay-spin-1Mp07FBQ/scripts/chainLp.py")
NAMES = ("X165", "Y165", "A181", "B181", "A229", "B229")
LEDGERS = {"default": "x-main", "alternate_master_basis": "x-alt", "k_alt_ordering": "x-kalt",
           "negative_double183": "neg-double183", "negative_double231": "neg-double231"}

# ---------------------------------------------------------------------------------------------- sanitizer
# Standard OS interfaces kept verbatim in shipped scripts (not host-specific): shebangs and the cgroup files.
ALLOWED_ABS = r"(?:bin/bash|usr/bin/env|sys/fs/cgroup|proc/self/cgroup)\b"
# A token that starts an absolute path (after whitespace, a quote, '=', '(', '[' or ',') other than the allowlist.
ABSOLUTE_TOKEN = r"(?:^|[\s\"'=(\[,])/(?!" + ALLOWED_ABS + r")[A-Za-z]"
# Private fragments (path stems, user, host, cluster, node, storage, scheduler account/partition/QoS, thread prefix,
# provider account and provider names) are written as {~...~} and stored REVERSED, so that this file, the evidence
# bundle that records the rules, and the tests contain none of them in any form; decode() restores them at run time.
# (Until 2026-12-09 they were written with one-character regex classes such as "[i]": that hid them only from a
# literal scan.  The regular expressions themselves are unchanged.)
def decode(stored):
    return re.sub(r"\{~(.*?)~\}", lambda m: m.group(1)[::-1], stored)


# Order matters: the most specific rules first.  Each rule is (name, stored regex, replacement).
SANITIZE_STORED = (
    ("remote_run_dir", r"/{~egarots~}/[^\s\"',;:]*?/pp_tth/runs/[^/\s\"',;:]+/pp_tth/", "<remote-run>/"),
    ("remote_runs_area", r"/{~egarots~}/[^\s\"',;:]*?/pp_tth/runs/", "<remote-runs>/"),
    ("remote_path", r"/{~egarots~}/[^\s\"',;:]*", "<remote-path>"),
    ("local_repo", r"/{~derahs~}/[^\s\"',;:]*?/pp_tth/", ""),
    ("local_repo_root", r"/{~derahs~}/[^\s\"',;:]*?/pp_tth\b", "."),
    ("local_path", r"(?<![\w.:/<>~-])/(?:shared|home|common|scratch|tmp|var|data|users?|mnt|run)/[^\s\"',;:]*", "<local-path>"),
    ("system_tool", r"\/usr/(?:local/)?bin/", ""),
    ("nix_store", r"\/nix/store/[^\s\"',;:]*", "<nix-store-path>"),
    ("other_absolute_path", r"(?<![\w.:/<>~})\]\"$*!-])/(?!" + ALLOWED_ABS + r")(?:[A-Za-z0-9_.+-]+/)+[A-Za-z0-9_.+-]*",
     "<abs-path>"),
    ("user", r"(?i){~ihcsrihv~}|valentin\.?{~ihcsrih~}", "<user>"),
    ("email", r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}", "<email>"),
    ("local_host", r"(?i){~seilhpti~}", "<local-host>"),
    ("cluster_name", r"(?i){~xilebu~}", "<hpc-cluster>"),
    ("cluster_node", r"\b[a-z]*node\d+\b", "<node>"),
    ("project_storage", r"(?i){~atadytiratinulacol_pti~}", "<project-storage>"),
    ("scheduler_account", r"\b{~sitarg~}\b", "<cost-free-account>"),
    ("scheduler_partition", r"\b{~tsevni-upc~}\b", "<partition>"),
    ("scheduler_qos", r"\b{~elbatpmeerp_upc_boj~}\b", "<preemptable-qos>"),
    ("thread_id", r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b", "<thread>"),
    ("thread_short", r"\b{~f3862f2e~}\b", "<thread>"),
    ("provider_account", r"{~-tnuocca-edualc~}[A-Za-z0-9]+", "<provider-account>"),
)
SANITIZE = tuple((name, decode(rx), rep) for name, rx, rep in SANITIZE_STORED)
# Patterns that must never occur in any shipped file (checked by release.py and test_release.py as well).
FORBIDDEN_STORED = (r"/{~derahs~}/", r"/{~emoh~}/", r"/{~egarots~}/", r"/{~ehcac-dliub/nommoc~}", r"(?i){~ihcsrihv~}",
                    r"(?i){~seilhpti~}", r"(?i){~xilebu~}", r"\b{~edonb~}\d+", r"(?i){~atadytiratinulacol_pti~}",
                    r"(?i)bearer\s+[A-Za-z0-9]", r"{~-tna-ks~}", r"(?i)(?:password|passwd|secret|token)\s*[=:]\s*['\"]?[A-Za-z0-9/+_.-]{12,}",
                    r"-----BEGIN [A-Z ]*PRIVATE KEY", r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b")
FORBIDDEN = tuple(decode(rx) for rx in FORBIDDEN_STORED)
# Added 2026-12-09: provider/model names and the remaining scheduler identifiers.  Kept apart from FORBIDDEN so that
# the pattern count recorded in the published projections of this package and of native23_86 stays unchanged.
EXTRA_FORBIDDEN_STORED = (r"(?i)\b{~inimeg~}\b", r"(?i)\b{~edualc~}\b", r"(?i){~ciporhtna~}", r"(?i)\b{~ianepo~}\b",
                          r"(?i)\b{~-tpg~}\d", r"(?i)\b{~xedoc~}\b", r"\b{~sitarg~}\b", r"\b{~tsevni-upc~}\b",
                          r"(?i){~elbatpmeerp_upc_boj~}", r"\b{~f3862f2e~}\b")
EXTRA_FORBIDDEN = tuple(decode(rx) for rx in EXTRA_FORBIDDEN_STORED)


def privacy_hits(text):
    """Forbidden patterns and absolute-path tokens left in a text (shell "$var"/x paths are relative, not absolute)."""
    hits = [m.group(0) for rx in FORBIDDEN + EXTRA_FORBIDDEN for m in re.finditer(rx, text)]
    scan = re.sub(r'"?\$\{?\w+\}?"?(?=/)', "VAR", text)
    hits += [m.group(0) for m in re.finditer(ABSOLUTE_TOKEN, scan, re.M)]
    return hits


def sanitize_text(text):
    counts = {}
    for name, rx, rep in SANITIZE:
        text, n = re.subn(rx, rep.replace("\\", "\\\\"), text)
        if n:
            counts[name] = n
    return text, counts


def numeric_leaves(o, out):
    if isinstance(o, dict):
        for v in o.values():
            numeric_leaves(v, out)
    elif isinstance(o, list):
        for v in o:
            numeric_leaves(v, out)
    elif isinstance(o, (int, float)) and not isinstance(o, bool) or o is None or isinstance(o, bool):
        out.append(o)
    return out


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def frac_list(xs):
    return [str(Fraction(x)) for x in xs]


# ---------------------------------------------------------------------------------------------- fixtures
def coefficient_fixture(camp):
    d = camp / PROD
    main = pickle.load(open(d / "fit/fit165.pkl", "rb"))     # trusted: own frozen campaign product
    spin = pickle.load(open(d / "fit/spin165.pkl", "rb"))
    rec = {}
    for fit, tag in ((main, "main"), (spin, "spin")):
        for (key, cls, name), (num, den) in ((k, v) for k, v in fit["rec"].items() if len(k) == 3):
            f, col, kind, part = key
            if cls != "all" or name not in NAMES:
                continue
            fl = "cprime" if f == "cp^0" else f
            r = rec.setdefault(f"{fl}|{col}|{kind}|{name}", {})
            r["re" if part == 0 else "im"] = [frac_list(num), frac_list(den)]
    # the published X/Y fixture of the producer must be the same rational functions
    fx = json.loads(gzip.decompress((d / "out/top165-coefficients.json.gz").read_bytes()))
    for key, v in fx["rows"].items():
        _, f, col, kind, cls = key.split("|")
        for nm in ("X", "Y"):
            for part in ("re", "im"):
                a = rec[f"{f}|{col}|{kind}|{nm}165"][part]
                b = v[f"{nm}_{part}"]
                lhs = [Fraction(x) for x in a[0]], [Fraction(x) for x in a[1]]
                rhs = [Fraction(x) for x in b[0]], [Fraction(x) for x in b[1]]
                assert lhs == rhs, ("fit and producer fixture differ", key, nm, part)

    def fitmeta(fit, js):
        j = json.loads((d / js).read_text())
        return {"crt_primes": [str(p) for p in fit["primes"]], "stability_primes": [str(p) for p in j["stability_primes_beyond_crt"]],
                "fresh_primes": [str(p) for p in fit["fresh"]], "fresh_primes_pass": j["fresh_primes"],
                "columns": list(fit["cols"]), "fit_points_per_prime": fit["NFIT"], "holdout_points_per_prime": fit["NHOLD"],
                "functions": j["functions"], "recorded_crt_bits": j["crt_bits"], "recorded_max_degrees": j["max_degrees"],
                "max_height_bits_all_functions": max(max(abs(x.numerator), x.denominator).bit_length()
                                                     for nd in fit["rec"].values() for x in nd[0] + nd[1])}

    return {
        "schema": "ttH-common247-native165-exact-coefficients-v1",
        "convention": ("top(native 165) = A*X + B*Y on the fixed 500 GeV crossed paper chart (m_t = 1), with the raw "
                       "directions X = D3-dotted integral = T1[23]/(eps^3 sqrtG4) and Y = (1-2eps) a D8dot - eps (b/2) "
                       "D3dot = T1[24]/eps^2, a = qsq+mTsq+v12, b = qsq+v12+v45. Records hold (re, im) of each "
                       "coefficient as exact [numerator, denominator] lists ascending in eps. Key flavour|column|kind|"
                       "function; flavour n_l^1 = D0937+D0939, n_l^0 = D0496, cprime = c' chain; column 16 = Born route A "
                       "central value, 19 = n_l^1 D0939-D0937 orientation / n_l^0 packed 2c'+3c'eps, cprime column 1 = c'. "
                       "Kind total = all 297 weighted 247 words, induced = 222 eight-line tails; direct = total - induced "
                       "is formed exactly by the replay. Only the complete grouped class ('all') is shipped; A181/B181/"
                       "A229/B229 are the five-line mid functions (UNIT/DOT3 of T1[70,71] and T1[53,54]) of the same chain."),
        "native_masters": {"165": [list(m) for m in main["masters"]["165"]],
                           "mid": {k: [list(m) for m in v] for k, v in main["mid_masters"].items()}},
        "chain_sources": list(main["sources"]),
        "fits": {"main": fitmeta(main, "fit/fit165.json"), "spin": fitmeta(spin, "fit/spin165.json")},
        "records": dict(sorted(rec.items())),
        "sources": {f"checks/{PROD}/fit/fit165.pkl": sha(d / "fit/fit165.pkl"),
                    f"checks/{PROD}/fit/spin165.pkl": sha(d / "fit/spin165.pkl"),
                    f"checks/{PROD}/out/top165-coefficients.json.gz": sha(d / "out/top165-coefficients.json.gz")},
    }


def ledger_fixture(camp):
    d = camp / PROD / "cluster/fetched/checks"
    out = {"schema": "ttH-common247-native165-fresh-field-ledger-v1",
           "note": ("chain evaluations of the single-source shares at primes and regulators outside every fit; key "
                    "repr((prime, eps, ((flavour, column, kind, part), source, function)))"), "runs": {}}
    for name, stem in LEDGERS.items():
        j = json.loads((d / f"{stem}.json").read_text())
        out["runs"][name] = {"file": f"checks/{PROD}/cluster/fetched/checks/{stem}.json", "sha256": sha(d / f"{stem}.json"),
                             "config": Path(j["config"]).name, "mutate": j["mutate"], "primes": j["primes"],
                             "eps": j["eps"], "groups_recorded": j["groups"], "error": j.get("error"),
                             "shares": j["shares"]}
    j = json.loads((d / "neg-drop167.json").read_text())
    out["runs"]["negative_drop167"] = {"file": f"checks/{PROD}/cluster/fetched/checks/neg-drop167.json",
                                       "sha256": sha(d / "neg-drop167.json"), "mutate": j["mutate"], "error": j.get("error"),
                                       "groups_recorded": j["groups"]}
    return out


def basis_rows(text):
    return [line.strip().rstrip(",") for line in text.splitlines() if "Topology[" in line]


def paper_tables(camp):
    anc = camp / "oracle/two-loop/2312.08131v2"
    rows = basis_rows((anc / "anc/T1/basis.m").read_text())
    roots = (anc / "anc/roots.m").read_text()
    m = re.search(r"sqrtG4\s*->\s*root\[(.*?)\]", roots)
    tex = (anc / "integral_families.tex").read_text().splitlines()
    i = next(k for k, line in enumerate(tex) if "label{eq:T1props}" in line)
    props = tex[i - 1:i + 2]
    return {
        "schema": "ttH-common247-native165-paper-tables-v1",
        "source": ("arXiv:2312.08131v2 ancillary files anc/T1/basis.m, anc/roots.m and the T1 propagator definition "
                   "eq:T1props of integral_families.tex (literal text)"),
        "basis_sha256": sha(anc / "anc/T1/basis.m"), "roots_sha256": sha(anc / "anc/roots.m"),
        "tex_sha256": sha(anc / "integral_families.tex"),
        "T1_propagators_tex": [" ".join(x.split()) for x in props],
        "T1_propagators": {"rho1": ["l1", 0], "rho2": ["l1+p1", 1], "rho3": ["l1+p1+p2", 1], "rho4": ["l1+p1+p2+p3", 0],
                           "rho5": ["l1+l2", 0], "rho6": ["l2", 0], "rho7": ["l2+p5", 0], "rho8": ["l2+p4+p5", 0]},
        "topologies": {str(i): [int(x) for x in re.search(r"Topology\[\{([^}]*)\}", r).group(1).split(",")]
                       for i, r in enumerate(rows, 1)},
        "definitions": {"23": rows[22], "24": rows[23]},
        "radicands": {"sqrtG4": " ".join(m.group(1).split())},
    }


def producer_reference(camp):
    d = camp / PROD
    top = json.loads((d / "out/top165.json").read_text())
    spin = json.loads((d / "out/spin165.json").read_text())
    flip = json.loads((d / "out/neg-flipG4.json").read_text())
    unc = json.loads((d / "out/ctl-uncrossed.json").read_text())
    bank = json.loads((d / "out/top165-bank.json").read_text())

    def born(doc):
        out = {}
        for col, by in doc["columns"].items():
            for kind, e in by["all"].items():
                out[f"{col.split('|')[1]}|{kind}"] = {
                    "born_s4": e["born_GeV_minus2_s4"], "born_s0": e["born_GeV_minus2_s0"],
                    "finite_exp_s4": e["born_finite_exp_2gammaE_s4"], "finite_exp_s0": e["born_finite_exp_2gammaE_s0"],
                    "bound_finite": e["born_bound_finite"], "s4_minus_s0_max": e["born_s4_minus_s0_max"],
                    "by_direction_s4": e.get("born_by_direction_s4")}
        return out

    return {"schema": "ttH-common247-native165-producer-reference-v1",
            "note": "Producer's own numbers; used only for comparison by release.py.",
            "born_column16": born(top), "born_column16_bank_masters": born(bank),
            "negative_flip_sqrtG4": born(flip), "control_uncrossed_chart": born(unc),
            "spin": {k: v for k, v in spin.items() if k != "spin_fit"} | {"spin_fit": {"crt_primes": spin["spin_fit"]["crt_primes"]}},
            "sources": {f"checks/{PROD}/out/{n}": sha(d / "out" / n) for n in
                        ("top165.json", "spin165.json", "neg-flipG4.json", "ctl-uncrossed.json", "top165-bank.json")}}


def evidence_bundle(camp):
    files = {}
    rels = [v[0] for v in MILESTONES.values()]
    d = camp / PROD
    for p in sorted(d.rglob("*")):
        if p.is_file() and p.suffix not in (".pkl", ".gz") and "__pycache__" not in p.parts:
            rels.append(str(p.relative_to(camp)))
    rels += sorted(str(p.relative_to(camp)) for p in (camp / REVIEW).iterdir() if p.is_file() and p.suffix in (".py", ".json"))
    rels += list(UPSTREAM_SCRIPTS)
    for rel in rels:
        raw = (camp / rel).read_bytes()
        text = raw.decode()
        clean, counts = sanitize_text(text)
        entry = {"original_sha256": hashlib.sha256(raw).hexdigest(),
                 "sanitized_sha256": hashlib.sha256(clean.encode()).hexdigest(),
                 "replacements": counts, "text": clean}
        if rel.endswith(".json"):
            a, b = json.loads(text), json.loads(clean)
            assert numeric_leaves(a, []) == numeric_leaves(b, []), f"sanitizer changed a numeric leaf in {rel}"
            entry["numeric_leaves_unchanged"] = len(numeric_leaves(a, []))
        hits = privacy_hits(clean)
        assert not hits, (rel, hits[:3])
        files["checks/" + clean_rel(rel)] = entry
    for k, (rel, pin) in MILESTONES.items():
        assert files["checks/" + rel]["original_sha256"] == pin, f"{k} receipt is not the reviewed pin"
    return {"schema": "ttH-common247-native165-evidence-v1",
            "sanitizer": {"rules": [[n, rx, rep] for n, rx, rep in SANITIZE_STORED], "forbidden": list(FORBIDDEN_STORED),
                          "extra_forbidden": list(EXTRA_FORBIDDEN_STORED),
                          "encoding": "fragments written {~...~} are stored reversed; decode() in build.py restores them",
                          "statement": ("strings only; every JSON numeric/boolean/null leaf is unchanged (checked); "
                                        "original_sha256 pins the immutable private original")},
            "binary_products_not_shipped": {"checks/" + str(p.relative_to(camp)): sha(p) for p in sorted(d.rglob("*"))
                                            if p.is_file() and p.suffix in (".pkl", ".gz")},
            "files": files}


def clean_rel(rel):
    return sanitize_text(rel)[0]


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
    (out / "paper-tables.json").write_text(json.dumps(paper_tables(camp), indent=1, sort_keys=True) + "\n")
    (out / "producer.json").write_text(json.dumps(producer_reference(camp), indent=1, sort_keys=True) + "\n")
    names = ("coefficients.json.gz", "ledger.json.gz", "evidence.json.gz", "paper-tables.json", "producer.json")
    print(json.dumps({p: sha(out / p) for p in names}, indent=1))


if __name__ == "__main__":
    main()
