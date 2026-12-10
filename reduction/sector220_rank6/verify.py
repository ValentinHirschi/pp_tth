"""Verify the rank-six package of native mask 220 from a clean checkout or Git archive.

usage (from the repository root, Python >= 3.11 with mpmath):
  uv run --no-project --with mpmath python -B reduction/sector220_rank6/verify.py [--receipt OUT.json]
  uv run --no-project --with mpmath python -B reduction/sector220_rank6/verify.py --full WORKDIR [--workers 2]

Default (about two minutes): file digests against MANIFEST.sha256, a privacy scan of every package file and of the
committed producers, the byte-exact rebuild of the solver table and of the cluster product file (checked against the
remote output manifest), the rank <= 5 part against the public rank-five table, exact additivity of the shipped signed
kernels against the public rank-five kernels, the Born numbers against the public release, consistency of the run
record with the table metadata, and the independent review's generalized-cut check with its rank-six mutation control.

--full additionally runs finish.py (all stages, about ten minutes on two workers) into WORKDIR and requires the
regenerated signed results and the producer's independent check to equal the shipped ones, apart from wall times.
Nothing is written inside the repository.
"""

import argparse
import gzip
import hashlib
import json
import re
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import finish as F  # noqa: E402

PKG = "reduction/sector220_rank6"
MANIFEST = "MANIFEST.sha256"
IGNORED = {"review/laporta"}  # optional local build of review/laporta.rs, never committed
PRODUCERS = ["reduction/cluster/" + n for n in ("replay_sector220.py", "sector220_basis.py", "sector220_independent.py",
                                                "sector220_physical.py", "sector220_weights.py", "sector220_weights36.py",
                                                "sector220_words.py")]
RESULTS = ("signed-580", "signed-block60", "signed-h11-580", "signed-h11-block60")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def require(cond, msg):
    if not cond:
        raise SystemExit(f"FAILED: {msg}")


# ----------------------------------------------------------------------------------------------- privacy
# Private fragments are written {~...~} and stored REVERSED, decoded at run time, so this file contains none of them
# in clear and is itself scanned without exemption (the convention of the sector-247 packages).
def decode(stored):
    return re.sub(r"\{~(.*?)~\}", lambda m: m.group(1)[::-1], stored)


FORBIDDEN_STORED = (
    r"/{~derahs~}/", r"/{~emoh~}/", r"/{~egarots~}/", r"/{~erots/xin~}", r"/{~ehcac-dliub/nommoc~}", r"/{~resu/nur~}",
    r"(?i){~ihcsrihv~}", r"(?i){~seilhpti~}", r"(?i){~xilebu~}", r"(?i)\b{~edonb~}\d+", r"(?i){~atadytiratinulacol_pti~}",
    r"{~48253742~}", r"{~69ad5894be89~}", r"(?i)\b{~sitarg~}\b", r"(?i)\b{~tsevni-upc~}\b", r"(?i){~elbatpmeerp_upc_boj~}",
    r"(?i)\b{~2cype~}\b", r"(?i){~tnuocca-edualc~}", r"(?i){~tnuocca_edualc~}", r"(?i)\b{~LL_tnuocca~}", r"(?i)\b{~EE-tnuocca~}",
    r"(?i)\b{~edualc~}\b", r"(?i)\b{~supo~}\b", r"(?i){~ciporhtna~}", r"(?i)\b{~xedoc~}\b", r"(?i)\b{~daerht 3T~}",
    r"{~f3862f2e~}", r"{~wnSW9TYQ~}", r"{~WsGP550a~}", r"(?i)\b{~maetul~}", r"(?i)bearer\s+[A-Za-z0-9]", r"{~-tna-ks~}",
    r"(?i)\b{~_phg~}[A-Za-z0-9]{20,}", r"-----BEGIN [A-Z ]*{~YEK ETAVIRP~}",
    r"(?i)(?:password|passwd|secret|token)\s*[=:]\s*['\"]?[A-Za-z0-9/+_.-]{12,}",
    r"(?<![A-Za-z0-9._%+-])[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}",
    r"(?i)\bjob[ _=-]*(?:id)?[ _=:#-]*\d{6,}",
)
FORBIDDEN = tuple(re.compile(decode(rx)) for rx in FORBIDDEN_STORED)
ABSOLUTE = re.compile(r"(?:^|[\s\"'=(\[,])/(?!(?:bin/bash|usr/bin/env)\b)[A-Za-z][A-Za-z0-9_.-]*/", re.M)


def privacy_hits(text):
    return [m.group(0) for rx in (*FORBIDDEN, ABSOLUTE) for m in rx.finditer(text)]


def privacy_scan(files):
    hits = {}
    for name, raw in files.items():
        text = (gzip.decompress(raw) if name.endswith(".gz") else raw).decode()
        found = privacy_hits(text) + privacy_hits(name)
        if found:
            hits[name] = sorted(set(found))[:3]
    require(not hits, f"privacy scan: {hits}")
    return {"files_scanned": len(files), "patterns": len(FORBIDDEN) + 1, "hits": 0,
            "rules": "absolute paths; user, workstation, cluster, compute-node, storage-project, job, run, queue and "
                     "account identifiers; agent and provider names; private campaign directory names; tokens, keys "
                     "and e-mail addresses"}


# ----------------------------------------------------------------------------------------------- manifest
def package_files():
    out = {}
    for p in sorted(HERE.rglob("*")):
        rel = p.relative_to(HERE).as_posix()
        if p.is_file() and "__pycache__" not in rel and rel not in IGNORED:
            out[rel] = p.read_bytes()
    return out


def check_manifest(files):
    require(MANIFEST in files, "MANIFEST.sha256 missing")
    entries = {}
    for line in files[MANIFEST].decode().splitlines():
        digest, name = line.split("  ", 1)
        entries[name] = digest
    listed = {k for k in entries if not k.startswith("../")}
    present = set(files) - {MANIFEST}
    require(listed == present, f"package content differs from the manifest: {sorted(listed ^ present)}")
    bad = [k for k, d in entries.items() if sha(files[k] if k in files else (HERE / k).resolve().read_bytes()) != d]
    require(not bad, f"digest mismatch: {bad}")
    return {"entries": len(entries), "package_files": len(listed), "repository_files": len(entries) - len(listed),
            "manifest_sha256": sha(files[MANIFEST])}


# ----------------------------------------------------------------------------------------------- results
def shipped(name):
    p = HERE / "results" / name
    return json.loads(gzip.decompress(p.read_bytes()) if name.endswith(".gz") else p.read_bytes())


def check_results(rebuilt):
    tab = {"signed-580": "table-d2r6.json", "signed-h11-580": "table-d2r6.json",
           "signed-block60": "table-d2r6-rank6block.json", "signed-h11-block60": "table-d2r6-rank6block.json"}
    words = {}
    for stem in RESULTS:
        doc, ker = shipped(f"{stem}.json"), shipped(f"{stem}.kernels.json.gz")
        want = sha(rebuilt[tab[stem]])
        require(doc["table_sha256"] == ker["table_sha256"] == want, f"{stem}: table digest")
        n = doc["words_integrated_including_corners"]
        require("all 542" not in doc["scope"] and f"the {n} five-line words" in doc["scope"], f"{stem}: scope text")
        require(doc["class"]["max_numerator_rank"] == 6 and doc["class"]["max_dots"] == 2, f"{stem}: class")
        words[stem] = n
    require(words == {"signed-580": 580, "signed-block60": 62, "signed-h11-580": 542, "signed-h11-block60": 62},
            f"integrated word counts {words}")
    return words


def check_physics():
    full, block = shipped("signed-580.json"), shipped("signed-block60.json")
    phys = F.physics_summary(full, block)
    hi, lo = float(phys["max_abs_block_over_public_518_Born"]), float(phys["min_abs_block_over_public_518_Born"])
    require(2.7e-12 < lo and hi < 2.1e-11, f"block shift outside the quoted 2.8e-12 .. 2.1e-11 range: {lo} {hi}")
    closures = [abs(float(v["closure_578_minus_518_minus_block_GeV^-2"])) for c in ("D0937_Born", "D0496_Born")
                for k, v in phys[c].items() if "|" in k]
    require(max(closures) < 1e-30, f"bookkeeping closure {max(closures)}")
    for c in ("D0937_Born", "D0496_Born"):
        require(float(phys[c]["leading_pole_abs_Re_over_Im_block"]) > 0.1, "block leading pole unexpectedly resolved")
    return phys


def check_production(meta):
    prod = json.loads((HERE / "production.json").read_text())
    tr = meta["training"]
    run = prod["run"]
    require(run["primes"] == len(tr) == 72 and run["samples"] == sum(x["regular"] for x in tr) == 1461
            and run["primes_from_local_checkpoint"] == 2 and run["samples_this_job"] == sum(x["regular"] for x in tr[2:]),
            "prime and sample counts")
    require(prod["selection"] == meta["selection"] and prod["solver"]["seed_box"] == meta["selection"]["kira_box"],
            "seed box / selection statistics")
    require(abs(prod["timings_seconds"]["row_selection"] - meta["timings"]["selection_seconds"]) < 1
            and abs(prod["timings_seconds"]["modular_sampling"] - meta["timings"]["modular_sample_seconds"]) < 1,
            "solver timings")
    src = (HERE / prod["solver"]["source"]).read_bytes()
    require(sha(src) == prod["solver"]["source_sha256"], "v8 solver source digest")
    require(prod["solver"]["binary_sha256"].startswith("f09e7191"), "pinned binary digest")
    return {"primes": run["primes"], "samples": run["samples"], "seed_box": prod["solver"]["seed_box"],
            "solver_source_sha256": prod["solver"]["source_sha256"], "solver_binary_sha256": prod["solver"]["binary_sha256"]}


def compare_regenerated(work):
    diffs = {}
    for stem in RESULTS:
        a, b = shipped(f"{stem}.json"), json.loads((work / f"{stem}.json").read_text())
        a.pop("timings"), b.pop("timings")
        if a != b:
            diffs[stem] = "signed JSON"
        if shipped(f"{stem}.kernels.json.gz") != json.loads(gzip.decompress((work / f"{stem}.kernels.json.gz").read_bytes())):
            diffs[f"{stem}.kernels"] = "kernels"
    a, b = shipped("independent-580.json"), json.loads((work / "independent-580.json").read_text())
    a.pop("seconds"), b.pop("seconds")
    if a != b:
        diffs["independent-580"] = "report"
    require(not diffs, f"regenerated outputs differ from the shipped ones: {diffs}")
    return {"compared": [*RESULTS, *(f"{s}.kernels" for s in RESULTS), "independent-580"], "differences": 0,
            "ignored_fields": ["timings", "seconds"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", type=Path, metavar="WORKDIR")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--receipt", type=Path)
    a = ap.parse_args()
    t0 = time.perf_counter()
    out, secs = {}, {}

    def step(name, fn, *args):
        t = time.perf_counter()
        out[name] = fn(*args)
        secs[name] = round(time.perf_counter() - t, 2)
        print(f"{name}: ok ({secs[name]} s)", flush=True)
        return out[name]

    files = package_files()
    step("manifest", check_manifest, files)
    scan = {**{f"{PKG}/{k}": v for k, v in files.items()}, **{p: (ROOT / p).read_bytes() for p in PRODUCERS}}
    step("privacy", privacy_scan, scan)
    rebuilt, table, info = step("rebuild", F.rebuild)
    out["rebuild"] = info
    step("rank5_versus_public", F.compare_rank5, table)
    step("results", check_results, rebuilt)
    k580, kblock = shipped("signed-580.kernels.json.gz"), shipped("signed-block60.kernels.json.gz")
    step("exact_additivity", F.exact_additivity, k580, json.loads(F.gunzip(F.R5 / "kernels36.json.gz")), kblock)
    step("exact_additivity_h11", F.exact_additivity_h11, shipped("signed-h11-580.kernels.json.gz"),
         json.loads(F.gunzip(F.R5 / "kernels-h11.json.gz")), shipped("signed-h11-block60.kernels.json.gz"))
    step("physics", check_physics)
    step("production", check_production, json.loads((HERE / "table-meta.json").read_text()))
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("table-d2r6.json", "manifest36-d2r6.json"):
            (work / name).write_bytes(rebuilt[name])
        rec = {}
        step("review_cut_check", F.stage_review, work, rec)
        out["review_cut_check"] = rec
    if a.full:
        a.full.mkdir(parents=True, exist_ok=True)
        rec = {}
        t = time.perf_counter()
        F.stage_unpack(a.full, rec)
        F.stage_physical(a.full, rec, a.workers)
        F.stage_analyse(a.full, rec)
        F.stage_independent(a.full, rec)
        secs["finish_unpack_physical_analyse_independent"] = round(time.perf_counter() - t, 2)
        out["finish"] = {k: rec[k] for k in ("physical_wall_seconds", "exact_additivity_580_eq_public_520_plus_block60",
                                             "weight5_census_block60", "weight5_census_578_new",
                                             "producer_independent_check", "negative_controls_producer_check")}
        step("regenerated_equal_shipped", compare_regenerated, a.full)
    out["seconds"] = secs
    out["total_seconds"] = round(time.perf_counter() - t0, 2)
    out["python"] = sys.version.split()[0]
    print(f"verify: all checks passed{' (full)' if a.full else ''} in {out['total_seconds']} s")
    if a.receipt:
        a.receipt.write_text(json.dumps(out, indent=1, default=str) + "\n")


if __name__ == "__main__":
    main()
