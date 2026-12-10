"""Finish the 580-word mask-220 table from this package: rebuild, project, analyse and check.

usage (from the repository root, Python >= 3.11 with mpmath):
  uv run --no-project --with mpmath python -B reduction/sector220_rank6/finish.py WORKDIR [--stage all|unpack|physical|analyse|independent|review] [--workers 2]

WORKDIR is a scratch directory; nothing in the repository is written.  Stages:

  unpack       rebuild the solver's table file and the cluster product file byte for byte from the packed table, its
               metadata and the same-session dump; check them against the pinned digests and the remote output
               manifest; compare the rank <= 5 part with the public rank-five table word by word and byte by byte.
  physical     run the producer reduction/cluster/sector220_physical.py (unchanged apart from its scope text) on the
               full table and on the 60-word rank-six block plus the two corners, in the 36-column and in the
               three-graph H11 layout (four subprocesses).
  analyse      exact additivity 580 = 520 + 60 of the signed master kernels over Q against the public rank-five
               kernels, identical corners, the per-word eps^-5 census with its exact sums, the Born interference of the
               block and of the 578 new words against the public 518-word values, the size of the block in every
               column, and the canonical-weight sizes of the rank-six words.
  independent  the producer's maximal-cut identities and canonical-form check (sector220_independent.py, run
               in-process), followed by three negative controls that must each end in their own specific rejection:
               a changed rank-six table entry, the same change made consistently in table and session dump, and a
               dropped sqrt(C1) logarithmic derivative.
  review       the independent review's generalized-cut check (review/check.py) of all 580 rows on the stored
               reductions of review/cuts, and a changed lower-sector rank-six entry, which must fail on exactly the
               cuts that carry its row.

This replaces the producer's private finisher finish_rank6.py (see production.json for what changed).  The producer's
own slice-agreement step has no counterpart: the table came from one slice, so a second reconstruction does not exist.
"""

import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CL = ROOT / "reduction/cluster"
R5 = ROOT / "reduction/sector220_rank5"
sys.path.insert(0, str(CL))

CORNERS = ((0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0), (0, 0, 1, 1, 2, 0, 1, 1, 0, 0, 0))
ROWS = [1, 2, 3, 5, 6, 7, 8, 12, 13, 18, 19, 47, 48]

# Digests of the private campaign files that this package rebuilds byte for byte.
PINNED = {
    "table-d2r6.json": "4ddb2f28528668e1260c009257d87758f8a1b987637c5ff1e6ba7b8e300971ef",
    "table-d2r6-slice0.json": "de1150b7fe5bd6dbff33c21e61af02d589565ff1984a66f5a83186cd0f92fcce",
    "cut-dump-d2r6.json": "e2bbad9524fa6bae2ef9380368d7b0cedfdf2fb8d8161975f59602649083a432",
    "table-d2r6-rank6block.json": "cf532a44ba85e8180cef64d3dcba7e94d056bbddefc120f30bfee6535dbfaa20",
    "manifest36-d2r6.json": "bb2484318421dba918680e586f9390daf8467f3f8098a805fba58a47a7a2dba9",
    "de-dump-d2r3.json": "3a7e109290e29dd180495f9c410b55091fc7e1a49a409320456eb648ea27392b",
    "weights.json.gz": "807ffb843e788e1bdb79de711dd5dd865c09830bd59f322fb2abfc5941ff64dd",
    "weights36.json.gz": "9df56b3f73830221e258236f4ad3862aff718cf315004aa236572ed6c2755a9d",
    "public table-500.json.gz": "40aba249f1970b3210e3b2ce8555ec38de53f22e8f0e005bf5e4ebabe36e55bf",
    "public kernels36.json.gz": "5464ea0fdf044c19d221b2ec391a80f7c10fb311aee6d639fd9b789155506819",
    "public born.json": "02ccfd063fe38e8e6927c81946501129da30709845ddb3f1af63ee7991d714c8",
}
PHYSICAL_JOBS = {  # output stem: (weights, table)
    "signed-580": ("weights36.json.gz", "table-d2r6.json"),
    "signed-block60": ("weights36.json.gz", "table-d2r6-rank6block.json"),
    "signed-h11-580": ("weights.json.gz", "table-d2r6.json"),
    "signed-h11-block60": ("weights.json.gz", "table-d2r6-rank6block.json"),
}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def require(cond, msg):
    if not cond:
        raise SystemExit(f"FAILED: {msg}")


def gunzip(path):
    return gzip.decompress(Path(path).read_bytes())


def rank(w):
    return sum(-x for x in w if x < 0)


# ----------------------------------------------------------------------------------------------- table formats
def expand(compact):
    den = compact["denominators"]
    return [{"terms": [{"T1_row": r, "function": {"denominator": list(den[d]), "numerator": a}} for r, a, d in terms],
             "word": word} for word, terms in compact["targets"]]


def pack(rows, targets):
    """Byte-exact re-statement of reduction/sector220_rank5/common.py packed_scalar_bytes (gzip level 6, mtime 0)."""
    dens, idx, out = [], {}, []
    for word in targets:
        terms = []
        for it in word["terms"]:
            f = it["function"]
            k = tuple(f["denominator"])
            if k not in idx:
                idx[k] = len(dens)
                dens.append(k)
            terms.append([it["T1_row"], f["numerator"], idx[k]])
        out.append([word["word"], terms])
    raw = (json.dumps({"schema": "sector220-rational-table-v1", "rows": rows, "denominators": dens, "targets": out},
                      separators=(",", ":"), ensure_ascii=True) + "\n").encode()
    b = bytearray(gzip.compress(raw, compresslevel=6, mtime=0))
    b[9] = 255
    return bytes(b)


def solver_table(package=HERE):
    """The solver's table document (all fields, key order of the original file)."""
    meta = json.loads((package / "table-meta.json").read_text())
    compact = json.loads(gunzip(package / "table-580.json.gz"))
    require(compact["schema"] == "sector220-rational-table-v1" and compact["rows"] == meta["T1_rows"] == ROWS,
            "packed table schema or rows")
    return dict(sorted({**meta, "targets": expand(compact)}.items()))


def rebuild(package=HERE):
    """Return {name: bytes} of the rebuilt files with digests checked against PINNED and the remote manifest."""
    table = solver_table(package)
    dump_raw = gunzip(package / "session-dump-580.json.gz")
    out = {"table-d2r6.json": (json.dumps(table) + "\n").encode(), "cut-dump-d2r6.json": dump_raw}
    block = dict(table, targets=[t for t in table["targets"] if rank(t["word"]) == 6 or tuple(t["word"]) in CORNERS])
    out["table-d2r6-rank6block.json"] = (json.dumps(block) + "\n").encode()
    slice0 = dict(sorted({**table, "same_session_dump": json.loads(dump_raw)}.items()))
    slice0_bytes = json.dumps(slice0, separators=(",", ":")).encode()
    out["manifest36-d2r6.json"] = gunzip(package / "inputs/manifest-580.json.gz")
    out["de-dump-d2r3.json"] = gunzip(package / "inputs/derivative-dump-rank3.json.gz")
    out["weights.json.gz"] = (package / "inputs/weights-h11.json.gz").read_bytes()
    out["weights36.json.gz"] = (R5 / "weights36.json.gz").read_bytes()
    for name, b in out.items():
        require(sha(b) == PINNED[name], f"rebuilt {name} digest {sha(b)}")
    remote = dict(reversed(line.split()) for line in (package / "remote-outputs.sha256").read_text().splitlines())
    require(len(remote) == 75, "remote output manifest should list 75 files")
    require(sha(slice0_bytes) == PINNED["table-d2r6-slice0.json"] == remote["table-d2r6-slice0.json"],
            "rebuilt cluster product file differs from the remote output manifest")
    info = {"rebuilt_sha256": {k: sha(v) for k, v in out.items()},
            "cluster_product_table-d2r6-slice0.json": {"bytes": len(slice0_bytes), "sha256": sha(slice0_bytes),
                                                       "equals_remote_outputs_sha256_entry": True},
            "remote_outputs_listed": len(remote),
            "remote_prime_images_listed": sum(1 for k in remote if re.match(r"ckpt-d2r6/images-\d{3}-\d+\.json$", k))}
    return out, table, info


def compare_rank5(table):
    """Rank <= 5 part of the 580-word table versus the public rank-five table."""
    gz = (R5 / "table-500.json.gz").read_bytes()
    require(sha(gz) == PINNED["public table-500.json.gz"], "public table-500.json.gz changed")
    pub = expand(json.loads(gzip.decompress(gz)))
    new = {tuple(t["word"]): t["terms"] for t in table["targets"]}
    low = [t for t in table["targets"] if rank(t["word"]) <= 5]
    same = sum(1 for t in pub if new.get(tuple(t["word"])) == t["terms"])
    cells = sum(len(t["terms"]) for t in pub)
    res = {"public_words": len(pub), "rank_le5_words_in_580": len(low),
           "rank6_words_in_580": sum(1 for t in table["targets"] if rank(t["word"]) == 6),
           "max_rank_580": max(rank(t["word"]) for t in table["targets"]),
           "same_words_same_order": [t["word"] for t in low] == [t["word"] for t in pub],
           "words_with_identical_rational_terms": f"{same}/{len(pub)}", "nonzero_cells_compared": cells,
           "repacked_rank_le5_part_byte_identical_to_public_gz": pack(ROWS, low) == gz}
    require(res["same_words_same_order"] and same == len(pub) == 520 and res["repacked_rank_le5_part_byte_identical_to_public_gz"]
            and res["rank6_words_in_580"] == 60, f"rank <= 5 comparison: {res}")
    return res


# ----------------------------------------------------------------------------------------------- stages
def stage_unpack(work, rec):
    files, table, info = rebuild()
    for name, b in files.items():
        p = work / name
        if not p.exists() or p.read_bytes() != b:
            p.write_bytes(b)
    rec["unpack"] = info
    rec["rank5_versus_public"] = compare_rank5(table)


def stage_physical(work, rec, workers):
    def job(item):
        stem, (wts, tab) = item
        t = time.perf_counter()
        out = work / f"{stem}.json"
        with open(work / f"{stem}.log", "w") as log:
            subprocess.run([sys.executable, "-B", str(CL / "sector220_physical.py"), str(work / wts),
                            str(work / "manifest36-d2r6.json"), str(work / tab), str(out)],
                           check=True, stdout=log, stderr=subprocess.STDOUT, cwd=ROOT)
        return stem, time.perf_counter() - t

    with ThreadPoolExecutor(max_workers=workers) as ex:
        secs = dict(ex.map(job, PHYSICAL_JOBS.items()))
    rec["physical_wall_seconds"] = {k: round(v, 2) for k, v in secs.items()}
    rec["physical_workers"] = workers
    for stem in PHYSICAL_JOBS:
        doc = json.loads((work / f"{stem}.json").read_text())
        require("all 542" not in doc["scope"] and f"the {doc['words_integrated_including_corners']} five-line words" in doc["scope"],
                f"scope text of {stem}")
    rec["physical_scope_texts"] = {s: json.loads((work / f"{s}.json").read_text())["scope"][:120] + " ..." for s in PHYSICAL_JOBS}


def kernels(path):
    return json.loads(gunzip(path))


def exact_additivity(full, r5, block):
    def comps(doc, cls, g, r):
        return {int(n): [Q(x) for x in v] for n, v in doc["kernels"][cls].get(g, {}).get(r, {}).items()}

    checked, bad, cbad, ncorner = 0, [], [], 0
    cols = sorted(full["kernels"]["new"])
    require(cols == sorted(r5["kernels"]["new"]) == sorted(block["kernels"]["new"]) and len(cols) == 36, "kernel columns")
    z = [Q(0), Q(0)]
    for g in cols:
        rows = set(full["kernels"]["new"][g]) | set(r5["kernels"]["new"][g]) | set(block["kernels"]["new"][g])
        for r in rows:
            f, a, b = comps(full, "new", g, r), comps(r5, "new", g, r), comps(block, "new", g, r)
            for n in set(f) | set(a) | set(b):
                for i in (0, 1):
                    checked += 1
                    if f.get(n, z)[i] - a.get(n, z)[i] - b.get(n, z)[i]:
                        bad.append(f"{g}|{r}|{n}|{i}")
        for r in set(full["kernels"]["corners"].get(g, {})) | set(r5["kernels"]["corners"].get(g, {})):
            ncorner += 1
            if comps(full, "corners", g, r) != comps(r5, "corners", g, r) or comps(full, "corners", g, r) != comps(block, "corners", g, r):
                cbad.append(f"{g}|{r}")
    res = {"columns": len(cols), "rational_components_checked": checked, "nonzero_differences": len(bad),
           "corner_column_rows_checked": ncorner, "corner_differences": len(cbad)}
    require(not bad and not cbad, f"exact additivity: {bad[:3]} {cbad[:3]}")
    return res


def weight5_census(weights, manifest, table, select):
    """Per-word eps^(<=-5) contributions of every (column,row) and their exact sums (from the producer's finisher)."""
    import sector220_physical as P
    from sector213_release_weights import COLUMNS

    ks, _ = P.load_table(table, manifest)
    sums, per_word = {}, {}
    for row in weights["rows"]:
        w = tuple(row[0])
        if w not in ks or not select(w):
            continue
        comps = P.parts(row, weights["factors"])
        for r, (num, den) in ks[w].items():
            kl, kc = P.laurent(num, den, -3)
            if not kc or kl > -4:
                continue
            for gi, g in enumerate(COLUMNS):
                for part in (0, 1):
                    n, d = comps[2 * gi + part]
                    if not any(n):
                        continue
                    lo, s = P.series_mul(P.laurent(n, d, -5 - kl), (kl, kc), -5)
                    for i, x in enumerate(s):
                        if x:
                            key = (g, r, lo + i, part)
                            sums[key] = sums.get(key, Q(0)) + x
                            per_word.setdefault((r, lo + i), set()).add(w)
    res = {"row_order_with_individually_nonzero_terms": {f"row{r}:eps^{o}": len(ws) for (r, o), ws in sorted(per_word.items())},
           "column_row_order_part_sums_checked": len(sums),
           "nonzero_exact_sums": sum(1 for v in sums.values() if v)}
    require(res["nonzero_exact_sums"] == 0, f"weight-five census: {res}")
    return res


def born(signed, cls, col, mt):
    from project_undotted_daughters import interference
    import mpmath as mp

    out = {}
    for src in ("s4", "s0"):
        series = [[mp.mpf(x), mp.mpf(y)] for x, y in signed["signed"][cls][col][src]]
        b = interference(series, mt)
        out[src] = {"raw": mp.mpf(b["twice_real_raw_measure_GeV_minus2"][-1]),
                    "exp": mp.mpf(b["finite_with_exp_2gammaE_epsilon_GeV_minus2"])}
    return out


def physics_summary(full, block):
    """Born numbers of the block and of the 578 new words, against the public 518-word release."""
    import mpmath as mp

    mp.mp.dps = 60
    pub = json.loads((R5 / "born.json").read_text())["born"]
    res, rel = {}, []
    for flav, col in (("light", "D0937_Born"), ("zero", "D0496_Born")):
        b, f = born(block, "new", col, 173.3), born(full, "new", col, 173.3)
        lead_b, lead_f = (mp.mpc(*map(mp.mpf, d["signed"]["new"][col]["s4"][0])) for d in (block, full))
        res[col] = {"leading_pole_abs_Re_over_Im_block": mp.nstr(abs(lead_b.real / lead_b.imag), 3),
                    "leading_pole_abs_Re_over_Im_578": mp.nstr(abs(lead_f.real / lead_f.imag), 3)}
        for src in ("s4", "s0"):
            for kind in ("raw", "exp"):
                p518 = mp.mpf(pub["new"][flav]["total"][src][kind])
                r = b[src][kind] / p518
                rel.append(abs(r))
                res[col][f"{src}|{kind}"] = {"abs_block_over_public_518": mp.nstr(abs(r), 4),  # magnitude only: no sign is resolved
                                            "closure_578_minus_518_minus_block_GeV^-2": mp.nstr(f[src][kind] - p518 - b[src][kind], 3),
                                            "578_new_GeV^-2": mp.nstr(f[src][kind], 16), "public_518_GeV^-2": mp.nstr(p518, 16)}
    ratios = {}
    for g, v in full["signed"]["new"].items():
        if "s0" not in v:
            continue
        a = abs(mp.mpc(*map(mp.mpf, v["s4"][-1])))
        bb = abs(mp.mpc(*map(mp.mpf, block["signed"]["new"][g]["s4"][-1])))
        ratios[g] = bb / a
    res["block_over_578_finite_order_all_36_columns"] = {"min": mp.nstr(min(ratios.values()), 3),
                                                         "max": mp.nstr(max(ratios.values()), 3), "columns": len(ratios)}
    res["max_abs_block_over_public_518_Born"] = mp.nstr(max(rel), 3)
    res["min_abs_block_over_public_518_Born"] = mp.nstr(min(rel), 3)
    for d, name in ((full, "578"), (block, "block60")):
        worst = mp.mpf(0)
        for g, v in d["signed"]["new"].items():
            if "s0" in v:
                mags = [abs(mp.mpc(*map(mp.mpf, z))) for z in v["s4"]]
                worst = max(worst, max(mp.mpf(e) / m for e, m in zip(v["propagated_error_L1_s4"], mags) if m))
        res[f"max_relative_transport_error_L1_s4_{name}"] = mp.nstr(worst, 3)
    return res


def weight_sizes(weights):
    import statistics

    from sector213_release_weights import COLUMNS
    from sector220_weights import parts

    def lead(n, d):
        if not any(n):
            return 0.0
        a = next(i for i, x in enumerate(n) if x)
        b = next(i for i, x in enumerate(d) if x)
        return abs(float(Q(n[a]) / Q(d[b])))

    r6, r5 = [], []
    for row in weights["rows"]:
        c = parts(row, weights["factors"])
        vals = [max(lead(*c[2 * gi]), lead(*c[2 * gi + 1])) for gi in range(len(COLUMNS))]
        (r6 if rank(row[0]) == 6 else r5).extend(vals)
    return {"rank6_max_leading_weight_all_36_columns": f"{max(r6):.3e}",
            "rank_le5_median_nonzero_leading_weight": f"{statistics.median([x for x in r5 if x]):.3e}"}


def stage_analyse(work, rec):
    t = time.perf_counter()
    k580, kblock = kernels(work / "signed-580.kernels.json.gz"), kernels(work / "signed-block60.kernels.json.gz")
    k520 = (R5 / "kernels36.json.gz").read_bytes()
    require(sha(k520) == PINNED["public kernels36.json.gz"], "public kernels36.json.gz changed")
    rec["exact_additivity_580_eq_public_520_plus_block60"] = exact_additivity(k580, json.loads(gzip.decompress(k520)), kblock)
    h580, h520, hblock = (kernels(work / "signed-h11-580.kernels.json.gz"), json.loads(gunzip(R5 / "kernels-h11.json.gz")),
                          kernels(work / "signed-h11-block60.kernels.json.gz"))
    rec["exact_additivity_h11_graphs"] = exact_additivity_h11(h580, h520, hblock)
    weights = json.loads(gunzip(work / "weights36.json.gz"))
    manifest = json.loads((work / "manifest36-d2r6.json").read_text())
    table = json.loads((work / "table-d2r6.json").read_text())
    rec["weight5_census_block60"] = weight5_census(weights, manifest, table, lambda w: rank(w) == 6)
    rec["weight5_census_578_new"] = weight5_census(weights, manifest, table, lambda w: w not in CORNERS)
    full, block = (json.loads((work / f"{s}.json").read_text()) for s in ("signed-580", "signed-block60"))
    rec["physics"] = physics_summary(full, block)
    rec["canonical_weight_sizes"] = weight_sizes(weights)
    rec["analyse_seconds"] = round(time.perf_counter() - t, 2)


def exact_additivity_h11(full, r5, block):
    def comps(doc, g, r):
        return {int(n): [Q(x) for x in v] for n, v in doc["kernels"]["new"].get(g, {}).get(r, {}).items()}

    z, bad, checked = [Q(0), Q(0)], [], 0
    for g in sorted(full["kernels"]["new"]):
        for r in set(full["kernels"]["new"][g]) | set(r5["kernels"]["new"].get(g, {})) | set(block["kernels"]["new"].get(g, {})):
            f, a, b = comps(full, g, r), comps(r5, g, r), comps(block, g, r)
            for n in set(f) | set(a) | set(b):
                for i in (0, 1):
                    checked += 1
                    if f.get(n, z)[i] - a.get(n, z)[i] - b.get(n, z)[i]:
                        bad.append(f"{g}|{r}|{n}|{i}")
    require(not bad, f"H11 exact additivity: {bad[:3]}")
    return {"graphs": sorted(full["kernels"]["new"]), "rational_components_checked": checked, "nonzero_differences": 0}


# ----------------------------------------------------------------------------------------------- independent
def mutate(table, word, row):
    """Copy of the table with the highest nonzero numerator coefficient of (word, row) multiplied by 1 + 10^-40."""
    out = dict(table, targets=[dict(t) for t in table["targets"]])
    for t in out["targets"]:
        if t["word"] == list(word):
            terms = [dict(x, function=dict(x["function"])) for x in t["terms"]]
            for x in terms:
                if x["T1_row"] == row:
                    num = list(x["function"]["numerator"])
                    k = max(i for i, c in enumerate(num) if Q(c))
                    num[k] = str(Q(num[k]) * (1 + Q(1, 10**40)))
                    x["function"]["numerator"] = num
                    t["terms"] = terms
                    return out, k
    raise SystemExit(f"FAILED: no T1[{row}] entry for {word}")


def expect_rejection(fn, pattern):
    try:
        fn()
    except ValueError as e:
        msg = str(e)
        return {"rejected": True, "message": msg, "matches_expected": bool(re.fullmatch(pattern, msg))}
    return {"rejected": False, "message": None, "matches_expected": False}


def stage_independent(work, rec):
    import sector220_independent as I

    manifest = json.loads((work / "manifest36-d2r6.json").read_text())
    table = json.loads((work / "table-d2r6.json").read_text())
    dump = json.loads((work / "cut-dump-d2r6.json").read_text())
    de = json.loads((work / "de-dump-d2r3.json").read_text())
    t = time.perf_counter()
    fam, ids, op, dwords, _, _, build = I.build_words(manifest)
    out = work / "independent-580.json"
    I.MUTATE_ROOT = None
    I.verify(manifest, table, dump, de, fam, ids, op, dwords, out, build)
    rep = json.loads(out.read_text())
    rec["producer_independent_check"] = {k: rep[k] for k in ("identities", "words_reduced", "table_words_substituted", "canonical_form")}
    rec["producer_independent_check"]["points"] = len(rep["points"])
    rec["producer_independent_check"]["seconds"] = round(time.perf_counter() - t, 2)
    # Pick a rank-six word whose T1[47] entry enters the identities with a nonzero coefficient.
    used = {w for ident in ids for w in ident}
    terms = {tuple(x["word"]): {y["T1_row"] for y in x["terms"]} for x in table["targets"]}
    word = next(w for w in (tuple(x["word"]) for x in table["targets"]) if rank(w) == 6 and w in used and 47 in terms[w])
    controls = {}
    bad, k = mutate(table, word, 47)
    scratch = work / "negative-control.json"
    t = time.perf_counter()
    controls["rank6_entry_changed_in_table"] = {
        "word": list(word), "T1_row": 47, "change": f"numerator coefficient eps^{k} x (1 + 1e-40)",
        **expect_rejection(lambda: I.verify(manifest, bad, dump, de, fam, ids, op, dwords, scratch, build),
                           re.escape(f"fresh session and reconstructed table differ at {word}")),
        "seconds": round(time.perf_counter() - t, 2)}
    # Same change in the table and, consistently, in the session dump: now only the IBP identities can see it.
    bad_dump = json.loads(json.dumps(dump))
    i = [tuple(w) for w in bad_dump["targets"]].index(word)
    mutated = next(x for x in bad["targets"] if tuple(x["word"]) == word)
    for pt in bad_dump["points"]:
        r = [0] * len(ROWS)
        for term in mutated["terms"]:
            r[ROWS.index(term["T1_row"])] = I.eval_function(term["function"], pt["epsilon"], pt["prime"])
        pt["values"][i] = r
    t = time.perf_counter()
    controls["rank6_entry_changed_in_table_and_session_dump"] = {
        "word": list(word), "T1_row": 47,
        **expect_rejection(lambda: I.verify(manifest, bad, bad_dump, de, fam, ids, op, dwords, scratch, build),
                           r"[1-9]\d* independent IBP identities fail at prime \d+, eps \d+"),
        "seconds": round(time.perf_counter() - t, 2)}
    t = time.perf_counter()
    I.MUTATE_ROOT = "sqrtC1"
    try:
        controls["dropped_sqrtC1_dlog"] = {
            **expect_rejection(lambda: I.verify(manifest, table, dump, de, fam, ids, op, dwords, scratch, build),
                               r"connection is not eps-factorized at prime \d+"),
            "note": "does not involve rank-six entries; kept as a control of the canonical-form test",
            "seconds": round(time.perf_counter() - t, 2)}
    finally:
        I.MUTATE_ROOT = None
    if scratch.exists():
        scratch.unlink()  # written only by a run that was expected to fail
    rec["negative_controls_producer_check"] = controls
    require(all(c["rejected"] and c["matches_expected"] for c in controls.values()), f"negative controls: {controls}")


def stage_review(work, rec):
    """Independent review: generalized-cut check of all rows, and a lower-sector rank-six mutation."""
    cuts = sorted((HERE / "review/cuts").glob("cut*.json.gz"))
    out = work / "review-check.json"
    cmd = [sys.executable, "-B", str(HERE / "review/check.py"), str(out), str(work / "table-d2r6.json"), *map(str, cuts)]
    env = dict(os.environ, SECTOR220_MANIFEST=str(work / "manifest36-d2r6.json"))
    t = time.perf_counter()
    subprocess.run(cmd, check=True, cwd=ROOT, env=env, stdout=subprocess.DEVNULL)
    rep = json.loads(out.read_text())
    summary = [{"cut": c["cut"], "prime": c["p"], "masters": len(c["masters"]), "rows": c["table_rows_nonzero_on_cut"],
                "rank_of_row_images": c["rank_of_row_images"], "failing_words": len(c["failing_words"]),
                "rank6_words_checked": c["rank6_words_checked"], "master_columns_hit_by_rank6_words": c["master_columns_hit_by_rank6_words"],
                "normalized_row_convention_failing_words": c["alternative_normalized_rows_failing_words"],
                "rank6_mutations_caught": f"{sum(x['caught'] for x in c['negative_controls'])}/{len(c['negative_controls'])}"}
               for c in rep["cuts"]]
    rec["review_cut_check"] = {"cuts": summary, "seconds": round(time.perf_counter() - t, 2),
                               "master_columns_covered": sorted({r for c in rep["cuts"] for r in c["table_rows_nonzero_on_cut"]})}
    require(all(c["failing_words"] == 0 and c["rank_of_row_images"] == c["masters"] and c["normalized_row_convention_failing_words"] == 580
                and c["rank6_mutations_caught"].split("/")[0] == c["rank6_mutations_caught"].split("/")[1] for c in summary)
            and rec["review_cut_check"]["master_columns_covered"] == ROWS, f"review cut check: {summary}")
    # Changed lower-sector entry of one rank-six word: it must fail exactly where its row lives, and nowhere else.
    table = json.loads((work / "table-d2r6.json").read_text())
    word = next(tuple(x["word"]) for x in table["targets"] if rank(x["word"]) == 6 and 1 in {y["T1_row"] for y in x["terms"]})
    bad, k = mutate(table, word, 1)
    bad_path, bad_out = work / "review-mutated-table.json", work / "review-mutated-check.json"
    bad_path.write_text(json.dumps(bad) + "\n")
    t = time.perf_counter()
    subprocess.run([*cmd[:3], str(bad_out), str(bad_path), *map(str, cuts)], check=True, cwd=ROOT, env=env, stdout=subprocess.DEVNULL)
    mrep = json.loads(bad_out.read_text())
    per_cut = {c["cut"] if c["p"] == rep["cuts"][0]["p"] else f"{c['cut']}@p2": [tuple(w) for w in c["failing_words"]] for c in mrep["cuts"]}
    expected = {c["cut"] if c["p"] == rep["cuts"][0]["p"] else f"{c['cut']}@p2": ([word] if 1 in c["table_rows_nonzero_on_cut"] else [])
                for c in mrep["cuts"]}
    rec["negative_control_review_check"] = {
        "word": list(word), "T1_row": 1, "change": f"numerator coefficient eps^{k} x (1 + 1e-40)",
        "failing_words_by_cut": {str(c): [list(w) for w in v] for c, v in per_cut.items()},
        "rejected_exactly_on_cuts_carrying_row_1": per_cut == expected,
        "cuts_carrying_row_1": sorted(str(c) for c, v in expected.items() if v), "seconds": round(time.perf_counter() - t, 2)}
    bad_path.unlink()
    require(per_cut == expected and any(expected.values()), f"review negative control: {per_cut}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work", type=Path)
    ap.add_argument("--stage", default="all", choices=["all", "unpack", "physical", "analyse", "independent", "review"])
    ap.add_argument("--workers", type=int, default=2, help="parallel producer subprocesses in the physical stage")
    a = ap.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    rp = a.work / "finish.json"
    rec = json.loads(rp.read_text()) if rp.exists() else {}
    stages = ["unpack", "physical", "analyse", "independent", "review"] if a.stage == "all" else [a.stage]
    t0 = time.perf_counter()
    for s in stages:
        t = time.perf_counter()
        if s == "unpack":
            stage_unpack(a.work, rec)
        elif s == "physical":
            stage_physical(a.work, rec, a.workers)
        elif s == "analyse":
            stage_analyse(a.work, rec)
        elif s == "independent":
            stage_independent(a.work, rec)
        else:
            stage_review(a.work, rec)
        rec.setdefault("stage_wall_seconds", {})[s] = round(time.perf_counter() - t, 2)
        rp.write_text(json.dumps(rec, indent=1, default=str) + "\n")
        print(f"{s}: ok ({rec['stage_wall_seconds'][s]} s)", flush=True)
    rec["schema"] = "sector220-rank6-finish-v1"
    rec["python"] = sys.version.split()[0]
    rp.write_text(json.dumps(rec, indent=1, default=str) + "\n")
    print(f"all requested stages passed in {time.perf_counter() - t0:.1f} s; record {rp.name}")


if __name__ == "__main__":
    main()
