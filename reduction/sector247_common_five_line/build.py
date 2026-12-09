"""Steward-side extraction of the public common-247 five-line fixtures from the frozen campaign products.

This script is *not* needed to replay the release.  It documents, and can repeat, how the tracked fixtures

    coefficients.json.gz   exact Q(eps) top-level coefficients (combined class + diagnostic shares)
    paper-tables.json      literal T1 basis.m rows and roots.m radicands used by the contraction
    producer.json          the producer's own Born numbers, controls, counts and fit records (comparison only)

were cut from the read-only campaign directories.  It needs the untracked campaign tree, passed explicitly:

    python -B -I reduction/sector247_common_five_line/build.py --campaign /path/to/checks [--output-dir DIR]

Only the combined (grouped-by-label) class is a physical coefficient.  The single-source shares are exported as an
ordering-dependent ledger so that the exact identity all = mother + second and the exact eps^-5 cancellation can be
re-checked; they are never contracted into published Born values.
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent

# native target -> (T1 sector, (UNIT row, DOT3 row), mother source, second source, fixture dir, label of second share)
TARGETS = {
    244: (214, (72, 73), 245, 246, "fixtures", "from246"),
    117: (211, (68, 69), 245, 119, "lower", "fromX"),
    229: (151, (53, 54), 245, 231, "lower", "fromX"),
    181: (213, (70, 71), 245, 183, "lower", "fromX"),
    213: (87, (39, 40), 245, 215, "lower", "fromX"),
    87: (91, (41, 42), 215, 119, "lower", "fromX"),
    151: (93, (43, 44), 215, 183, "lower", "fromX"),
    214: (94, (45, 46), 215, 246, "lower", "fromX"),
}
ROOTS = ("sqrtG1", "sqrtG2", "sqrtG3", "sqrtG4", "sqrtC2")
FLAVOURS = ("n_l^1", "n_l^0")
CLASSES = ("total", "induced")
# combined-class columns kept per flavour: 16 = Born-projected central value; controls as in sector245_feed:
#   n_l^1 19 = D0939 - D0937 orientation;  n_l^0 17 = colour route C, 18 = vanishing-colour fit, 19 = packed P - L68
COLUMNS = {"n_l^1": (16, 19), "n_l^0": (16, 17, 18, 19)}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def gz(path):
    return json.loads(gzip.decompress(Path(path).read_bytes()))


def paths(camp, T):
    m244 = camp / "native-campaign/mask244-common-L6sjfdrL"
    if T == 244:
        return (m244 / "fixtures/top244-coefficients.json.gz", m244 / "cprime/top244-cprime-coefficients.json.gz",
                m244 / "top244.json", m244 / "diffx244.json", m244 / "counts244.json", m244 / "fit244.json",
                m244 / "cprime/fit-cprime.json")
    lo = m244 / "lower"
    return (lo / f"top{T}-coefficients.json.gz", lo / f"cprime/top{T}-cprime-coefficients.json.gz",
            lo / f"top{T}.json", lo / f"diffx{T}.json", lo / f"counts{T}.json", lo / f"fit{T}.json",
            lo / f"cprime/fit{T}-cprime.json")


def rel(camp, p):
    return "checks/" + str(Path(p).relative_to(camp))


def basis_rows(text):
    text = re.sub(r"\(\*.*?\*\)", "", text, flags=re.S)
    body = text[text.index("{") + 1:text.rindex("}")]
    items, depth, cur = [], 0, ""
    for ch in body:
        depth += ch in "{[("
        depth -= ch in "}])"
        if ch == "," and depth == 0:
            items.append(" ".join(cur.split()))
            cur = ""
        else:
            cur += ch
    items.append(" ".join(cur.split()))
    return {i: it for i, it in enumerate(items, 1)}


def roots_defs(text):
    text = re.sub(r"\(\*.*?\*\)", "", text, flags=re.S)
    out = {}
    for m in re.finditer(r"(sqrt\w+)\s*->\s*root\[(.*?)\]\s*,\s*(?=sqrt|\n\s*\}|$)", text, flags=re.S):
        out[m.group(1)] = " ".join(m.group(2).split())
    return out


def rename(src, second_label):
    return {"all": "combined", "from245": "mother", second_label: "second"}[src]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--campaign", required=True, type=Path, help="the untracked checks/ directory")
    ap.add_argument("--output-dir", type=Path, default=HERE)
    a = ap.parse_args()
    camp = a.campaign.resolve()
    out = a.output_dir
    out.mkdir(parents=True, exist_ok=True)

    anc = camp / "oracle/two-loop/2312.08131v2/anc"
    btxt, rtxt = (anc / "T1/basis.m").read_text(), (anc / "roots.m").read_text()
    rows = basis_rows(btxt)
    rdefs = roots_defs(rtxt)
    wanted = sorted(r for t in TARGETS.values() for r in t[1])
    tables = {
        "schema": "ttH-common247-five-line-paper-tables-v1",
        "source": "arXiv:2312.08131v2 ancillary files anc/T1/basis.m and anc/roots.m (literal row text)",
        "basis_sha256": sha(anc / "T1/basis.m"),
        "roots_sha256": sha(anc / "roots.m"),
        "definitions": {str(r): rows[r] for r in wanted},
        "radicands": {k: rdefs[k] for k in ROOTS},
    }
    (out / "paper-tables.json").write_text(json.dumps(tables, indent=1, sort_keys=True) + "\n")

    coeff = {"schema": "ttH-common247-five-line-exact-coefficients-v1",
             "convention": ("top(D_T) = A*UNIT + B*DOT3 on the fixed 500 GeV crossed paper chart; UNIT = raw integral of "
                            "the first T1 row of the pair, DOT3 = raw integral of the second row with the dot on native "
                            "D3 = rho5 (the '/z5' of basis.m removed); raw = T1 / literal basis.m factor. Each record "
                            "stores (re, im) of A and B as exact [numerator, denominator] coefficient lists ascending in "
                            "eps. Classes: total = all 297 weighted 247 words, induced = 222 eight-line tails; direct = "
                            "total - induced is formed exactly by the replay. Column 16 is the Born-projected central "
                            "value; see README for control columns. 'combined' = grouped-by-label mother remainder + "
                            "second source (the published quantity); 'mother'/'second' = ordering-dependent ledger."),
             "targets": {}}
    producer = {"schema": "ttH-common247-five-line-producer-reference-v1",
                "note": "Producer's own numbers; used only for comparison by release.py.", "targets": {}}
    for T, (sec, pair, mother, second, _, slabel) in TARGETS.items():
        fx, cp, top, diffx, counts, fit, fitc = paths(camp, T)
        F, C = gz(fx), gz(cp)
        recs = {}
        for key, v in F["rows"].items():
            f, col, cls, src = key.split("|")
            col = int(col)
            if src == "all" and col in COLUMNS[f] or col == 16:
                recs[f"{f}|{col}|{cls}|{rename(src, slabel)}"] = v
        cprime = {}
        for key, v in C["rows"].items():
            f, col, cls, src = key.split("|")
            if src == "all":
                assert f == "n_l^0"
                cprime[f"{f}|cprime{col}|{cls}|combined"] = v
        ct = json.loads(counts.read_text())
        cnt = {}
        for k, v in ct["rows"].items():
            f, col, cls, comp = k.split("|")
            if comp == "0":
                cnt[f"{f}|{cls}"] = {"mother": v["from245"], "second": v.get("fromX", v.get("from246")),
                                     "shared": v["shared"], "union": v["union"],
                                     "nonzero_after_grouping": v.get("nonzero_after_grouping", v["union"])}
        coeff["targets"][str(T)] = {
            "native_mask": T, "T1_sector": sec, "T1_rows": list(pair),
            "mother_basis_source": mother, "second_source": second,
            "native_masters": F.get("native_masters", F.get("native_masters244")),
            "producer_plans": F["plans"],
            "label_counts_column16": cnt,
            "records": dict(sorted(recs.items())), "records_cprime": dict(sorted(cprime.items())),
            "sources": {rel(camp, fx): sha(fx), rel(camp, cp): sha(cp)},
        }
        tj, dj, fj, fcj = (json.loads(p.read_text()) for p in (top, diffx, fit, fitc))
        ref = {}
        for f in FLAVOURS:
            col = tj["columns"][f"{f}|16"]
            for src, by in col.items():
                for cls, e in by.items():
                    if not e:
                        continue
                    ref[f"{f}|{cls}|{rename(src, slabel)}"] = {
                        "born_s4": e["born_GeV_minus2_s4"], "born_s0": e["born_GeV_minus2_s0"],
                        "finite_exp_s4": e["born_finite_exp_2gammaE_s4"],
                        "finite_exp_s0": e["born_finite_exp_2gammaE_s0"],
                        "bound_finite": e["born_bound_finite"], "s4_minus_s0_max": e["born_s4_minus_s0_max"]}
        producer["targets"][str(T)] = {
            "born_column16": ref,
            "controls": {k: v for k, v in dj.items() if k.startswith("all|")},
            "fit": {"crt_primes": fj["crt_primes"], "crt_bits": fj["crt_bits"], "functions": fj["functions"],
                    "fit_points_per_prime": fj["fit_points_per_prime"],
                    "holdout_points_per_prime": fj["holdout_points_per_prime"],
                    "stability_primes": fj["stability_primes_beyond_crt"],
                    "fresh_primes_pass": all(fj["fresh_primes"].values()) if isinstance(fj["fresh_primes"], dict) else fj["fresh_primes"],
                    "wall_seconds": round(fj["seconds"]["wall"], 1),
                    "cprime_crt_primes": fcj["crt_primes"], "cprime_wall_seconds": round(fcj["seconds"]["wall"], 1)},
            "sources": {rel(camp, p): sha(p) for p in (top, diffx, counts, fit, fitc)},
        }
    data = json.dumps(coeff, sort_keys=True, separators=(",", ":")).encode()
    (out / "coefficients.json.gz").write_bytes(gzip.compress(data, 9, mtime=0))
    (out / "producer.json").write_text(json.dumps(producer, indent=1, sort_keys=True) + "\n")
    print(json.dumps({p: sha(out / p) for p in ("coefficients.json.gz", "paper-tables.json", "producer.json")}, indent=1))


if __name__ == "__main__":
    main()
