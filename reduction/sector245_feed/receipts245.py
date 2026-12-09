"""Extract the fixed-chart campaign witnesses and verify the proper-row correction."""

import argparse
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cut245 import HERE, ROOT, read, value
from evidence245 import historical_values
from field_checks import value as rational
from remainder245 import EPS, LABELS, PRIME
from triangle import mask


def sha(p):
    with p.open("rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


def corrections(campaign, archive=HERE):
    fresh_top = read(campaign / "fixtures/top245-coefficients.json.gz")["rows"]
    mu = {tuple(w): value(q, PRIME) for w, q in read(archive / "plans.json.gz")["mu"]}
    reports = {}
    common = None
    for name, old_path in (
        ("default", "fixtures/lower245-remainder-modp.json.gz"),
        ("alternate", "alt/lower245-alt-remainder-modp.json.gz"),
    ):
        new_path = archive / f"lower-{name}.json.gz"
        new = read(new_path)
        old = read(campaign / old_path)
        words = list(map(tuple, new["words"]))
        changed = 0
        changed_words = set()
        support = set()
        for i, x in enumerate(EPS):
            for j, label in enumerate(LABELS):
                f, kind, part = label.split("-")
                f = f.replace("n_l", "n_l^")
                k = {"Re": 0, "Im": 1}[part]
                source = f"{f}|16|{kind}"
                oldrow = {
                    tuple(w): v for w, v in old["remainder"][f"{source}|{k}|eps={x}"]
                }
                newrow = {
                    w: v
                    for w, v in zip(words, new["values"][i * 8 + j], strict=True)
                    if v
                }
                support.add((len(oldrow), len(newrow)))
                beta = rational(fresh_top[source][("MU_re", "MU_im")[k]], x, PRIME)
                diff = {
                    w: (newrow.get(w, 0) - oldrow.get(w, 0)) % PRIME
                    for w in newrow.keys() | oldrow.keys()
                    if newrow.get(w, 0) != oldrow.get(w, 0)
                }
                if len(diff) != 9 or any(
                    w not in mu or a != (-beta * mu[w]) % PRIME for w, a in diff.items()
                ):
                    raise ValueError(
                        "Proper-remainder correction is not −β times the omitted μ terms"
                    )
                if changed_words and set(diff) != changed_words:
                    raise ValueError("Correction support changed")
                changed += len(diff)
                changed_words = set(diff)
        if common is not None and changed_words != common:
            raise ValueError("Plans have different omitted bindings")
        common = changed_words
        reports[name] = {
            "historical": old_path,
            "historical_sha256": sha(campaign / old_path),
            "corrected": new_path.name,
            "corrected_sha256": sha(new_path),
            "changed_nonzero_residues": changed,
            "old_new_words_per_component": sorted(support),
        }
    if Counter(map(mask, common)) != {244: 3, 181: 3, 117: 3}:
        raise ValueError("Wrong intersection with μ spectators")
    exact = {tuple(w): q for w, q in read(archive / "plans.json.gz")["mu"]}
    return {
        "rule": "L_corrected(w) = L_original(w) - beta(row, epsilon) * MU(w) mod prime",
        "prime": PRIME,
        "regulators": EPS,
        "proper_MU_words": sum(mask(w) != 245 for w in mu),
        "plans": reports,
        "omitted_terms": [[list(w), exact[w]] for w in sorted(common)],
    }


def papers():
    basis = ROOT / "checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m"
    definitions = [
        r.strip().rstrip(",")
        for r in basis.read_text().splitlines()
        if r.strip().startswith("Topology[")
    ]
    if len(definitions) != 111:
        raise ValueError("Wrong T1 basis size")
    directory = ROOT / "checks/oracle/two-loop/2611.12661v1/ancillary"
    files = {}
    entries = {}
    for w in range(4):
        p = next(directory.glob(f"*weight{w}.m"))
        files[p.name] = sha(p)
        for n in (85, 86):
            pat = rf"master\[T1,{n},{w}\]->(.*?)(?:,master|\}})"
            terms = re.findall(pat, p.read_text(), re.DOTALL)
            if len(terms) != 1:
                raise ValueError("Missing published master rule")
            entries[f"T1[{n},{w}]"] = terms[0].strip()
    return {
        "basis_sha256": sha(basis),
        "definitions": {str(n): definitions[n - 1] for n in (85, 86)},
        "function_table_sha256": files,
        "master_rules": entries,
    }


def historical(campaign):
    r = read(campaign / "provenance.json")
    for section in ("inputs", "reused_read_only", "campaign_sources", "outputs"):
        for key, h in r[section].items():
            p = (ROOT if section in ("inputs", "reused_read_only") else campaign) / key
            if sha(p) != h:
                raise ValueError(f"Wrong production source digest: {section}/{key}")
    return {
        "production_sha256": r,
        "production_provenance_sha256": sha(campaign / "provenance.json"),
        "plan": {
            n: read(campaign / f)
            for n, f in (
                ("default", "plan245.json"),
                ("alternate", "alt/plan245-alt.json"),
            )
        },
        "fits": {
            n: read(campaign / f)
            for n, f in (
                ("default", "fit245.json"),
                ("alternate", "alt/fit-alt.json"),
                ("curvature", "cprime/fit-cprime.json"),
                ("parent_control", "ctl215/fit215.json"),
            )
        },
        "top": read(campaign / "top245.json")["columns"],
        "parent_control": read(campaign / "ctl215/top215.json")["columns"],
        "spin": read(campaign / "spin245.json"),
        "signed_controls": read(campaign / "diff245.json"),
        "regeneration": read(campaign / "replay/replay-receipt.json"),
        "D0409": read(campaign / "top-control.json"),
        "source_certs": read(campaign / "xfixture245.json"),
        "lower_sectors": read(campaign / "lowermap245.json"),
        "original_checks": read(campaign / "controls245.json"),
        "historical_lower_semantic_sha256": {
            n: historical_values(read(campaign / file))
            for n, file in (
                ("default", "fixtures/lower245-remainder-modp.json.gz"),
                ("alternate", "alt/lower245-alt-remainder-modp.json.gz"),
            )
        },
    }


def review_receipts(directory):
    files = sorted(directory.glob("receipt_*.json"))
    scripts = sorted(directory.glob("verify_*.py"))
    if len(files) != 6 or len(scripts) != 5:
        raise ValueError("Incomplete independent native-245 audit")
    report = directory.parent / "checkpoints/mask245-549-neon-review.md"
    return {
        "reviewed_utc": "2026-12-09 04:15",
        "report_sha256": sha(report),
        "receipt_sha256": {p.name: sha(p) for p in files},
        "independent_script_sha256": {p.name: sha(p) for p in scripts},
        "receipts": {p.stem.removeprefix("receipt_"): read(p) for p in files},
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign", type=Path)
    p.add_argument(
        "--review", type=Path, help="directory of the six independent audit receipts"
    )
    p.add_argument("--output-dir", type=Path, required=True)
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    docs = {
        "proper-correction": corrections(args.campaign),
        "paper-tables": papers(),
        "campaign": historical(args.campaign),
    }
    if args.review:
        docs["review"] = review_receipts(args.review)
    for k, v in docs.items():
        path = args.output_dir / (k + ".json")
        path.write_text(json.dumps(v, sort_keys=True, indent=2) + "\n")
        print(sha(path), path.name)
