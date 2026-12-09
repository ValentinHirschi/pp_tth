"""Build data/inventory.json from the shipped objects and the producer snapshot (release-time tool).

With --producer it also bundles the producer's per-word validation and degree records into
data/producer-validate-{mask}.json.gz and data/producer-degrees-{mask}.json.gz, keyed by original
file name, each with the SHA-256 of the original bytes.

usage: python -B make_inventory.py [--producer DIR]
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

from shared3 import DATA, MASKS, OBJECTS, PRODUCER, ROWS, features, read_json, read_object, sha256, word_of


def bundle(files, out):
    doc = {}
    for f in sorted(files):
        raw = f.read_bytes()
        doc[f.name] = {"sha256": hashlib.sha256(raw).hexdigest(), "content": json.loads(raw)}
    raw = json.dumps(doc, separators=(",", ":")).encode() + b"\n"
    out.write_bytes(gzip.compress(raw, compresslevel=9, mtime=0))


def manifest(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        out[name.lstrip("*")] = digest
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--producer", type=Path)
    a = ap.parse_args()
    if a.producer:
        for m, sub in ((158, "out"), (94, "out94")):
            bundle((a.producer / sub / "validate-all").glob("*.json"), DATA / f"producer-validate-{m}.json.gz")
            bundle((a.producer / sub / "deg-all").glob("*.json"), DATA / f"producer-degrees-{m}.json.gz")
    plans = {158: read_json(PRODUCER / "out/plan-all.json"), 94: read_json(PRODUCER / "out94/plan-all-v2.json")}
    surveys = {m: read_json(PRODUCER / f"out/survey3-{m}.json") for m in MASKS}
    obj_manifest = {
        158: manifest(PRODUCER / "out/manifest-obj-all-158.sha256"),
        94: manifest(PRODUCER / "out94/manifest-obj-all-94.sha256"),
    }
    inv = {
        "schema": "ttH-rank3-five-invariant-inventory-v1",
        "producer_campaign": "checks/native-campaign/rank3-five-invariant-158-tPV2f0IF (untracked, frozen)",
        "producer_manifests_sha256": {
            name: sha256(PRODUCER / name)
            for name in (
                "out/manifest-campaign.sha256",
                "out/manifest-obj-all-158.sha256",
                "out94/manifest-obj-all-94.sha256",
                "README.md",
            )
        },
        "standalone_objects_not_shipped": "out/obj/ (A-E): mathematically identical to the grouped objects, "
        "different provenance metadata; listed in out/manifest-campaign.sha256",
        "evidence_bundles_sha256": {
            f.name: sha256(f) for f in sorted(DATA.glob("producer-*.json.gz"))
        },
        "masks": {},
    }
    for m in MASKS:
        group_of = {w: g["name"] if "name" in g else f"g{i:02d}" for i, g in enumerate(plans[m]["groups"]) for w in g["wids"]}
        survey = {tuple(w["word"]): w for w in surveys[m]["words"]}
        words = []
        for path in sorted((OBJECTS / str(m)).glob("*.json.gz")):
            doc = read_object(path)
            w = path.name[: -len(".json.gz")]
            word = word_of(w)
            if tuple(doc["word"]) != word or doc["mask"] != m:
                raise ValueError(f"{path} identity")
            if obj_manifest[m][f"obj-all/{path.name}"] != sha256(path):
                raise ValueError(f"{path} differs from the producer manifest")
            a3 = doc["coordinates"].index("a3")
            dots, top, rank = features(word, m)
            if rank != 3:
                raise ValueError(f"{w} is not numerator rank 3")
            terms = sum(len(r["terms"]) for r in doc["rows"])
            sv = survey[word]
            words.append(
                {
                    "wid": w,
                    "word": list(word),
                    "gzip_sha256": sha256(path),
                    "logical_sha256": sha256(path, logical=True),
                    "rows": [r["row"] for r in doc["rows"]],
                    "structurally_zero_rows": [r for r in ROWS[m] if r not in {x["row"] for x in doc["rows"]}],
                    "terms": terms,
                    "max_integer_bits": doc["max_integer_bits"],
                    "fit_primes": doc["fit_primes"],
                    "lift_verified_on_prime": doc["lift_verified_on_prime"],
                    "holdout_primes": doc["holdout_primes"],
                    "group": group_of[w],
                    "dots": dots,
                    "spectator_top_rank": top,
                    "h_independent": all(k[a3] == 0 for r in doc["rows"] for k, _ in r["terms"]),
                    "survey_500GeV_finite_raw_s4_GeV^-2": sv["finite_raw_interference_500GeV_s4_GeV^-2"],
                }
            )
        inv["masks"][str(m)] = {
            "words": words,
            "count": len(words),
            "entries": sum(len(w["rows"]) for w in words),
            "terms": sum(w["terms"] for w in words),
            "max_integer_bits": max(w["max_integer_bits"] for w in words),
            "h_independent_words": sum(w["h_independent"] for w in words),
            "dotted_words": sum(w["dots"] > 0 for w in words),
            "gzip_bytes": sum((OBJECTS / str(m) / f"{w['wid']}.json.gz").stat().st_size for w in words),
            "fit_primes_union": sorted({p for w in words for p in w["fit_primes"] + [w["lift_verified_on_prime"]]}),
        }
    (DATA / "inventory.json").write_text(json.dumps(inv, indent=1) + "\n")
    print({m: {k: v for k, v in d.items() if k != "words"} for m, d in inv["masks"].items()})


if __name__ == "__main__":
    main()
