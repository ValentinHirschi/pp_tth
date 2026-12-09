"""Portable file formats shared by the native mask-220 calculation."""

import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CLUSTER = ROOT / "reduction/cluster"
ROWS = (1, 2, 3, 5, 6, 7, 8, 12, 13, 18, 19, 47, 48)
CORNERS = ((0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0), (0, 0, 1, 1, 2, 0, 1, 1, 0, 0, 0))
TRANSPORTS = {
    "500_GeV": ROOT / "benchmarks/two-loop-D0937-planar-daughters.json",
    "fixed_mass_paper1": ROOT / "benchmarks/two-loop-D0937-fixed-mass-paper1-T1.json",
}


def read(path):
    path = Path(path)
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def encoded(value):
    return (json.dumps(value, separators=(",", ":"), ensure_ascii=True) + "\n").encode()


def digest(value):
    return hashlib.sha256(encoded(value)).hexdigest()


def table_at(point):
    return expand(read(HERE / f"table-{point}.json.gz"))


def expand(compact):
    if compact["schema"] != "sector220-rational-table-v1" or compact["rows"] != list(
        ROWS
    ):
        raise ValueError("unexpected rational table schema or T1 rows")
    den = compact["denominators"]
    return {
        "T1_rows": list(ROWS),
        "targets": [
            {
                "terms": [
                    {"T1_row": r, "function": {"denominator": den[d], "numerator": a}}
                    for r, a, d in terms
                ],
                "word": word,
            }
            for word, terms in compact["targets"]
        ],
    }


def require(condition, message):
    if not condition:
        raise ValueError(message)


def packed_scalar_bytes(table):
    """Serialize conventional rational rows with a dictionary of common denominators."""
    denominators = []
    indices = {}
    targets = []
    for word in table["targets"]:
        terms = []
        for item in word["terms"]:
            f = item["function"]
            key = tuple(f["denominator"])
            if key not in indices:
                indices[key] = len(denominators)
                denominators.append(key)
            terms.append([item["T1_row"], f["numerator"], indices[key]])
        targets.append([word["word"], terms])
    raw = encoded(
        {
            "schema": "sector220-rational-table-v1",
            "rows": table["T1_rows"],
            "denominators": denominators,
            "targets": targets,
        }
    )
    # Set the gzip OS field explicitly for Python versions that inherit it from zlib.
    packed = bytearray(gzip.compress(raw, compresslevel=6, mtime=0))
    packed[9] = 255
    return bytes(packed)
