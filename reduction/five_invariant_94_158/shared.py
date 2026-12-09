"""Paths, native word conventions and deterministic evidence for the two five-line sectors."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CLUSTER = HERE.parent / "cluster"
DATA = HERE / "data"
sys.path.insert(0, str(CLUSTER))

import sector94_158_map
import sector126_map

CHARTS = sector126_map.CHARTS
CORNERS = sector94_158_map.CORNERS
PAPER = sector94_158_map.PAPER
ROWS = sector94_158_map.ROWS

VARS = ("s", "t13", "t14", "t23", "t24")
MASKS = (94, 158)
ROOT_ROW = {94: (14, "sqrtG3"), 158: (16, "sqrtG4")}


def read_json(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        return json.load(stream)


def sha256(path, *, logical=False):
    opener = gzip.open if logical else open
    with opener(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def residue_digest(path):
    """Canonical SHA-256 over three typed, shaped arrays, independent of NPZ compression."""
    import numpy as np

    digest = hashlib.sha256()
    with np.load(path, allow_pickle=False) as data:
        for name, dtype in (("ent", "<i4"), ("exp", "i1"), ("res", "<i8")):
            array = np.ascontiguousarray(data[name], dtype=dtype)
            header = json.dumps([name, dtype, list(array.shape)], separators=(",", ":")).encode()
            digest.update(header + b"\n")
            digest.update(memoryview(array).cast("B"))
    return digest.hexdigest()


def write_json(path, data):
    path = Path(path)
    if path.suffix == ".gz":
        raw = json.dumps(data, separators=(",", ":")).encode() + b"\n"
        path.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
    else:
        path.write_text(json.dumps(data, indent=2) + "\n")


def object_path(mask):
    return DATA / f"block-r2-hsym-{mask}.json.gz"


def structure_path(mask):
    return DATA / f"structure-{mask}.json.gz"


def features(w, mask):
    """Dot count, numerator rank involving the other external top, total numerator rank."""
    dots = sum(max(0, w[i] - 1) for i in (1, 2, 3, 4, 6, 7))
    pt = max(0, -w[7]) - w[8] if mask == 94 else max(0, -w[6]) - w[9]
    rank = sum(max(0, -w[i]) for i in (0, 5, 6, 7, 8, 9, 10))
    return dots, pt, rank
