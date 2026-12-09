"""Paths, word identifiers and inventory access for the rank-3 release (no third-party imports)."""

import gzip
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent  # reduction/five_invariant_94_158 (rank <= 2 release)
ROOT = HERE.parents[2]  # repository root
DATA = HERE / "data"
OBJECTS = DATA / "objects"
PRODUCER = HERE / "producer"
MASKS = (158, 94)
# T1 rows of each native mask and the single row carrying a square root (b itself is rational).
ROWS = {94: (1, 4, 5, 6, 14, 15, 21, 49, 50), 158: (2, 3, 4, 7, 8, 16, 51, 52)}
ROOT_ROW = {94: (14, "sqrtG3"), 158: (16, "sqrtG4")}
T1_SECTOR = {94: 122, 158: 124}


def wid(word):
    return "w" + "_".join(str(x).replace("-", "m") for x in word)


def word_of(w):
    return tuple(int(x.replace("m", "-")) for x in w[1:].split("_"))


def object_path(mask, w):
    return OBJECTS / str(mask) / f"{w if isinstance(w, str) else wid(w)}.json.gz"


def read_object(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def read_json(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return json.load(f)


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1) + "\n")


def sha256(path, *, logical=False):
    opener = gzip.open if logical else open
    with opener(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inventory():
    return read_json(DATA / "inventory.json")


def features(word, mask):
    """(dots, rank carried by the spectator top, total numerator rank) in native slot conventions."""
    dots = sum(max(0, word[i] - 1) for i in (1, 2, 3, 4, 6, 7))
    top = max(0, -word[7]) - word[8] if mask == 94 else max(0, -word[6]) - word[9]
    rank = sum(max(0, -word[i]) for i in (0, 5, 6, 7, 8, 9, 10))
    return dots, top, rank
