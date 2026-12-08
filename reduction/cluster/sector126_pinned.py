"""Pinned published T1 inputs of the sector-126 release, in one tracked file.

reduction/fixtures/two-loop-gg-sector126-pinned-inputs.json.gz holds verbatim
text extracts of the arXiv:2312.08131v2 ancillary files that the sector-126
map reads (they live only in the untracked checks/oracle tree):

  rows   the Topology/Insertion entries of the 28 published T1 rows inside the
         sector-126 tree (basis.m holds 111 rows; their count is recorded);
  mu11   the right-hand side of Mu11 in muijs.m;
  roots  every `sqrtXn -> root[...]` entry of roots.m;

together with the SHA-256 of each source file.  `build OUT --anc DIR` writes
the file; `verify --anc DIR` rebuilds it and requires byte equality with the
tracked file.  The release only reads the packed file.  Standard library only.
"""

import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PINNED = ROOT / "reduction/fixtures/two-loop-gg-sector126-pinned-inputs.json.gz"
DEFAULT_ANC = ROOT / "checks/oracle/two-loop/2312.08131v2/anc"
SCHEMA = "ttH-sector126-pinned-inputs-v1"
ROWS_126 = [1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 15, 16, 18, 19, 21,
            37, 38, 45, 46, 47, 48, 49, 50, 51, 52, 80, 81]
SOURCES = ("T1/basis.m", "T1/muijs.m", "roots.m")
ROW_RE = re.compile(r"Topology\[\{([^}]*)\},\s*Insertion\[(.*?)\]\]\s*[,}]", re.DOTALL)
ROOT_RE = re.compile(r"(sqrt[A-Z]\d)\s*->\s*root\[(.*?)\]\s*,", re.DOTALL)


def extract(anc):
    anc = Path(anc)
    raw = {name: (anc / name).read_bytes() for name in SOURCES}
    basis, mu, roots = (raw[n].decode() for n in SOURCES)
    rows = ROW_RE.findall(basis)
    start = mu.index("Mu11 ->") + len("Mu11 ->")
    stop = mu.index("Mu12 ->")
    return {
        "schema": SCHEMA,
        "source": "arXiv:2312.08131v2 ancillary files (anc/)",
        "source_sha256": {n: hashlib.sha256(raw[n]).hexdigest() for n in SOURCES},
        "basis_row_count": len(rows),
        "rows": {str(r): {"powers": " ".join(rows[r - 1][0].split()),
                          "insertion": " ".join(rows[r - 1][1].split())} for r in ROWS_126},
        "mu11": " ".join(mu[start:stop].strip().rstrip(",").split()),
        "roots": {name: " ".join(body.split()) for name, body in ROOT_RE.findall(roots)},
    }


def pack(doc):
    return gzip.compress(json.dumps(doc, indent=1, sort_keys=True).encode() + b"\n", mtime=0)


_CACHE = {}


def load(path=PINNED):
    path = Path(path)
    if path not in _CACHE:
        doc = json.loads(gzip.decompress(path.read_bytes()))
        if doc.get("schema") != SCHEMA or doc["basis_row_count"] != 111:
            raise ValueError("unexpected pinned-input schema or basis row count")
        if sorted(map(int, doc["rows"])) != ROWS_126:
            raise ValueError("pinned rows differ from the sector-126 row list")
        _CACHE[path] = doc
    return _CACHE[path]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("build", "verify"))
    ap.add_argument("out", nargs="?", default=str(PINNED))
    ap.add_argument("--anc", default=str(DEFAULT_ANC))
    a = ap.parse_args()
    data = pack(extract(a.anc))
    if a.mode == "build":
        Path(a.out).write_bytes(data)
    elif Path(a.out).read_bytes() != data:
        sys.exit("pinned inputs differ from a rebuild of the ancillary sources")
    print(json.dumps({"mode": a.mode, "file": a.out, "sha256": hashlib.sha256(data).hexdigest(),
                      "source_sha256": extract(a.anc)["source_sha256"]}))


if __name__ == "__main__":
    main()
