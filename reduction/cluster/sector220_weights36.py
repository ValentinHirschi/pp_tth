"""Native mask-220 weights in the common 36-column layout of sector94_158_weights.py.

The builder of masks 94/158 is reused unchanged; only its selection is set to
mask 220 and its corners to the two T1 words of rows 47/48 already integrated
in NONPLANAR_FIVE_LINE_T1.md.  Columns: 0..15 D0937+D0939 helicity singlets,
16 D0937+D0939 Born, 17..32 D0496 helicities, 33 D0496 Born, 34/35 H11
singlets of D0496 / D0937.  Selected words = chain daughters plus native
direct-only words of mask 220.

usage: python -B sector220_weights36.py OUT.json.gz [--timing T.json]
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import sector94_158_weights as base

base.MASKS = (220,)
base.CORNERS = {220: ((0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0), (0, 0, 1, 1, 2, 0, 1, 1, 0, 0, 0))}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--timing", type=Path)
    a = ap.parse_args()
    W = base.build()
    doc = {"schema": "ttH-sector220-weights36-v1", **base.encode(W)}
    raw = (json.dumps(doc, separators=(",", ":")) + "\n").encode()
    a.output.write_bytes(gzip.compress(raw, mtime=0))
    info = {"logical_sha256": hashlib.sha256(raw).hexdigest(), "counts": W["counts"], "timing": W["timing"]}
    if a.timing:
        a.timing.write_text(json.dumps(info, indent=1) + "\n")
    print(json.dumps(info, indent=1)[:2500])
