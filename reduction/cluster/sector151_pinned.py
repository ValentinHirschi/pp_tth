"""Pin the sector-151 campaign run (first run) for the clean-checkout release.

The campaign driver (checks/native-campaign/sector151-Zrv00Xk6/sector151_signed.py,
untracked) contracted the same exact 37-column weights.  This extracts its
Born, H11 and route-C series for every word set and both boundaries plus its
physical Born interferences into reduction/fixtures/two-loop-gg-sector151-first-run.json
(compact JSON), with the SHA-256 of the campaign file.  sector151_release.py
compares every pinned entry (the fit columns 37/38 are new in the release and
have no campaign counterpart).

    python -B sector151_pinned.py build CAMPAIGN_SIGNED_JSON OUTPUT
    python -B sector151_pinned.py verify CAMPAIGN_SIGNED_JSON   # byte equality with the fixture
"""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "reduction/fixtures/two-loop-gg-sector151-first-run.json"
COLUMNS = ("D0937+D0939_Born", "D0496_Born", "D0496_Born_cartesian_route_C", "n_l^0_D0496_H11", "n_l^1_D0937_H11")
FLAVOURS = {"n_l^1": "n_l^1_D0937+D0939", "n_l^0": "n_l^0_D0496"}


def build(src):
    raw = Path(src).read_bytes()
    d = json.loads(raw)
    doc = {
        "schema": "ttH-sector151-first-run-pin-v1",
        "source": "checks/native-campaign/sector151-Zrv00Xk6/signed-500.json (campaign run, untracked)",
        "campaign_signed_sha256": hashlib.sha256(raw).hexdigest(),
        "campaign_reduction_tables_sha256": d["reduction_tables_sha256"],
        "chart": d["chart"],
        "results": {
            c: {label: {b: v["laurent"] for b, v in bds.items()} for label, bds in d["results"][c].items()}
            for c in COLUMNS
        },
        "Born_interference_GeV_minus2": {FLAVOURS[k]: v for k, v in d["Born_interference_GeV_minus2"].items()},
    }
    return json.dumps(doc, separators=(",", ":")) + "\n"


def main():
    mode, src, *rest = sys.argv[1:]
    text = build(src)
    if mode == "build":
        Path(rest[0]).write_text(text)
    elif mode == "verify":
        if FIXTURE.read_text() != text:
            sys.exit("pinned first-run fixture differs from the campaign file")
        print("pinned first-run fixture reproduced byte for byte")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
