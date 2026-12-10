#!/usr/bin/env python3
"""Compare a run_graphs.py output with the production values shipped in ../fixtures/variations.json.gz (standard library).

    python3 -B compare_replay.py RUN_OUTPUT.json EVENT
EVENT is 'archived' or '1TeV'; the scale and reference are read from the run output. Exit code 0 when every released
graph in the run equals the shipped production value bit for bit (complex raw Laurent coefficients eps^-4..eps^1)."""
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
run = json.load(open(sys.argv[1]))
event = sys.argv[2]
mt2 = run["event"]["mt_GeV"] ** 2
mu = "mt" if abs(run["mu2_GeV2"] - mt2) < 1e-9 * mt2 else ("1" if run["mu2_GeV2"] == 1.0 else None)
key = f"{event}|{mu}|{run['basis']}"
var = json.load(gzip.open(HERE / "fixtures" / "variations.json.gz", "rt"))["graphs"]
same, diff, other = 0, [], 0
for gid, rec in run["graphs"].items():
    if rec["name"] not in var:
        other += 1
        continue
    if rec["complex_raw"] == var[rec["name"]][key]["production"]:
        same += 1
    else:
        diff.append(rec["name"])
print(f"{key}: {same} graphs bit-identical, {len(diff)} different {diff[:10]}, {other} not released")
sys.exit(0 if same and not diff else 1)
