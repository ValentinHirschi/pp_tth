"""Extract compiled PentagonFunctions++ v5.0.1 values of T1 rows 39-44 (post-freeze reference).

Runs the public, unchanged benchmarks/oracle/compiled_tth/comparison.py --run
<event>.qd.32 for archived, fresh and paper1, keeps T1 rows 39-44 (raw
canonical, weights 0..4) and requires the compiled input chart (input/scale)
to equal the exact chart of benchmarks/oracle/native_planar/events.json.
Writes receipts/compiled_rows.json (byte-reproducible; the replay regenerates
and compares it).

  uv run --no-project --offline --with mpmath python -B compiled_rows.py [--out PATH]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CMP = ROOT / "benchmarks/oracle/compiled_tth/comparison.py"
VALUES = ROOT / "benchmarks/oracle/compiled_tth/compiled-values.json.gz"
EVENTS = ROOT / "benchmarks/oracle/native_planar/events.json"
RUNS = {"500_GeV": "archived.qd.32", "fresh_500.774_GeV": "fresh.qd.32", "fixed_mass_paper1": "paper1.qd.32"}
EVENT_KEY = {"500_GeV": "archived", "fresh_500.774_GeV": "fresh", "fixed_mass_paper1": "paper1"}
ROWS = range(39, 45)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=HERE / "receipts/compiled_rows.json")
    a = ap.parse_args()
    ev = json.loads(EVENTS.read_bytes())
    out = dict(
        schema="ttH-t1-39-44-compiled-rows-v1",
        source=dict(script=str(CMP.relative_to(ROOT)), script_sha256=sha(CMP), values=str(VALUES.relative_to(ROOT)), values_sha256=sha(VALUES), library="PentagonFunctions++ v5.0.1 (own 70-digit AMFlow boundary; independent of the 2024 s0 boundary)", precision="qd"),
        points={},
    )
    for point, run in RUNS.items():
        res = subprocess.run([sys.executable, "-B", "-I", str(CMP), "--run", run], capture_output=True, text=True, check=True)
        d = json.loads(res.stdout)
        scale = Q(d["scale"])
        chart = [Q(x) / scale for x in d["input"]]
        want = [Q(x) for x in ev[EVENT_KEY[point]]["chart"]]
        if chart != want:
            raise SystemExit(f"{run}: compiled chart differs from events.json {EVENT_KEY[point]}")
        out["points"][point] = dict(run=run, chart_equals_events_json=True, rows={str(r): d["raw_masters"]["T1"][str(r)] for r in ROWS})
    a.out.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print("compiled rows", a.out, "sha256", sha(a.out))


if __name__ == "__main__":
    main()
