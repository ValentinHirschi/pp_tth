#!/usr/bin/env bash
# Sector-126 (native mask 222, T1 sector 126) H11 release replay from tracked inputs only.
# Usage: reduction/cluster/replay_sector126.sh OUTDIR [WORKERS] [CAMPAIGN_DIR]
#
# Pure Python standard library (python3 -B); no Cargo build, no cluster or native
# Symbolica jobs, no untracked inputs.  Stages, each timed into OUTDIR/stage-seconds.json:
#   inputs      SHA-256 of tracked inputs and sector-126 fixtures against the manifest
#   integrand   exact X/Y integrands vs the tracked inner evaluator (2,132 comparisons)
#   discovery   Laporta pivot plan at paper1 mod 2^61-1, byte-compared with the fixture
#   modular     pairing conditions + unit/Z identities at paper1, 500 GeV, random chart
#   map_500     exact rational map b(eps)=N/(d D) at 500 GeV: probes + reconstruction
#   map_paper1  same at the fixed-mass paper1 chart
#   physical    physical assembly (both graphs) + summary
#   checks      weight-5 cancellations, 30 triples, roots, ledger (byte-compared)
#   mutations   every mutation must be detected
#   conversion  only with CAMPAIGN_DIR: authenticated pickle -> portable round trip
# Every deterministic output is compared with the tracked fixture or manifest digest.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out=$(mkdir -p "$1" && cd "$1" && pwd)
workers=${2:-16}
campaign=${3:-}
export PYTHONDONTWRITEBYTECODE=1
py() { python3 -B "$@"; }
fx="$root/reduction/fixtures"
man="$fx/two-loop-gg-sector126-manifest.json"
: > "$out/stage-seconds.txt"
stamp() { local name=$1; shift; local t0 t1; t0=$(date +%s.%N); "$@"; t1=$(date +%s.%N);
          py -c "print('$name', round($t1 - $t0, 3))" >> "$out/stage-seconds.txt"; }
cd "$here"
T0=$(date +%s.%N)

check_inputs() {
  py - "$root" "$man" <<'EOF'
import hashlib, json, pathlib, sys
root, man = pathlib.Path(sys.argv[1]), json.loads(pathlib.Path(sys.argv[2]).read_text())
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
bad = [n for n, d in {**man["tracked_inputs_sha256"], **man["fixture_sha256"]}.items() if sha(root / n) != d]
if bad: sys.exit(f"input digests differ: {bad}")
print("inputs ok", len(man["tracked_inputs_sha256"]) + len(man["fixture_sha256"]))
EOF
}
stamp inputs     check_inputs > "$out/inputs.log"
stamp integrand  py sector126_map.py integrand > "$out/integrand.json"
stamp discovery  py sector126_map.py discover "$out/plan.json.gz" > "$out/discovery.json"
cmp "$out/plan.json.gz" "$fx/two-loop-gg-sector126-plan.json.gz"
PAPER1="1562500/3003289 778/21 -376063/14448 -159/25 -103/16 -134237/8925"
GEV500="2343056035488559/4503599627370496 2343056035488559/281474976710656 -3963452720962105/2251799813685248 -2978458279212177/2251799813685248 -4671626480743829/2251799813685248 -6149756259985921/2251799813685248"
modular() {
  py sector126_map.py known "$fx/two-loop-gg-sector126-plan.json.gz" $PAPER1 13/41 2305843009213693951 > "$out/known-paper1.json"
  py sector126_map.py known "$fx/two-loop-gg-sector126-plan.json.gz" $GEV500 -17/53 1201000061 > "$out/known-500GeV.json"
  py sector126_map.py known "$fx/two-loop-gg-sector126-plan.json.gz" 3/7 41/3 -29/11 -7/5 -13/4 -9/2 7/19 1000000007 > "$out/known-random.json"
}
stamp modular    modular
stamp map_500    py sector126_map.py map 500_GeV "$out/map-500GeV.json.gz" --workers "$workers" --timing "$out/map-500GeV.timing.json" > "$out/map-500GeV.log"
stamp map_paper1 py sector126_map.py map fixed_mass_paper1 "$out/map-paper1.json.gz" --workers "$workers" --timing "$out/map-paper1.timing.json" > "$out/map-paper1.log"
stamp physical   py sector126_physical.py "$out/map-500GeV.json.gz" "$out/map-paper1.json.gz" "$out" > "$out/physical.log"
cmp "$out/rows.json" "$fx/two-loop-gg-sector126-rows.json"
cmp "$out/summary.json" "$fx/two-loop-gg-sector126-summary.json"
stamp checks     py sector126_checks.py release "$out/map-500GeV.json.gz" "$out/map-paper1.json.gz" "$out" "$out/checks.json" > "$out/checks.log"
cmp "$out/checks.json" "$fx/two-loop-gg-sector126-checks.json"
stamp mutations  py sector126_checks.py mutate "$out/map-500GeV.json.gz" "$out/map-paper1.json.gz" "$out" "$out/mutations.json" > "$out/mutations.log"
cmp "$out/mutations.json" "$fx/two-loop-gg-sector126-mutations.json"
if [ -n "$campaign" ]; then
  stamp conversion py sector126_checks.py convert "$campaign" "$out/map-500GeV.json.gz" "$out/map-paper1.json.gz" "$out/conversion.json" > "$out/conversion.log"
  cmp "$out/conversion.json" "$fx/two-loop-gg-sector126-conversion.json"
fi
py - "$out" "$man" <<'EOF'
import gzip, hashlib, json, pathlib, sys
out, man = pathlib.Path(sys.argv[1]), json.loads(pathlib.Path(sys.argv[2]).read_text())
sha = lambda b: hashlib.sha256(b).hexdigest()
got = {"map-500GeV.json.gz": sha((out / "map-500GeV.json.gz").read_bytes()),
       "map-paper1.json.gz": sha((out / "map-paper1.json.gz").read_bytes()),
       "physical.json": sha((out / "physical.json").read_bytes()),
       "scalars.json": sha(gzip.decompress((out / "scalars.json.gz").read_bytes()))}
bad = [k for k, v in man["regenerated_sha256"].items() if got[k] != v]
if bad: sys.exit(f"regenerated outputs differ: {bad}")
print("regenerated outputs ok")
EOF
T1=$(date +%s.%N)
py - "$out" "$T0" "$T1" "$workers" <<'EOF'
import json, os, pathlib, platform, sys
out = pathlib.Path(sys.argv[1])
st = {l.split()[0]: float(l.split()[1]) for l in (out / "stage-seconds.txt").read_text().splitlines()}
maps = {c: json.loads((out / f"map-{c}.timing.json").read_text()) for c in ("500GeV", "paper1")}
doc = {"end_to_end_wall_seconds": round(float(sys.argv[3]) - float(sys.argv[2]), 3), "stage_wall_seconds": st,
       "map_split_seconds": {c: {"probe": round(m["probe_seconds"], 3), "reconstruction": round(m["reconstruction_seconds"], 3),
                                 "probe_points": m["probe_points"], "workers": m["workers"]} for c, m in maps.items()},
       "physical_assembly_seconds": st["physical"], "workers": int(sys.argv[4]),
       "python": platform.python_version(), "cpus": os.cpu_count(), "loadavg_at_end": os.getloadavg()}
(out / "stage-seconds.json").write_text(json.dumps(doc, indent=1) + "\n")
print(json.dumps(doc))
EOF
echo "sector126 replay ok: $out"
