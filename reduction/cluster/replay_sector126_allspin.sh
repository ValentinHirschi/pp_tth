#!/usr/bin/env bash
# All-helicity, Born-projected sector-126 (native mask 222) release replay from tracked inputs only.
# Usage: reduction/cluster/replay_sector126_allspin.sh OUTDIR [WORKERS=16] [MAP_500]
#
# OUTDIR must not exist or be empty. Without MAP_500 the lossless 500 GeV map is regenerated with
# sector126_map.py (about one minute with 16 workers) and must match the digest pinned by the sector-126
# release manifest; with MAP_500 an existing map file is used after the same digest check.
# Stages (wall times in OUTDIR/stage-seconds.json):
#   inputs   SHA-256 of the tracked inputs against two-loop-gg-sector126-allspin-manifest.json
#   map      regenerate (or digest-check) map-500GeV.json.gz
#   weights  exact all-helicity mask-222 weights (exact IBP, no fit) -> weights.json.gz (digest-pinned)
#   born     exact C, weight-5 test, T1 contraction, Born interference, fit family, cumulative sums
#   checks   supports/disjointness incl. mask 254, 90 words/30 triples, fit algebra, negative controls
#   degree   modular identity test of the map at fresh primes and random eps
# Every deterministic output is compared byte for byte with its tracked fixture.
# Needs python3 >= 3.10 and uv with an mpmath wheel in its offline cache; no Cargo, cluster or network.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
[ -z "$(ls -A "$out")" ] || { echo "OUTDIR $out is not empty" >&2; exit 2; }
workers=${2:-16}
map=${3:-}
export PYTHONDONTWRITEBYTECODE=1
run() { uv run --no-project --offline --with mpmath python -B "$@"; }
fx="$root/reduction/fixtures"
: > "$out/stage-seconds.txt"
stamp() { local name=$1; shift; local t0 t1; t0=$(date +%s.%N); "$@"; t1=$(date +%s.%N);
          python3 -B -c "print('$name', round($t1 - $t0, 3))" >> "$out/stage-seconds.txt"; }
cd "$here"
T0=$(date +%s.%N)
stamp inputs run sector126_allspin.py inputs > "$out/inputs.log"
if [ -n "$map" ]; then
  stamp map run sector126_allspin.py inputs --map500 "$map" > "$out/map.log"
else
  map="$out/map-500GeV.json.gz"
  stamp map python3 -B sector126_map.py map 500_GeV "$map" --workers "$workers" \
        --timing "$out/map-500GeV.timing.json" > "$out/map.log"
  run sector126_allspin.py inputs --map500 "$map" >> "$out/map.log"
fi
stamp weights run sector126_allspin.py weights "$out/weights.json.gz" "$out/weights-receipt.json" \
      --timing "$out/weights.timing.json" > "$out/weights.log"
cmp "$out/weights-receipt.json" "$fx/two-loop-gg-sector126-allspin-weights-receipt.json"
stamp born run sector126_allspin.py born "$out/weights.json.gz" "$map" "$out/born.json" \
      --timing "$out/born.timing.json" > "$out/born.log"
cmp "$out/born.json" "$fx/two-loop-gg-sector126-allspin-born.json"
stamp checks run sector126_allspin.py checks "$out/weights.json.gz" "$map" "$out/born.json" "$out/checks.json" \
      --timing "$out/checks.timing.json" > "$out/checks.log"
cmp "$out/checks.json" "$fx/two-loop-gg-sector126-allspin-checks.json"
stamp degree run sector126_allspin.py degree "$map" "$out/degree.json" --workers "$(( workers < 8 ? workers : 8 ))" \
      --timing "$out/degree.timing.json" > "$out/degree.log"
cmp "$out/degree.json" "$fx/two-loop-gg-sector126-allspin-degree.json"
run sector126_allspin.py manifest verify "$out" > "$out/manifest.log"
T1=$(date +%s.%N)
python3 -B - "$out" "$T0" "$T1" "$workers" <<'EOF'
import json, os, pathlib, platform, statistics, sys
out = pathlib.Path(sys.argv[1])
st = {l.split()[0]: float(l.split()[1]) for l in (out / "stage-seconds.txt").read_text().splitlines()}
doc = {"end_to_end_wall_seconds": round(float(sys.argv[3]) - float(sys.argv[2]), 3), "stage_wall_seconds": st,
       "workers": int(sys.argv[4]), "python": platform.python_version(), "cpus": os.cpu_count(),
       "loadavg_at_end": os.getloadavg()}
for name in ("weights", "born", "checks"):
    doc[f"{name}_split_seconds"] = json.loads((out / f"{name}.timing.json").read_text())
mt = out / "map-500GeV.timing.json"
if mt.exists():
    m = json.loads(mt.read_text())
    doc["map_rational_fixed_chart"] = {
        "probe_wall_seconds": round(m["probe_seconds"], 3), "reconstruction_wall_seconds": round(m["reconstruction_seconds"], 3),
        "probe_points": m["probe_points"], "workers": m["workers"],
        "per_point_median_seconds": {k: round(statistics.median(p[k] for p in m["per_point"]), 3) for k in m["per_point"][0]},
        "per_point_cpu_sum_seconds": round(sum(p["total"] for p in m["per_point"]), 3)}
d = json.loads((out / "degree.timing.json").read_text())
doc["modular_generic_point"] = {p: {"wall_seconds": round(v["wall_seconds"], 3), "workers": v["workers"],
                                    "per_point_median_seconds": {k: round(statistics.median(x[k] for x in v["per_point"]), 3)
                                                                 for k in v["per_point"][0]}}
                                for p, v in d["per_prime"].items()}
(out / "stage-seconds.json").write_text(json.dumps(doc, indent=1) + "\n")
print(json.dumps(doc["stage_wall_seconds"]), doc["end_to_end_wall_seconds"])
EOF
echo "sector126 all-spin replay ok: $out"
