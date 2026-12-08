#!/usr/bin/env bash
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_lower.sh output-directory [verify|regenerate]}
mode=${2:-verify}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx="$root/reduction/fixtures"
weights_archive="$fx/two-loop-gg-d0409-e12-215-exact-proper.json.gz"
plans_archive="$fx/two-loop-gg-d0409-below215-plans.json.gz"
packed_archive="$fx/two-loop-gg-d0409-below215-exact.json.gz"
python3 -B reduction/cluster/replay_d0409_lower.py "$fx/two-loop-gg-d0409-source.json" \
  "$weights_archive" "$plans_archive" --packed "$packed_archive" > "$work/independent-check.json"
if [[ $mode == verify ]]; then
  cat "$work/independent-check.json"
  exit 0
fi
if [[ $mode != regenerate ]]; then
  echo "mode must be verify or regenerate" >&2
  exit 2
fi
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
gzip -dc "$weights_archive" > "$work/weighted.json"
python3 -B - "$plans_archive" "$work" <<'PY'
import gzip,json,pathlib,sys
with gzip.open(sys.argv[1],"rt") as f:
    plans=json.load(f)["independent_plans"]
for p in plans:
    (pathlib.Path(sys.argv[2])/f'plan-{p["paper_sector"]}.json').write_text(json.dumps(p))
PY
pairs=()
fits=()
for sec in 87 151 210 211 212 213 214; do
  if [[ $sec == 210 || $sec == 212 ]]; then
    limits=(1 2 3)
  else
    limits=(2 5 6)
  fi
  "$bin/d0409_lower" "$work/weighted.json" "$sec" "${limits[@]}" 1210039931 13/41 1800000 \
    "$work/checked-$sec.json" "$work/plan-$sec.json"
  if [[ $sec != 210 && $sec != 212 ]]; then
    "$bin/d0409_e12_cut" fit "$work/weighted.json" "$work/checked-$sec.json" 640 "$work/fit-$sec.json"
    fits+=("$work/fit-$sec.json")
  fi
  "$bin/d0409_e12_cut" tails "$work/weighted.json" "$work/checked-$sec.json" "$work/profiles-$sec.json"
  "$bin/d0409_e12_cut" exact-tails "$work/weighted.json" "$work/checked-$sec.json" \
    "$work/profiles-$sec.json" 640 "$work/exact-$sec.json"
  pairs+=("$work/checked-$sec.json" "$work/exact-$sec.json")
done
"$bin/d0409_lower_merge" "$work/packed.json" "$work/raw.json" "$work/metrics.json" "${pairs[@]}"
python3 -B - "$packed_archive" "$work/packed.json" "$fx/two-loop-gg-d0409-below215-master-coefficients.json.gz" "${fits[@]}" <<'PY'
import gzip,hashlib,json,pathlib,sys
with gzip.open(sys.argv[1],"rb") as stream:
    archived=hashlib.file_digest(stream,"sha256").digest()
with pathlib.Path(sys.argv[2]).open("rb") as stream:
    fresh=hashlib.file_digest(stream,"sha256").digest()
if fresh!=archived:
    raise SystemExit("packed rational table disagrees with archived bytes")
with gzip.open(sys.argv[3],"rt") as f:
    expected={r["paper_sector"]:r["terms"] for r in json.load(f)["fits"]}
for path in sys.argv[4:]:
    r=json.loads(pathlib.Path(path).read_bytes())
    if r["terms"]!=expected.pop(r["paper_sector"]):
        raise SystemExit("reconstructed canonical weight differs")
if expected:
    raise SystemExit("missing a canonical pair")
print("Verified every packed coefficient and all ten canonical direction weights.")
PY
if [[ -n ${T1_BASIS:-} ]]; then
  "$bin/d0409_lower_value" benchmarks/two-loop-D0409-matched-masters.json \
    benchmarks/two-loop-D0409-independent-sources.json "$T1_BASIS" "$work/physical.json" "${fits[@]}"
  cmp "$work/physical.json" "$fx/two-loop-gg-d0409-below215-matched-masters.json"
fi
