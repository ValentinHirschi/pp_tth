#!/usr/bin/env bash
# Reconstruct the change in the complete S215 component under the independent affine spin fit.
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_full_affine.sh output-directory [verify|regenerate]}
mode=${2:-verify}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx="$root/reduction/fixtures"
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
input="$fx/two-loop-gg-d0409-complete-215-affine-ordinary.json.gz"
python3 -B - "$input" "$work" <<'PY'
import gzip,json,pathlib,sys
with gzip.open(sys.argv[1],"rt") as f: a=json.load(f)
d=pathlib.Path(sys.argv[2])
def save(k,v):
    (d/(k+".json")).write_text(json.dumps(v,separators=(",",":"))+"\n")
for k in ("plan","fit","difference_physical","difference_pole"): save(k,a[k])
for i,t in enumerate(a["verification"]):
    for key in ("pinned","affine","difference","incoming"):
        save(key+str(i),t[key])
PY
for i in 0 1; do
  if [[ $i == 0 ]]; then p=1210039931; e=13/41; rev=(); else p=1201000061; e=17/53; rev=(--reverse); fi
  python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$work/incoming$i.json" \
    "$work/plan.json" "$p" "$e" "${rev[@]}" --reference "$work/difference$i.json" --fit "$work/fit.json" > "$work/check$i.json"
done
if [[ $mode == verify ]]; then cat "$work/check0.json" "$work/check1.json"; exit 0; fi
if [[ $mode != regenerate ]]; then echo 'expected verify or regenerate' >&2; exit 2; fi
: "${T1_BASIS:?set T1_BASIS to the published T1/basis.m}"
: "${T1_WEIGHT0:?set T1_WEIGHT0 to the published pentagonbasis_weight0.m}"
# The native charts and their original 1,730 proper weights are regenerated, before the new ordinary solve.
if [[ -n ${D0409_AFFINE_SOURCE_DIR:-} ]]; then
  src=$(cd "$D0409_AFFINE_SOURCE_DIR" && pwd)
else
  src="$work/source"
  D0409_BIN_DIR="$bin" bash reduction/examples/replay_d0409_affine.sh "$src" both
fi
gzip -dc "$fx/two-loop-gg-d0409-e12-215-exact-proper.json.gz" > "$work/pinned-source.json"
gzip -dc "$fx/two-loop-gg-d0409-below215-master-coefficients.json.gz" > "$work/ten.json"
raw="$src/difference/215-exact.json"
"$bin/d0409_deep" all-proper-plan "$raw" 1000000007 3/17 2200000 "$work/rebuilt-plan.json"
"$bin/d0409_deep" fit "$raw" "$work/rebuilt-plan.json" 768 "$work/rebuilt-fit.json"
for i in 0 1; do
  if [[ $i == 0 ]]; then p=1210039931; e=13/41; else p=1201000061; e=17/53; fi
  "$bin/d0409_deep" at "$work/pinned-source.json" "$work/rebuilt-plan.json" "$p" "$e" "$work/current-pinned$i.json"
  "$bin/d0409_deep" at "$src/affine/215-exact.json" "$work/rebuilt-plan.json" "$p" "$e" "$work/current-affine$i.json"
  "$bin/d0409_deep" at "$raw" "$work/rebuilt-plan.json" "$p" "$e" "$work/current-difference$i.json"
done
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1]); get=lambda n:json.loads((d/(n+".json")).read_bytes())
assert get("fit")["terms"]==get("rebuilt-fit")["terms"]
for i in "01":
    for k in ["pinned","affine","difference"]:
        assert get(k+i)["weights_real_imaginary"]==get("current-"+k+i)["weights_real_imaginary"]
PY
"$bin/d0409_deep_value" "$work/rebuilt-fit.json" benchmarks/two-loop-D0409-matched-masters.json \
  benchmarks/two-loop-D0409-independent-sources.json benchmarks/two-loop-D0409-subsector-roots.json "$T1_BASIS" \
  "$src/difference/four.json" "$fx/two-loop-gg-d0409-one-scale-components.json" \
  "$fx/two-loop-gg-d0409-below215-matched-masters.json" "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$work/rebuilt-physical.json"
"$bin/d0409_deep_pole" "$work/rebuilt-fit.json" "$work/rebuilt-physical.json" "$work/ten.json" \
  "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$fx/two-loop-gg-d0409-one-scale-components.json" "$T1_WEIGHT0" "$work/rebuilt-pole.json"
"$bin/d0409_full_affine" "$fx/two-loop-gg-d0409-complete-215-physical.json" "$work/rebuilt-physical.json" \
  "$fx/two-loop-gg-d0409-complete-215-leading-pole.json" "$work/rebuilt-pole.json" "$work/current-pinned0.json" \
  "$work/current-affine0.json" "$work/current-difference0.json" "$work/check0.json" "$work/rebuilt-affine.json"
cmp "$work/rebuilt-affine.json" "$fx/two-loop-gg-d0409-complete-215-affine.json"
