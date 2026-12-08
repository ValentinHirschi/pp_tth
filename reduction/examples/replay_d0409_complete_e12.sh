#!/usr/bin/env bash
# Reproduce the second daughter and combine the two complete e12 contact projections.
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_complete_e12.sh output-directory [verify|regenerate]}
mode=${2:-verify}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx="$root/reduction/fixtures"
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
python3 -B - "$fx/two-loop-gg-d0409-complete-95-ordinary.json.gz" "$work" <<'PY'
import gzip,json,pathlib,sys
with gzip.open(sys.argv[1],"rt") as f: a=json.load(f)
d=pathlib.Path(sys.argv[2])
def save(k,s):
    (d/(k+".json")).write_text(json.dumps(s,separators=(",",":"))+"\n")
for k in ("plan","fit","difference_fit","pole","difference_pole","physical","difference_physical","gamma_controls"):save(k,a[k])
for i,c in enumerate(a["controls"]):
    for k in ("pinned_dot9","pinned_dot11","affine_dot9","difference_dot9"): save(k+str(i),c[k])
PY
gzip -dc "$fx/two-loop-gg-d0409-e12-95-canonical.json.gz" > "$work/projected.json"
"$bin/d0409_s95_input" "$work/projected.json" "$work/dot9.json" "$work/dot11.json"
for i in 0 1; do
  if [[ $i == 0 ]]; then p=1210039931; e=13/41; rev=(); else p=1201000061; e=17/53; rev=(--reverse); fi
  python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$work/dot11.json" \
    "$work/plan.json" "$p" "$e" "${rev[@]}" --reference "$work/pinned_dot9$i.json" --fit "$work/fit.json" > "$work/check$i.json"
done
python3 -B reduction/cluster/verify_d0409_s95.py "$work/plan.json" "$work/dot9.json" \
  "$fx/two-loop-gg-d0409-one-scale-components.json" "$bin/d0409_deep" "$work/gamma" > "$work/rechecked-gamma.json"
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1]); read=lambda n:json.loads((d/(n+".json")).read_bytes())
assert read("rechecked-gamma")==read("gamma_controls")
PY
combine() {
  "$bin/d0409_e12_complete" "$1" "$2" "$fx/two-loop-gg-d0409-complete-215-physical.json" \
    "$fx/two-loop-gg-d0409-complete-215-affine.json" "$3" "$4" \
    "$fx/two-loop-gg-d0409-complete-215-leading-pole.json" "$work/e12.json"
  cmp "$work/e12.json" "$fx/two-loop-gg-d0409-complete-e12.json"
  if [[ $mode == regenerate ]]; then
    python3 -B reduction/cluster/d0409_shared_master_errors.py "$src/difference" > "$work/shared-master-errors.json"
  else
    python3 -B reduction/cluster/d0409_shared_master_errors.py > "$work/shared-master-errors.json"
  fi
  cmp "$work/shared-master-errors.json" "$fx/two-loop-gg-d0409-e12-shared-master-errors.json"
  python3 -B reduction/cluster/verify_d0409_e12_fresh.py "$fx" "$work/dot11.json" > "$work/fresh-field.json"
  cmp "$work/fresh-field.json" "$fx/two-loop-gg-d0409-e12-fresh-field.json"
}
if [[ $mode == verify ]]; then
  combine "$work/physical.json" "$work/difference_physical.json" "$work/pole.json" "$work/difference_pole.json"
  exit 0
fi
if [[ $mode != regenerate ]]; then echo 'expected verify or regenerate' >&2; exit 2; fi
: "${T1_BASIS:?set T1_BASIS to the published T1/basis.m}"
: "${T1_WEIGHT0:?set T1_WEIGHT0 to the published pentagonbasis_weight0.m}"
if [[ -n ${D0409_AFFINE_SOURCE_DIR:-} ]]; then
  src=$(cd "$D0409_AFFINE_SOURCE_DIR" && pwd)
else
  src="$work/source"
  D0409_BIN_DIR="$bin" bash reduction/examples/replay_d0409_affine.sh "$src" both
fi
"$bin/d0409_deep" s95-plan "$work/dot9.json" 1000000007 3/17 2200000 "$work/new-plan.json"
gzip -dc "$fx/two-loop-gg-d0409-below215-master-coefficients.json.gz" > "$work/ten.json"
for lane in affine difference; do
  "$bin/d0409_s95_input" "$src/$lane/two-loop-gg-d0409-e12-95-canonical.json" "$work/$lane-dot9.json" "$work/$lane-dot11.json"
done
for lane in original difference; do
  if [[ $lane == original ]]; then
    incoming="$work/dot9.json"; four="$fx/two-loop-gg-d0409-e12-dual-source-components.json"; expected="$work/fit.json"
  else
    incoming="$work/difference-dot9.json"; four="$src/difference/four.json"; expected="$work/difference_fit.json"
  fi
  "$bin/d0409_deep" fit "$incoming" "$work/new-plan.json" 768 "$work/$lane-new-fit.json"
  python3 -B - "$work/$lane-new-fit.json" "$expected" <<'PY'
import json,sys
with open(sys.argv[1]) as a,open(sys.argv[2]) as b: assert json.load(a)["terms"]==json.load(b)["terms"]
PY
  "$bin/d0409_deep_value" "$work/$lane-new-fit.json" benchmarks/two-loop-D0409-matched-masters.json \
    benchmarks/two-loop-D0409-independent-sources.json benchmarks/two-loop-D0409-subsector-roots.json "$T1_BASIS" \
    "$four" "$fx/two-loop-gg-d0409-one-scale-components.json" "$fx/two-loop-gg-d0409-below215-matched-masters.json" \
    "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$work/$lane-value.json" benchmarks/two-loop-D0937-planar-daughters.json
  "$bin/d0409_deep_pole" "$work/$lane-new-fit.json" "$work/$lane-value.json" "$work/ten.json" \
    "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$fx/two-loop-gg-d0409-one-scale-components.json" "$T1_WEIGHT0" "$work/$lane-pole.json"
done
for i in 0 1; do
  if [[ $i == 0 ]]; then p=1210039931; e=13/41; rev=(); else p=1201000061; e=17/53; rev=(--reverse); fi
  python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$work/difference-dot11.json" \
    "$work/new-plan.json" "$p" "$e" "${rev[@]}" --reference "$work/difference_dot9$i.json" --fit "$work/difference-new-fit.json" > "$work/difference-check$i.json"
  "$bin/d0409_deep" at "$work/affine-dot9.json" "$work/new-plan.json" "$p" "$e" "$work/observed-affine$i.json"
done
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1]);read=lambda key:json.loads((d/(key+".json")).read_bytes())
for i in "01":
    o=read("check"+i);a=read("observed-affine"+i);b=read("difference-check"+i)
    assert (a["prime"],a["epsilon"],a["names"])==(b["prime"],b["epsilon"],b["names"])==(o["prime"],o["epsilon"],o["names"])
    assert len(a["names"])==17
    assert all((x+y-z)%a["prime"]==0 for x,y,z in zip(o["weights_real_imaginary"],b["weights_real_imaginary"],a["weights_real_imaginary"]))
PY
combine "$work/original-value.json" "$work/difference-value.json" "$work/original-pole.json" "$work/difference-pole.json"
