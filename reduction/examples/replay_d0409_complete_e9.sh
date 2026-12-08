#!/usr/bin/env bash
# Reproduce the separate signed e9 chart and its union with the completed e12 chart.
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_complete_e9.sh output-directory [verify|regenerate]}
mode=${2:-verify}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx="$root/reduction/fixtures"
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
table=${T2_MASTERS:-benchmarks/two-loop-D0409-T2-matched-masters.json}
python3 -B - "$fx/two-loop-gg-d0409-complete-e9-ordinary.json.gz" "$work" <<'PY'
import gzip,json,pathlib,sys
with gzip.open(sys.argv[1],"rt") as f: a=json.load(f)
d=pathlib.Path(sys.argv[2])
def save(name, value):
    (d/(name+".json")).write_text(json.dumps(value,separators=(",",":"))+"\n")
for k in ("plan","pinned_fit","difference_fit","mu_fit","pinned_canonical","difference_canonical","individual_analytic_controls","partition"): save(k,a[k])
for i,r in enumerate(a["checks"]):
    for k in ("pinned_dot10","difference_dot10","affine_dot10","mu_dot10"):save(k+str(i),r[k])
PY
gzip -dc "$fx/two-loop-gg-d0409-e9-weighted.json.gz" > "$work/pinned-fractional.json"
"$bin/d0409_t2_input" "$work/pinned-fractional.json" benchmarks/two-loop-eight-line-classification.json "$work/pinned"
for i in 0 1; do
  if [[ $i == 0 ]]; then p=1210039931; e=13/41; rev=(); else p=1201000061; e=17/53; rev=(--reverse); fi
  for k in pinned mu; do
    if [[ $k == mu ]]; then src=mu; else src=physical; fi
    python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$work/pinned/$src-edge11.json" \
      "$work/plan.json" "$p" "$e" "${rev[@]}" --reference "$work/${k}_dot10$i.json" --fit "$work/${k}_fit.json" > "$work/$k-check$i.json"
  done
done
python3 -B reduction/cluster/verify_d0409_t2_integrals.py "$work/pinned/physical-edge10.json" "$work/plan.json" \
  "$fx/two-loop-gg-d0409-one-scale-components.json" "$fx/two-loop-gg-d0409-e9-onshell-increment.json" "$bin/d0409_deep" "$work/gamma" > "$work/checked-gamma.json"
python3 -B reduction/cluster/verify_d0409_e9_e12_partition.py "$root" > "$work/checked-partition.json"
python3 -B reduction/cluster/verify_d0409_scaleless.py "$root" > "$work/scaleless.json"
cmp "$work/scaleless.json" "$fx/two-loop-gg-d0409-scaleless-sectors.json"
python3 -B reduction/cluster/verify_d0409_e9_quartic.py --root "$root" > "$work/quartic.json"
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1]);get=lambda k:json.loads((d/(k+".json")).read_bytes())
assert get("checked-gamma")==get("individual_analytic_controls")
assert get("checked-partition")==get("partition")
PY
physical() {
  "$bin/d0409_t2_value" physical "$1" "$table" "$work/pinned-physical.json"
  "$bin/d0409_t2_value" physical "$2" "$table" "$work/difference-physical.json"
  "$bin/d0409_t2_value" combine "$work/pinned-physical.json" "$work/difference-physical.json" \
    "$fx/two-loop-gg-d0409-complete-e12.json" "$work/checked-partition.json" "$work/joint.json"
  cmp "$work/joint.json" "$fx/two-loop-gg-d0409-e9-e12-physical.json"
  python3 -B reduction/cluster/verify_d0409_t2_physical.py "$root" "$table" "$work/joint.json" > "$work/independent-physical.json"
  cmp "$work/independent-physical.json" "$fx/two-loop-gg-d0409-e9-physical-checks.json"
}
if [[ $mode == verify ]]; then physical "$work/pinned_canonical.json" "$work/difference_canonical.json"; exit 0; fi
if [[ $mode != regenerate ]]; then echo 'expected verify or regenerate' >&2; exit 2; fi
: "${T2_BASIS:?set T2_BASIS to the published T2/basis.m}"
: "${T1_WEIGHT0:?set T1_WEIGHT0 to pentagonbasis_weight0.m, which also contains the T2 vector}"
if [[ -n ${D0409_AFFINE_SOURCE_DIR:-} ]]; then
  src=$(cd "$D0409_AFFINE_SOURCE_DIR" && pwd)
else
  src="$work/source"
  D0409_BIN_DIR="$bin" bash reduction/examples/replay_d0409_affine.sh "$src" both
fi
for k in affine difference; do
  "$bin/d0409_t2_input" "$src/$k/e9-weights.json" benchmarks/two-loop-eight-line-classification.json "$work/$k"
done
"$bin/d0409_deep" t2-plan "$work/pinned/physical-edge10.json" 1000000007 3/17 2200000 "$work/new-plan.json"
"$bin/d0409_deep" fit "$work/pinned/mu-edge10.json" "$work/new-plan.json" 384 "$work/new-mu-fit.json"
for k in pinned difference; do
  "$bin/d0409_deep" fit "$work/$k/physical-edge10.json" "$work/new-plan.json" 768 "$work/new-$k-fit.json"
  "$bin/d0409_t2_value" project "$work/new-$k-fit.json" "$work/new-mu-fit.json" "$work/$k/physical-edge10.json" \
    benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-subsector-roots.json "$T2_BASIS" "$T1_WEIGHT0" "$work/new-$k-canonical.json"
done
"$bin/d0409_deep" fit "$work/affine/physical-edge11.json" "$work/new-plan.json" 768 "$work/new-affine-fit.json"
"$bin/d0409_t2_value" project "$work/new-affine-fit.json" "$work/new-mu-fit.json" "$work/affine/physical-edge11.json" \
  benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-subsector-roots.json "$T2_BASIS" "$T1_WEIGHT0" "$work/new-affine-canonical.json"
"$bin/d0409_t2_value" check-linearity "$work/new-pinned-fit.json" "$work/new-difference-fit.json" "$work/new-affine-fit.json" \
  "$work/new-pinned-canonical.json" "$work/new-difference-canonical.json" "$work/new-affine-canonical.json"
for i in 0 1; do
  if [[ $i == 0 ]]; then p=1210039931; e=13/41; rev=(); else p=1201000061; e=17/53; rev=(--reverse); fi
  python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$work/difference/physical-edge11.json" \
    "$work/new-plan.json" "$p" "$e" "${rev[@]}" --reference "$work/difference_dot10$i.json" --fit "$work/new-difference-fit.json" > "$work/difference-check$i.json"
  "$bin/d0409_deep" at "$work/affine/physical-edge11.json" "$work/new-plan.json" "$p" "$e" "$work/absolute-affine$i.json"
done
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1]);get=lambda k:json.loads((d/(k+".json")).read_bytes())
for k in ("pinned","difference","mu"):
    assert get(k+"_fit")["terms"]==get("new-"+k+"-fit")["terms"]
for k in ("pinned","difference"):
    assert get(k+"_canonical")==get("new-"+k+"-canonical")
for i in "01":
    p=get("pinned-check"+i);d0=get("difference-check"+i);a=get("absolute-affine"+i)
    assert a["names"]==d0["names"]==p["names"] and len(a["names"])==19
    assert all((x+y-z)%a["prime"]==0 for x,y,z in zip(p["weights_real_imaginary"],d0["weights_real_imaginary"],a["weights_real_imaginary"]))
PY
physical "$work/new-pinned-canonical.json" "$work/new-difference-canonical.json"
python3 -B reduction/cluster/verify_d0409_t2_fresh.py "$fx/two-loop-gg-d0409-source.json" "$work" > "$work/fresh-field.json"
cmp "$work/fresh-field.json" "$fx/two-loop-gg-d0409-e9-fresh-field.json"
