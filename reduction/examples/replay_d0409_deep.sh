#!/usr/bin/env bash
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_deep.sh output-directory [verify|regenerate]}
mode=${2:-verify}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx="$root/reduction/fixtures"
packed="$fx/two-loop-gg-d0409-below215-exact.json.gz"
campaign="$fx/two-loop-gg-d0409-complete-215-ordinary.json.gz"
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
python3 -B - "$work" "$campaign" "$mode" "$packed" <<'PY'
from fractions import Fraction
import gzip,json,pathlib,sys
d=pathlib.Path(sys.argv[1])
with gzip.open(sys.argv[2],"rt") as f: report=json.load(f)
for k in ("plan","fit","original_field","reversed_field"):
    (d/(k+".json")).write_text(json.dumps(report[k],separators=(",",":"))+"\n")
if sys.argv[3]=="regenerate":
    with gzip.open(sys.argv[4],"rt") as f: packed=json.load(f)
    rows=[]
    for n,pair in packed["terms"]:
        coeff=[]
        for den,scale,integers in pair:
            q=Fraction(scale)
            coeff.append({"numerator":[str(q*int(k)) for k in integers],"denominator":packed["denominators"][den]})
        rows.append({"powers":n,"coefficient":coeff})
    (d/"raw.json").write_text(json.dumps({"event":packed["event"],"terms":rows},separators=(",",":"))+"\n")
PY
python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$packed" "$work/plan.json" \
  1210039931 13/41 --reference "$work/original_field.json" --fit "$work/fit.json" > "$work/check1.json"
python3 -B reduction/cluster/replay_d0409_deep.py "$fx/two-loop-gg-d0409-source.json" "$packed" "$work/plan.json" \
  1201000061 17/53 --reverse --reference "$work/reversed_field.json" --fit "$work/fit.json" > "$work/check2.json"
if [[ $mode == verify ]]; then
  cat "$work/check1.json" "$work/check2.json"
  exit 0
fi
if [[ $mode != regenerate ]]; then echo 'expected verify or regenerate' >&2; exit 2; fi
"$bin/d0409_deep" plan "$work/raw.json" 1000000007 3/17 2200000 "$work/regenerated-plan.json"
"$bin/d0409_deep" fit "$work/raw.json" "$work/regenerated-plan.json" 1024 "$work/regenerated-fit.json"
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1]);read=lambda k:json.loads((d/(k+".json")).read_bytes())
if read("fit")["terms"]!=read("regenerated-fit")["terms"]:
    raise SystemExit("exact full signed source coefficients differ")
PY
if [[ -n ${T1_BASIS:-} ]]; then
  "$bin/d0409_deep_value" "$work/regenerated-fit.json" benchmarks/two-loop-D0409-matched-masters.json \
    benchmarks/two-loop-D0409-independent-sources.json benchmarks/two-loop-D0409-subsector-roots.json "$T1_BASIS" \
    "$fx/two-loop-gg-d0409-e12-dual-source-components.json" "$fx/two-loop-gg-d0409-one-scale-components.json" \
    "$fx/two-loop-gg-d0409-below215-matched-masters.json" "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$work/physical.json"
  cmp "$work/physical.json" "$fx/two-loop-gg-d0409-complete-215-physical.json"
  if [[ -n ${T1_WEIGHT0:-} ]]; then
    gzip -dc "$fx/two-loop-gg-d0409-below215-master-coefficients.json.gz" > "$work/ten-raw-directions.json"
    "$bin/d0409_deep_pole" "$work/regenerated-fit.json" "$work/physical.json" "$work/ten-raw-directions.json" \
      "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$fx/two-loop-gg-d0409-one-scale-components.json" \
      "$T1_WEIGHT0" "$work/pole.json"
    cmp "$work/pole.json" "$fx/two-loop-gg-d0409-complete-215-leading-pole.json"
  fi
fi
