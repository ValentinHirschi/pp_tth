#!/usr/bin/env bash
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_sunset.sh output-directory}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx="$root/reduction/fixtures"
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
python3 -B - "$work" "$fx" <<'PY'
from fractions import Fraction
import gzip,json,pathlib,sys
out,fx=map(pathlib.Path,sys.argv[1:])
def read(name):
    with gzip.open(fx/name,"rb") as f: return json.load(f)
def save(name,data):
    (out/name).write_text(json.dumps(data,separators=(",",":"))+"\n")
packed=read("two-loop-gg-d0409-below215-exact.json.gz")
witness=read("two-loop-gg-d0409-descendant-209-ordinary.json.gz")
plan=witness["independent_209_plan"]
rows=[]
for n,cc in packed["terms"]:
    mask=sum(1<<(rho-1) for rho,k in zip((2,3,1,4,7,8,5),n) if k>0)
    if mask!=209: continue
    pair=[]
    for den,scale,integers in cc:
        s=Fraction(scale)
        pair.append({"numerator":[str(s*int(k)) for k in integers],"denominator":packed["denominators"][den]})
    rows.append({"powers":n,"coefficient":pair})
if len(rows)!=317: raise ValueError("signed S209 source differs from the published table")
save("weighted-209.json",{"event":packed["event"],"terms":rows})
save("plan-209.json",plan)
plan145=witness["independent_145_plan"]
save("plan-145.json",plan145)
weights=[dict((tuple(n),x) for n,x in c["proper_integrals"]) for c in plan["physical_components"]]
tests=[]
for r in plan145["resolved"]:
    n=tuple(r["powers"])
    tests.append({"powers":n,"coefficient":[{"numerator":[str(q.get(n,0))],"denominator":["1"]} for q in weights]})
save("heldout-145-weights.json",{"event":packed["event"],"terms":tests})
save("expected-fit.json",witness["fit"]["raw_sunset_source_coefficients"])
PY
for sec in 209 145; do
  bank="$work/weighted-209.json"
  if [[ $sec == 145 ]]; then bank="$work/heldout-145-weights.json"; fi
  python3 -B reduction/cluster/replay_d0409_lower.py "$fx/two-loop-gg-d0409-source.json" "$bank" "$work/plan-$sec.json" > "$work/verified-$sec.json"
done
"$bin/d0409_e12_cut" sunset209 "$work/weighted-209.json" "$work/plan-209.json" "$work/plan-145.json" 704 "$work/full-fit.json"
python3 -B - "$work" <<'PY'
import json,pathlib,sys
d=pathlib.Path(sys.argv[1])
assert json.loads((d/"full-fit.json").read_bytes())["raw_sunset_source_coefficients"]==json.loads((d/"expected-fit.json").read_bytes())
PY
"$bin/d0409_sunset_value" "$work/full-fit.json" benchmarks/two-loop-D0409-matched-masters.json \
  benchmarks/two-loop-D0409-independent-sources.json "$fx/two-loop-gg-d0409-below215-matched-masters.json" \
  "$fx/two-loop-gg-d0409-one-scale-components.json" "$work/plan-145.json" "$work/physical.json"
cmp "$work/physical.json" "$fx/two-loop-gg-d0409-descendant-209-sunset.json"
