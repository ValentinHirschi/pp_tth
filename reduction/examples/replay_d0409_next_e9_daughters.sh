#!/usr/bin/env bash
# Regenerate the e9-cancelled light-bubble class of native D0409 and D0410 and compare it with
# the archive. verify: reuse the archived ordinary plans and Q(eps) fits; regenerate: rebuild
# them from the native numerator and require identical exact coefficients.
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_next_e9_daughters.sh output-dir [verify|regenerate]}
mode=${2:-verify}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx=reduction/fixtures
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
T2_BASIS=${T2_BASIS:-checks/oracle/two-loop/2312.08131v2/anc/T2/basis.m}
T1_WEIGHT0=${T1_WEIGHT0:-checks/oracle/two-loop/2611.12661v1/ancillary/pentagonbasis_weight0.m}
classification=benchmarks/two-loop-eight-line-classification.json
zero=$fx/two-loop-gg-d0409-scaleless-sectors.json
times="$work/times.tsv"
# D0409_NEXT_RECORD=1 writes the derived tables into the fixtures instead of comparing them.
same() { # same new archived [python-normalizer]
  if [[ -n ${D0409_NEXT_RECORD:-} ]]; then cp "$1" "$2"; return; fi
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);[x.pop('seconds',None) for x in (a,b)];assert a==b,'derived table differs: '+sys.argv[1]" "$1" "$2"
}
: > "$times"
step() { # step label command...
  local label=$1 t0 t1
  shift
  t0=$(date +%s.%N)
  "$@"
  t1=$(date +%s.%N)
  printf '%s\t%s\n' "$label" "$(python3 -B -c "print(round($t1-$t0,3))")" >> "$times"
}
python3 -B - "$fx/two-loop-gg-d0409-next-e9-daughters-ordinary.json.gz" "$work/archive" <<'PY'
import gzip, json, pathlib, sys
a = json.load(gzip.open(sys.argv[1], "rt"))
d = pathlib.Path(sys.argv[2]); d.mkdir(parents=True, exist_ok=True)
for k, v in a.items():
    if isinstance(v, dict):
        (d / f"{k}.json").write_text(json.dumps(v, separators=(",", ":")) + "\n")
PY
for g in D0409 D0410; do
  mkdir -p "$work/$g"
  step "bubble-$g" "$bin/d0409_next_bubble" "benchmarks/two-loop-$g-uncut-scalar-numerator.json.gz" "$zero" "$work/$g/source" > "$work/$g/bubble.json"
  lanes=(all)
  [[ $g == D0409 ]] && lanes=(all subset_ordinary subset_control_unsigned_D5)
  for l in "${lanes[@]}"; do
    step "t2-input-$g-$l" "$bin/d0409_t2_input" "$work/$g/source/$l-composed.json" "$classification" "$work/$g/t2/$l" > /dev/null
  done
done
same "$work/D0409/source/census.json" "$fx/two-loop-gg-d0409-next-e9-daughters-census.json"
src=$work/D0409/t2/all/physical-edge10.json
step union python3 -B reduction/cluster/d0409_next_union.py "$work/routes" \
  "bubble=$work/D0409/t2/subset_ordinary/physical-edge10.json" \
  "control=$work/D0409/t2/subset_control_unsigned_D5/physical-edge10.json" \
  "direct=$work/D0409/source/subset-direct-native.json" > /dev/null
if [[ $mode == regenerate ]]; then
  step plan "$bin/d0409_deep" t2-plan "$src" 1000000007 3/17 2200000 "$work/plan.json" 2> "$work/plan.log"
  step plan-routes "$bin/d0409_deep" t2-plan "$work/routes/bubble.json" 1000000007 3/17 3000000 "$work/plan-routes.json" 2> "$work/plan-routes.log"
  step fit-D0409 "$bin/d0409_deep" fit "$src" "$work/plan.json" 1536 "$work/fit-D0409.json" 2> "$work/fit-D0409.log"
  step fit-D0410 "$bin/d0409_deep" fit "$work/D0410/t2/all/physical-edge10.json" "$work/plan.json" 1536 "$work/fit-D0410.json" 2> "$work/fit-D0410.log"
  step fit-mu "$bin/d0409_deep" fit "$work/D0409/t2/all/mu-edge10.json" "$work/plan.json" 384 "$work/fit-mu.json" 2> "$work/fit-mu.log"
  python3 -B - "$work" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1]); get = lambda p: json.loads(p.read_text())
for k in ("fit-D0409", "fit-D0410", "fit-mu"):
    assert get(d / f"{k}.json")["terms"] == get(d / "archive" / f"{k}.json")["terms"], k
for k in ("plan", "plan-routes"):
    a, b = get(d / f"{k}.json"), get(d / "archive" / f"{k}.json")
    for x, y in zip(a["sectors"], b["sectors"], strict=True):
        assert x["selected_ordinary_seed_and_operator"] == y["selected_ordinary_seed_and_operator"], k
PY
else
  for k in plan plan-routes fit-D0409 fit-D0410 fit-mu; do cp "$work/archive/$k.json" "$work/$k.json"; done
fi
# Route A (unchanged native ISP words) against route B (integrated bubble) and the unsigned-D5 control.
for pe in "1400000023 7/29" "1600000009 -5/19"; do
  set -- $pe
  for s in bubble direct control; do
    step "at-$s-$1" "$bin/d0409_deep" at "$work/routes/$s.json" "$work/plan-routes.json" "$1" "$2" "$work/routes/at-$s-$1.json" > /dev/null
  done
  step "rust-at-$1" "$bin/d0409_deep" at "$src" "$work/plan.json" "$1" "$2" "$work/rust-edge10-$1.json" > /dev/null
done
# Independent standard-library momentum differentiation with the opposite inner dot.
(
  cd reduction/cluster
  step python-replay-1400000023 python3 -B replay_d0409_deep.py ../fixtures/two-loop-gg-d0409-source.json "$work/D0409/t2/all/physical-edge11.json" \
    "$work/plan.json" 1400000023 7/29 --reference "$work/rust-edge10-1400000023.json" --fit "$work/fit-D0409.json" --unused-prime > "$work/python-replay-1400000023.json"
  step python-replay-1600000009 python3 -B replay_d0409_deep.py ../fixtures/two-loop-gg-d0409-source.json "$work/D0409/t2/all/physical-edge11.json" \
    "$work/plan.json" 1600000009 -5/19 --reverse --reference "$work/rust-edge10-1600000009.json" --fit "$work/fit-D0409.json" --unused-prime > "$work/python-replay-1600000009.json"
)
# Closed-form one-scale reductions on their own plan (archived in verify mode).
if [[ $mode == regenerate ]]; then
  step one-scale python3 -B reduction/cluster/verify_d0409_next_one_scale.py "$src" "$bin/d0409_deep" "$work/one-scale" > "$work/one-scale.json"
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert all(x['selected_ordinary_seed_and_operator']==y['selected_ordinary_seed_and_operator'] for x,y in zip(a['sectors'],b['sectors'],strict=True))" \
    "$work/one-scale/plan.json" "$work/archive/plan-one-scale.json"
else
  mkdir -p "$work/one-scale"
  cp "$work/archive/plan-one-scale.json" "$work/one-scale/plan.json"
  step one-scale python3 -B reduction/cluster/verify_d0409_next_one_scale.py "$src" "$bin/d0409_deep" "$work/one-scale" --plan "$work/one-scale/plan.json" > "$work/one-scale.json"
fi
# Canonical T2 rotation and both published boundary transports.
for g in D0409 D0410; do
  step "project-$g" "$bin/d0409_t2_value" project "$work/fit-$g.json" "$work/fit-mu.json" "$work/$g/t2/all/physical-edge10.json" \
    benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-subsector-roots.json "$T2_BASIS" "$T1_WEIGHT0" "$work/canonical-$g.json" > /dev/null
  step "physical-$g" "$bin/d0409_t2_value" physical "$work/canonical-$g.json" benchmarks/two-loop-D0409-T2-matched-masters.json "$work/physical-$g.json" > /dev/null
  # d0409_t2_value labels its output as the edge-9 face; state the actual class instead.
  python3 -B - "$work/physical-$g.json" "$g" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
d["source"] = (f"Bare native {sys.argv[2]} numerator at helicity 5, ordered colour 0: the 1,135 words with no e9 line "
               "and undotted e10,e11 outside the committed e9 face (27 sectors), integrated light bubble embedded in T2.")
json.dump(d, open(sys.argv[1], "w"), indent=2); open(sys.argv[1], "a").write("\n")
PY
done
same "$work/physical-D0409.json" "$fx/two-loop-gg-d0409-next-e9-daughters-physical.json"
(cd reduction/cluster && step pair python3 -B project_d0409_next_pair.py "$work/physical-D0409.json" "$work/D0409/source/census.json" "$work/physical-D0410.json" > "$work/pair.json")
same "$work/pair.json" "$fx/two-loop-gg-d0409-next-e9-daughters-pair.json"
python3 -B reduction/cluster/d0409_next_report.py "$work" > "$work/checks.json"
same "$work/checks.json" "$fx/two-loop-gg-d0409-next-e9-daughters-checks.json"
echo "replay $mode passed; step times in $times"
