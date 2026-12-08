#!/usr/bin/env bash
# Regenerate the e10-cancelled e9,e11 light-bubble class of native D0409 and D0410 (paper T1
# sector-95 routing) and compare it with the archive. verify: reuse the archived ordinary plans
# and Q(eps) fits; regenerate: rebuild them from the native numerators and require identical
# exact coefficients and selected equations.
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_e10_bubble.sh output-dir [verify|regenerate]}
mode=${2:-verify}
[[ $mode == verify || $mode == regenerate ]] || { echo 'expected verify or regenerate' >&2; exit 2; }
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx=reduction/fixtures
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
T1_BASIS=${T1_BASIS:-checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m}
zero=$fx/two-loop-gg-d0409-scaleless-sectors.json
recurrence=$fx/two-loop-d0409-paper95-archived-recurrence.json.gz
chart=13/25,23/3,-5/4,-7/5,-9/4,-12/7
times="$work/times.tsv"
# D0409_E10_RECORD=1 writes the derived tables into the fixtures instead of comparing them.
same() { # same new archived
  if [[ -n ${D0409_E10_RECORD:-} ]]; then cp "$1" "$2"; return; fi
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
python3 -B - "$fx/two-loop-gg-d0409-e10-bubble-ordinary.json.gz" "$work/archive" <<'PY'
import gzip, json, pathlib, sys
a = json.load(gzip.open(sys.argv[1], "rt"))
d = pathlib.Path(sys.argv[2]); d.mkdir(parents=True, exist_ok=True)
for k, v in a.items():
    if isinstance(v, dict):
        (d / f"{k}.json").write_text(json.dumps(v, separators=(",", ":")) + "\n")
PY
# 1. Census, inner tensor integration, exact Feynman checks, sector-95 recurrence and promotion.
for g in D0409 D0410; do
  mkdir -p "$work/$g"
  step "bubble-$g" "$bin/d0409_e10_bubble" "benchmarks/two-loop-$g-uncut-scalar-numerator.json.gz" "$zero" "$work/$g/source" "$recurrence" > "$work/$g/bubble.json"
  lanes=(all)
  [[ $g == D0409 ]] && lanes=(all low_words subset_ordinary subset_control_flipped_D6)
  for l in "${lanes[@]}"; do
    mkdir -p "$work/$g/native/$l"
    step "embed-$g-$l" "$bin/d0409_s95_input" "$work/$g/source/$l-paper95.json" "$work/$g/native/$l/dot9.json" "$work/$g/native/$l/dot11.json" > /dev/null
  done
done
same "$work/D0409/source/census.json" "$fx/two-loop-gg-d0409-e10-bubble-census.json"
python3 -B reduction/cluster/d0409_next_union.py "$work/routes" \
  "bubble=$work/D0409/native/subset_ordinary/dot9.json" \
  "control=$work/D0409/native/subset_control_flipped_D6/dot9.json" \
  "direct=$work/D0409/source/subset-direct-native.json" > /dev/null
# Fresh rational chart: tensor integration and routes only (no archived recurrence there).
R=$work/rational-point
mkdir -p "$R"
step rational-bubble "$bin/d0409_e10_bubble" benchmarks/two-loop-D0409-uncut-scalar-numerator.json.gz "$zero" "$R/source" --chart "$chart" > "$R/bubble.json"
for l in subset_ordinary subset_control_flipped_D6; do
  mkdir -p "$R/native/$l"
  "$bin/d0409_s95_input" "$R/source/$l-paper95.json" "$R/native/$l/dot9.json" "$R/native/$l/dot11.json" > /dev/null
done
python3 -B reduction/cluster/d0409_next_union.py "$R/routes" "bubble=$R/native/subset_ordinary/dot9.json" \
  "control=$R/native/subset_control_flipped_D6/dot9.json" "direct=$R/source/subset-direct-native.json" > /dev/null
src=$work/D0409/native/all/dot9.json
if [[ $mode == regenerate ]]; then
  step plan "$bin/d0409_deep" s95-plan "$src" 1000000007 3/17 2200000 "$work/plan.json" 2> "$work/plan.log"
  step plan-routes "$bin/d0409_deep" s95-plan "$work/routes/bubble.json" 1000000007 3/17 3000000 "$work/plan-routes.json" 2> "$work/plan-routes.log"
  step plan-rational "$bin/d0409_deep" s95-plan "$R/routes/bubble.json" 1000000007 3/17 3000000 "$work/plan-rational.json" 2> "$work/plan-rational.log"
  step fit-D0409 "$bin/d0409_deep" fit "$src" "$work/plan.json" 1536 "$work/fit-D0409.json" 2> "$work/fit-D0409.log"
  step fit-D0410 "$bin/d0409_deep" fit "$work/D0410/native/all/dot9.json" "$work/plan.json" 1536 "$work/fit-D0410.json" 2> "$work/fit-D0410.log"
  step fit-low "$bin/d0409_deep" fit "$work/D0409/native/low_words/dot9.json" "$work/plan.json" 1536 "$work/fit-low.json" 2> "$work/fit-low.log"
  python3 -B - "$work" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1]); get = lambda p: json.loads(p.read_text())
for k in ("fit-D0409", "fit-D0410", "fit-low"):
    assert get(d / f"{k}.json")["terms"] == get(d / "archive" / f"{k}.json")["terms"], k
for k in ("plan", "plan-routes", "plan-rational"):
    a, b = get(d / f"{k}.json"), get(d / "archive" / f"{k}.json")
    for x, y in zip(a["sectors"], b["sectors"], strict=True):
        assert x["selected_ordinary_seed_and_operator"] == y["selected_ordinary_seed_and_operator"], k
PY
else
  for k in plan plan-routes plan-rational fit-D0409 fit-D0410 fit-low; do cp "$work/archive/$k.json" "$work/$k.json"; done
fi
# 2. Route A (unchanged native words) against route B (integrated bubble) and the flipped-D6 control.
for pe in "1400000023 7/29" "1600000009 -5/19"; do
  set -- $pe
  for s in bubble direct control; do
    step "at-$s-$1" "$bin/d0409_deep" at "$work/routes/$s.json" "$work/plan-routes.json" "$1" "$2" "$work/routes/at-$s-$1.json" > /dev/null
    step "rational-at-$s-$1" "$bin/d0409_deep" at "$R/routes/$s.json" "$work/plan-rational.json" "$1" "$2" "$R/routes/at-$s-$1.json" > /dev/null
  done
  step "rust-at-$1" "$bin/d0409_deep" at "$src" "$work/plan.json" "$1" "$2" "$work/rust-dot9-$1.json" > /dev/null
done
# 3. Independent standard-library momentum differentiation with the opposite inner dot (e11).
(
  cd reduction/cluster
  step python-replay-1400000023 python3 -B replay_d0409_deep.py ../fixtures/two-loop-gg-d0409-source.json "$work/D0409/native/all/dot11.json" \
    "$work/plan.json" 1400000023 7/29 --reference "$work/rust-dot9-1400000023.json" --fit "$work/fit-D0409.json" --unused-prime > "$work/python-replay-1400000023.json"
  step python-replay-1600000009 python3 -B replay_d0409_deep.py ../fixtures/two-loop-gg-d0409-source.json "$work/D0409/native/all/dot11.json" \
    "$work/plan.json" 1600000009 -5/19 --reverse --reference "$work/rust-dot9-1600000009.json" --fit "$work/fit-D0409.json" --unused-prime > "$work/python-replay-1600000009.json"
)
# 4. Closed-form massless triangle (sector 89) and scaleless sectors 81, 88 on their own plan.
if [[ $mode == regenerate ]]; then
  step one-scale python3 -B reduction/cluster/verify_d0409_e10_one_scale.py "$src" "$bin/d0409_deep" "$work/one-scale" > "$work/one-scale.json"
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert all(x['selected_ordinary_seed_and_operator']==y['selected_ordinary_seed_and_operator'] for x,y in zip(a['sectors'],b['sectors'],strict=True))" \
    "$work/one-scale/plan.json" "$work/archive/plan-one-scale.json"
else
  mkdir -p "$work/one-scale"
  cp "$work/archive/plan-one-scale.json" "$work/one-scale/plan.json"
  step one-scale python3 -B reduction/cluster/verify_d0409_e10_one_scale.py "$src" "$bin/d0409_deep" "$work/one-scale" --plan "$work/one-scale/plan.json" > "$work/one-scale.json"
fi
# 5. Canonical T1[78,79] from the sector-95 promotion, then all 17 lower canonical directions,
#    each with the two published boundary transports s4 and s0.
python3 -B -c "import json,sys;e=json.load(open(sys.argv[1]))['event'];json.dump({'schema':'pp-tth.d0409.e10.empty-sector215-adapter.v1','event':e,'complete':True,'terms':[]},open(sys.argv[2],'w'))" \
  "$work/D0409/source/all-paper95.json" "$work/empty215.json"
for run in D0409:all:fit-D0409 D0410:all:fit-D0410 D0409:low_words:fit-low; do
  IFS=: read -r g l f <<< "$run"
  step "canonical-$g-$l" "$bin/d0409_e12_value" "$work/$g/source/$l-paper95.json" "$work/empty215.json" benchmarks/two-loop-D0409-matched-masters.json \
    "$work/four-$g-$l.json" benchmarks/two-loop-D0409-independent-sources.json > /dev/null
  step "value-$g-$l" "$bin/d0409_deep_value" "$work/$f.json" benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-independent-sources.json \
    benchmarks/two-loop-D0409-subsector-roots.json "$T1_BASIS" "$work/four-$g-$l.json" "$fx/two-loop-gg-d0409-one-scale-components.json" \
    "$fx/two-loop-gg-d0409-below215-matched-masters.json" "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$work/physical-$g-$l.json" \
    benchmarks/two-loop-D0937-planar-daughters.json > /dev/null
done
python3 -B - "$work" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1])
out = {"schema": "pp-tth.d0409.e10-bubble-physical-bundle.v1"}
for g, l in (("D0409", "all"), ("D0410", "all"), ("D0409", "low_words")):
    v = json.loads((d / f"physical-{g}-{l}.json").read_text())
    v["source"] = (f"Bare native {g} numerator ({'stored binary64 words' if l == 'all' else 'binary64 low words of the double-double numerator only'}) "
                   "at helicity 5, ordered colour 0: the 1,115 words with e9 and e11, no e10 line, outside the committed faces and "
                   "scaleless sectors (26 sectors). Integrated light bubble at K=k+p1; full-spectator terms through the archived sector-95 "
                   "recurrence to T1[78,79]; proper words through the 12-sector ordinary T1 system to 17 lower canonical directions.")
    for k in ("physical_fractional_words", "scaleless_fractional_words"):
        v.pop(k, None)
    out[f"{g}_{l}"] = v
    out[f"{g}_{l}_canonical_78_79"] = json.loads((d / f"four-{g}-{l}.json").read_text())
(d / "physical.json").write_text(json.dumps(out, indent=1) + "\n")
PY
same "$work/physical.json" "$fx/two-loop-gg-d0409-e10-bubble-physical.json"
(cd reduction/cluster && step pair python3 -B project_d0409_e10_pair.py "$work/physical-D0409-all.json" "$work/physical-D0410-all.json" \
  "$work/D0409/source/census.json" "$work/physical-D0409-low_words.json" > "$work/pair.json")
same "$work/pair.json" "$fx/two-loop-gg-d0409-e10-bubble-pair.json"
python3 -B reduction/cluster/d0409_e10_report.py "$work" > "$work/checks.json"
same "$work/checks.json" "$fx/two-loop-gg-d0409-e10-bubble-checks.json"
echo "replay $mode passed; step times in $times"
