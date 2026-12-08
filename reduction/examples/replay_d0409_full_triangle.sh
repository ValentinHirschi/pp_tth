#!/usr/bin/env bash
# Full light-triangle class of native D0409/D0410 (1,660 words keeping e9,e10,e11 below eight lines).
# Exact Euler and (l+p1) light-triangle identities, dotted bubble integration for words with both
# outer gluon lines, ordinary T1/T2 reductions, the sector-215 maximal cut, canonical convolution
# with both published transports, and the Born projection of both orientations.
#   verify      reuse the archived ordinary plans and Q(eps) fits
#   regenerate  rebuild every plan and fit and require identical exact coefficients and equations
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_full_triangle.sh output-dir [verify|regenerate]}
mode=${2:-verify}
[[ $mode == verify || $mode == regenerate ]] || { echo 'expected verify or regenerate' >&2; exit 2; }
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx=reduction/fixtures
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
T1_BASIS=${T1_BASIS:-checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m}
T2_BASIS=${T2_BASIS:-checks/oracle/two-loop/2312.08131v2/anc/T2/basis.m}
T1_WEIGHT0=${T1_WEIGHT0:-checks/oracle/two-loop/2611.12661v1/ancillary/pentagonbasis_weight0.m}
archive=$fx/two-loop-gg-d0409-full-triangle-ordinary.json.gz
py="python3 -B reduction/cluster/d0409_full_triangle.py"
lanes=(D0409 D0410 joint D0409_low)
times="$work/times.tsv"
: > "$times"
step() { # step label command...
  local label=$1 t0 t1
  shift
  t0=$(date +%s.%N)
  "$@"
  t1=$(date +%s.%N)
  printf '%s\t%s\n' "$label" "$(python3 -B -c "print(round($t1-$t0,3))")" >> "$times"
}
same() { # same new archived
  if [[ -n ${D0409_FT_RECORD:-} ]]; then cp "$1" "$2"; return; fi
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);[x.pop('seconds',None) for x in (a,b)];assert a==b,'derived table differs: '+sys.argv[1]" "$1" "$2"
}
# 0. Census and the independent derivative check of every applied light-triangle identity.
step census $py census "$work/census.json"
same "$work/census.json" "$fx/two-loop-gg-d0409-full-triangle-census.json"
step identities $py check-identities "$work/identity-check.json"
# 1. Exact identities to native targets, per stage and order.
step emit-generic $py emit generic euler-first "$work/generic" > /dev/null
step emit-s215 $py emit s215 euler-first "$work/s215" > /dev/null
step emit-both-euler $py emit both euler-first "$work/both-euler" > /dev/null
step emit-both-shift $py emit both shift-first "$work/both-shift" > /dev/null
# 2. Dotted light bubbles of the e8,e12 words, embedded back into native T2 (x) and T1 (y).
for l in "${lanes[@]}"; do
  step "bubble-x-$l" "$bin/d0409_full_triangle_bubble" x "$work/both-euler/X_bubble_integration-$l.json" "$work/both-euler/composed-$l.json" > "$work/both-euler/bubble-$l.json"
  step "bubble-y-$l" "$bin/d0409_full_triangle_bubble" y "$work/both-shift/Y_bubble_integration-$l.json" "$work/both-shift/paper95-$l.json" > "$work/both-shift/bubble-$l.json"
  "$bin/d0409_t2_input" "$work/both-euler/composed-$l.json" benchmarks/two-loop-eight-line-classification.json "$work/both-euler/t2-$l" > /dev/null
  "$bin/d0409_s95_input" "$work/both-shift/paper95-$l.json" "$work/both-shift/dot9-$l.json" "$work/both-shift/dot11-$l.json" > /dev/null
done
python3 -B - "$archive" "$work/archive" <<'PY'
import gzip, json, pathlib, sys
a = json.load(gzip.open(sys.argv[1], "rt"))
d = pathlib.Path(sys.argv[2]); d.mkdir(parents=True, exist_ok=True)
for k, v in a.items():
    if isinstance(v, dict):
        (d / f"{k}.json").write_text(json.dumps(v, separators=(",", ":")) + "\n")
PY
# 3. Sector-215 maximal cut: canonical T1[85,86] and exact proper tails.
s=$work/s215
if [[ $mode == regenerate ]]; then
  step plan-S215 "$bin/d0409_full_triangle_s215" "$s/S215-D0409.json" 2 5 1000000007 3/17 40000000 "$s/plan-S215.json" > /dev/null
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert a['selected_sources']==b['selected_sources']" "$s/plan-S215.json" "$work/archive/s215-plan-S215.json"
else
  cp "$work/archive/s215-plan-S215.json" "$s/plan-S215.json"
fi
python3 -B -c "import json,sys;e=json.load(open(sys.argv[1]))['event'];json.dump({'schema':'pp-tth.d0409.full-triangle.empty-sector95-adapter.v1','event':e,'canonical_terms':[]},open(sys.argv[2],'w'))" "$s/S215-D0409.json" "$s/empty95.json"
for l in "${lanes[@]}"; do
  step "s215-fit-$l" "$bin/d0409_full_triangle_s215" fit "$s/S215-$l.json" "$s/plan-S215.json" 512 "$s/w215-$l.json" > /dev/null 2>&1
  step "s215-tails-$l" "$bin/d0409_full_triangle_s215" tails "$s/S215-$l.json" "$s/plan-S215.json" "$s/profiles-$l.json" > /dev/null 2>&1
  step "s215-exact-$l" "$bin/d0409_full_triangle_s215" exact-tails "$s/S215-$l.json" "$s/plan-S215.json" "$s/profiles-$l.json" 384 "$s/exact-$l.json" > /dev/null 2>&1
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert a['terms']==b['terms'],sys.argv[1]" "$s/w215-$l.json" "$work/archive/s215-w215-$l.json"
  "$bin/d0409_e12_value" "$s/empty95.json" "$s/w215-$l.json" benchmarks/two-loop-D0409-matched-masters.json "$s/four-$l.json" benchmarks/two-loop-D0409-independent-sources.json > /dev/null
done
# 4. One input per stage, family and lane; words that vanish in every lane (exchange controls) are dropped.
$py concat-pad-lanes T1 "$work/generic/T1in-{lane}.json" "$work/generic/T1-{lane}.json" > /dev/null
$py concat-pad-lanes T2 "$work/generic/T2in-{lane}.json" "$work/generic/T2_bubble-{lane}.json" > /dev/null
$py concat-pad-lanes T1 "$s/T1in-{lane}.json" "$s/exact-{lane}.json" > /dev/null
$py concat-pad-lanes T2 "$s/T2in-{lane}.json" "$s/T2_bubble-{lane}.json" > /dev/null
$py concat-pad-lanes T1 "$work/both-euler/T1in-{lane}.json" "$work/both-euler/T1-{lane}.json" > /dev/null
$py concat-pad-lanes T2 "$work/both-euler/T2in-{lane}.json" "$work/both-euler/t2-{lane}/physical-edge10.json" > /dev/null
$py concat-pad-lanes T1 "$work/both-shift/T1in-{lane}.json" "$work/both-shift/T1-{lane}.json" "$work/both-shift/dot9-{lane}.json" > /dev/null
$py concat-pad-lanes T2 "$work/both-shift/T2in-{lane}.json" "$work/both-shift/T2_bubble-{lane}.json" > /dev/null
# 5. Ordinary plans and Q(eps) fits.
gzip -dc "$fx/two-loop-gg-d0409-next-e9-daughters-ordinary.json.gz" | python3 -B -c "import json,sys;json.dump(json.load(sys.stdin)['fit-mu'],open(sys.argv[1],'w'))" "$work/fit-mu.json"
for st in generic s215 both-euler both-shift; do
  for f in T1 T2; do
    if [[ $mode == regenerate ]]; then
      cap=3000000; [[ $st == both-* ]] && cap=15000000
      step "plan-$f-$st" "$bin/d0409_full_triangle" "$(tr 'T' 't' <<< "$f")-plan" "$work/$st/${f}in-D0409.json" 1000000007 3/17 $cap "$work/$st/plan-$f.json" 2> "$work/$st/plan-$f.log" > /dev/null
      python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert all(x['selected_ordinary_seed_and_operator']==y['selected_ordinary_seed_and_operator'] for x,y in zip(a['sectors'],b['sectors'],strict=True))" \
        "$work/$st/plan-$f.json" "$work/archive/$st-plan-$f.json"
      for l in "${lanes[@]}"; do
        step "fit-$f-$st-$l" "$bin/d0409_full_triangle" fit "$work/$st/${f}in-$l.json" "$work/$st/plan-$f.json" 1536 "$work/$st/fit-$f-$l.json" 2> "$work/$st/fit-$f-$l.log" > /dev/null
        python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert a['terms']==b['terms'],sys.argv[1]" "$work/$st/fit-$f-$l.json" "$work/archive/$st-fit-$f-$l.json"
      done
    else
      cp "$work/archive/$st-plan-$f.json" "$work/$st/plan-$f.json"
      for l in "${lanes[@]}"; do cp "$work/archive/$st-fit-$f-$l.json" "$work/$st/fit-$f-$l.json"; done
    fi
  done
done
# 6. Canonical T1 and T2 rotations, literal published insertions, both transports.
python3 -B -c "import json,sys;e=json.load(open(sys.argv[1]))['event'];json.dump({'event':e,'sector_sums':[]},open(sys.argv[2],'w'))" "$s/S215-D0409.json" "$work/empty-four.json"
for st in generic s215 both-euler both-shift; do
  for l in "${lanes[@]}"; do
    step "value-T1-$st-$l" "$bin/d0409_deep_value" "$work/$st/fit-T1-$l.json" benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-independent-sources.json \
      benchmarks/two-loop-D0409-subsector-roots.json "$T1_BASIS" "$work/empty-four.json" "$fx/two-loop-gg-d0409-one-scale-components.json" \
      "$fx/two-loop-gg-d0409-below215-matched-masters.json" "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$work/$st/physical-T1-$l.json" \
      benchmarks/two-loop-D0937-planar-daughters.json > /dev/null
    step "value-T2-$st-$l" "$bin/d0409_t2_value" project "$work/$st/fit-T2-$l.json" "$work/fit-mu.json" "$work/$st/T2in-$l.json" \
      benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-subsector-roots.json "$T2_BASIS" "$T1_WEIGHT0" "$work/$st/canonical-T2-$l.json" > /dev/null
    "$bin/d0409_t2_value" physical "$work/$st/canonical-T2-$l.json" benchmarks/two-loop-D0409-T2-matched-masters.json "$work/$st/physical-T2-$l.json" > /dev/null
  done
done
# 7. Independent standard-library differentiation of every selected equation at fields absent from the fits.
(
  cd reduction/cluster
  for st in generic s215 both-euler both-shift; do
    for f in T1 T2; do
      for pe in "1400000023 7/29" "1600000009 -5/19"; do
        set -- $pe
        rev=(); [[ $1 == 1600000009 ]] && rev=(--reverse)
        "$bin/d0409_full_triangle" at "$work/$st/${f}in-D0409.json" "$work/$st/plan-$f.json" "$1" "$2" "$work/$st/at-$f-$1.json" > /dev/null
        step "python-$st-$f-$1" python3 -B replay_d0409_deep.py ../fixtures/two-loop-gg-d0409-source.json "$work/$st/${f}in-D0409.json" \
          "$work/$st/plan-$f.json" "$1" "$2" "${rev[@]}" --reference "$work/$st/at-$f-$1.json" --fit "$work/$st/fit-$f-D0409.json" --unused-prime \
          > "$work/$st/python-$f-$1.json"
      done
    done
  done
)
# The two stage-3 orders must give identical exact raw-master coefficients in both families.
for f in T1 T2; do for l in "${lanes[@]}"; do
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);assert a['terms']==b['terms'],'stage-3 orders differ '+sys.argv[1]" "$work/both-euler/fit-$f-$l.json" "$work/both-shift/fit-$f-$l.json"
done; done
# 8. Assembly, both stage-3 orders, orientations, joint Born projection and cumulative contraction.
python3 -B reduction/cluster/d0409_full_triangle_value.py "$work" "$work/census.json" "$work/identity-check.json" > "$work/physical.json"
same "$work/physical.json" "$fx/two-loop-gg-d0409-full-triangle-physical.json"
python3 -B reduction/cluster/d0409_full_triangle_report.py "$work" > "$work/checks.json"
echo "replay $mode passed; step times in $times"
