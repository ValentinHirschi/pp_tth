#!/usr/bin/env bash
# Graph-level control of native D0409 (helicity 5, ordered colour 0, 500 GeV) over all four
# non-scaleless word classes. No plan or Q(eps) fit is rebuilt: the three bubble/triangle classes are
# replayed only up to their canonical rotations from the archived fits, the faces are read from their
# archived exact weights. Then reduction/cluster/d0409_graph_control.py checks conventions, integrates
# the light loop pointwise per class and sums the exact canonical weights per published master.
#   usage: bash reduction/examples/replay_d0409_graph_control.sh output-dir
# D0409_GC_RECORD=1 writes the derived table into the fixture instead of comparing with it.
set -euo pipefail
work=${1:?usage: bash reduction/examples/replay_d0409_graph_control.sh output-dir}
root=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$work"
work=$(cd "$work" && pwd)
cd "$root"
fx=reduction/fixtures
bin=${D0409_BIN_DIR:-${CARGO_TARGET_DIR:-$root/reduction/target}/release/examples}
T1_BASIS=${T1_BASIS:-checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m}
T2_BASIS=${T2_BASIS:-checks/oracle/two-loop/2312.08131v2/anc/T2/basis.m}
T1_WEIGHT0=${T1_WEIGHT0:-checks/oracle/two-loop/2611.12661v1/ancillary/pentagonbasis_weight0.m}
classification=benchmarks/two-loop-eight-line-classification.json
zero=$fx/two-loop-gg-d0409-scaleless-sectors.json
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
unpack() { # unpack archive.json.gz directory
  python3 -B - "$1" "$2" <<'PY'
import gzip, json, pathlib, sys
a = json.load(gzip.open(sys.argv[1], "rt"))
d = pathlib.Path(sys.argv[2]); d.mkdir(parents=True, exist_ok=True)
for k, v in a.items():
    if isinstance(v, dict):
        (d / f"{k}.json").write_text(json.dumps(v, separators=(",", ":")) + "\n")
PY
}
# 1. Full light triangle: steps 0-6 of the release replay in verify mode (census, identities to native
#    targets, dotted bubbles, archived plans and fits, canonical T1/T2 rotations). The derivative and
#    standard-library checks of steps 0 and 7 belong to the release replay and are not repeated here.
sed -n '1,/^# 7\./p' reduction/examples/replay_d0409_full_triangle.sh \
  | sed -e "s|^root=.*|root=$root|" -e 's/^step identities .*$/: identity checks are part of the release replay/' > "$work/ft-canonical.sh"
step full-triangle-canonical bash "$work/ft-canonical.sh" "$work/ft" verify > "$work/ft.log"
# 2. e9-cancelled light bubble: native T2 inputs and canonical rotation from the archived fits.
unpack "$fx/two-loop-gg-d0409-next-e9-daughters-ordinary.json.gz" "$work/e9b/archive"
for g in D0409 D0410; do
  mkdir -p "$work/e9b/$g"
  "$bin/d0409_next_bubble" "benchmarks/two-loop-$g-uncut-scalar-numerator.json.gz" "$zero" "$work/e9b/$g/source" > "$work/e9b/$g/bubble.json"
  "$bin/d0409_t2_input" "$work/e9b/$g/source/all-composed.json" "$classification" "$work/e9b/$g/t2/all" > /dev/null
  cp "$work/e9b/archive/fit-$g.json" "$work/e9b/fit-$g.json"
done
cp "$work/e9b/archive/fit-mu.json" "$work/e9b/fit-mu.json"
for g in D0409 D0410; do
  step "e9b-canonical-$g" "$bin/d0409_t2_value" project "$work/e9b/fit-$g.json" "$work/e9b/fit-mu.json" "$work/e9b/$g/t2/all/physical-edge10.json" \
    benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-subsector-roots.json "$T2_BASIS" "$T1_WEIGHT0" "$work/e9b/canonical-$g.json" > /dev/null
  "$bin/d0409_t2_value" physical "$work/e9b/canonical-$g.json" benchmarks/two-loop-D0409-T2-matched-masters.json "$work/e9b/physical-$g.json" > /dev/null
done
python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);[x.pop('source',None) for x in (a,b)];assert a==b,'e9-cancelled class differs from its archive'" \
  "$work/e9b/physical-D0409.json" "$fx/two-loop-gg-d0409-next-e9-daughters-physical.json"
# 3. e10-cancelled light bubble: sector-95 promotion and canonical T1 from the archived fits.
unpack "$fx/two-loop-gg-d0409-e10-bubble-ordinary.json.gz" "$work/e10/archive"
for g in D0409 D0410; do
  mkdir -p "$work/e10/$g"
  "$bin/d0409_e10_bubble" "benchmarks/two-loop-$g-uncut-scalar-numerator.json.gz" "$zero" "$work/e10/$g/source" \
    "$fx/two-loop-d0409-paper95-archived-recurrence.json.gz" > "$work/e10/$g/bubble.json"
done
python3 -B -c "import json,sys;e=json.load(open(sys.argv[1]))['event'];json.dump({'schema':'pp-tth.d0409.e10.empty-sector215-adapter.v1','event':e,'complete':True,'terms':[]},open(sys.argv[2],'w'))" \
  "$work/e10/D0409/source/all-paper95.json" "$work/e10/empty215.json"
for g in D0409 D0410; do
  "$bin/d0409_e12_value" "$work/e10/$g/source/all-paper95.json" "$work/e10/empty215.json" benchmarks/two-loop-D0409-matched-masters.json \
    "$work/e10/four-$g-all.json" benchmarks/two-loop-D0409-independent-sources.json > /dev/null
  step "e10-canonical-$g" "$bin/d0409_deep_value" "$work/e10/archive/fit-$g.json" benchmarks/two-loop-D0409-matched-masters.json benchmarks/two-loop-D0409-independent-sources.json \
    benchmarks/two-loop-D0409-subsector-roots.json "$T1_BASIS" "$work/e10/four-$g-all.json" "$fx/two-loop-gg-d0409-one-scale-components.json" \
    "$fx/two-loop-gg-d0409-below215-matched-masters.json" "$fx/two-loop-gg-d0409-descendant-209-sunset.json" "$work/e10/physical-$g-all.json" \
    benchmarks/two-loop-D0937-planar-daughters.json > /dev/null
done
python3 -B -c "import json,sys;a=json.load(open(sys.argv[1]));b=json.load(open(sys.argv[2]))['D0409_all'];[x.pop('source',None) for x in (a,b)];[a.pop(k) for k in set(a)-set(b)];assert a==b,'e10-cancelled class differs from its archive'" \
  "$work/e10/physical-D0409-all.json" "$fx/two-loop-gg-d0409-e10-bubble-physical.json"
# 4. Graph-level control.
step report uv run --offline --no-project --with mpmath python -B reduction/cluster/d0409_graph_control.py report "$work" > "$work/graph-control.json"
target=$fx/two-loop-gg-d0409-graph-control.json
if [[ -n ${D0409_GC_RECORD:-} ]]; then
  cp "$work/graph-control.json" "$target"
else
  python3 -B -c "import json,sys;a,b=(json.load(open(f)) for f in sys.argv[1:]);[x['light_loop_pointwise'].pop('seconds',None) for x in (a,b)];assert a==b,'graph control differs from the fixture'" \
    "$work/graph-control.json" "$target"
fi
echo "graph control replay passed; step times in $times"
