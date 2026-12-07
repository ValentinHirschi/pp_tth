#!/usr/bin/env bash
# Repeat the affine-Ds source contraction or directly propagate the exact signed difference.
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
case ${1:-} in "") echo "usage: bash reduction/examples/replay_d0409_affine.sh OUTPUT_DIRECTORY [difference|affine|both]" >&2; exit 2;; esac
mkdir -p "$1"
work=$(cd "$1" && pwd)
mode=${2:-both}
case "$mode" in difference|affine|both) ;; *) echo "choose difference, affine, or both" >&2; exit 2;; esac
cd "$root"
bin=${D0409_BIN_DIR:-reduction/target/release/examples}
fx=reduction/fixtures
cert=benchmarks/two-loop-D0409-spin-dimension-bound.json
transport=benchmarks/two-loop-D0409-matched-masters.json
second=benchmarks/two-loop-D0409-independent-sources.json
plan="$fx/two-loop-gg-d0409-e12-215-plan.json"
"$bin/d0409_affine" benchmarks "$cert" "$work"
gzip -dc "$fx/two-loop-d0409-e9-central-recurrence.json.gz" > "$work/e9-rules.json"
gzip -dc "$fx/two-loop-d0409-paper95-archived-recurrence.json.gz" > "$work/95-rules.json"
for lane in affine difference; do
  if [[ "$mode" != both && "$mode" != "$lane" ]]; then continue; fi
  dir="$work/$lane"
  "$bin/d0409_e12" "$dir" "$dir"
  "$bin/d0409_bubble" "$dir/e9-all.json" "$dir" "$dir/two-loop-D0409-D5-contacts.json" \
    "$dir/e9-off.json" "$dir/two-loop-D0409-scalar-requests.json"
  "$bin/d0409_outer_weights" "$dir/e9-all.json" "$dir/e9-off.json" "$work/e9-rules.json" \
    "$dir/e9-complete.json" "$dir/e9-weights.json" "$dir"
  weights="$dir/two-loop-gg-d0409-e12-daughters-weighted.json"
  "$bin/d0409_e12_bubble" "$weights" "$dir" "$work/95-rules.json"
  "$bin/d0409_e12_cut" fit "$weights" "$plan" 512 "$dir/215-weights.json"
  "$bin/d0409_e12_cut" tails "$weights" "$plan" "$dir/215-profiles.json"
  "$bin/d0409_e12_cut" exact-tails "$weights" "$plan" "$dir/215-profiles.json" 384 "$dir/215-exact.json"
  "$bin/d0409_e12_value" "$dir/two-loop-gg-d0409-e12-95-canonical.json" "$dir/215-weights.json" \
    "$transport" "$dir/four.json" "$second"
  "$bin/d0409_e12_massless" "$dir/e9-weights.json" "$dir/two-loop-gg-d0409-e12-95-canonical.json" \
    "$dir/215-exact.json" "$transport" "$dir/combined.json" "$dir/four.json"
done
if [[ "$mode" == both ]]; then
  "$bin/d0409_affine" compare "$fx/two-loop-gg-d0409-e12-dual-source-components.json" \
    "$fx/two-loop-gg-d0409-one-scale-components.json" "$work/affine/four.json" \
    "$work/affine/combined.json" "$work/difference/four.json" "$work/difference/combined.json" \
    "$cert" "$work/affine-spin-sensitivity.json"
fi
