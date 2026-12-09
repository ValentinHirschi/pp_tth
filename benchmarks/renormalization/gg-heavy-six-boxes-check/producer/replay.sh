#!/usr/bin/env bash
# Replay of the independent six-box (D104,D105,D112,D113,D120,D121) integration.
# Run from the pp_tth repository root.  Writes only into $OUT (default: a fresh mktemp dir).
set -euo pipefail
C=checks/native-campaign/maintenance-20261209/gg-heavy-six-boxes-independent-20261209T0500
OUT=${OUT:-$(mktemp -d)}
NPROC=${NPROC:-96}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$OUT/out"
python3 -B $C/src/extract_events.py benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json "$OUT/fixture_events.json"
cmp "$OUT/fixture_events.json" $C/fixture_events.json && echo "fixture identical"
python3 -B $C/src/sanity.py "$OUT/fixture_events.json"                    # Born gauge check, spinor checks
for ev in archived_500gev authors_1tev; do
  python3 -B $C/src/prod.py "$OUT/fixture_events.json" $ev "$OUT/out/prod_$ev.json" $NPROC   # ~10-40 min/event, load dependent
  python3 -B $C/src/jc.py   "$OUT/fixture_events.json" $ev "$OUT/out/jc_$ev.json" $NPROC
done
# Comparison against targets (reads native inputs, MadLoop csv, light packets) uses the frozen campaign outputs:
#   python -B $C/src/compare.py $C
