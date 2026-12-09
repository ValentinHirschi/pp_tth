#!/usr/bin/env bash
# Regenerate every data file of this package into OUTDIR (cold: ~10 min derive on 2 workers + ~6 min MB
# anchors + ~1 min route-2 fit + ~1 min analysis on an idle host), then compare with the shipped files.
#   PY=/path/to/python3 bash run.sh OUTDIR
# numpy + mpmath are needed for the regeneration; verify.py quick mode is standard library only.
# The same comparison is available as  python -B verify.py --cold OUTDIR.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
OUT=${1:?usage: bash run.sh OUTDIR}
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
$PY -B verify.py --cold "$OUT" --report "$OUT/verify-report.json"
