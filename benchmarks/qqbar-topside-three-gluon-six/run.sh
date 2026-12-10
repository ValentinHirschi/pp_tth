#!/usr/bin/env bash
# Full regeneration with numpy + mpmath (the producer's job lists, unchanged): about 3.2 CPU-h on two single-threaded
# workers, peak memory about 0.4 GB per job.  No scheduler, no licence, no network.
#   PY=python3 bash run.sh WORKDIR     -> WORKDIR/out/<job>.json, check_C1.json, check_misc.json, results.json
#   python3 -B verify.py --compare WORKDIR
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p "${1:?usage: run.sh WORKDIR}/out"
export QQ3G6_WORK="$(cd "$1" && pwd)"
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
worker() {
  while read -r line; do
    [ -z "$line" ] && continue
    eval "$PY -B src/run.py $line" >> "$QQ3G6_WORK/out/worker.log" 2>&1 || echo "FAILED: $line" >> "$QQ3G6_WORK/out/worker.log"
  done < "$1"
}
worker jobs/c1.txt                                   # C1: the public Abelian D151 D160 D130 D128 by this code path
worker jobs/qq-A.txt & worker jobs/qq-B.txt; wait    # q qbar six: integer controls, K24 ladders, K32, contour variants
worker jobs/gg-A.txt & worker jobs/gg-B.txt; wait    # gg twins (R^gg closure, opposite-beam reference)
$PY -B src/c1.py
$PY -B src/checks_misc.py
$PY -B src/assemble.py qq gg
echo ALLDONE >> "$QQ3G6_WORK/out/worker.log"
