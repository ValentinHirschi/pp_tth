#!/usr/bin/env bash
# Optional costly runs (hours with two workers).  Kept separate from the practical replay.sh.
# Run from the pp_tth repository root:  benchmarks/renormalization/gg-heavy-six-boxes-check/optional.sh WHICH OUTDIR [NPROC]
#   fdx500     frozen producer fd_extra.py: 500 GeV small-step stencil, 8x24 lam1, h=2.5e-4 and 5e-4
#              (36 displaced + 6 central graph integrations; ~2 h with 2 workers).  The producer's own replay.sh
#              omitted this step.  Check:  python -B verify.py --fresh-fdx OUTDIR/fdx_archived_500gev.json
#   prod       frozen producer prod.py for one event (EVENT=archived_500gev|authors_1tev): all three rules,
#              Furry, the h=1e-3/4e-3 stencil, negative controls and scale (several hours)
#   jc         frozen producer jc.py for one event (J_c projection used by the X_bare[1] box share)
#   rev500     reviewer 8x32 rules and the 8x32 displaced-mass stencil at 500 GeV (run.py + fd3.py)
#   rev1tev    reviewer 6x32/8x32 rules and the 6x24 stencils at 1 TeV
# Outputs are compared with the bundled files by the corresponding verify.py option or by plain JSON equality of
# every physics field (timings excluded).  One BLAS/OpenMP thread per process.
set -euo pipefail
K=benchmarks/renormalization/gg-heavy-six-boxes-check
WHICH=${1:?usage: optional.sh WHICH OUTDIR [NPROC]}
OUT=${2:?usage: optional.sh WHICH OUTDIR [NPROC]}
NP=${3:-2}
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
FX=$K/producer/fixture_events.json
R="python3 -B $K/reviewer/src/run.py $FX"
case $WHICH in
  fdx500) python3 -B $K/producer/src/fd_extra.py $FX archived_500gev "$OUT/fdx_archived_500gev.json" $NP 2.5e-4 5e-4 8 24 1.0 ;;
  prod)   python3 -B $K/producer/src/prod.py $FX ${EVENT:?set EVENT} "$OUT/prod_$EVENT.json" $NP ;;
  jc)     python3 -B $K/producer/src/jc.py $FX ${EVENT:?set EVENT} "$OUT/jc_$EVENT.json" $NP ;;
  rev500)
    $R archived_500gev "$OUT/archived_500gev_best.json" $NP 8 32 1.0
    $R archived_500gev "$OUT/archived_500gev_alt832_l1.5.json" $NP 8 32 1.5
    for rel in -0.0005 -0.00025 -0.000125 +0.000125 +0.00025 +0.0005; do
      $R archived_500gev "$OUT/archived_500gev_fd832_M$rel.json" $NP 8 32 1.0 --M $rel
    done
    cp "$OUT/archived_500gev_best.json" "$OUT/archived_500gev_fd832_M+0.json" ;;
  rev1tev)
    $R authors_1tev "$OUT/authors_1tev_best.json" $NP 6 32 1.0
    $R authors_1tev "$OUT/authors_1tev_alt832_l1.5.json" $NP 8 32 1.5
    for rel in +0 -0.001 +0.001 -0.002 +0.002 -0.004 +0.004 -0.008 +0.008; do
      $R authors_1tev "$OUT/authors_1tev_fd_M$rel.json" $NP 6 24 1.0 --M $rel
    done ;;
  *) echo "unknown WHICH=$WHICH" >&2; exit 2 ;;
esac
