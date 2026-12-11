#!/usr/bin/env bash
set -u; tag=$1; shift; cd "$(dirname "$0")"
export RAYON_NUM_THREADS=8 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 NUMEXPR_NUM_THREADS=8 PYTHONDONTWRITEBYTECODE=1
/run/current-system/sw/bin/time -f "$tag user_s=%U sys_s=%S wall_s=%e maxrss_kb=%M exit=%x" -a -o logs/ledger.txt taskset -c 117-124 "$@"
