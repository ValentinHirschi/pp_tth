#!/usr/bin/env bash
# usage (repository root): run_jobs.sh JOBS.txt NPROC CORES LOGDIR
# NPROC single-threaded gg_crossline processes (RAYON/OMP = 1), all pinned to CORES; CPU from getrusage into the v5 ledger
set -u
J=$1; N=$2; CORES=$3; LOG=$4
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1
RU=benchmarks/gg-wp4-crossline-production/run_rusage.py; LED=benchmarks/gg-wp5-box-v5/runs/cpu-ledger.jsonl
mkdir -p $LOG
while IFS=$'\t' read -r lab cmd; do
  printf '%s\0%s\0' "$lab" "$cmd"
done < "$J" | xargs -0 -n 2 -P "$N" bash -c '[ -e '"$LOG"'/"$0".done ] && exit 0; taskset -c '"$CORES"' python3 -B '"$RU"' '"$LED"' "$0" -- bash -c "$1" > '"$LOG"'/"$0".log 2>&1; rc=$?; echo "$0 exit $rc"; [ $rc = 0 ] && touch '"$LOG"'/"$0".done'
