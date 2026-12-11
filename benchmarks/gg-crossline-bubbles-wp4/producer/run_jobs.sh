#!/usr/bin/env bash
# usage (from the repository root): run_jobs.sh JOBS.txt NPROC CORES LOGDIR
# each job: one single-threaded gg_crossline process, pinned to CORES, CPU recorded by run_rusage.py
set -u
J=$1; N=$2; CORES=$3; LOG=$4
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4
O=benchmarks/gg-wp4-crossline-production
mkdir -p $LOG
while IFS=$'\t' read -r lab cmd; do
  printf '%s\0%s\0' "$lab" "$cmd"
done < "$J" | xargs -0 -n 2 -P "$N" bash -c 'taskset -c '"$CORES"' python3 -B '"$O"'/run_rusage.py '"$O"'/runs/cpu-ledger.jsonl "$0" -- bash -c "$1" > '"$LOG"'/"$0".log 2>&1; echo "$0 exit $?"'
