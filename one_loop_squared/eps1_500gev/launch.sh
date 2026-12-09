#!/usr/bin/env bash
# Run a job list (one eval3.py argument line per row) with P single-threaded workers, nice 10.
# usage: EPS1_WORKDIR=W one_loop_squared/eps1_500gev/launch.sh JOBS_FILE P
# Records go to W/results/raw (W/results/definitions.json must exist: EPS1_WORKDIR=W python -B defs.py),
# the job log to W/logs/pids.txt. Campaign: jobs-1 with P=24, jobs-2 P=10, jobs-3 P=12, jobs-4 P=2
# (jobs-1..3 overlapped: up to 46 concurrent workers per the job log), then python -B collect.py --safety 5.
# The 12 lambda-2 D6 pentagon jobs at the top of jobs-2.txt (budget 2e6) were superseded by jobs-3.txt.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
: "${EPS1_WORKDIR:?set EPS1_WORKDIR to the work directory}"
export EPS1_WORKDIR HERE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
# glibc: keep large NumPy temporaries on the heap (avoids mmap/munmap page-fault churn; 5x less sys time)
export MALLOC_MMAP_THRESHOLD_=4294967296 MALLOC_TRIM_THRESHOLD_=4294967296 MALLOC_TOP_PAD_=268435456
mkdir -p "$EPS1_WORKDIR/logs/jobs"
grep -v '^#' "$1" | grep -v '^$' | xargs -P "$2" -I{} bash -c '
  args="{}"; name=$(echo "$args" | tr " " "_" | tr -d "/");
  echo "$(date -u +%FT%TZ) start $$ $args" >> "$EPS1_WORKDIR/logs/pids.txt"
  nice -n 10 python3 -B "$HERE/eval3.py" $args > "$EPS1_WORKDIR/logs/jobs/$name.out" 2> "$EPS1_WORKDIR/logs/jobs/$name.err"
  echo "$(date -u +%FT%TZ) end rc=$? $args" >> "$EPS1_WORKDIR/logs/pids.txt"'
