#!/usr/bin/env bash
# Run a job list (one eval3.py argument line per row) with P single-threaded workers, nice 10.
# Package form of the campaign's src/launch.sh (which ran from the campaign root): records go to
# $EPS1_1TEV_WORKDIR/results/raw, the job log to $EPS1_1TEV_WORKDIR/logs/pids.txt. Needs results/definitions.json
# (EPS1_1TEV_WORKDIR=W python -B defs.py). The campaign used P = 6 on a shared host.
# usage: EPS1_1TEV_WORKDIR=W one_loop_squared/eps1_1tev/launch.sh one_loop_squared/eps1_1tev/jobs.txt P
set -u
: "${EPS1_1TEV_WORKDIR:?set EPS1_1TEV_WORKDIR to a work directory}"
JOBS=$(realpath "$1"); P="$2"
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MALLOC_MMAP_THRESHOLD_=4294967296 MALLOC_TRIM_THRESHOLD_=4294967296 MALLOC_TOP_PAD_=268435456
mkdir -p "$EPS1_1TEV_WORKDIR/logs/jobs"
grep -v '^#' "$JOBS" | grep -v '^$' | xargs -P "$P" -I{} bash -c '
  args="{}"; name=$(echo "$args" | tr " " "_" | tr -d "/");
  echo "$(date -u +%FT%TZ) start $$ $args" >> "$EPS1_1TEV_WORKDIR/logs/pids.txt"
  nice -n 10 python3 -B eval3.py $args > "$EPS1_1TEV_WORKDIR/logs/jobs/$name.out" 2> "$EPS1_1TEV_WORKDIR/logs/jobs/$name.err"
  echo "$(date -u +%FT%TZ) end rc=$? $args" >> "$EPS1_1TEV_WORKDIR/logs/pids.txt"'
