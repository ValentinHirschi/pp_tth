#!/bin/bash
# paid queue: never put back by itself, and only from submit.py, which counts the costs
# The words between @ signs are filled in by submit.py from a private file.
#SBATCH --job-name=@NAME@
@WORDS@
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=@CORES@
#SBATCH --mem=@MEMORY_MB@M
#SBATCH --time=@MINUTES@
#SBATCH --no-requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:USR1@@DRAIN_S@
#SBATCH --output=@LOG@
set -u
cd "@PACKAGE@" || exit 1
# A job that is not in the book of costs does not start.
python3 -I -B code/submit.py --private "@PRIVATE@" --booked "@BOOKING@" || exit 5
before=$(ls "lists/@LIST@/done" 2>/dev/null | wc -l)
python3 -I -B code/worker.py . "@LIST@" --cores @CORES@ --memory @WORK_MB@ --hours @HOURS@ --licences @LICENCES@ --scratch "${TMPDIR:-/tmp}" --wait 0 &
worker=$!
trap 'kill -USR1 $worker 2>/dev/null' USR1
trap 'kill -TERM $worker 2>/dev/null' TERM
# A signal ends "wait" before the worker ended.
while :; do
  wait $worker; status=$?
  [ $status -le 128 ] && break
  kill -0 $worker 2>/dev/null || { wait $worker; status=$?; break; }
done
exit $status
