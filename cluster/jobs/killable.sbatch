#!/bin/bash
# free queue whose jobs may be killed at any time; the batch system puts a killed job back by itself
# The words between @ signs are filled in by submit.py from a private file.
#SBATCH --job-name=@NAME@
@WORDS@
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=@CORES@
#SBATCH --mem=@MEMORY_MB@M
#SBATCH --time=@MINUTES@
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:USR1@@DRAIN_S@
#SBATCH --output=@LOG@
set -u
cd "@PACKAGE@" || exit 1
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
after=$(ls "lists/@LIST@/done" 2>/dev/null | wc -l)
# Pieces are left and this start finished some: once more, under the same number.
if [ $status = 3 ] && [ "$after" -gt "$before" ]; then scontrol requeue "$SLURM_JOB_ID"; fi
exit $status
