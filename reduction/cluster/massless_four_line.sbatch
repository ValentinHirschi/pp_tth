#!/usr/bin/env bash
#SBATCH --job-name=tth-four-line
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --qos=job_debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=slurm-%j.log

set -eu
cd "${SLURM_SUBMIT_DIR:?}"
module load Python/3.12.3-GCCcore-13.3.0
sha256sum --check inputs_sha256
export PYTHONPATH="$PWD/mpmath.zip${PYTHONPATH:+:$PYTHONPATH}"
case "${1:-massless}" in
    massless) replay=reduction/cluster/replay_massless_four_line.py ;;
    coincident) replay=reduction/cluster/replay_coincident_four_line.py ;;
    *) echo "Expected massless or coincident" >&2; exit 2 ;;
esac
python3 -B "$replay" "replay-${SLURM_JOB_ID:?}" > "result-${SLURM_JOB_ID}.json"
