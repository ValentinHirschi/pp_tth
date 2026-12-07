#!/usr/bin/env bash
#SBATCH --job-name=tth-d0409
#SBATCH --account=gratis
#SBATCH --partition=epyc2
#SBATCH --qos=job_debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=slurm-%j.log

set -eu
cd "${SLURM_SUBMIT_DIR:?}"
rows=${1:?Supply a fixed-prime IBP fixture filename}
python3 -B replay_rows.py "$rows" > "d0409-${SLURM_JOB_ID}.json"
