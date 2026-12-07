#!/usr/bin/env bash
#SBATCH --job-name=tth-e12-215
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
prime=${1:?Supply a verification prime}
epsilon=${2:?Supply a rational epsilon}
job=${SLURM_JOB_ID:?}
sha256sum --check inputs_sha256
python3 -B replay_d0409_sector215.py \
    two-loop-gg-d0409-source.json \
    two-loop-gg-d0409-e12-daughters-weighted.json.gz \
    two-loop-gg-d0409-e12-215-plan.json \
    --prime "$prime" --epsilon "$epsilon" --coefficients "signed-${job}.json.gz" \
    > "sector215-${job}.json"
