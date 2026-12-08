#!/usr/bin/env bash
#SBATCH --job-name=tth-triangle-chain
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
sha256sum --check --status inputs_sha256
export PYTHONPATH="$PWD/mpmath.zip${PYTHONPATH:+:$PYTHONPATH}"
if [[ "${1:-}" == sector149-daughters ]]; then
    python3 -B reduction/cluster/replay_sector149_daughters.py "replay-${SLURM_JOB_ID:?}" \
        --point-workers "${SLURM_CPUS_PER_TASK:-1}" --independent-directory independent \
        > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == null-pair-daughters ]]; then
    python3 -B reduction/cluster/replay_sector85_daughters.py "replay-${SLURM_JOB_ID:?}" --null-pair > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == sector85-daughters ]]; then
    python3 -B reduction/cluster/replay_sector85_daughters.py "replay-${SLURM_JOB_ID:?}" > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == undotted-daughters ]]; then
    python3 -B reduction/cluster/verify_undotted_daughters.py "checks-${SLURM_JOB_ID:?}.json" \
        --signed-output "signed-${SLURM_JOB_ID}.json" > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == light-box-spins ]]; then
    python3 -B reduction/cluster/project_light_box_helicities.py \
        benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz "signed-${SLURM_JOB_ID:?}.json" --benchmark \
        > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == light-box-pair ]]; then
    python3 -B reduction/cluster/project_light_box_pair.py \
        benchmarks/two-loop-D0939-uncut-scalar-numerator.json.gz "signed-${SLURM_JOB_ID:?}.json" --benchmark \
        > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == dotted-null-pair ]]; then
    python3 -B reduction/cluster/replay_five_line_triangles.py "replay-${SLURM_JOB_ID:?}" \
        --dotted-null-pair > "result-${SLURM_JOB_ID}.json"
    exit
fi
if [[ "${1:-}" == five-to-four ]]; then
    python3 -B reduction/cluster/replay_five_line_triangles.py "replay-${SLURM_JOB_ID:?}" \
        --binary "$PWD/run-triangle-binary" > "result-${SLURM_JOB_ID}.json"
    exit
fi
python3 -B reduction/cluster/replay_shared_triangle_chain.py "replay-${SLURM_JOB_ID:?}" \
    --ancillary checks/oracle/two-loop/2312.08131v2/anc > "result-${SLURM_JOB_ID}.json"
if [[ "${1:-}" == benchmark ]]; then
    python3 -B reduction/cluster/benchmark_shared_triangle_chain.py \
        "replay-${SLURM_JOB_ID}/two-loop-gg-d0937-d0496-shared-triangle-chain.json.gz" \
        > "benchmark-${SLURM_JOB_ID}.json"
fi
