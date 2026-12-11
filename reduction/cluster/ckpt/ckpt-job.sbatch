#!/bin/bash
# Template: one checkpointed reduction job. Copy next to the staged solver (job directory on project storage),
# write job-<TAG>.env (see ckpt-run.sh) and submit, e.g.
#   sbatch --job-name=<TAG> --export=ALL,CKPT_TAG=<TAG> --cpus-per-task=16 --mem=120G --time=24:00:00 \
#          --wckey=<project key from swckeys> ckpt-job.sbatch
# Accounting: billed max(cpus, mem_GB/8) x hours; fit --mem to the measured peak (mem-<TAG>.tsv) plus ~15 %.
#SBATCH --account=paygo
#SBATCH --partition=epyc2
#SBATCH --qos=job_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --requeue
#SBATCH --open-mode=append
#SBATCH --signal=B:USR1@900
#SBATCH --output=slurm-%x.log
# --signal=B:USR1@900: 15 min before the time limit Slurm sends USR1 to this batch shell; ckpt-run.sh forwards it
# to the solver, which flushes (sampling: at once; selection: right after the post-selection snapshot) and exits 75;
# ckpt-run.sh then writes the per-attempt sha256 manifest and requeues the job (scontrol requeue) up to
# MAX_REQUEUES times. The same job id resumes from CKPT_DIR on the next start; slurm-%x.log is appended to.
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
exec ./ckpt-run.sh
