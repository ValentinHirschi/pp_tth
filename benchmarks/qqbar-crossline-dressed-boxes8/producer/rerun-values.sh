# Run with bash (no interpreter line, by the package privacy rule).
# Rerun the producer's route A for the published values of QQ-NL1-CROSS8 (GAUGE-DEPENDENT SUBSET).
# Written by the release steward; the Python sources it runs are the producer's, verbatim (fixtures/pins.json).
#
#   bash rerun-values.sh WORKDIR [JOBS [REGEX]]   JOBS: 'central' (default: n80 metric and long of the eight graphs, 32 jobs)
#                                                    'all'     (every job of src/jobs.txt and eight/jobs_all.txt, 270 jobs)
#                                              REGEX: optional filter on the job lines, e.g. '^D119 archived500 metric'
#   PY='uv run --offline --no-project --with numpy --with mpmath python -B' bash rerun-values.sh ...   (interpreter override)
#   python3 -B compare-rerun.py WORKDIR   compares the new Laurent coefficients with fixtures/route-a-laurent.json.gz
#
# Needs python3 with numpy and mpmath (the producer used the uv offline cache: numpy, mpmath, sympy), one thread per job.
# Cost on the producer's host: about 8.5 CPU-min per graph and event for all route-A variants, about 1.5 CPU-min for
# the central n80 metric + long pair. Nothing is written inside this package: the sources are copied to WORKDIR.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
repo="$(cd "$here/../../.." && pwd)"
work="${1:?usage: bash rerun-values.sh WORKDIR [central|all [REGEX]]}"
jobs="${2:-central}"
filt="${3:-.}"
PY="${PY:-python3 -B}"
mkdir -p "$work"
cp -R "$here/src" "$here/eight" "$here/runs" "$work/"
ln -sfn "$repo" "$work/ref"          # pair.py reads ref/benchmarks/qqbar-bridge-partners/fixtures (pinned public inputs)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -B - "$here/../fixtures/pins.json" "$repo" <<'EOF'
import hashlib, json, sys
pins = json.load(open(sys.argv[1]))['public']['files']
for rel, h in pins.items():
    got = hashlib.sha256(open(sys.argv[2] + '/' + rel, 'rb').read()).hexdigest()
    if got != h:
        sys.exit('public input changed: ' + rel)
print('public inputs: %d files match their pins' % len(pins))
EOF
sel() {  # keep only the central n80 metric/long lines unless 'all'
  if [ "$jobs" = all ]; then cat "$1"; else awk '$9 == "n80" && ($3 == "metric" || $3 == "long") && $10 == ""' "$1"; fi \
    | { grep -E "$filt" || true; }
}
# D113, D120: the pilot's run.py and job list (outputs in WORKDIR/runs/A)
(cd "$work/src" && sel jobs.txt | while read -r g ev part n K rho lam pm tag conj; do
   $PY run.py "$g" "$ev" "$part" "$n" "$K" "$rho" "$lam" "$pm" "$tag" $conj; done)
# the six (and the conjugated-event runs): eight/src/run8.py with eight/jobs_all.txt (outputs in WORKDIR/eight/runs/A)
(cd "$work/eight/src" && sel ../jobs_all.txt | while read -r g ev part n K rho lam pm tag conj; do
   [ "$jobs" != all ] && { [ "$g" = D113 ] || [ "$g" = D120 ]; } && continue
   $PY run8.py "$g" "$ev" "$part" "$n" "$K" "$rho" "$lam" "$pm" "$tag" $conj; done)
echo "done; now: python3 -B $here/compare-rerun.py $work"
