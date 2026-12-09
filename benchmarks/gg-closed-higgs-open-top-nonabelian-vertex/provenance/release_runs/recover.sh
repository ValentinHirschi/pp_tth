#!/usr/bin/env bash
# recovery after session teardown: worker A = box96 replay then d4all replay; worker B = archived V3 third moments
cd "$(dirname "$0")/.."
PY=$(cat ../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/PYTHON.txt)
( bash scripts/replay_chain.sh "archived:box_m4_96:runs/atoms-archived-mt-box-m4_96.json" "archived:d4all:../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/results/atoms_cache/archived-mt.json:--vertex-all-d4" > logs/recover-A.log 2>&1 ) &
( OMP_NUM_THREADS=1 $PY -B scripts/v3_moments_check.py --ints ../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/results/integrals/archived.json --out runs/v3-moments-third-archived.json --kinds V3 --dps 25 > logs/v3-moments-archived.log 2>&1; echo "v3 archived exit $?" > logs/recover-B.log ) &
wait
echo recover-done >> logs/recover-A.log
