#!/usr/bin/env bash
# waits for the first replay chain (pid 1259260), then runs the mutation replays and the third V3 moment check (1 worker)
cd "$(dirname "$0")/.."
while kill -0 1259260 2>/dev/null; do sleep 20; done
bash scripts/replay_chain.sh "archived:d4:../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/results/atoms_cache/archived-mt.json:--vertex-numerator-d4" "archived:conj_sheet:runs/atoms-archived-mt-conj.json"
PY=$(cat ../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/PYTHON.txt)
for ev in authors1TeV archived; do
  OMP_NUM_THREADS=1 $PY -B scripts/v3_moments_check.py --ints ../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/results/integrals/$ev.json --out runs/v3-moments-third-$ev.json --kinds V3 --dps 25 > logs/v3-moments-$ev.log 2>&1
  echo "v3 $ev exit $?"
done
echo queue2-done
