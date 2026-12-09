#!/usr/bin/env bash
# waits for queue2 (pid 1261775), then the full D = 4 open-vertex mutation replay (1 worker)
cd "$(dirname "$0")/.."
while kill -0 1261775 2>/dev/null; do sleep 20; done
bash scripts/replay_chain.sh "archived:d4all:../gg-closed-higgs-open-top-nonabelian32-20261209-o5KCQCeG/results/atoms_cache/archived-mt.json:--vertex-all-d4"
echo queue3-done
