#!/usr/bin/env bash
# redacted copy (sha256 of the original: f67dc76a6e1271b49d238e3929114545c082f12abe441fbefd72595bda38a8ab); redaction rule: a path under a private file-system root -> '<private path>' | the reviewer's private working directory name -> '<review directory>' | the reviewer's crate name -> '<review crate>' | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>' | the reviewer's two-letter account label -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at ' | the reviewer's literal privacy-scan pattern -> a description
# v5 glue: final pySecDec phase in 4 parallel chains of <= 4 threads (16 cores 352-367), replacing psd_tail.sh's loop.
# usage (repository root): psd_par.sh WAITPID   (WAITPID = the metric package still building on 364-367)
set -u
V=benchmarks/gg-wp5-box-v5; J=$V/runs/jobs
long() { for h in "$ at "; do python3 -B $V/budget.py 35.6 2000 $J/prod.txt > $V/runs/logs/budget-psdlong-$h.json || { echo "budget stop before long $h"; return; }; bash $V/psd_chain.sh $C $h long_direct; done; }
( C=352-355; for h in D0156 D0158 D0162 D0164; do bash $V/psd_chain.sh $C $h metric; done ) &
( C=356-359; long D0464 D0471 D0492 D0499 ) &
( C=360-363; long D0466 D0477 D0494 D0505 ) &
( while kill -0 $1 2>/dev/null; do sleep 10; done; for h in D0496 D0155 D0157 D0161 D0163; do bash $V/psd_chain.sh 364-367 $h metric; done ) &
wait; echo psd par finished
