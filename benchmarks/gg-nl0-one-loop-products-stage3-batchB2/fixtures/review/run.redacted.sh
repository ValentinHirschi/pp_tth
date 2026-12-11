# redacted copy (sha256 of the original: dc850ddaf5c3e10cf1776e1493f193e5a81e68a85c86fb5e3b736166645c81fb); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
#!/bin/sh
# reviewer runner: cores 252-259 (8), single-threaded processes (<= 8 concurrent), offline uv env, no bytecode, rusage logged
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=$(cd "$(dirname "$0")" && pwd)
cd "$D"
exec taskset -c 252-259 uv run --offline --no-project --with numpy --with mpmath python -B "$D/src/rusage.py" "$ at "
