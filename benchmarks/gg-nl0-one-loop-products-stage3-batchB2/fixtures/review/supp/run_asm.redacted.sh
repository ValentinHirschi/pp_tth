# redacted copy (sha256 of the original: 2d756577c9b90238fd3e6367a8efaabdcf735e104d14e5d7800f26e0e6f7e8c5); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
#!/bin/sh
# supplement runner for engine-side scripts (assembly, combination, comparison): cwd review root, offline uv env as the parent run.sh,
# cores 252-259, threads 1, no bytecode, rusage -> supp/logs/costs.jsonl
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=$(cd "$(dirname "$0")" && pwd)
cd "$D/.."
exec taskset -c 252-259 uv run --offline --no-project --with numpy --with mpmath python -B "$D/src/rusage.py" "$ at "
