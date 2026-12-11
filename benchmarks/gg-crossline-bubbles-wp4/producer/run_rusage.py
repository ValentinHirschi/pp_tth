"""Run one command and append its CPU use (rusage of the child tree) to a JSONL ledger.

usage: python3 -B run_rusage.py LEDGER.jsonl LABEL -- CMD ARGS...
stdout/stderr of the command are passed through. Records wall seconds, user+system CPU seconds
(RUSAGE_CHILDREN after the wait, i.e. the command and all its waited-for descendants), max RSS, exit code.
"""
import json, os, resource, subprocess, sys, time

ledger, label = sys.argv[1], sys.argv[2]
assert sys.argv[3] == "--"
cmd = sys.argv[4:]
before = resource.getrusage(resource.RUSAGE_CHILDREN)
t0 = time.time()
rc = subprocess.call(cmd)
wall = time.time() - t0
after = resource.getrusage(resource.RUSAGE_CHILDREN)
rec = {
    "label": label,
    "cmd": cmd,
    "start_unix": t0,
    "wall_s": wall,
    "cpu_user_s": after.ru_utime - before.ru_utime,
    "cpu_sys_s": after.ru_stime - before.ru_stime,
    "max_rss_kb": after.ru_maxrss,
    "exit": rc,
    "env_threads": {k: os.environ.get(k) for k in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS")},
}
with open(ledger, "a") as f:
    f.write(json.dumps(rec) + "\n")
sys.exit(rc)
