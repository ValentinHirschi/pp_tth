"""Run one command, append wall/CPU/max-RSS of the child to logs/timings.jsonl (single process, no threads)."""
import json, os, resource, subprocess, sys, time
from pathlib import Path
label, cmd = sys.argv[1], sys.argv[2:]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
t0 = time.perf_counter()
r = subprocess.run(cmd, env=env)
wall = time.perf_counter() - t0
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
rec = {"label": label, "cmd": cmd, "exit": r.returncode, "wall_s": round(wall, 3), "cpu_s": round(ru.ru_utime + ru.ru_stime, 3),
       "max_rss_MB": round(ru.ru_maxrss / 1024, 1), "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
with open(Path(__file__).resolve().parents[1] / "logs/timings.jsonl", "a") as f:
    f.write(json.dumps(rec) + "\n")
print(json.dumps(rec))
sys.exit(r.returncode)
