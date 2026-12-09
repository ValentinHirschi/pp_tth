"""Run a command, record wall time and peak RSS of the largest child (resource.RUSAGE_CHILDREN).
usage: python -B memtime.py OUT.json -- CMD..."""
import json, resource, subprocess, sys, time
out = sys.argv[1]; cmd = sys.argv[sys.argv.index("--") + 1:]
t = time.perf_counter(); rc = subprocess.call(cmd); wall = time.perf_counter() - t
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
json.dump({"cmd": cmd, "returncode": rc, "wall_seconds": wall, "cpu_user_seconds": ru.ru_utime, "cpu_sys_seconds": ru.ru_stime,
           "peak_rss_largest_child_MB": ru.ru_maxrss / 1024}, open(out, "w"), indent=1)
sys.exit(rc)
