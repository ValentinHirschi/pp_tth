"""Run one replay step, append 'name<TAB>wall_seconds<TAB>max_rss_kib' to TIMES (standard library only).

usage: python -B run_step.py TIMES NAME LOG -- command ...
"""
import resource
import subprocess
import sys
import time


def main():
    times, name, log = sys.argv[1:4]
    assert sys.argv[4] == "--"
    cmd = sys.argv[5:]
    t0 = time.perf_counter()
    with open(log, "w") as fh:
        rc = subprocess.call(cmd, stdout=fh, stderr=subprocess.STDOUT)
    wall = time.perf_counter() - t0
    rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    with open(times, "a") as fh:
        fh.write(f"{name}\t{wall:.2f}\t{rss}\n")
    print(f"{name:28s} {wall:8.2f} s  rss {rss} KiB  exit {rc}", flush=True)
    sys.exit(rc)


if __name__ == "__main__":
    main()
