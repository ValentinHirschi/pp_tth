"""Run one job with a receipt; CPU from getrusage(RUSAGE_CHILDREN) of this runner.
usage: python3 -B run.py RECEIPT.json LOG CPUS MEMMAX -- CMD...
Runs: taskset -c CPUS systemd-run --user --scope -p MemoryMax=MEMMAX --quiet CMD...
with RAYON_NUM_THREADS=OMP_NUM_THREADS=8 (the ./py wrapper further pins numpy/BLAS to 1 thread per process).
Symbolica is not used."""
import json, os, resource, subprocess, sys, time
receipt, log, cpus, memmax = sys.argv[1:5]
assert sys.argv[5] == '--'
cmd = sys.argv[6:]
full = ['taskset', '-c', cpus, 'systemd-run', '--user', '--scope', '-p', f'MemoryMax={memmax}', '--quiet'] + cmd
env = dict(os.environ, RAYON_NUM_THREADS='8', OMP_NUM_THREADS='8')
start = time.time(); started = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(start))
with open(log, 'a') as lf:
    lf.write(f'start {started}\n'); lf.flush()
    p = subprocess.Popen(full, stdout=lf, stderr=subprocess.STDOUT, env=env)
    with open(receipt + '.pid', 'x') as pf:
        pf.write(f'{p.pid}\n')
    rc = p.wait()
    wall = time.time() - start
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    lf.write(f'rc={rc} wall_s={wall:.1f} end {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}\n')
rec = {'command': full, 'pid': p.pid, 'exit_code': rc, 'wall_seconds': wall, 'cpu_user_seconds': ru.ru_utime,
       'cpu_sys_seconds': ru.ru_stime, 'max_single_process_rss_kb': ru.ru_maxrss,
       'env_overrides': {'RAYON_NUM_THREADS': '8', 'OMP_NUM_THREADS': '8'}, 'started_utc': started,
       'cpu_source': 'getrusage(RUSAGE_CHILDREN) of the runner'}
with open(receipt, 'x') as f:
    json.dump(rec, f, indent=1)
sys.exit(rc)
