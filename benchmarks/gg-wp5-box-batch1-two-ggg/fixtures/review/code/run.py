"""Run one job with a receipt; CPU from getrusage(RUSAGE_CHILDREN) of this runner (whole process group reaped).
usage: python3 -B run.py RECEIPT.json LOG CPUS NTHREADS WALLCAP_S -- CMD...
taskset -c CPUS, RAYON_NUM_THREADS=OMP_NUM_THREADS=NTHREADS (<= 8), own session/process group; on wall cap the
whole process group gets SIGTERM then SIGKILL."""
import json, os, resource, signal, subprocess, sys, time
receipt, log, cpus, nth, cap = sys.argv[1:6]
assert sys.argv[6] == '--'
cmd = sys.argv[7:]
assert int(nth) <= 8 and len(os.sched_getaffinity(0)) > 0
ncpu = sum(len(range(int(a.split('-')[0]), int(a.split('-')[-1]) + 1)) for a in cpus.split(','))
assert ncpu <= 8, ncpu
env = dict(os.environ, RAYON_NUM_THREADS=nth, OMP_NUM_THREADS=nth, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
           PYTHONDONTWRITEBYTECODE='1')
start = time.time(); started = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime(start))
killed = False
with open(log, 'a') as lf:
    lf.write(f'start {started} cmd {cmd}\n'); lf.flush()
    p = subprocess.Popen(['taskset', '-c', cpus] + cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, start_new_session=True)
    with open(receipt + '.pid', 'x') as pf:
        pf.write(f'{p.pid}\n')
    try:
        rc = p.wait(timeout=float(cap))
    except subprocess.TimeoutExpired:
        killed = True
        os.killpg(p.pid, signal.SIGTERM)
        try:
            rc = p.wait(timeout=20)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL); rc = p.wait()
    wall = time.time() - start
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    lf.write(f'rc={rc} wall_s={wall:.1f} killed_by_cap={killed} end {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}\n')
rec = {'command': ['taskset', '-c', cpus] + cmd, 'pid': p.pid, 'exit_code': rc, 'killed_by_wall_cap': killed,
       'wall_cap_s': float(cap), 'wall_seconds': wall, 'cpu_user_seconds': ru.ru_utime, 'cpu_sys_seconds': ru.ru_stime,
       'max_single_process_rss_kb': ru.ru_maxrss, 'env_overrides': {'RAYON_NUM_THREADS': nth, 'OMP_NUM_THREADS': nth},
       'started_utc': started, 'cpu_source': 'getrusage(RUSAGE_CHILDREN) of the runner'}
with open(receipt, 'x') as f:
    json.dump(rec, f, indent=1)
sys.exit(rc)
