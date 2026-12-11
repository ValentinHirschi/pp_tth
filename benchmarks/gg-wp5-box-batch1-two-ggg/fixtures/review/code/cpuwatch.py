"""CPU watchdog from /proc (rusage of run.py under-counts when deep process trees are stopped).
usage: python3 -B cpuwatch.py RUNPY_PID CAP_CPU_S OUT.json
Every 10 s: total = sum over run.py and all processes of the job's session (sid = pid in run.py's .pid file) of
utime + stime + cutime + cstime (a live process's reaped children are not live, so nothing is counted twice).
Writes OUT.json with the running maximum; at total >= CAP the whole session gets SIGTERM, then SIGKILL after 10 s."""
import os, sys, json, time, signal
runpy_pid, cap, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
TCK = os.sysconf('SC_CLK_TCK')


def stat(pid):
    try:
        s = open('/proc/%d/stat' % pid).read()
    except OSError:
        return None
    f = s[s.rindex(')') + 2:].split()
    # fields after comm: state(0) ppid(1) pgrp(2) session(3) ... utime(11) stime(12) cutime(13) cstime(14)
    return dict(sid=int(f[3]), cpu=(int(f[11]) + int(f[12]) + int(f[13]) + int(f[14])) / TCK)


def job_sid():
    try:
        return int(open(pidfile).read().split()[0])
    except (OSError, ValueError, IndexError):
        return None


cmdline = open('/proc/%d/cmdline' % runpy_pid).read().split('\0')
pidfile = [x for x in cmdline if x.endswith('.json')][0] + '.pid'
maxtot, killed, t0 = 0.0, False, time.time()
while True:
    r = stat(runpy_pid)
    if r is None:
        break
    sid = job_sid()
    tot = r['cpu']
    if sid is not None:
        for p in os.listdir('/proc'):
            if p.isdigit() and int(p) != runpy_pid:
                s = stat(int(p))
                if s is not None and s['sid'] == sid:
                    tot += s['cpu']
    maxtot = max(maxtot, tot)
    with open(out + '.tmp', 'w') as f:
        json.dump(dict(runpy_pid=runpy_pid, cap_cpu_s=cap, max_total_cpu_s=maxtot, last_total_cpu_s=tot, elapsed_s=time.time() - t0,
                       killed_at_cap=killed, updated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())), f)
    os.replace(out + '.tmp', out)
    if tot >= cap and not killed and sid is not None:
        killed = True
        try:
            os.killpg(sid, signal.SIGTERM)
            time.sleep(10)
            os.killpg(sid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    time.sleep(10)
with open(out + '.tmp', 'w') as f:
    json.dump(dict(runpy_pid=runpy_pid, cap_cpu_s=cap, max_total_cpu_s=maxtot, elapsed_s=time.time() - t0, killed_at_cap=killed, final=True,
                   updated=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())), f)
os.replace(out + '.tmp', out)
