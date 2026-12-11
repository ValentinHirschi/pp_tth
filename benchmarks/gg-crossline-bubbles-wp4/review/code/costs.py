"""Costs from rusage receipts (top-level runner receipts only; logs/core/* receipts are inside queue_core and are
listed for detail, not added).  usage: python3 -I -B costs.py RD OUT.json"""
import json, os, sys
RD, OUT = sys.argv[1:3]
top = {}
for f in sorted(os.listdir(os.path.join(RD, 'logs', 'receipts'))):
    if f.endswith('.json'):
        r = json.load(open(os.path.join(RD, 'logs', 'receipts', f)))
        top[f[:-5]] = dict(cpu_s=r['cpu_user_seconds'] + r['cpu_sys_seconds'], wall_s=r['wall_seconds'], exit=r['exit_code'],
                           maxrss_kb=r['max_single_process_rss_kb'])
core = {}
for f in sorted(os.listdir(os.path.join(RD, 'logs', 'core'))):
    if f.endswith('.receipt.json'):
        r = json.load(open(os.path.join(RD, 'logs', 'core', f)))
        core[f[:-13]] = dict(cpu_s=r['cpu_user_seconds'] + r['cpu_sys_seconds'], wall_s=r['wall_seconds'], exit=r['exit_code'])
raised = {}
for f in sorted(os.listdir(os.path.join(RD, 'logs', 'raised'))):
    if f.endswith('.receipt.json'):
        r = json.load(open(os.path.join(RD, 'logs', 'raised', f)))
        raised[f[:-13]] = dict(cpu_s=r['cpu_user_seconds'] + r['cpu_sys_seconds'], wall_s=r['wall_seconds'], exit=r['exit_code'])
top.update({'raised:' + k: v for k, v in raised.items()})
tot = sum(v['cpu_s'] for v in top.values())
out = dict(top_level=top, core_jobs_detail=core, core_jobs_sum_cpu_s=sum(v['cpu_s'] for v in core.values()),
           total_cpu_s=tot, total_cpu_h=tot / 3600, cap_cpu_h=10.0,
           not_receipted='C1 inventory, C4 lambda audit, C2 comparison: python3 -I -B on JSON files, a few seconds each (run interactively)',
           source='getrusage(RUSAGE_CHILDREN) of code/run.py')
json.dump(out, open(OUT, 'x'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'core_jobs_detail'}, indent=1))
