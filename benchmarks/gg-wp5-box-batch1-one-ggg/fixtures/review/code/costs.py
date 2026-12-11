"""Sum CPU from all rusage receipts logs/rc-*.json.  usage: costs.py [OUT.json]"""
import glob, json, os, sys
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'logs')
rows = []
for f in sorted(glob.glob(os.path.join(D, 'rc-*.json'))):
    d = json.load(open(f))
    rows.append(dict(receipt=os.path.basename(f), cpu_s=d['cpu_user_seconds'] + d['cpu_sys_seconds'], wall_s=d['wall_seconds'],
                     exit_code=d['exit_code'], killed_by_wall_cap=d.get('killed_by_wall_cap'), cpus=d['command'][2]))
tot = sum(r['cpu_s'] for r in rows)
out = dict(receipts=rows, total_cpu_s=tot, total_cpu_h=tot / 3600)
print('total CPU-h %.3f over %d receipts' % (tot / 3600, len(rows)))
if len(sys.argv) > 1:
    json.dump(out, open(sys.argv[1], 'x'), indent=1)
