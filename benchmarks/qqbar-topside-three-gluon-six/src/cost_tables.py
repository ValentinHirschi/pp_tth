"""One-off cost: Dirac reduction + numerator-table evaluation per graph and part (both closures), CPU seconds."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import setup as S, kernel, gg
out = {}
for ev in S.EVENTS:
    evd, K = S.event(ev)
    for cl, R in (('qq', K.Ra), ('gg', gg.R_gg(ev))):
        for g in ('D040', 'D041', 'D043', 'D044', 'D046', 'D047'):
            a = S.topo.analyse(S.routes()[g])
            for part in ('metric', 'long'):
                kr = kernel.Kernel(a['seq'], a['kind'], evd['P'], evd['mt'], R)
                t0 = time.process_time(); red = kr.red(part); t1 = time.process_time(); kr.tab(part); t2 = time.process_time()
                out['%s %s %s %s' % (cl, ev, g, part)] = dict(reduce_cpu_s=t1 - t0, tables_cpu_s=t2 - t1)
json.dump(out, open(os.path.join(S.ROOT, 'out', 'cost_tables.json'), 'w'), indent=1)
print('total cpu s', sum(v['reduce_cpu_s'] + v['tables_cpu_s'] for v in out.values()), 'max', max(v['reduce_cpu_s'] + v['tables_cpu_s'] for v in out.values()))
