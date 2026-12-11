import sys, os, time, resource, runpy, json
D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
script = sys.argv[1]; sys.argv = sys.argv[1:]
t0 = time.time(); r0 = resource.getrusage(resource.RUSAGE_SELF)
status = 'ok'
try:
    runpy.run_path(script, run_name='__main__')
except SystemExit as e:
    status = 'exit %s' % e.code
except BaseException as e:
    status = 'error %r' % (e,); raise
finally:
    r = resource.getrusage(resource.RUSAGE_SELF); c = resource.getrusage(resource.RUSAGE_CHILDREN)
    rec = dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), pid=os.getpid(), argv=sys.argv,
               wall_s=time.time()-t0, cpu_s=(r.ru_utime+r.ru_stime)-(r0.ru_utime+r0.ru_stime)+c.ru_utime+c.ru_stime,
               maxrss_MB=r.ru_maxrss/1024, status=status)
    with open(os.path.join(D, 'logs', 'costs.jsonl'), 'a') as f: f.write(json.dumps(rec)+'\n')
