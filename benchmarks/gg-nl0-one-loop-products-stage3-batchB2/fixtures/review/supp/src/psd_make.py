"""Build a generated pySecDec package (FORM + C++ disteval libraries) under rusage. usage: psd_make.py <package dir> [jobs]"""
import sys, subprocess, os, time
d = sys.argv[1]; jobs = sys.argv[2] if len(sys.argv) > 2 else '8'
env = dict(os.environ, PATH=os.path.dirname(os.path.realpath(sys.executable)) + ':' + os.environ.get('PSD_MAKE_DIR', '') + ':' + os.environ['PATH'])
t0 = time.time(); p = subprocess.run(['make', '-C', d, '-j' + jobs, 'disteval'], env=env, capture_output=True, text=True)
open(os.path.join(d, 'make-disteval.log'), 'w').write(p.stdout[-20000:] + '\n--- stderr ---\n' + p.stderr[-20000:])
print('make rc', p.returncode, 'wall %.1f s' % (time.time() - t0)); sys.exit(p.returncode)
