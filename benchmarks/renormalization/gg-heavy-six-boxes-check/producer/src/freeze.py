"""Hash the independent predictions and sources before any native/MadLoop/release target is read."""
import hashlib, json, sys, os, time, glob
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
files = sorted(glob.glob(os.path.join(root, 'src', '*.py')) + glob.glob(os.path.join(root, 'out', '*.json')) + [os.path.join(root, 'fixture_events.json')])
man = {'frozen_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'note': 'written before compare.py reads any target', 'sha256': {}}
for f in files:
    man['sha256'][os.path.relpath(f, root)] = hashlib.sha256(open(f, 'rb').read()).hexdigest()
out = os.path.join(root, 'FREEZE.json')
if os.path.exists(out):
    sys.exit('FREEZE.json exists; refusing to overwrite')
json.dump(man, open(out, 'w'), indent=1)
print(hashlib.sha256(open(out, 'rb').read()).hexdigest(), out)
