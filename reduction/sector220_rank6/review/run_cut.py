"""Run laporta.rs on one cut and store the reductions (review code).

usage: python3 -B run_cut.py OUT.json --cut MASK --box SECTOR:DOTS:RANK ... --p P --eps E [--targets census|table]
Boxes may use 'all:DOTS:RANK' (every sector T with cut <= T <= 220).

Release copy (reduction/sector220_rank6/review): only file handling differs from the reviewer's original
(sha256 6b8e44e994919739a8452c68bdda3650713783a9833320bd8c724d3a516beb78): the manifest is the package's
inputs/manifest-580.json.gz unless SECTOR220_MANIFEST names a plain JSON copy, and the solver binary is
review/laporta unless SECTOR220_LAPORTA names another path.  Build it with
    rustc -O laporta.rs -o laporta        (single file, no dependencies; the review used -C target-cpu=native)
"""
import argparse, gzip, json, subprocess, time, os, sys, resource
import gen

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = 220
MANIFEST = os.environ.get('SECTOR220_MANIFEST') or os.path.join(HERE, '..', 'inputs', 'manifest-580.json.gz')
LAPORTA = os.environ.get('SECTOR220_LAPORTA') or os.path.join(HERE, 'laporta')


def sector(w):
    return sum(1 << i for i, x in enumerate(w) if x > 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--cut', type=int, required=True)
    ap.add_argument('--box', action='append', required=True)
    ap.add_argument('--p', type=int, required=True)
    ap.add_argument('--eps', type=int, required=True)
    ap.add_argument('--targets', default='table')
    a = ap.parse_args()
    with (gzip.open if MANIFEST.endswith('.gz') else open)(MANIFEST, 'rt') as f:
        man = json.load(f)
    names, ops, _ = gen.build(man['source'])
    boxes = []
    for b in a.box:
        s, d, r = b.split(':')
        if s == 'all':
            for T in range(TOP + 1):
                if T & TOP == T and T & a.cut == a.cut:
                    boxes.append((T, int(d), int(r)))
        else:
            boxes.append((int(s), int(d), int(r)))
    if a.targets == 'table':
        targets = [w for w in man['targets']]
        for row in man['basis']:
            for t in row['terms']:
                if t['word'] not in targets:
                    targets.append(t['word'])
    else:  # census: corner and light variants of the cut sector
        targets = []
        lines = [i for i in range(11) if a.cut >> i & 1]
        isps = [i for i in range(11) if not a.cut >> i & 1]
        base = [1 if i in lines else 0 for i in range(11)]
        targets.append(base)
        for i in lines:
            w = base[:]; w[i] = 2; targets.append(w)
        for i in isps:
            w = base[:]; w[i] = -1; targets.append(w)
    targets = [t for t in targets if sector(t) & a.cut == a.cut]
    inp = gen.rust_input(ops, a.p, a.eps, TOP, a.cut, boxes, targets)
    t0 = time.time()
    r = subprocess.run([LAPORTA], input=inp, capture_output=True, text=True)
    wall = time.time() - t0
    if r.returncode != 0:
        sys.stderr.write(r.stderr); raise SystemExit(r.returncode)
    red = {}
    lines_ = r.stdout.split('\n')
    i = 0
    while i < len(lines_) and lines_[i]:
        _, ti, nt = lines_[i].split(); ti, nt = int(ti), int(nt)
        terms = []
        for k in range(nt):
            xs = list(map(int, lines_[i + 1 + k].split()))
            terms.append([xs[:11], xs[11]])
        red[json.dumps(targets[ti])] = terms
        i += 1 + nt
    masters = sorted({json.dumps(m) for v in red.values() for m, _ in v})
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    res = {'cut': a.cut, 'boxes': boxes, 'p': a.p, 'eps': a.eps, 'targets': len(targets),
           'wall_seconds': round(wall, 1), 'child_maxrss_GiB': round(usage.ru_maxrss / 2**20, 3),
           'solver_log': r.stderr.strip().split('\n'), 'masters': [json.loads(m) for m in masters],
           'reductions': red}
    json.dump(res, open(a.out, 'w'))
    print(json.dumps({k: v for k, v in res.items() if k not in ('reductions', 'boxes')}, indent=0)[:3000])


if __name__ == '__main__':
    main()
