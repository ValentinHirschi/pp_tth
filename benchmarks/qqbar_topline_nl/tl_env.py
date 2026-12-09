"""Environment helper for the q qbar -> t tbar H C_F T_F n_l top-line release.

Makes `mpmath` importable without hard-coding a store path:
  1. an importable mpmath on sys.path is used as is;
  2. otherwise $MPMATH_PATH (a site-packages directory) is prepended;
  3. otherwise /nix/store/*-python3.<minor>-mpmath-*/lib/python3.<minor>/site-packages is searched
     (first compatible directory in reverse path order).
Default BLAS to one thread unless the caller has already set the thread count.
"""
import glob, os, sys

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))   # pp_tth repository root
POINTS = os.path.join(ROOT, 'reduction', 'fixtures', 'point-table-campaign.json')
GRAPHS = os.path.join(ROOT, 'benchmarks', 'qqbar-topline-nl-graphs.jsonl')
RELEASE = os.path.join(ROOT, 'benchmarks', 'qqbar-topline-nl.json')


def ensure_mpmath():
    try:
        import mpmath  # noqa: F401
        return
    except ImportError:
        pass
    cands = []
    if os.environ.get('MPMATH_PATH'):
        cands.append(os.environ['MPMATH_PATH'])
    minor = '%d.%d' % sys.version_info[:2]
    cands += sorted(glob.glob('/nix/store/*-python%s-mpmath-*/lib/python%s/site-packages' % (minor, minor)),
                    reverse=True)
    for c in cands:
        if os.path.isdir(os.path.join(c, 'mpmath')):
            sys.path.insert(0, c)
            import mpmath  # noqa: F401
            return
    raise ImportError('mpmath not found: install it or set MPMATH_PATH to its site-packages directory')


ensure_mpmath()
