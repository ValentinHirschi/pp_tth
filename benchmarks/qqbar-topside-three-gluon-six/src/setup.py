"""Events, qq closure (public common.Kin), prefactors, Laurent helpers; path setup for the frozen public code.

Release port (benchmarks/qqbar-topside-three-gluon-six/src): the producer's working copy read the public code from a
frozen archive of the repository; here PUB is this repository (override with PPTTH_REPO), the pinned dirac.py in this
directory is imported first (byte-identical to benchmarks/qqbar-topline-eight-bubble/dirac.py, see provenance.json),
run outputs go to $QQ3G6_WORK/out (default: the package directory), the gg routes are read from the public
benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz (all 443 records identical to the producer's input) and
the bridge results from the public benchmarks/qqbar-bridge-top-current/results.json (same git blob 9bacba0b).
"""
import os, sys, json, math, hashlib, gzip
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
ROOT = os.environ.get('QQ3G6_WORK', PKG)
PUB = os.environ.get('PPTTH_REPO', os.path.dirname(os.path.dirname(PKG)))
EIGHT = os.path.join(PUB, 'benchmarks', 'qqbar-topline-eight-bubble')
os.environ.setdefault('PPTTH_REPO', PUB)
if EIGHT not in sys.path:
    sys.path.insert(0, EIGHT)
sys.path.insert(0, HERE)      # pinned dirac.py first
import numpy as np
import common, integ   # public, frozen (5623f7e / 9502f7e)
from dirac import mdot
import topo

QQ_ONE = os.path.join(PUB, 'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-one.json.gz')
QQ_FIVE = os.path.join(PUB, 'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz')
GG_ONE = os.path.join(PUB, 'benchmarks/gg-factorized-top-current/fixtures/native-one.json.gz')
# public benchmarks/qqbar-bridge-top-current/results.json (git blob 9bacba0b, as frozen by the producer at 51ca579)
BRIDGE = os.path.join(PUB, 'benchmarks/qqbar-bridge-top-current/results.json')
CIRCLES = {'K24': (24, 0.07), 'K32': (32, 0.05)}
EVENTS = ('archived500', 'authors1tev')

NEW = {'D040': 'abee8f5975eabd9c2559adc3b37a0e43', 'D041': '56a279035d7a6d6e2c4db4e560260ee5',
       'D043': 'e92aad2763f290924a031643da01c2d1', 'D044': 'd9e56c9498318744e164080416c66aab',
       'D046': '501b542387e9d0cad60c2c4ffb8dcea1', 'D047': 'e5633b11ca34b68c1b264982accc7393'}
GG_TWIN = {'D040': 'D0140', 'D041': 'D0141', 'D043': 'D0143', 'D044': 'D0144', 'D046': 'D0146', 'D047': 'D0147'}
ABEL = {'D151': 'Vg_A', 'D160': 'Vg_B', 'D130': 'VH_A', 'D128': 'VH_B', 'D144': 'SE_A', 'D156': 'SE_B',
        'D132': 'BOX_A', 'D131': 'BOX_B'}


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


_routes = {}


def routes(which='qq'):
    if which not in _routes:
        if which == 'qq':
            R = topo.load_routes(QQ_ONE)
        elif which == 'gg':
            R = json.loads(gzip.decompress(open(GG_ONE, 'rb').read()))['routes']
        _routes[which] = {r['name']: r for r in R}
    return _routes[which]


def event(name):
    ev = common.events()[name]
    K = common.Kin(ev)
    return ev, K


def cG(eps):
    return integ.cG(eps)


def pref(kind, eps_list, integer=False):
    """kin = norm * pref * tree * I (* half for 3g).  abelian: -i cG/(16pi^2)^2 (public); 3g: +cG/(16pi^2)^2
    (Peskin-Schroeder count relative to the abelian graphs, see README); integer=True: one-loop control, 1/(16 pi^2)."""
    if integer:
        base = np.ones(len(eps_list), complex) / (16 * np.pi ** 2)
    else:
        base = np.array([cG(e) for e in eps_list]) / (16 * np.pi ** 2) ** 2
    if kind == 'abelian':
        return -1j * base
    return base


def laurent(eps, vals, nmin=-4, nmax=2):
    return integ.laurent(np.asarray(eps), np.asarray(vals), nmin, nmax)


def lau_json(eps, vals, nmin=-4, nmax=2):
    return {str(k): [v.real, v.imag] for k, v in laurent(eps, vals, nmin, nmax).items()}
