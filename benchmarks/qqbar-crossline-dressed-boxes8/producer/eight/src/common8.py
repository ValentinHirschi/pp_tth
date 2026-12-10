"""Shared loaders for the eight-route package.  Imports the pilot modules read-only (pilot src/ on sys.path, python -B).
Same conventions as the pilot: quantities are pref * [b'(eps)] * Box(eps), colour stripped, raw measure, mu^2 = 1 GeV^2,
HV, Feynman gauge, GeV^-2."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PILOT = os.path.normpath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(PILOT, 'src'))
sys.path.insert(0, HERE)
import pair as PR          # pilot: setup, evaluate, bfac, event, conjugate_event, window
import numer as N
import secdec as SD
import amp8 as AMP8
import poles8 as PO8

RUNS = os.path.normpath(os.path.join(HERE, '..', 'runs'))
CENSUS = json.load(open(os.path.join(PILOT, 'runs', 'census.json')))
IDS = {k: v['id'] for k, v in CENSUS['routes'].items()}
PARTNER = {k: v['charge_conjugation_partner'] for k, v in CENSUS['routes'].items()}
NEW = ['D114', 'D115', 'D116', 'D119', 'D121', 'D122']
ALL = sorted(IDS)
PAIRS = [('D113', 'D120'), ('D114', 'D119'), ('D115', 'D122'), ('D116', 'D121')]
EVENTS = PR.EVENTS
_col = None


def colour(g):
    global _col
    if _col is None:
        _col = json.load(open(os.path.join(RUNS, 'colour8.json')))
    from fractions import Fraction
    return float(Fraction(_col[g]['symbolic']['sum_CG_conjCB']))


def routes():
    import gzip
    inv = json.loads(gzip.open(os.path.join(PR.FIX, 'qqbar-native-one.json.gz')).read())
    by = {r['id']: r for r in inv['routes']}
    return {k: by[v] for k, v in IDS.items()}


event = PR.event
conjugate_event = PR.conjugate_event
setup = PR.setup
evaluate = PR.evaluate
bfac = PR.bfac
window = PR.window


def setup_W8(route, P, m, strategy='minimal'):
    W = AMP8.build_longW8(route, P, m)
    for pc in W['pieces']:
        pc['tab'] = N.two_trace_table(pc['s1'], pc['s2'], pc['nmono'])
        pc['S'] = SD.SectorIntegrator(pc['props'], pc['tab'], strategy=strategy)
    return W
