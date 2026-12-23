#!/usr/bin/env python3
"""Collect the comparison values of the project into tests/data/reference.txt. File handling only, no physics.

usage: collect_reference.py REPOSITORY OUTPUT
MadLoop rows come from benchmarks/oracle (see its README), stored amplitudes from one_loop_squared/fixtures.
"""
import csv, json, sys
from pathlib import Path

sys.dont_write_bytecode = True
root = Path(sys.argv[1])
oracle = root / 'benchmarks/oracle'
sys.path.insert(0, str(oracle))
from authors_madloop import kinematics
from reproduce import paper_point
from reproduce_bank import charts, mixed_charts, nearby_charts
from reproduce_heavy import buccioni_point

out = open(sys.argv[2], 'w')
def put(*a): print(*a, file=out)
def num(x): return repr(float(x))

put('# EVENT name mt mh then five momenta E px py pz (beams, top, antitop, Higgs), GeV')
put('# ROW table channel event mu^2 helicity quantity order re im    2<Born|quantity>, GeV^-2, normalisation of MadLoop; - where the table has no value')
put('# AMP file channel event mu^2 helicity quantity order colour re im error    amplitude, GeV^-1, normalisation of the release')
events = {}
def event(name, mt, mh, p):
    if name not in events:
        events[name] = 1
        put('EVENT', name, num(mt), num(mh), *[num(x) for v in p for x in v])

runs = json.loads((root / 'benchmarks/one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
for r in runs: event(r['id'], 173.3, 125.0, r['momenta_E_px_py_pz_GeV'])
mt, mh, p = kinematics(charts()['authors'])
event('authors', mt, mh, p)
for group in (mixed_charts(), nearby_charts(physical=True)):
    for name, x in group.items():
        a = kinematics(x)
        event(name, *a)
b = buccioni_point()
event('buccioni', 175.0, 125.0, b[2])
with (oracle / 'published.csv').open() as f:
    papers = {q[0]: q for q in map(paper_point, csv.DictReader(f))}
for name, _, p in papers.values(): event(name, 1.0, (12 / 23)**0.5, p)

def rows(table, channel=None, mu2=None):
    with (oracle / f'{table}.csv').open() as f:
        for r in csv.DictReader(f):
            ch = r.get('channel', channel)
            m = float(r['mu_GeV'])**2 if 'mu_GeV' in r else mu2(r['point']) if callable(mu2) else mu2
            head = ('ROW', table, ch, r['point'], num(m), r['helicity'])
            put(*head, 'born', 0, r['born'], '-')
            keys = [k for k in r if '_eps_' in k and not k.startswith('light_im')]
            for k in keys:
                if '_im_eps' in k: continue
                quantity, order = k.replace('_re_eps_', '_eps_').split('_eps_')
                im = r.get(k.replace('_re_eps_', '_im_eps_')) if '_re_eps_' in k else (r.get('light_im_eps_0') if k == 'light_eps_0' else None)
                order = -int(order[1:]) if order[0] == 'm' else int(order)
                put(*head, quantity, order, r[k], im if im is not None else '-')
rows('qqbar_madloop', 'qqbar', 1.0)
rows('gg_madloop', 'gg', 1.0)
rows('full_laurent', None, 1.0)
rows('gg_light', 'gg', 1.0)
rows('gg_light_ren', 'gg', 1.0)
rows('authors_madloop')
rows('authors_mixed_madloop', None, 175.0**2)
rows('authors_nearby_madloop', None, 175.0**2)
# Points with m_t = 1, m_H^2 = 12/23 and mu^2 = s/4, and the authors' event with mu = m_t.
rows('literature_madloop', None, lambda p: papers[p][1]**2 if p in papers else 175.0**2)

for name in ('squared_amplitudes_1tev', 'squared_amplitudes_500gev_positive'):
    d = json.loads((root / f'one_loop_squared/fixtures/{name}.json').read_text())
    k = d['kinematics']
    event(name, k['top_mass'], k['higgs_mass'], k['momenta'])
    for ch, c in d['channels'].items():
        for h in c['helicities']:
            hel = h['helicities'] if isinstance(h['helicities'], str) else ''.join('+' if x > 0 else '-' for x in h['helicities'])
            head = ('AMP', name, ch, name, num(k['mu_squared']), hel)
            for i, z in enumerate(h['born']): put(*head, 'born', 0, i, num(z[0]), num(z[1]), 0)
            for q in ('bare', 'renormalized', 'light_bare', 'light_renormalized'):
                for o, power in enumerate(c['epsilon_powers']):
                    if power > 1: continue
                    for i, z in enumerate(h[q][o]):
                        e = 0.0
                        if not q.startswith('light'):
                            for s in ('colour_master_abs_error', 'colour_projection_roundoff_estimate', 'colour_numerator_roundoff_sensitivity'): e += h[s][o][i]
                        put(*head, q, power, i, num(z[0]), num(z[1]), num(e))
print(len(events), 'events', file=sys.stderr)
