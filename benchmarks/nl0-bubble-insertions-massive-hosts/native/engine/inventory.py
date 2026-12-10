"""Recount of the WP2 package from the scoping study's files (read only) -> inputs/wp2-graphs.json"""
import csv, hashlib, json, os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__))
NC = os.path.normpath(os.path.join(HERE, '..', '..'))
STUDY = os.path.join(NC, 'bubble-grouped-okvuhvxv', 'out')
def sha(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()
ids = open(os.path.join(STUDY, 'wp', 'WP2.ids')).read().split()
plan = {r['id']: r for r in csv.DictReader(open(os.path.join(STUDY, 'graph-plan.tsv')), delimiter='\t')}
fixed = {r['fixed_family']: r for r in csv.DictReader(open(os.path.join(STUDY, 'host-families-fixed.tsv')), delimiter='\t')}
rows = []
for i in ids:
    r = plan[i]
    pn, pid = r['partner'].split()
    rows.append(dict(id=i, name=r['name'], channel='gg' if r['cell'].startswith('gg') else 'qq', cell=r['cell'],
                     bubble=r['bubble'], cross_family=r['cross_family'], fixed_family=r['fixed_family'],
                     n_points=int(r['n_points']), ir_class=r['class'], mode=r['mode'], partner=pn, partner_id=pid,
                     partner_source=r['partner_source'], host=fixed[r['fixed_family']]['propagators'],
                     host_legs=fixed[r['fixed_family']]['host_legs']))
C = collections.Counter
out = dict(source_files={os.path.relpath(p, NC): sha(p) for p in [os.path.join(STUDY, 'wp', 'WP2.ids'),
           os.path.join(STUDY, 'graph-plan.tsv'), os.path.join(STUDY, 'host-families-fixed.tsv'),
           os.path.join(STUDY, 'partners.tsv'), os.path.join(STUDY, 'packages.json')]},
           counts=dict(graphs=len(rows), by_mode=C(r['mode'] for r in rows), by_cell_bubble=C('%s|%s' % (r['channel'], r['bubble']) for r in rows),
                       by_ir_class=C(r['ir_class'] for r in rows), by_n_points=C(r['n_points'] for r in rows),
                       cross_families=len(set(r['cross_family'] for r in rows)), fixed_families=len(set(r['fixed_family'] for r in rows)),
                       fixed_families_by_mode={m: sorted(set(r['fixed_family'] for r in rows if r['mode'] == m)) for m in ('R-public', 'S+L', 'R-pilot')},
                       partners=len(set((r['channel'], r['partner']) for r in rows))),
           graphs=rows)
json.dump(out, open(os.path.join(HERE, '..', 'inputs', 'wp2-graphs.json'), 'w'), indent=1)
print(json.dumps(out['counts'], indent=1))
