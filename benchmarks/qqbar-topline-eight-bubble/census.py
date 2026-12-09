"""Graph census (standard library only): the eight directed IDs, their chains and colour, their 40
five-flavour copies and their overlap with the published C_F eight.

    python3 -B census.py [OUT]        (default: print; OUT=census.json writes the package file)

1. Each frozen one-flavour native record of benchmarks/qqbar-topline-nl-graphs.jsonl is walked along the
   open top line from the external t to the external tbar.  The positions of the Higgs, of the
   s-channel gluon (gluon edge without loop momentum) and of the two ends of the dressed gluon (gluon
   edges touching the closed light loop) give the chain: the dressed gluon spans nothing (SE), only H
   (VH), only g* (Vg) or both (BOX); ordering A has H nearer the t end.  Colour follows: spanning g*
   gives (C_F - C_A/2) T_F, otherwise C_F T_F.
2. In the five-flavour native inventory (benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz)
   the d-flavour copy of each record carries the same native id.  A flavour-blind key (closed light-loop
   flavour and its vertex labels normalised) then finds every copy; each of the 8 must appear for
   flavours 1..5 exactly once with one common symmetry weight.
3. The published class benchmarks/qqbar-topline-nl.json maps the same eight native ids
   (native_graph_map): the overlap of directed IDs is 8 of 8 and the number of new IDs is 0.
"""
import gzip, hashlib, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get('PPTTH_REPO', os.path.normpath(os.path.join(HERE, '..', '..')))
GRAPHS = 'benchmarks/qqbar-topline-nl-graphs.jsonl'
FIVE = 'benchmarks/qqbar-bridge-partners/fixtures/qqbar-native-five.json.gz'
PUBLIC = 'benchmarks/qqbar-topline-nl.json'
COLOUR = {'span': {'colour': '(C_F - C_A/2) T_F', 'CF_projection': '4/3', 'minus_CA_over_2_projection': '-3/2',
                   'full_projection': '-1/6', 'minus_CA_over_2_over_CF': '-9/8'},
          'side': {'colour': 'C_F T_F', 'CF_projection': '4/3', 'minus_CA_over_2_projection': '0',
                   'full_projection': '4/3', 'minus_CA_over_2_over_CF': None}}


def walk(rec):
    g = rec['graph']; E = g['edges']
    closed = {e for pair in g['closed_quark_edges'] for e in pair}
    light = set()
    for e in E:
        if e['edge'] in closed:
            light |= {e['source'], e['target']}
    adj = {}
    for e in E:
        for v in (e['source'], e['target']):
            if v is not None:
                adj.setdefault(v, []).append(e)
    ext = {e['external_index']: e for e in E if e['external']}
    vx = lambda e: e['source'] if e['source'] is not None else e['target']
    start, end = vx(ext[2]), vx(ext[3])
    path, used = [start], set()
    while path[-1] != end:
        v = path[-1]
        nxt = [e for e in adj[v] if abs(e['pdg']) == 6 and not e['external'] and e['edge'] not in used]
        if len(nxt) != 1:
            raise SystemExit('top line not a simple path in ' + g['name'])
        used.add(nxt[0]['edge'])
        path.append(nxt[0]['target'] if nxt[0]['source'] == v else nxt[0]['source'])
    tags = []
    for v in path:
        t = []
        for e in adj[v]:
            if e['external'] and e['external_index'] == 4:
                t.append('H')
            if e['pdg'] == 21 and not e['external']:
                other = e['target'] if e['source'] == v else e['source']
                t.append('g*' if not any(e['loops']) else ('bub' if other in light else 'g?'))
        tags.append(t)
    pos = {k: [i for i, s in enumerate(tags) if k in s] for k in ('H', 'g*', 'bub')}
    if len(pos['bub']) != 2 or len(pos['H']) != 1 or len(pos['g*']) != 1:
        raise SystemExit('unexpected top line in ' + g['name'])
    b0, b1 = pos['bub']
    spans = tuple(k for k in ('H', 'g*') if b0 < pos[k][0] < b1)
    kind = {(): 'SE', ('H',): 'VH', ('g*',): 'Vg', ('H', 'g*'): 'BOX'}[spans]
    order = 'A' if pos['H'][0] < pos['g*'][0] else 'B'
    return dict(id=g['id'], chain=kind + '_' + order, spans=list(spans),
                colour_class='span' if 'g*' in spans else 'side',
                vertex_tags_t_to_tbar=['|'.join(s) for s in tags],
                n_loop_tops=sum(1 for e in E if e['edge'] in used and any(e['loops'])))


def flavour_key(r):
    closed = [c for c in r['fermions'] if not c['external'] and abs(c['pdg']) in (1, 2, 3, 4, 5)]
    if len(closed) != 1:
        return None, None
    flav = abs(closed[0]['pdg'])
    tr = set(closed[0]['edges'])
    verts = dict(r['vertices'])
    edges = []
    for e in r['edges']:
        en = dict(e)
        if e['edge'] in tr:
            if abs(e['pdg']) != flav or e['mass'] != 'zero':
                raise SystemExit('bad light edge in ' + r['id'])
            en['pdg'] = 1 if e['pdg'] > 0 else -1
            for v in (str(e['source']), str(e['target'])):
                verts[v] = 'LIGHT_QQG'
        edges.append(en)
    ferms = []
    for c in r['fermions']:
        cn = dict(c)
        if not c['external'] and abs(c['pdg']) in (1, 2, 3, 4, 5):
            cn['pdg'] = 1
        ferms.append(cn)
    key = dict(edges=edges, external_vertices=r['external_vertices'], vertices=verts,
               fermions=sorted(ferms, key=lambda c: c['edges']), weight=r.get('weight'),
               powers=r.get('powers'), rank=r.get('rank'))
    return json.dumps(key, sort_keys=True, separators=(',', ':')), flav


def build():
    sha = lambda p: hashlib.sha256(open(os.path.join(REPO, p), 'rb').read()).hexdigest()
    recs = [json.loads(l) for l in open(os.path.join(REPO, GRAPHS))]
    graphs = {}
    for rec in recs:
        w = walk(rec)
        graphs[rec['graph']['name']] = dict(w, **COLOUR[w['colour_class']])
    if sorted(graphs) != ['D128', 'D130', 'D131', 'D132', 'D144', 'D151', 'D156', 'D160']:
        raise SystemExit('unexpected graph set %s' % sorted(graphs))
    raw = gzip.open(os.path.join(REPO, FIVE)).read()
    five = json.loads(raw)
    by_id = {r['id']: r for r in five['routes']}
    keys = {}
    for name, g in graphs.items():
        k, fl = flavour_key(by_id[g['id']])
        if fl != 1:
            raise SystemExit('d copy of %s has flavour %s' % (name, fl))
        keys[k] = name
    copies = {n: [] for n in graphs}
    for r in five['routes']:
        k, fl = flavour_key(r)
        if k in keys:
            copies[keys[k]].append(dict(flavour_pdg=fl, five_flavour_name=r['name'], native_id=r['id'], weight=r.get('weight')))
    for n, c in copies.items():
        c.sort(key=lambda x: x['flavour_pdg'])
        if [x['flavour_pdg'] for x in c] != [1, 2, 3, 4, 5] or len({x['weight'] for x in c}) != 1:
            raise SystemExit('incomplete five-flavour orbit for ' + n)
        if c[0]['native_id'] != graphs[n]['id']:
            raise SystemExit('d copy id mismatch for ' + n)
    pub = json.load(open(os.path.join(REPO, PUBLIC)))['native_graph_map']['map']
    overlap = sorted(n for n in graphs if n in pub and pub[n]['native_id'] == graphs[n]['id'] and pub[n]['chain'] == [graphs[n]['chain']])
    return dict(
        schema='qqbar-topline-eight-bubble-census/1',
        inputs_sha256={GRAPHS: sha(GRAPHS), FIVE: sha(FIVE), PUBLIC: sha(PUBLIC)},
        five_flavour_decoded_sha256=hashlib.sha256(raw).hexdigest(),
        five_flavour_total_routes=len(five['routes']),
        graphs=dict(sorted(graphs.items())),
        five_flavour_copies=dict(sorted(copies.items())),
        five_flavour_copy_count=sum(len(c) for c in copies.values()),
        published_CF_eight_overlap=dict(directed_ids=overlap, count=len(overlap),
                                        new_directed_ids=sorted(set(graphs) - set(overlap)),
                                        note='all eight directed IDs are already in the published C_F T_F n_l top-line class; '
                                             'this package adds no directed ID, only new colour and longitudinal pieces, scales, measures, orders and an event'),
    )


if __name__ == '__main__':
    out = build()
    s = json.dumps(out, indent=1) + '\n'
    if len(sys.argv) > 1:
        open(sys.argv[1], 'w').write(s)
    else:
        sys.stdout.write(s)
