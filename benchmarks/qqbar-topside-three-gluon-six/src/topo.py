"""Graph structure from the frozen native route records (no hand-typed topology).

For a q qbar (or g g) -> t tbar H two-loop route with one closed light-quark bubble we derive
  seq   : the open top line from the t end to the tbar end, as a list of slot labels
          'H' (Higgs), 'd' (end of the bubble-dressed gluon), 'u' (undressed gluon to the 3g vertex),
          'S' (s-channel gluon from the beam vertex), 'd1'/'d2' (both ends of a dressed gluon on the line)
  kind  : '3g' (dressed gluon from the top line to the s-channel three-gluon vertex) or 'abelian'
plus denominator counts.  Native coefficient vectors are [k1, k2, p1, p2, p3, p4]; external_vertices
are [beam1, beam2, t, tbar, H]; vertex types V_141 ttH, V_137 ttg, V_74 qqg, V_36 ggg.
"""
import gzip, json, collections

LIGHT = {1, 2, 3, 4, 5}


def load_routes(path):
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        d = json.load(f)
    return d['routes']


def is_loop(e):
    return bool(e['coeff'][0] or e['coeff'][1])


def analyse(route):
    try:
        return _analyse(route)
    except (AssertionError, ValueError, KeyError) as exc:
        return dict(name=route['name'], id=route['id'], seq=None, kind='other', weight=route['weight'],
                    reason=repr(exc)[:80])


def _analyse(route):
    E = route['edges']
    V = {int(k): v for k, v in route['vertices'].items()}
    b1, b2, vt, vtb, vH = route['external_vertices']
    adj = collections.defaultdict(list)
    for e in E:
        adj[e['source']].append(e)
        adj[e['target']].append(e)
    other = lambda e, v: e['target'] if e['source'] == v else e['source']
    tops = [e for e in E if abs(e['pdg']) == 6]
    light = [e for e in E if abs(e['pdg']) in LIGHT]
    gl = [e for e in E if e['pdg'] == 21]
    # bubble vertices: light-quark loop (internal light edges; external beam quarks are not listed)
    bub_v = set()
    for e in light:
        bub_v.add(e['source']); bub_v.add(e['target'])
    assert len(light) == 2 and len(bub_v) == 2, 'expect one two-vertex light bubble'
    # walk the top line from the t vertex to the tbar vertex
    seq, verts = [], []
    v, prev = vt, None
    used = set()
    while True:
        verts.append(v)
        nxt = [e for e in adj[v] if abs(e['pdg']) == 6 and e['edge'] not in used]
        if v == vtb and not nxt:
            break
        assert len(nxt) == 1, (route['name'], v)
        used.add(nxt[0]['edge'])
        v = other(nxt[0], v)
    ggg = [v for v, t in V.items() if t == 'V_36' and v not in (b1, b2)]
    if V.get(b1) == 'V_36':     # gg channel: the beam ggg vertex is the external one
        ggg = [v for v in ggg if v != b1]
    labels = []
    for v in verts:
        t = V[v]
        if t == 'V_141':
            labels.append('H'); assert v == vH
            continue
        assert t == 'V_137', t
        g = [e for e in adj[v] if e['pdg'] == 21]
        assert len(g) == 1
        w = other(g[0], v)
        if w in bub_v:
            labels.append('d')
        elif w in ggg:
            labels.append('u')
        elif w == b1:
            labels.append('S')
        else:
            raise ValueError((route['name'], v, w))
    nd = labels.count('d')
    kind = '3g' if ('u' in labels and nd == 1) else ('abelian' if nd == 2 and 'S' in labels else 'other')
    if kind == 'abelian':
        i = [k for k, x in enumerate(labels) if x == 'd']
        labels[i[0]] = 'd1'; labels[i[1]] = 'd2'
    loop_tops = [e for e in tops if is_loop(e)]
    loop_gl = [e for e in gl if is_loop(e)]
    # distinct loop-dependent denominators (the dressed gluon appears twice with the same momentum)
    keys = collections.Counter()
    for e in loop_tops + loop_gl + light:
        c = tuple(e['coeff'])
        neg = tuple(-x for x in c)
        keys[min(c, neg)] += 1
    return dict(name=route['name'], id=route['id'], seq=labels, kind=kind, weight=route['weight'],
                n_loop_tops=len(loop_tops), distinct_denominators=len(keys),
                squared=sum(1 for v in keys.values() if v == 2), powers=route.get('powers'))


def twin_identity(rq, rg):
    """code-level identity of a q qbar route and a g g route: identical internal edges (pdg, ends, momentum,
    mass), identical vertex types except the beam vertex (V_74 -> V_36), identical external vertices."""
    strip = lambda r: sorted((e['edge'], e['pdg'], e['source'], e['target'], tuple(e['coeff']), e['mass'])
                             for e in r['edges'])
    vq = {int(k): v for k, v in rq['vertices'].items()}
    vg = {int(k): v for k, v in rg['vertices'].items()}
    b = rq['external_vertices'][0]
    diff = {k: (vq[k], vg.get(k)) for k in vq if vq[k] != vg.get(k)}
    return dict(edges_identical=strip(rq) == strip(rg),
                external_vertices_identical=rq['external_vertices'] == rg['external_vertices'],
                vertex_differences=diff,
                only_beam_vertex_differs=(set(diff) == {b} and diff[b] == ('V_74', 'V_36')))
