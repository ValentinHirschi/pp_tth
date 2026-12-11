"""Route A graph reader: native route + bubble location -> top-line string of the one-loop host.

The bubble (edges `bubble_edges` of the scoping record) is removed and its two outer edges are merged into one
dressed gluon of momentum k.  The top line is walked from the ubar(pt) end to the v(ptb) end.  Items:
  ('G',)              dressed-gluon vertex on the top line, other end also on the top line (Abelian host)
  ('d',)              dressed-gluon vertex on the top line, other end at a loop gluon vertex (here: gggg)
  ('u',)              undressed loop gluon on the top line (other end at the same loop gluon vertex)
  ('H',)              t t H vertex
  ('e1',) ('e2',)     beam gluon on the top line
  ('A',)              tree s-channel gluon on the top line
  ('T', sigma, r)     loop top propagator with momentum sigma*k + r along the fermion flow (towards ubar)
  ('t', r)            tree top propagator with momentum r along the fermion flow
r are integer 4-tuples over (p1, p2, pt, ptb).  k is the dressed momentum entering the top line at the
right-most dressed vertex (Abelian) or at the 'd' vertex.  For 'u' the entering momentum is sigma_u k + r_u.
"""
import numpy as np
import wp3common as C

VK = {'V_141': 'ttH', 'V_137': 'ttg', 'V_74': 'qqg', 'V_36': 'ggg', 'V_37': 'gggg', 'V_35': 'ghost'}
EXTN = {'gg': ('g1', 'g2', 't', 'tbar', 'H'), 'qq': ('q', 'qbar', 't', 'tbar', 'H')}


def is_loop(c):
    return bool(c[0] or c[1])


def host_string(route, hostrec, channel):
    E = {e['edge']: e for e in route['edges']}
    ext = dict(zip(EXTN[channel], route['external_vertices']))
    vk = {int(k): VK[v] for k, v in route['vertices'].items()}
    bub = set(hostrec['bubble_edges'])
    outer = list(hostrec['outer_edges'])
    bverts = set()
    for b in bub:
        bverts.add(E[b]['source']); bverts.add(E[b]['target'])
    host_end = {}
    for o in outer:
        e = E[o]
        ends = [v for v in (e['source'], e['target']) if v not in bverts]
        assert len(ends) == 1, (route['name'], o)
        host_end[o] = ends[0]
    top = [f for f in route['fermions'] if f['pdg'] == 6]
    assert len(top) == 1
    tedges = set(x for x in top[0]['edges'] if x >= 5)
    inc = {}
    for e in route['edges']:
        if e['edge'] in bub:
            continue
        inc.setdefault(e['source'], []).append(e['edge'])
        inc.setdefault(e['target'], []).append(e['edge'])
    # walk
    v = ext['t']; used = set(); raw = []
    while True:
        # attachments at v
        att = []
        for n, vv in ext.items():
            if vv == v and n not in ('t', 'tbar'):
                att.append(('ext', n))
        for x in inc.get(v, []):
            if x in tedges:
                continue
            e = E[x]
            s = 1 if e['target'] == v else -1          # momentum flowing INTO the line at v
            att.append(('edge', x, np.array(e['coeff']) * s))
        kind = vk[v]
        if kind == 'ttH':
            assert att == [('ext', 'H')], (route['name'], att)
            raw.append(('H',))
        elif kind == 'ttg':
            assert len(att) == 1, (route['name'], att)
            a = att[0]
            if a[0] == 'ext':
                raw.append(({'g1': 'e1', 'g2': 'e2'}[a[1]],))
            else:
                x, cin = a[1], a[2]
                if x in outer:
                    raw.append(('D', x, cin))
                elif is_loop(cin):
                    raw.append(('u', x, cin))
                else:
                    raw.append(('A', x, cin))
        else:
            raise ValueError((route['name'], 'top-line vertex', kind))
        nxt = [x for x in inc.get(v, []) if x in tedges and x not in used]
        if not nxt:
            break
        x = nxt[0]; used.add(x); e = E[x]
        nv = e['source'] if e['target'] == v else e['target']
        flow_src = e['source'] if e['pdg'] == 6 else e['target']
        assert flow_src == nv, (route['name'], x)
        c = np.array(e['coeff']) * (1 if e['pdg'] == 6 else -1)      # along fermion flow, towards ubar
        raw.append(('P', x, c))
        v = nv
    assert v == ext['tbar'], route['name']
    Ds = [i for i, y in enumerate(raw) if y[0] == 'D']
    us = [i for i, y in enumerate(raw) if y[0] == 'u']
    info = {}
    if len(Ds) == 2:
        kind = 'abelian'
        kc = raw[Ds[1]][2]
        assert np.array_equal(raw[Ds[0]][2], -kc), (route['name'], 'dressed momentum not conserved')
    else:
        assert len(Ds) == 1 and len(us) == 1, (route['name'], Ds, us)
        kind = 'loopvertex'
        kc = raw[Ds[0]][2]
        other = [o for o in outer if o != raw[Ds[0]][1]][0]
        gv = host_end[other]
        info['loop_vertex'] = vk[gv]
        info['loop_vertex_ext'] = sorted(n for n, vv in ext.items() if vv == gv)
        info['loop_vertex_edges'] = sorted(x for x in inc[gv])
    kl = kc[:2]
    items = []
    for y in raw:
        if y[0] == 'P':
            c = y[2]
            if is_loop(c):
                sig = 1 if np.array_equal(c[:2], kl) else -1
                assert np.array_equal(c[:2], sig * kl), (route['name'], 'loop top not +-k + r')
                r = c - sig * kc
                items.append(('T', sig, tuple(int(z) for z in r[2:])))
            else:
                items.append(('t', tuple(int(z) for z in c[2:])))
        elif y[0] == 'D':
            items.append(('G',) if kind == 'abelian' else ('d',))
        elif y[0] == 'u':
            c = y[2]
            sig = 1 if np.array_equal(c[:2], kl) else -1
            assert np.array_equal(c[:2], sig * kl), (route['name'], 'undressed gluon not +-k + r')
            r = c - sig * kc
            items.append(('u', sig, tuple(int(z) for z in r[2:])))
        elif y[0] == 'A':
            items.append(('A',))
        else:
            items.append(y)
    info.update(kind=kind, k=tuple(int(z) for z in kc), weight=route['weight'], native_name=route['name'])
    return items, info


def describe(items):
    out = []
    for y in items:
        if y[0] == 'T':
            out.append('T[%+dk%s]' % (y[1], C.__name__ and _m(y[2])))
        elif y[0] == 't':
            out.append('t[%s]' % _m(y[1]))
        elif y[0] == 'u':
            out.append('u[%+dk%s]' % (y[1], _m(y[2])))
        else:
            out.append(y[0])
    return ' '.join(out)


def _m(c):
    s = ''
    for v, n in zip(c, ('p1', 'p2', 'pt', 'ptb')):
        if v:
            s += ('+' if v > 0 else '-') + ('' if abs(v) == 1 else str(abs(v))) + n
    return s or '0'


def load_wp3():
    """all 76 WP3 graphs: plan row + host string"""
    rows = C.plan_rows()
    H = C.hosts()
    out = []
    for i in C.wp3_ids():
        row = rows[i]
        ch = 'gg' if row['cell'].startswith('gg') else 'qq'
        h = H[(row['cell'], i)]
        r = C.routes(ch)[h['route_id']]
        items, info = host_string(r, h, ch)
        out.append(dict(id=i, name=row['name'], cell=row['cell'], channel=ch, bubble=row['bubble'],
                        cross=row['cross_family'], fixed=row['fixed_family'], cls=row['class'],
                        npts=int(row['n_points']), mode=row['mode'], partner=row['partner'],
                        items=items, info=info, host=h))
    return out


if __name__ == '__main__':
    gs = load_wp3()
    for g in sorted(gs, key=lambda g: (g['cross'], g['fixed'], g['bubble'])):
        print(g['cross'], g['fixed'], g['cls'], g['name'], g['info']['native_name'], g['bubble'][:5], g['mode'],
              g['info']['kind'], g['info'].get('loop_vertex', ''), g['info'].get('loop_vertex_ext', ''),
              '|', describe(g['items']), '| k', _m(g['info']['k'][2:]), g['info']['weight'])
