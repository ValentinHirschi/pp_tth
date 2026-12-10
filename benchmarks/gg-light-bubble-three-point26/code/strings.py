"""Native gg route -> top-line string (from ubar(p3) to v(p4)) for graphs whose light bubble dresses a
gluon with both ends on the open top line (Abelian top-line graphs), plus helpers for the
four-gluon-vertex graphs.  Momenta are coefficient 6-vectors on (k1, k2, p1, p2, p3, p4).

Output items (left to right):
  ('G',)            dressed-gluon vertex (gamma^mu, mu contracted with the other 'G')
  ('T', rcoef)      loop top propagator, momentum r + k (k: dressed-gluon momentum, see below)
  ('t', qcoef)      tree top propagator, momentum q
  ('H',)            t t H vertex
  ('e1',) ('e2',)   beam gluon attached to the top line (eps-slash)
  ('A',)            s-channel gluon (open 4-dim index), the other end a tree g g g vertex with both beams
Top momenta are along the fermion flow (towards ubar(p3)).  k enters the line at the right (v-side)
dressed vertex and leaves at the left one, so every top between the two dressed vertices carries r + k."""
import numpy as np
import routes_describe as rd

LIGHT = {1, 2, 3, 4, 5}


def is_loop(c):
    return bool(c[0] or c[1])


def walk(r):
    """vertices and top edges from the ubar(p3) end; returns list of (vertex, top-edge-to-next or None) and
    the momentum (coefficients) of each top edge along fermion flow (towards ubar)."""
    E = {e['edge']: e for e in r['edges']}
    ext = dict(zip(rd.EXTN, r['external_vertices']))
    ferm = [f for f in r['fermions'] if f['pdg'] == 6][0]
    fedges = set(e for e in ferm['edges'] if e >= 5)
    inc = {}
    for e in r['edges']:
        inc.setdefault(e['source'], []).append(e['edge'])
        inc.setdefault(e['target'], []).append(e['edge'])
    v = ext['t']; used = set(); out = []
    while True:
        nxt = [e for e in inc[v] if e in fedges and e not in used]
        if not nxt:
            out.append((v, None, None))
            break
        e = nxt[0]; used.add(e); ed = E[e]
        nv = ed['source'] if ed['target'] == v else ed['target']
        # fermion (top) flow goes nv -> v (towards ubar).  edge momentum source->target = coeff;
        # pdg +6: top flows source->target ; pdg -6: top flows target->source.
        flow_src = ed['source'] if ed['pdg'] == 6 else ed['target']
        assert flow_src == nv, (r['name'], e)
        c = np.array(ed['coeff']) * (1 if ed['pdg'] == 6 else -1)
        out.append((v, e, c))
        v = nv
    assert v == ext['tbar'], r['name']
    return out, ext, E


def attachments(r, v, E, ext, fedges):
    vk = rd.KIND[r['vertices'][str(v)]]
    att = [('ext', n) for n, vv in ext.items() if vv == v and n not in ('t', 'tbar')]
    for e in r['edges']:
        if e['edge'] < 5 or e['edge'] in fedges:
            continue
        if v in (e['source'], e['target']):
            att.append(('edge', e['edge']))
    return vk, att


def topline_string(r):
    """Abelian top-line graphs only.  Returns dict(items, tops, k_gluon_edge, info)."""
    seq, ext, E = walk(r)
    ferm = [f for f in r['fermions'] if f['pdg'] == 6][0]
    fedges = set(e for e in ferm['edges'] if e >= 5)
    raw = []
    for v, e, c in seq:
        vk, att = attachments(r, v, E, ext, fedges)
        if vk == 'ttH':
            assert att == [('ext', 'H')], (r['name'], att)
            raw.append(('H',))
        elif vk == 'ttg':
            assert len(att) == 1, (r['name'], att)
            a = att[0]
            if a[0] == 'ext':
                raw.append(({'g1': 'e1', 'g2': 'e2'}[a[1]],))
            else:
                g = E[a[1]]
                other = g['target'] if g['source'] == v else g['source']
                ok = rd.KIND[r['vertices'][str(other)]]
                if is_loop(g['coeff']):
                    assert ok == 'qqg', (r['name'], 'loop gluon not to the light bubble')
                    # momentum entering the line at v
                    s = 1 if g['target'] == v else -1
                    raw.append(('G', a[1], np.array(g['coeff']) * s))
                else:
                    assert ok == 'ggg' and ext['g1'] == other and ext['g2'] == other, (r['name'], 'tree gluon not s-channel')
                    raw.append(('A',))
        else:
            raise ValueError((r['name'], vk))
        if e is not None:
            raw.append(('P', e, c))
    gpos = [i for i, x in enumerate(raw) if x[0] == 'G']
    assert len(gpos) == 2, r['name']
    iL, iR = gpos
    kin_R = raw[iR][2]          # momentum entering the line at the right dressed vertex
    kin_L = raw[iL][2]
    assert np.array_equal(kin_R, -kin_L), (r['name'], 'dressed gluon momentum not conserved through the bubble')
    k = kin_R                   # k := momentum entering at the right vertex (coefficients incl. loop part)
    items = []
    for i, x in enumerate(raw):
        if x[0] == 'P':
            c = x[2]
            if iL < i < iR:
                rc = c - k
                assert not is_loop(rc), (r['name'], 'loop top not of the form r + k')
                items.append(('T', tuple(int(z) for z in rc)))
            else:
                assert not is_loop(c), (r['name'], 'tree top carries loop momentum')
                items.append(('t', tuple(int(z) for z in c)))
        elif x[0] == 'G':
            items.append(('G',))
        else:
            items.append(x)
    return dict(items=items, k=tuple(int(z) for z in k), weight=r['weight'], name=r['name'], id=r['id'])


def vec(coef, P):
    """coefficients (k1,k2,p1..p4) without loop part -> 4-vector, P = [p1,p2,p3,p4,pH]"""
    assert not is_loop(coef)
    return sum(c * np.asarray(P[i], float) for c, i in zip(coef[2:], range(4)))


def check_conservation(s, P):
    """momentum along the line: starting from -p4 at the v end, each vertex adds the absorbed momentum;
    check that the tree/loop propagator momenta are consistent and end at p3."""
    p1, p2, p3, p4, pH = [np.asarray(x, float) for x in P]
    absorbed = {'e1': p1, 'e2': p2, 'H': -pH, 'A': p1 + p2}
    # walk from right to left
    cur = -p4; kpart = 0
    items = s['items']
    worst = 0.0
    for x in reversed(items):
        if x[0] in ('T', 't'):
            q = vec(x[1], P)
            worst = max(worst, float(np.max(np.abs(q - cur))))
        elif x[0] == 'G':
            pass   # loop momentum k enters at the right G and leaves at the left G: r unchanged
        else:
            cur = cur + absorbed[x[0]]
    worst = max(worst, float(np.max(np.abs(cur - p3))))
    return worst
