"""Describe native gg routes: top line from ubar(p3) to v(p4), attachments, loop momenta."""
import json, gzip, sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
NATIVE = os.path.join(HERE, '..', '..', 'gg-factorized-top-current', 'fixtures', 'native-one.json.gz')   # public routes
KIND = {"V_141": "ttH", "V_137": "ttg", "V_74": "qqg", "V_36": "ggg", "V_37": "gggg", "V_35": "ghost"}
EXTN = ('g1', 'g2', 't', 'tbar', 'H')
PN = ('k1', 'k2', 'p1', 'p2', 'p3', 'p4')


def load():
    d = json.load(gzip.open(NATIVE, 'rt'))
    return {r['name']: r for r in d['routes']}, {r['id']: r for r in d['routes']}


def mom(c, s=1):
    out = []
    for ci, n in zip(c, PN):
        ci *= s
        if ci:
            out.append(('+' if ci > 0 else '-') + ('' if abs(ci) == 1 else str(abs(ci))) + n)
    return ''.join(out) or '0'


def topline(r):
    """returns list of items from ubar(p3) end: ('V', vertex, kind, attachments) and ('P', edge, momentum along fermion flow towards ubar? )"""
    E = {e['edge']: e for e in r['edges']}
    ext = dict(zip(EXTN, r['external_vertices']))
    vk = {int(k): KIND[v] for k, v in r['vertices'].items()}
    ferm = [f for f in r['fermions'] if f['pdg'] == 6][0]
    fedges = [e for e in ferm['edges'] if e >= 5]
    inc = {}
    for e in r['edges']:
        inc.setdefault(e['source'], []).append(e['edge'])
        inc.setdefault(e['target'], []).append(e['edge'])
    v = ext['t']
    seq = []
    used = set()
    while True:
        att = [('ext', n) for n, vv in ext.items() if vv == v and n not in ('t', 'tbar')]
        nxt = None
        for e in inc.get(v, []):
            if e in fedges and e not in used:
                nxt = e
            elif e not in fedges:
                ed = E[e]
                loop = bool(ed['coeff'][0] or ed['coeff'][1])
                # momentum flowing INTO the top line at v
                s = 1 if ed['target'] == v else -1
                other = ed['source'] if s == 1 else ed['target']
                att.append(('edge', e, ed['pdg'], 'loop' if loop else 'tree', mom(ed['coeff'], s), other, vk[other]))
        seq.append(('V', v, vk[v], att))
        if nxt is None:
            break
        used.add(nxt)
        ed = E[nxt]
        # fermion flow: from v(p4) end towards ubar(p3); we walk against fermion flow.
        # top momentum along fermion flow (arriving at v from the next vertex):
        # pdg -6 on source->target means top flows target->source.
        if ed['pdg'] == 6:
            # top flows source->target; we are at v; if target==v top arrives at v
            s = 1 if ed['target'] == v else -1
        else:
            s = 1 if ed['source'] == v else -1
        seq.append(('P', nxt, 'loop' if (ed['coeff'][0] or ed['coeff'][1]) else 'tree', mom(ed['coeff'], s)))
        v = ed['source'] if ed['target'] == v else ed['target']
    return seq, ext, vk


def describe(r):
    seq, ext, vk = topline(r)
    lines = ['%s %s weight=%s ext=%s' % (r['name'], r['id'], r['weight'], ext)]
    for it in seq:
        if it[0] == 'V':
            lines.append('  V%d %s %s' % (it[1], it[2], it[3]))
        else:
            lines.append('    | top e%d %s p=%s' % it[1:])
    E = {e['edge']: e for e in r['edges']}
    ferm = [f for f in r['fermions'] if f['pdg'] == 6][0]
    others = [e for e in r['edges'] if e['edge'] >= 5 and e['edge'] not in ferm['edges']]
    for e in others:
        lines.append('  edge%d %d->%d pdg=%d %s(%s) %s' % (e['edge'], e['source'], e['target'], e['pdg'], vk[e['source']] + '-' + vk[e['target']], mom(e['coeff']), e['mass']))
    return '\n'.join(lines)


if __name__ == '__main__':
    N, I = load()
    for n in sys.argv[1:]:
        print(describe(N[n] if n in N else I[n]))
