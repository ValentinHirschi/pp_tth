# redacted copy (sha256 of the original: a1c825e7a690317c9f06c56a2e56fb007ed25ebcf0dabf92a7b2d862784061f0); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Supplement copy of src/assemble_b2.py (cwd review root; reads supp/evidence/facX, writes supp/evidence/graphX). B2 copy of assemble_o3.py: reads evidence/facX, writes supp/evidence/graphX/<ev>/<g>-<central>.json. Assemble graph values from stored factors: f_G per eps order (mu = m_t raw, GeV^-2), both references,
then the four blocks per reference. usage: assemble.py <event> <graph> <central> [alt ...]
writes evidence/graph3/<event>/<graph>.json with value and e_mine per block/order."""
import sys, os, json, itertools, numpy as np, mpmath as mp; sys.path.insert(0, 'src')
from gg import *
mp.mp.dps = 30
EG = float(mp.euler)
ORD = list(range(-2, 4))

def assemble_LG(g, ev, F):
    """F: list of two arrays [5 orders, open combos, 4, 4] in factor order along the line.
    returns dict (o0, o1) -> L_G[4, 4, 4, 4] (g1 index, g2 index, Dirac)"""
    fs = g.factors(); I = np.eye(4, dtype=complex); G = gammas(4); gm = metric(4)
    facs = [Factor(g, f, ev) for f in fs]
    # tree gluon edges and their propagator weights
    tree_gl = [e for e in g.E if g.E[e]['pdg'] == 21 and e not in g.loopof]
    labels = ['g1', 'g2'] + tree_gl
    def mom_in(e, v):
        if e == 'g1': return ev.p[0]
        if e == 'g2': return ev.p[1]
        r4, _ = g.mom(e, ev); return r4 if g.E[e]['target'] == v else -r4
    # offline tree ggg vertices (not in any loop)
    loopverts = set()
    for fc in facs: loopverts |= set(fc.vs) | set(fc.offline)
    off_tree = [v for v in g.kind if v not in g.line_v and v not in loopverts]
    assert all(g.kind[v] == 'ggg' for v in off_tree)
    pos_fac = {fc_i: (fs[fc_i]['i0'], fs[fc_i]['i1']) for fc_i in range(2)}
    out = {}
    for vals in itertools.product(range(4), repeat=len(labels)):
        lab = dict(zip(labels, vals))
        w = 1.0 + 0j
        for e in tree_gl:
            r4, _ = g.mom(e, ev); w *= -1j * gm[lab[e], lab[e]] / mdot(r4, r4)
        for v in off_tree:
            legs = g.glu[v]; w *= V3([lab[a] for a in legs], [mom_in(a, v) for a in legs], gm)
        if w == 0: continue
        # open combo index of each factor
        oc = []
        for fc in facs:
            idx = 0
            for (v, a) in fc.open: idx = idx * 4 + lab[a]
            oc.append(idx)
        # tree segments: product of tree vertices/propagators between/around factors
        segs = []; cur = I.copy(); j = 0; n = len(g.line_v) - 1
        while j <= n:
            fi = [i for i in range(2) if pos_fac[i][0] == j]
            if fi:
                segs.append(cur); cur = I.copy(); j = pos_fac[fi[0]][1]
            else:
                v = g.line_v[j]; kd = g.kind[v]
                if kd == 'ttH': cur = cur  at  (-1j * I)
                elif kd == 'ttg': cur = cur  at  (1j * G[lab[g.glu[v][0]]])
                else: raise ValueError(kd)
            if j < n:
                e = g.line_e[j]; r4, _ = g.mom(e, ev); vt = g.line_v[j]
                pf = r4 if g.E[e]['target'] == vt else -r4
                cur = cur  at  (1j * (slash(pf, 4) + I) / (mdot(pf, pf) - 1))
            j += 1
        segs.append(cur)
        assert len(segs) == 3
        for o0 in range(6):
            A = segs[0]  at  F[0][o0, oc[0]]  at  segs[1]
            for o1 in range(6):
                M = w * (A  at  F[1][o1, oc[1]]  at  segs[2])
                key = (o0, o1)
                if key not in out: out[key] = np.zeros((4, 4, 4, 4), dtype=complex)
                out[key][lab['g1'], lab['g2']] += M
    return out

def graph_series(g, ev, F, born, colG):
    LG = assemble_LG(g, ev, F)
    res = {}
    for ref in ('helicity', 'helicity_ref_top'):
        s = {o: 0j for o in range(-4, 7)}
        for (o0, o1), L in LG.items():
            val = 0j
            for Cb, Lb, _ in born:
                c = np.sum(Cb.conj() * colG)
                if c != 0: val += c * kin_overlap(ev, Lb, L, ref)
            s[ORD[o0] + ORD[o1]] += val
        res[ref] = {o: g.weight * LOOP ** 2 * v / ev.mt ** 2 for o, v in s.items()}
    return res

def laurent(fn, omin, omax, r=0.2, N=96):
    pts = [r * mp.expj(2 * mp.pi * k / N) for k in range(N)]; vals = [fn(z) for z in pts]
    return {o: complex(sum(v * mp.expj(-2 * mp.pi * k * o / N) for k, v in enumerate(vals)) / N / r ** o) for o in range(omin, omax + 1)}

def blocks(series, ev):
    """series at mu = m_t raw (dict order -> complex) -> 4 blocks x raw/exp, orders -4..1"""
    Lm = np.log(ev.mt ** 2)
    sh = laurent(lambda e: mp.exp(-2 * e * Lm), 0, 6); ex = laurent(lambda e: mp.exp(2 * EG * e), 0, 6)
    def mul(a, b): return {o: sum(a[k] * b.get(o - k, 0) for k in a if k <= o) for o in range(-4, 2)}
    raw_mt = {o: series[o] for o in range(-4, 2)}
    raw_1 = mul(raw_mt, sh)
    return {'mt|raw': raw_mt, '1|raw': raw_1, 'mt|exp': mul(raw_mt, ex), '1|exp': mul(raw_1, ex)}

if __name__ == '__main__':
    evn, gname = sys.argv[1], sys.argv[2]; settings = sys.argv[3:]
    ev = Event(evn); g = Graph(gname); born = born_diagrams(ev); colG = colour_tensor(g)
    load = lambda s: [np.load(f'supp/evidence/facX/{evn}/{gname}-{s}.npz')[f'f{i}'] for i in range(2)]
    Fc = load(settings[0]); cen = graph_series(g, ev, Fc, born, colG)
    alts = []
    for s in settings[1:]:
        Fa = load(s)
        for i in range(2):
            F = list(Fc); F[i] = Fa[i]; alts.append((s, i, graph_series(g, ev, F, born, colG)))
    out = {'graph': gname, 'event': evn, 'settings': settings, 'weight': g.weight, 'blocks': {}, 'e_mine': {}}
    for ref in cen:
        bc = blocks(cen[ref], ev)
        ba = [(s, i, blocks(a[ref], ev)) for s, i, a in alts]
        for b in bc:
            mu, meas = b.split('|'); key = f'{mu}|{ref}|{meas}'
            out['blocks'][key] = {str(o): [bc[b][o].real, bc[b][o].imag] for o in range(-4, 2)}
            e = {}
            for o in range(-4, 2):
                tot = 0.0
                for i in range(2):
                    tot += max([abs(x[b][o] - bc[b][o]) for s, ii, x in ba if ii == i] or [0.0])
                e[str(o)] = tot
            out['e_mine'][key] = e
    os.makedirs(f'supp/evidence/graphX/{evn}', exist_ok=True)
    json.dump(out, open(f'supp/evidence/graphX/{evn}/{gname}-{settings[0]}.json', 'w'), indent=1)
    print(gname, evn, 'mt|helicity|raw', {o: '%.6e%+.6ej' % tuple(out['blocks']['mt|helicity|raw'][str(o)]) for o in range(-4, 2)})
