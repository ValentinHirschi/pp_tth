# redacted copy (sha256 of the original: 9e44cb6594aa9aae113bf2c29b72ef6356d4be24161826c43680c1fe56baad29); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Pre-registered B2 comparison (prereg/PREREG.md): mine (evidence/graphX/<ev>/<g>-c.json) vs producer B2 central (out5/graphs/B2-B-<ev>-sub.json),
u_producer = producer's per-entry u (out5/cmp/B2.json). R1: |reviewer-producer| <= max(3u, 3e, 1e-12 G); R2: |reviewer-producer| <= max(u, 3e, 1e-12 G); reachable orders <= kmax only.
Sign: leading ratio; negative controls N1 (box x -1), N2 (box conj) at the leading order. Diagnostics: subN45, L, own, ownls minus mine over G.
usage: cmp_b2.py -> evidence/cmp-b2.json"""
import json, os, numpy as np
O5 = '<private directory>'
ORD = list(range(-4, 2)); KM = json.load(open('evidence/facX/kmax.json')); P = json.load(open('evidence/parse-b2.json'))
BLK = [f'{mu}|{ref}|{meas}' for mu in ('mt', '1') for ref in ('helicity', 'helicity_ref_top') for meas in ('raw', 'exp')]
C = json.load(open(O5 + 'cmp/B2.json'))
def arr(d, blk):
    mu, ref, meas = blk.split('|'); return np.array([complex(*x) for x in d[f'{mu}|{ref}'][meas]])
def mine(M, blk): return np.array([complex(*M['blocks'][blk][str(o)]) for o in ORD])
out = {'per_graph': {}, 'diag': {}, 'controls': {}}
for evn in ('archived', '1TeV'):
    B = json.load(open(O5 + f'graphs/B2-B-{evn}-sub.json'))['graphs']
    V = {}
    for v, f in (('subN45', f'B2-B-{evn}-subN45'), ('L', f'B2-B-{evn}-L'), ('own', f'B2-own-partial-{evn}'), ('ownls', f'B2-ownls-partial-{evn}')):
        if os.path.exists(O5 + f'graphs/{f}.json'): V[v] = json.load(open(O5 + f'graphs/{f}.json'))['graphs']
    for g in sorted(C['events'][evn]):
        key = f'{evn}|{g}'; km = KM[key]; Cg = C['events'][evn][g]
        M = json.load(open(f'evidence/graphX/{evn}/{g}-c.json'))
        NC = {n: json.load(open(f'evidence/graphX/{evn}/{g}-{n}.json')) for n in ('N1', 'N2')}
        rows = []; lead = {}; diag = {}; ctl = {}
        for blk in BLK:
            b = arr(B[g], blk); val = np.array([complex(*x) for x in Cg['blocks'][blk]['value']]); u = np.array(Cg['blocks'][blk]['u'], dtype=float)
            m = mine(M, blk); em = np.array([M['e_mine'][blk][str(o)] for o in ORD]); G = max(np.max(np.abs(b)), 1e-300)
            for k, o in enumerate(ORD):
                if o > km: continue
                for comp, f in (('Re', np.real), ('Im', np.imag)):
                    d = abs(f(m[k]) - f(b[k])); T1 = max(3 * u[k], 3 * em[k], 1e-12 * G); T2 = max(u[k], 3 * em[k], 1e-12 * G)
                    rows.append(dict(block=blk, order=o, comp=comp, mine=float(f(m[k])), producer=float(f(b[k])), u=float(u[k]), e=float(em[k]),
                                     d_over_G=float(d / G), d_over_u=float(d / u[k]) if u[k] > 0 else None, d_over_T1=float(d / T1), d_over_T2=float(d / T2), R1=bool(d <= T1), R2=bool(d <= T2)))
            k0 = next(k for k in range(6) if abs(b[k]) > 1e-9 * G); r = m[k0] / b[k0]
            lead[blk] = dict(order=ORD[k0], ratio=[r.real, r.imag], sign_ok=bool(abs(r - 1) < 1e-6))
            T0 = max(3 * u[k0], 3 * em[k0], 1e-12 * G); cc = {}
            for n, Mn in NC.items():
                x = mine(Mn, blk)[k0]; cc[n] = dict(d_over_T=float(max(abs(x.real - b[k0].real), abs(x.imag - b[k0].imag)) / T0), fails=bool(max(abs(x.real - b[k0].real), abs(x.imag - b[k0].imag)) > T0))
            cc['lead_im_over_abs'] = float(abs(b[k0].imag) / abs(b[k0])); ctl[blk] = cc
            dg = {'value_minus_Bsub_over_G': float(np.max(np.abs(val - b)) / G)}
            for v, D in V.items():
                if g in D: x = arr(D[g], blk); dg[f'{v}_minus_mine_over_G'] = [float(abs(x[k] - m[k]) / G) if ORD[k] <= km else None for k in range(6)]
            diag[blk] = dg
        byo = {}
        for o in ORD:
            rr = [r for r in rows if r['order'] == o]
            byo[str(o)] = dict(reachable=o <= km, R1=all(r['R1'] for r in rr) if rr else None, R2=all(r['R2'] for r in rr) if rr else None,
                               max_d_over_T1=max((r['d_over_T1'] for r in rr), default=None), max_d_over_u=max((r['d_over_u'] or 0 for r in rr), default=None),
                               max_d_over_G=max((r['d_over_G'] for r in rr), default=None), max_e_over_G=max((r['e'] / max(abs(r['producer']), 1e-300) * 0 + r['e'] for r in rr), default=None),
                               max_u=max((r['u'] for r in rr), default=None))
        out['per_graph'][key] = dict(labels=P[key]['labels'], kmax=km, by_order=byo, leading=lead, sign_ok=all(x['sign_ok'] for x in lead.values()), rows=rows)
        out['controls'][key] = ctl; out['diag'][key] = diag
        print(f"{g} {evn:8s} {'+'.join(P[key]['labels'])} kmax={km:+d} " + ' '.join(f"{o:+d}:{'-' if not byo[str(o)]['reachable'] else ('ok' if byo[str(o)]['R1'] and byo[str(o)]['R2'] else ('R2x' if byo[str(o)]['R1'] else 'R1x'))}({(byo[str(o)]['max_d_over_T1'] or 0):.1e})" for o in ORD)
              + f" sign={'ok' if out['per_graph'][key]['sign_ok'] else 'FLIP?'} N1={all(c['N1']['fails'] for c in ctl.values())} N2={all(c['N2']['fails'] for c in ctl.values())}")
json.dump(out, open('evidence/cmp-b2.json', 'w'), indent=1)
