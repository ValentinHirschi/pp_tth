# redacted copy (sha256 of the original: 6e6ebd8b7367134c806c8e502c2a3670229295ea48acadb11a5900a15e378060); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Supplement comparison (prereg/PREREG-SUPP.md + addenda; cwd review root): mine (supp/evidence/graphX/<ev>/<g>-c.json, PS box) vs producer B-sub,
u_producer from out5/cmp/B2.json. Rows at every order <= supplement kmax; 'supp' = order above the parent kmax (the 88 entries), else 'recheck'.
R1 |reviewer-producer| <= max(3u, 3e, 1e-12 G); R2 |reviewer-producer| <= max(u, 3e, 1e-12 G); resolving iff 3e < u. Negative controls N1/N2 per entry.
usage: cmp_s.py -> supp/evidence/cmp-s.json"""
import json, numpy as np
O5 = '<private directory>'; ORD = list(range(-4, 2))
BLK = [f'{mu}|{ref}|{meas}' for mu in ('mt', '1') for ref in ('helicity', 'helicity_ref_top') for meas in ('raw', 'exp')]
KS = json.load(open('supp/evidence/facX/kmax.json')); KP = json.load(open('evidence/facX/kmax.json')); C = json.load(open(O5 + 'cmp/B2.json'))
def arr(d, blk):
    mu, ref, meas = blk.split('|'); return np.array([complex(*x) for x in d[f'{mu}|{ref}'][meas]])
def mine(M, blk): return np.array([complex(*M['blocks'][blk][str(o)]) for o in ORD])
out = {}
for evn in ('archived', '1TeV'):
    B = json.load(open(O5 + f'graphs/B2-B-{evn}-sub.json'))['graphs']
    V = {v: json.load(open(O5 + f'graphs/B2-B-{evn}-{v}.json'))['graphs'] for v in ('subN45', 'L')}
    for key in sorted(k for k in KS if k.startswith(evn + '|')):
        g = key.split('|')[1]; km = KS[key]['kmax']; kp = KP[key]; Cg = C['events'][evn][g]
        M = json.load(open(f'supp/evidence/graphX/{evn}/{g}-c.json')); NC = {n: json.load(open(f'supp/evidence/graphX/{evn}/{g}-{n}.json')) for n in ('N1', 'N2')}
        rows = []; diag = {}
        for blk in BLK:
            b = arr(B[g], blk); u = np.array(Cg['blocks'][blk]['u'], dtype=float); m = mine(M, blk); em = np.array([M['e_mine'][blk][str(o)] for o in ORD])
            G = max(np.max(np.abs(b)), 1e-300); nc = {n: mine(X, blk) for n, X in NC.items()}
            for k, o in enumerate(ORD):
                if o > km: continue
                for comp, f in (('Re', np.real), ('Im', np.imag)):
                    d = abs(f(m[k]) - f(b[k])); T1 = max(3 * u[k], 3 * em[k], 1e-12 * G); T2 = max(u[k], 3 * em[k], 1e-12 * G)
                    r = dict(block=blk, order=o, comp=comp, kind='supp' if o > kp else 'recheck', mine=float(f(m[k])), producer=float(f(b[k])), u=float(u[k]), e=float(em[k]),
                             d_over_G=float(d / G), d_over_u=float(d / u[k]) if u[k] > 0 else None, e3_over_G=float(3 * em[k] / G), u_over_G=float(u[k] / G),
                             d_over_T1=float(d / T1), R1=bool(d <= T1), R2=bool(d <= T2), resolving=bool(3 * em[k] < u[k]))
                    for n, x in nc.items():
                        dn = abs(f(x[k]) - f(b[k])); contrib = abs(f(x[k]) - f(m[k]))
                        r[f'{n}_fails'] = bool(dn > T1); r[f'{n}_biting'] = bool(contrib > 2 * T1)
                    rows.append(r)
            diag[blk] = {v: [float(abs(arr(D[g], blk)[k] - m[k]) / G) if ORD[k] <= km else None for k in range(6)] for v, D in V.items()}
        byo = {}
        for o in ORD:
            rr = [r for r in rows if r['order'] == o]
            if not rr: byo[str(o)] = dict(reachable=False); continue
            byo[str(o)] = dict(reachable=True, kind=rr[0]['kind'], R1=all(r['R1'] for r in rr), R2=all(r['R2'] for r in rr), resolving_entries=sum(r['resolving'] for r in rr), n=len(rr),
                               max_d_over_T1=max(r['d_over_T1'] for r in rr), max_d_over_u=max((r['d_over_u'] or 0) for r in rr), max_d_over_G=max(r['d_over_G'] for r in rr),
                               max_e3_over_G=max(r['e3_over_G'] for r in rr), max_u_over_G=max(r['u_over_G'] for r in rr),
                               N1_biting=sum(r['N1_biting'] for r in rr), N1_biting_and_fails=sum(r['N1_biting'] and r['N1_fails'] for r in rr),
                               N2_biting=sum(r['N2_biting'] for r in rr), N2_biting_and_fails=sum(r['N2_biting'] and r['N2_fails'] for r in rr))
        out[key] = dict(kmax=km, parent_kmax=kp, by_order=byo, rows=rows, diag=diag)
        print(f"{g} {evn:8s} kmax {kp:+d}->{km:+d} " + ' '.join(f"{int(o):+d}:{'-' if not v['reachable'] else (v['kind'][0] + ('ok' if v['R1'] and v['R2'] else ('R2x' if v['R1'] else 'R1x')) + '(%.1e,res%d/%d,3e/G %.0e,N1 %d/%d)' % (v['max_d_over_T1'], v['resolving_entries'], v['n'], v['max_e3_over_G'], v['N1_biting_and_fails'], v['N1_biting']))}" for o, v in byo.items()))
json.dump(out, open('supp/evidence/cmp-s.json', 'w'), indent=1)
