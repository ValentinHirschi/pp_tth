"""Supplement factor sets per [gttg] graph-event (cwd review root): partner = parent engine factor (evidence/fac3, c/n/l), box = PS route
(supp/evidence/ps/main, orders eps^-2..eps^3, orders above the package's reach are 0 and tracked by kmax). Settings: c (central), n, l (partner alt),
f (box x (1 + 1e-10)), p0..p15 (box + ensemble delta_k), N1 (box x -1), N2 (box conjugated). usage: mkfacx_s.py -> supp/evidence/facX/..., kmax.json"""
import json, os, glob, numpy as np
KM = {}
for p in sorted(glob.glob('supp/evidence/ps/lo/*/*.json')):
    M = json.load(open(p)); evn, g = M['event'], M['graph']; b = M['box_index']; q = 1 - b
    PS = np.load(p[:-5] + '.npz'); box = PS['box']; dl = PS['box_delta']
    E = {s: np.load(f'evidence/fac3/{evn}/{g}-{s}.npz') for s in 'cnl'}
    part = E['c'][f'f{q}']; sc = np.max(np.abs(part)); plead = next(k for k in range(6) if np.max(np.abs(part[k])) > 1e-12 * sc) - 2
    boxmax = 3 if M['pattern'] == 'A' else 2
    KM[f'{evn}|{g}'] = dict(kmax=min(1, boxmax + plead), partner_lead=plead, box_max_order=boxmax, pattern=M['pattern'])
    od = f'supp/evidence/facX/{evn}'; os.makedirs(od, exist_ok=True)
    def save(tag, bx, ps='c'):
        F = {f'f{b}': bx, f'f{q}': E[ps][f'f{q}']}; np.savez(f'{od}/{g}-{tag}.npz', **F)
    save('c', box); save('n', box, 'n'); save('l', box, 'l'); save('f', box * (1 + 1e-10))
    for k in range(dl.shape[0]): save(f'p{k}', box + dl[k])
    save('N1', -box); save('N2', np.conj(box))
    print(evn, g, KM[f'{evn}|{g}'])
json.dump(KM, open('supp/evidence/facX/kmax.json', 'w'), indent=1)
