"""Combine factors per graph/event (PREREG): engine factors (evidence/fac3, settings c/n/l) and, for [gttg] boxes, the library
route: c -> LT, n -> LN, l -> LT x (1 + 1e-10) (so e_mine >= max(|LT - LN|, 1e-10 |LT|)); box orders eps^1..eps^3 set to 0 and
the graph orders they would reach recorded as unreachable (kmax). Also writes negative-control factor sets (box x -1, box conj).
usage: mkfacx.py -> evidence/facX/<event>/<graph>-<s>.npz, evidence/facX/kmax.json"""
import json, os, numpy as np
P = json.load(open('evidence/parse-b2.json')); kmax = {}
for key in P:
    evn, g = key.split('|'); os.makedirs(f'evidence/facX/{evn}', exist_ok=True)
    M = json.load(open(f'evidence/fac3/{evn}/{g}-c.json')); lib = np.load(f'evidence/lib/{evn}/{g}.npz')
    E = {s: np.load(f'evidence/fac3/{evn}/{g}-{s}.npz') for s in 'cnl'}
    box = [i for i in range(2) if 'library' in M[i]['kind']]
    lead = {}
    for i in range(2):
        a = E['c'][f'f{i}'] if i not in box else np.concatenate([lib[f'f{i}_LT'], np.zeros((3,) + lib[f'f{i}_LT'].shape[1:])])
        sc = np.nanmax(np.abs(a)); lead[i] = next(k for k in range(6) if np.nanmax(np.abs(a[k])) > 1e-12 * sc) - 2
    if box:
        b = box[0]; p = 1 - b; kmax[key] = 0 + lead[p]
    else:
        kmax[key] = 1
    for s in 'cnl':
        F = {}
        for i in range(2):
            if i in box:
                src = {'c': lib[f'f{i}_LT'], 'n': lib[f'f{i}_LN'], 'l': lib[f'f{i}_LT'] * (1 + 1e-10)}[s]
                F[f'f{i}'] = np.concatenate([src, np.zeros((3,) + src.shape[1:], dtype=complex)])
            else:
                F[f'f{i}'] = E[s][f'f{i}']
        np.savez(f'evidence/facX/{evn}/{g}-{s}.npz', **F)
        if s == 'c':
            bi = box[0] if box else [i for i in range(2) if M[i]['n_prop'] == 4][0]
            N1 = dict(F); N1[f'f{bi}'] = -F[f'f{bi}']; np.savez(f'evidence/facX/{evn}/{g}-N1.npz', **N1)
            N2 = dict(F); N2[f'f{bi}'] = np.conj(F[f'f{bi}']); np.savez(f'evidence/facX/{evn}/{g}-N2.npz', **N2)
    print(key, 'box', box, 'lead', lead, 'kmax', kmax[key])
json.dump(kmax, open('evidence/facX/kmax.json', 'w'), indent=1)
