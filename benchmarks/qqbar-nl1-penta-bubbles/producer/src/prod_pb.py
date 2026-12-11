"""Penta-bubble production driver (released cross-line kernel, unchanged; builder amp_pb.py; driver run_pb.py).
Pre-registered grid rule (PREREGISTRATION-pentabubbles.md):
  pass 1: every sector at n = N1 and N2 (isotropic, 'q' map, lambda LAM);
  scale = max_eps |sum_s I_s(N2)|; a sector is *hot* if max_eps |I_s(N2) - I_s(N1)| > THR * scale;
  pass 2: the HOTMAX hot sectors with the largest difference also at N3 and N4 (other hot sectors keep N1/N2).
  central I_s = value at the highest n computed; allowance a_s = 3 |I_s(top) - I_s(next)| (per eps point).
Laurent coefficients (K points on |eps| = RHO) of pref x b'(eps) x I (metric) or pref x I (int); the allowance of
each coefficient is sum_s 3 |L_k(pref b' (I_s(top) - I_s(next)))|, separately for Re and Im.
Usage: python -B prod_pb.py GRAPH EVENT PART TAG [N1 N2 N3 N4 THR HOTMAX K RHO LAM]
Writes runs/PBP/<GRAPH>_<EVENT>_<PART>_<TAG>.json (O_EXCL); colour stripped, raw measure, mu^2 = 1."""
import json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import run_pb as R          # applies the driver-side node dispatch; kernel files unchanged
import amp_pb as A
import secdec as SD

DEFAULTS = dict(N1=32, N2=40, N3=48, N4=56, THR=1e-4, HOTMAX=6, K=24, RHO=0.1, LAM=5.0)


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def main(g, ev, part, tag, N1, N2, N3, N4, THR, HOTMAX, K, RHO, LAM):
    assert part in ('metric', 'int')
    t0, c0 = time.time(), time.process_time()
    eps = SD.circle(K, RHO)
    b, P, m = R.setup(g, ev, part)
    S = b['S']
    fac = b['pref'] * (np.array([A.bprime(e) for e in eps]) if part == 'metric' else np.ones(len(eps)))
    allsec = list(S.sectors)
    vals = [dict() for _ in allsec]
    diags = [dict() for _ in allsec]

    ck = os.path.join(WD, 'runs', 'PBP', 'ckpt', '%s_%s_%s_%s.jsonl' % (g, ev, part, tag))   # per-sector checkpoint (resume only)
    os.makedirs(os.path.dirname(ck), exist_ok=True)
    done = {}
    if os.path.exists(ck):
        for line in open(ck):
            try:
                r = json.loads(line)
            except ValueError:          # a line cut by a kill
                continue
            if r['K'] == K and r['RHO'] == RHO and r['LAM'] == LAM and r['nsec'] == len(allsec):
                done[(r['k'], r['n'])] = (np.array([complex(*x) for x in r['I']]), r['diag'])

    def run(k, n):
        if (k, n) in done:
            vals[k][n], diags[k][n] = done[(k, n)]
            diags[k][n] = dict(diags[k][n], from_checkpoint=True)
            return
        S.sectors = [allsec[k]]
        try:
            I, d = S.integrate(np.asarray(eps), npts=n, lam=LAM, pmap='q', return_diag=True)
        finally:
            S.sectors = allsec
        vals[k][n] = I
        diags[k][n] = dict(min_absF=float(d['min_absF']), max_ImF_over_absF=float(d['max_ImF_over_absF']), cpu_cum=time.process_time() - c0)
        with open(ck, 'a') as f:
            f.write(json.dumps(dict(k=k, n=n, K=K, RHO=RHO, LAM=LAM, nsec=len(allsec), I=[cplx(x) for x in I], diag=diags[k][n])) + '\n')

    for k in range(len(allsec)):
        run(k, N1); run(k, N2)
    tot2 = sum(v[N2] for v in vals)
    scale = float(np.max(np.abs(tot2)))
    dif = {k: float(np.max(np.abs(vals[k][N2] - vals[k][N1]))) for k in range(len(allsec))}
    hot = sorted([k for k in dif if dif[k] > THR * scale], key=lambda k: -dif[k])[:HOTMAX]
    for k in hot:
        run(k, N3); run(k, N4)
    cen, dlt = [], []
    for k in range(len(allsec)):
        ns = sorted(vals[k])
        cen.append(vals[k][ns[-1]]); dlt.append(vals[k][ns[-1]] - vals[k][ns[-2]])
    Ic = sum(cen)
    v = fac * Ic
    L = SD.laurent(eps, v, -4, 2)
    al = {kk: [0.0, 0.0] for kk in L}
    for d in dlt:
        Ld = SD.laurent(eps, fac * d, -4, 2)
        for kk, x in Ld.items():
            al[kk][0] += 3 * abs(x.real); al[kk][1] += 3 * abs(x.imag)
    variants = {}
    for n in (N1, N2):
        variants['iso_n%d' % n] = {str(kk): cplx(x) for kk, x in SD.laurent(eps, fac * sum(vv[n] for vv in vals), -4, 2).items()}
    out = dict(graph=g, event=ev, part=part, rule=dict(N1=N1, N2=N2, N3=N3, N4=N4, THR=THR, HOTMAX=HOTMAX, K=K, RHO=RHO, LAM=LAM, pmap='q'),
               m_t=m, props=[dict(label=p['label'], q=list(map(float, p['q'])), m=p['m'], nu=list(p['nu'])) for p in b['props']],
               pref=cplx(b['pref']), sectors=len(allsec), hot=hot, pass1_rel_diff={str(k): x / scale for k, x in dif.items()}, scale=scale, nearest_singular_eps=S.singular_eps(),
               per_sector=[dict(index=k, l=int(allsec[k]['l']), T=np.asarray(allsec[k]['T']).tolist(), diag={str(n): dd for n, dd in diags[k].items()},
                                values={str(n): [cplx(x) for x in vals[k][n]] for n in sorted(vals[k])}) for k in range(len(allsec))],
               eps=[cplx(e) for e in eps], values=[cplx(x) for x in v],
               laurent={str(kk): cplx(x) for kk, x in L.items()}, allowance={str(kk): x for kk, x in al.items()},
               variants=variants, wall_s=time.time() - t0, cpu_s=time.process_time() - c0)
    d = os.path.join(WD, 'runs', 'PBP')
    os.makedirs(d, exist_ok=True)
    fn = os.path.join(d, '%s_%s_%s_%s.json' % (g, ev, part, tag))
    with open(fn, 'x') as f:
        json.dump(out, f, indent=1)
    print(os.path.basename(fn), 'cpu %.1f' % out['cpu_s'], 'hot', hot,
          {kk: '%.9e%+.9ej +- (%.1e,%.1e)' % (x[0], x[1], *out['allowance'][kk]) for kk, x in out['laurent'].items()}, flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    p = dict(DEFAULTS)
    if len(a) > 4:
        for key, x in zip(['N1', 'N2', 'N3', 'N4', 'THR', 'HOTMAX', 'K', 'RHO', 'LAM'], a[4:]):
            p[key] = int(x) if key in ('N1', 'N2', 'N3', 'N4', 'HOTMAX', 'K') else float(x)
    main(a[0], a[1], a[2], a[3], **p)
