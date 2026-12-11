"""Reviewer driver v2 (t-space deformation + Cheng-Wu weights): Q = 2 sum_spins B* M_graph (colour stripped),
raw mu^2 = 1, per part, archived500.
usage: run2.py GRAPH PART N R OUTJSON [nproc]
env: PB_LAM0 (initial lambda, default 4), PB_KSEARCH (number of random Cheng-Wu weight candidates, default 0),
     PB_KPILOT_N (pilot lattice size, default 1009), PB_SEED, PB_KAPPA (json list of lists, fixes the weights)
"""
import json
import multiprocessing as mpc
import os
import sys
import time

os.environ['OPENBLAS_NUM_THREADS'] = '1'  # explicit: 8 single-threaded worker processes on 8 cores
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
import model as Mo  # noqa: E402
import secdec as SD  # noqa: E402
import qmc as Q  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EV = os.path.join(HERE, 'out', 'archived-point.copy.json')
RT = os.path.join(HERE, 'out', 'qqbar-native-one.copy.json.gz')
ORDS = list(range(SD.ORD_MIN, SD.ORD_MAX + 1))
LAM0 = float(os.environ.get('PB_LAM0', '4.0'))
SEED = int(os.environ.get('PB_SEED', '12345'))

G = {}
_CACHE = {}


def setup(gname, part):
    P, mt, mh = Mo.load_event(EV)
    s = Mo.mdot(P[0] + P[1], P[0] + P[1])
    g = Mo.Graph(Mo.load_routes(RT, [gname])[gname])
    terms = Mo.build_terms(g, part)
    raw = []
    info = []
    for T in terms:
        props, const, r, poly, diag = Mo.term_numerator(g, T, P, mt)
        raw.append((props, T.cpow, poly, r, const))
        I = SD.Integral(props, T.cpow, poly, r, s, eps_power=(part != 'int'))
        info.append(dict(label=T.label, nprops=len(props), kinds=[p['kind'] for p in props], rank=r, const=[const.real, const.imag],
                         D4_coef_rel=diag, scaleless=I.scaleless, nsec=0 if I.scaleless else len(I.secs),
                         snaps=[(a, b, float(c), d) for a, b, c, d in I.snaps] if not I.scaleless else []))
    return dict(g=g, P=P, mt=mt, s=s, raw=raw, info=info, part=part)


def get_integral(ti, kappa):
    key = (ti, tuple(np.round(kappa, 12)))
    if key not in _CACHE:
        props, cpow, poly, r, const = G['raw'][ti]
        I = SD.Integral(props, cpow, poly, r, G['s'], eps_power=(G['part'] != 'int'), kappa=kappa)
        if not I.scaleless:
            for si, S in enumerate(I.secs):
                I.choose_lambda(S, np.random.default_rng(SEED + 7919 * si + 104729 * ti), lam0=LAM0)
        _CACHE[key] = I
    return _CACHE[key]


def task(args):
    ti, si, ri, u0, z, Np, chunk, kappa = args
    I = get_integral(ti, kappa)
    S = I.secs[si]
    acc = {}
    nviol = 0
    k = np.arange(Np, dtype=np.int64)
    n = I.n
    t0 = time.process_time()
    sing = None
    for c0 in range(0, Np, chunk):
        kk = k[c0:c0 + chunk]
        u = ((kk[None, :] * z[:n, None]) % Np / Np + u0[:n, None]) % 1.0
        res, sing, nv = I.sector_series(S, u)
        nviol += nv
        for j, arr in res.items():
            acc[j] = acc.get(j, 0) + arr.sum(1)
    for j in acc:
        acc[j] = acc[j] / Np
    return ti, si, ri, acc, nviol, time.process_time() - t0, sing, S.lam, S.Fmin, S.Fmax


def evaluate(pool, kappas, N, R, seed):
    rng = np.random.default_rng(seed)
    nmax = 0
    nsec = {}
    for ti in range(len(G['raw'])):
        I = get_integral(ti, kappas[ti])
        if I.scaleless:
            continue
        nmax = max(nmax, I.n)
        nsec[ti] = len(I.secs)
    Np = Q.next_prime(N)
    z = Q.korobov_vector(nmax, Np)
    shifts = rng.random((R, nmax))
    tasks = [(ti, si, r, shifts[r], z, Np, 8192, kappas[ti]) for ti in nsec for si in range(nsec[ti]) for r in range(R)]
    results = pool.map(task, tasks, chunksize=1)
    bS = Q.b_series(8)
    born = 2 * (-1j / G['s']) * (1j / (16 * np.pi ** 2))
    per_shift = [dict() for _ in range(R)]
    secinfo = {}
    cpu = 0.0
    nviol = 0
    for res in results:
        ti, si, r, acc, nv, dt, sing, lam, Fmin, Fmax = res
        I = get_integral(ti, kappas[ti])
        const = G['raw'][ti][4]
        cpu += dt; nviol += nv
        tot = {}
        for j, v in acc.items():
            ser = {o: v[o - SD.ORD_MIN] for o in ORDS}
            for o, x in Q.smul(I.prefactor(j), ser, -4, 2).items():
                tot[o] = tot.get(o, 0) + x
        q = Q.smul(Q.smul(bS, tot, -5, 2), {0: born * const}, -5, 2)
        for o, x in q.items():
            per_shift[r][o] = per_shift[r].get(o, 0) + x
        key = '%d/%d' % (ti, si)
        secinfo.setdefault(key, dict(lam=lam, Fmin=Fmin, Fmax=Fmax, sing={str(j): s for j, s in sing.items()}, per_shift=[None] * R))
        secinfo[key]['per_shift'][r] = {str(o): [x.real, x.imag] for o, x in q.items() if -3 <= o <= 0}
    orders = range(-4, 1)
    mean = {o: np.mean([ps.get(o, 0) for ps in per_shift]) for o in orders}
    err = {o: (np.std([np.real(ps.get(o, 0)) for ps in per_shift], ddof=1) / np.sqrt(R),
               np.std([np.imag(ps.get(o, 0)) for ps in per_shift], ddof=1) / np.sqrt(R)) for o in orders}
    return dict(Np=Np, z=z, mean=mean, err=err, per_shift=per_shift, secinfo=secinfo, cpu=cpu, nviol=nviol)


def score(ev):
    return sum(ev['err'][o][0] + ev['err'][o][1] for o in (0, -1))


def main():
    gname, part, N, R, outp = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    nproc = int(sys.argv[6]) if len(sys.argv) > 6 else 8
    nks = int(os.environ.get('PB_KSEARCH', '0'))
    npil = int(os.environ.get('PB_KPILOT_N', '1009'))
    t0 = time.time()
    G.update(setup(gname, part))
    nt = len(G['raw'])
    J = [len(G['raw'][ti][0]) for ti in range(nt)]
    kappas = [np.ones(J[ti]) for ti in range(nt)]
    if os.environ.get('PB_KAPPA'):
        kappas = [np.array(k, dtype=float) for k in json.loads(os.environ['PB_KAPPA'])]
    search = []
    with mpc.get_context('fork').Pool(nproc) as pool:
        if nks > 0:
            krng = np.random.default_rng(SEED + 1)
            cands = [[k.copy() for k in kappas]]
            for _ in range(nks):
                cands.append([np.exp(krng.uniform(-1.2, 1.2, J[ti])) for ti in range(nt)])
            best = None
            for ci, kc in enumerate(cands):
                ev = evaluate(pool, kc, npil, 6, SEED + 100 + ci)
                sc = score(ev)
                search.append(dict(kappa=[list(map(float, k)) for k in kc], score=sc, cpu=ev['cpu'],
                                   m3=[ev['mean'][-3].real, ev['mean'][-3].imag], m0=[ev['mean'][0].real, ev['mean'][0].imag]))
                print('pilot', ci, 'score %.3e' % sc, 'cpu %.1f' % ev['cpu'], 'm0', search[-1]['m0'], flush=True)
                if best is None or sc < best[0]:
                    best = (sc, kc)
            kappas = best[1]
        ev = evaluate(pool, kappas, N, R, SEED)
    orders = range(-4, 1)
    secerr = {}
    for key, si_ in ev['secinfo'].items():
        for o in ('0', '-1'):
            vals = [ps.get(o, [0, 0]) for ps in si_['per_shift']]
            secerr.setdefault(o, {})[key] = [np.std([v[0] for v in vals], ddof=1) / np.sqrt(R), np.std([v[1] for v in vals], ddof=1) / np.sqrt(R)]
    pilot_cpu = sum(x['cpu'] for x in search)
    out = dict(graph=gname, part=part, N=ev['Np'], R=R, z=[int(x) for x in ev['z']], nproc=nproc, lam0=LAM0, seed=SEED,
               kappa=[list(map(float, k)) for k in kappas], kappa_search=search,
               values={str(o): [ev['mean'][o].real, ev['mean'][o].imag, ev['err'][o][0], ev['err'][o][1]] for o in orders},
               per_shift=[{str(o): [np.real(ps.get(o, 0)), np.imag(ps.get(o, 0))] for o in orders} for ps in ev['per_shift']],
               terms=G['info'], worker_cpu_s=ev['cpu'] + pilot_cpu, main_cpu_s=time.process_time(), wall_s=time.time() - t0,
               nviol=ev['nviol'],
               sectors={k: dict(lam=v['lam'], Fmin=v['Fmin'], Fmax=v['Fmax'], sing=v['sing']) for k, v in ev['secinfo'].items()},
               sector_err=secerr,
               convention='Q = 2 sum_spins B* M, colour stripped, raw (mu^2)^eps/(16pi^2) d^Dk/(i pi^(D/2)) per loop (outer i/(16pi^2)), mu^2=1')
    fd = os.open(outp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    with os.fdopen(fd, 'w') as f:
        json.dump(out, f, indent=1, default=lambda o: o.item() if hasattr(o, 'item') else str(o))
    for o in orders:
        print(o, out['values'][str(o)])
    print('cpu', out['worker_cpu_s'], 'wall', time.time() - t0, 'nviol', ev['nviol'])


if __name__ == '__main__':
    main()
