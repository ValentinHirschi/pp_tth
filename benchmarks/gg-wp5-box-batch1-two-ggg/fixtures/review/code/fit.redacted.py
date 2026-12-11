# redacted copy (sha256 of the original: e9c305afd534213076076bd9c395ff442c5e99f77cd264ee5d3cd8c3671ffb68); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""Exact polynomial fit of the host numerators in the template variables x = (k.p1, k.p2, k.pt, k.ptb, k^2) [labels]
and in D (metric: linear, long: constant; both verified at fresh points and extra D).
N(k) = i * sum_m (a_m + b_m D) x^m   (the real part of N vanishes identically; checked).
usage: fit.py OUTDIR HOST EVENT PART [CTRL]"""
import sys, os, json, time
import numpy as np
import wp5num as N, templ as T

outdir, host, evn, part = sys.argv[1:5]
ctrl = sys.argv[5] if len(sys.argv) > 5 else None
t0 = time.process_time()
routes = N.load_routes(); hr = N.load_hostrecs(); evs = N.events()
cls = N.HOSTS[host][0]
Ht = N.Host(routes[hr[N.TEMPLATE[cls]]['id']], hr[N.TEMPLATE[cls]])
H = N.Host(routes[hr[host]['id']], hr[host])
maps = T.find_maps(T.template_props(Ht), H)
assert len(maps) == 1, maps
mp = maps[0]; perm = T.PERMS[mp['perm']]
rank = 3 if part == 'metric' else 5
monos = T.monomials(rank)
ev = evs[evn]
rng = np.random.default_rng(abs(hash((host, evn, part, ctrl))) % (2 ** 32))
ctxs = {}


def ctx(D):
    if D not in ctxs:
        ctxs[D] = N.Ctx(ev, D)
    return ctxs[D]


proj = {}


def evaluate(x, D):
    c = ctx(D); A = c.A
    P4 = c.P4
    L = [np.asarray(P4[perm[l]], float) for l in range(4)]          # label l -> physical vector
    eta = np.diag([1.0, -1, -1, -1])
    M = np.array([eta  at  v for v in L])                               # rows: (eta p_l)
    k4 = np.linalg.solve(M, x[:4])
    k4sq = k4  at  eta  at  k4
    cextra = np.sqrt(complex(k4sq - x[4]))
    k = np.zeros(D, complex); k[:4] = k4; k[4] = cextra
    cphys = sum(ci * np.asarray(P4[i], float) for i, ci in enumerate(mp['c']))
    kN = mp['s'] * k + N.pad(cphys, D)
    if D not in proj:
        proj[D] = c.colour_proj(H.amp(c.P, A, kN, part, ctrl, colour=True))
    return c.numerator(H, kN, part, ctrl, proj=proj[D])


def sample(n):
    return rng.uniform(-1, 1, size=(n, 5))


def fitD(D, npts):
    X = sample(npts)
    v = np.array([evaluate(x, D) for x in X])
    A = T.mono_vals(X, monos)
    sol, *_ = np.linalg.lstsq(A, v.imag, rcond=None)
    res = A  at  sol - v.imag
    return sol, dict(D=D, npts=npts, max_abs_re=float(np.abs(v.real).max()), max_abs=float(np.abs(v).max()),
                     train_max_rel_res=float(np.abs(res).max() / np.abs(v).max()), cond=float(np.linalg.cond(A)))


nfit = 2 * len(monos) + 20
info = {}
if part == 'metric':
    f6, info['fit6'] = fitD(6, nfit)
    f8, info['fit8'] = fitD(8, nfit)
    b = (f8 - f6) / 2; a = f6 - 6 * b
else:
    a, info['fit6'] = fitD(6, nfit)
    b = np.zeros_like(a)
val = {}
for D, n in ((6, 30), (8, 30), (10, 20), (12, 4)):
    X = sample(n)
    v = np.array([evaluate(x, D) for x in X])
    pred = T.mono_vals(X, monos)  at  (a + b * D)
    val[D] = dict(npts=n, max_rel_res=float(np.abs(1j * pred - v).max() / np.abs(v).max()), max_abs=float(np.abs(v).max()))
out = dict(host=host, event=evn, part=part, ctrl=ctrl, cls=cls, template_host=N.TEMPLATE[cls], map=mp,
           kin=T.kin_params(ctxs[6].P4, perm), monomials=monos, a=a.tolist(), b=b.tolist(), fit=info, validation=val,
           colour_proj={str(D): {c: [v.real, v.imag] for c, v in p.items()} for D, p in proj.items()},
           max_val_rel_res=max(v['max_rel_res'] for v in val.values()), cpu_s=time.process_time() - t0)
fn = os.path.join(outdir, '%s_%s_%s%s.json' % (host, evn, part, '' if ctrl is None else '_' + ctrl))
with open(fn, 'x') as f:
    json.dump(out, f, indent=0)
print(fn, 'maxres', out['max_val_rel_res'], 'cpu', out['cpu_s'], flush=True)
