# redacted copy (sha256 of the original: a56a87d1da324880376609a29a2f37e5f29308407ebf33e431e55f50c98aca63); redaction rule: a campaign directory prefix (the campaign's checks directory followed by one directory name) -> '<private directory>/'; the campaign's checks directory itself -> removed | a path under a private file-system root -> '<private path>' | the name of any directory of the campaign's private checks tree (a worker directory), with any path continuation -> '<private directory>' | a quota-receipt file name -> '<quota receipt>' | the account name after the model name, and any other account name -> removed | the producer's two-letter account label -> 'producer', also inside notation (u_<label> -> u_producer, |<reviewer label>-<producer label>| -> |reviewer-producer|; possessive -> "producer's"); the reviewer's -> 'reviewer'; any other two-letter account label -> 'another account' | the at-sign -> ' at '
"""Library route (PREREG): drive existing libraries only. For every loop factor of a graph at an event:
my numerator (gg.Factor.numer, fitted by engine.Numerator in (k0..k3, mu^2) at D = 6..14 and continued to D = 4 - 2 eps)
contracted with raw tensor integrals I^(j)[n0 n1 n2 n3] (j = mu^2 power 0, 1) from
  LT: TIRust supplied_tensors (invariants snapped by my relative rule before the call), and
  LN: NinjaRS ninjars-tensors driver (invariants formed by NinjaRS from the shifts; precondition checked first).
Raw measure d^Dk/(i pi^{D/2}), mu^2 = 1 (m_t units); OneLOop normalisation converted with r_Gamma; I^(1) from TIRust via
the dimension shift I^(1)_D = -eps I_{D+2}; NinjaRS returns mu^2 moments directly. Factor orders eps^-2..eps^0.
usage: libfac.py <event> <graph>  -> evidence/lib/<event>/<graph>.npz (+ .json)"""
import sys, os, json, time, subprocess, numpy as np, mpmath as mp; sys.path.insert(0, 'src')
from gg import *
from engine import Numerator, dpoly_to_eps
LIBS = os.path.abspath('<private directory>')
TIRUST = LIBS + '/src/TIRust/target/release/examples/supplied_tensors'
NINJA = LIBS + '/drivers/ninjars-tensors/target/release/ninjars-tensors'
WRAP = os.path.expanduser('<private path>')
DSX = (6, 8, 10, 12, 14)
with mp.workdps(40):
    RG = [complex(x) for x in mp.taylor(lambda e: mp.gamma(1 + e) * mp.gamma(1 - e) ** 2 / mp.gamma(1 - 2 * e), 0, 3)]
ORD = (-2, -1, 0)


def raw(ser):   # OneLOop-normalised {o: v} -> raw, orders -2..0
    return {o: sum(ser.get(o - k, 0) * RG[k] for k in range(3)) for o in ORD}


def snap_inv(rs, m2):
    out, pre = [], True
    for i in range(len(rs)):
        for j in range(i + 1, len(rs)):
            d = rs[i] - rs[j]; v = float(mdot(d, d)); sc = max([1.0, abs(v)] + [abs(m) for m in m2])
            tgt = [0.0] + [m for m in m2 if m > 0]
            near = [t for t in tgt if abs(v - t) < 1e-9 * sc]
            if near:
                pre &= abs(v - near[0]) <= 1e-12 * sc; v = near[0]
            else:
                pre &= all(abs(v - t) >= 1e-6 * sc for t in tgt)
            out.append(v)
    return out, bool(pre)


def run(binary, doc, tag, outdir):
    inp = f'{outdir}/{tag}.in.json'; json.dump(doc, open(inp, 'w'))
    p = subprocess.run([WRAP, binary, inp], capture_output=True, text=True)
    open(f'{outdir}/{tag}.err.txt', 'w').write(p.stderr[-4000:])
    if p.returncode != 0: raise RuntimeError(p.stderr[-1500:])
    open(f'{outdir}/{tag}.out.json', 'w').write(p.stdout)
    return json.loads(p.stdout)


evn, gname = sys.argv[1], sys.argv[2]
ev = Event(evn); g = Graph(gname); fs = g.factors()
od = f'evidence/lib/{evn}'; io = f'evidence/lib/io/{evn}/{gname}'; os.makedirs(od, exist_ok=True); os.makedirs(io, exist_ok=True)
out, meta = {}, []
for i, f in enumerate(fs):
    t0 = time.time()
    fc = Factor(g, f, ev); L = fc.loop; n = L.n; R = fc.rank
    num = Numerator(fc.numer, R, Ds=DSX)
    # numerator coefficients as eps series: c[mono] = [eps^0..eps^4] arrays (m,)
    C = dpoly_to_eps({D: num.coef[D] for D in DSX}, DSX)          # [k, mono, m]
    C4 = dpoly_to_eps({D: num.coef[D] for D in DSX[:4]}, DSX[:4])   # degree <= 3 check
    deg_check = float(np.max(np.abs(C[:4] - C4)) / max(1e-300, np.max(np.abs(C))))
    rs = [np.array(r, float) for r in L.r]; m2 = [float(x) for x in L.m2]
    inv, pre = snap_inv(rs, m2)
    js = sorted({mk[4] // 2 for mk in num.mk})
    # ---- TIRust (supplied snapped invariants)
    doc = {'groups': [{'n': n, 'rank': R, 'h': j, 'rows': [{'shifts': [r.tolist() for r in rs], 'invariants': inv, 'm2': m2, 'mu2': 1.0}]} for j in js]}
    T = run(TIRUST, doc, f'f{i}-tirust', io); It = {}; tstat = []
    for j, gr in zip(js, T['groups']):
        row = gr['rows'][0]; tstat.append(row.get('status') + '/' + str(row.get('precision')))
        if row['status'] != 'success': continue
        for b, mom in zip(gr['basis'], row['moments']):
            e = tuple(b) if isinstance(b, (list, tuple)) else tuple(b['exponents'])
            uv1, ir1, ir2, fin = [complex(*z) for z in mom]
            rw = raw({-2: ir2, -1: uv1 + ir1, 0: fin})
            It[(e, j)] = rw if j == 0 else {o: (-rw[o - 1] if o - 1 >= -2 else 0) for o in ORD}
    # ---- NinjaRS (shifts; its absolute 1e-9 snap; precondition pre)
    In = {}; nstat = []
    if pre:
        items = [{'id': j, 'shifts': [r.tolist() for r in rs], 'm2': [[m, 0.0] for m in m2], 'rank': R, 'mu_powers': j, 'mu2': 1.0} for j in js]
        N_ = run(NINJA, {'integrals': items}, f'f{i}-ninjars', io)
        for it in N_['integrals']:
            j = it['id']
            for c in it['components']:
                nstat.append(c['status'])
                if c['mu_power'] != j or c['status'] != 'Success': continue
                fin, sp, dp = [complex(*z) for z in c['laurent']]
                In[(tuple(c['exponents']), j)] = raw({-2: dp, -1: sp, 0: fin})

    def contract(I):
        F = {o: np.zeros(num.m, dtype=complex) for o in ORD}; missing = 0
        for a, mk in enumerate(num.mk):
            if not np.any(C[:, a]): continue
            key = (tuple(mk[:4]), mk[4] // 2)
            if key not in I: missing += 1; continue
            for o in ORD:
                for k in range(0, o + 3):
                    F[o] += C[k, a] * I[key].get(o - k, 0)
        return np.array([F[o] for o in ORD]), missing
    FT, mT = contract(It) if It else (np.full((3, num.m), np.nan + 0j), -1)
    FN, mN = contract(In) if In else (np.full((3, num.m), np.nan + 0j), -1)
    out[f'f{i}_LT'] = FT.reshape(3, 4 ** len(fc.open), 4, 4); out[f'f{i}_LN'] = FN.reshape(3, 4 ** len(fc.open), 4, 4)
    sc = max(1e-300, np.nanmax(np.abs(FT)) if np.isfinite(FT).any() else 1.0)
    meta.append(dict(i=i, n=n, m2=m2, rank=R, key=fc.key, invariants_snapped=inv, ninjars_precondition=pre, js=js, tirust_status=tstat,
                     ninjars_status=sorted(set(nstat)), missing_T=mT, missing_N=mN, numerator_fit_resid=num.resid, D_degree_check=deg_check,
                     LT_minus_LN_over_max=[float(np.max(np.abs(FT[k] - FN[k])) / sc) for k in range(3)], seconds=time.time() - t0))
    print(gname, evn, i, 'n', n, 'R', R, 'pre', pre, 'T', tstat, 'miss', mT, mN, 'deg %.1e' % deg_check, 'LT-LN', ['%.1e' % x for x in meta[-1]['LT_minus_LN_over_max']], '%.1fs' % meta[-1]['seconds'], flush=True)
np.savez(f'{od}/{gname}.npz', **out)
json.dump(meta, open(f'{od}/{gname}.json', 'w'), indent=1)
