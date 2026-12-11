"""Supplement route PS (thin driver, no new integrator): the [gttg] box factor of a graph at an event, factor orders eps^-2..eps^3.
Raw tensor integrals I^(j)[n0..n3] of the box (my monomials in the loop-momentum components, mu^2 power j) are evaluated by the
generated pySecDec 1.6.6 disteval libraries (psd/box<P>j<j>, src/psd_gen.py); my numerator (gg.Factor.numer, engine.Numerator
at D = 6..14, continued to D = 4 - 2 eps; same code as src/libfac.py) is contracted with them exactly as in src/libfac.py.
Calibration data: the parent library-route box (evidence/lib, LT/LN) at eps^-2..eps^0.
usage (cwd supp/): psd_box.py <event> <graph> <tag> <epsrel> [pkgroot]  -> supp/evidence/ps/<tag>/<event>/<graph>.npz (+ .json)"""
import sys, os, json, time, zlib, numpy as np
evn, gname, tag, epsrel = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); pkg = os.path.abspath(sys.argv[5] if len(sys.argv) > 5 else 'psd')
SUPP = os.getcwd(); os.chdir('..'); sys.path.insert(0, 'src')
from gg import *
from engine import Numerator, dpoly_to_eps
from pySecDec.integral_interface import DistevalLibrary
DSX = (6, 8, 10, 12, 14); ORDS = list(range(-2, 4))

def snap_inv(rs, m2):   # identical rule to src/libfac.py
    out, pre = [], True
    for i in range(len(rs)):
        for j in range(i + 1, len(rs)):
            d = rs[i] - rs[j]; v = float(mdot(d, d)); sc = max([1.0, abs(v)] + [abs(m) for m in m2])
            tgt = [0.0] + [m for m in m2 if m > 0]
            near = [t for t in tgt if abs(v - t) < 1e-9 * sc]
            if near: pre &= abs(v - near[0]) <= 1e-12 * sc; v = near[0]
            else: pre &= all(abs(v - t) >= 1e-6 * sc for t in tgt)
            out.append(v)
    return out, bool(pre)

ev = Event(evn); g = Graph(gname); fs = g.factors(); t0 = time.time()
bi = [i for i, f in enumerate(fs) if (lambda L: L.n == 4 and list(L.m2).count(0) == 2)(Factor(g, f, ev).loop)]; assert len(bi) == 1; i = bi[0]
fc = Factor(g, fs[i], ev); L = fc.loop; R = fc.rank; assert [float(x) for x in L.m2] == [1.0, 1.0, 0.0, 0.0]
num = Numerator(fc.numer, R, Ds=DSX); C = dpoly_to_eps({D: num.coef[D] for D in DSX}, DSX)   # [k, mono, m]
rs = [np.array(r, float) for r in L.r]; inv, pre = snap_inv(rs, [1.0, 1.0, 0.0, 0.0])
s = dict(zip(['s01', 's02', 's03', 's12', 's13', 's23'], inv)); assert s['s13'] == 1.0 and s['s23'] == 0.0
pat = 'B' if s['s01'] == 0.0 else 'A'
par = {k: s[k] for k in ('s01', 's02', 's03', 's12') if not (pat == 'B' and k == 's01')}
for jq in (1, 2, 3):
    for a in range(4): par[f'q{jq}{a}'] = float((rs[jq] - rs[0])[a])
for a in range(4): par[f'r0{a}'] = float(rs[0][a])
I, Ierr, rawres, stat = {}, {}, {}, {}
for j in sorted({mk[4] // 2 for mk in num.mk}):
    lib = DistevalLibrary(f'{pkg}/box{pat}j{j}/disteval/box{pat}j{j}.json', verbose=False)
    t1 = time.time(); res = lib(parameters=dict(par), epsrel=epsrel, epsabs=float(os.environ.get('PSD_EPSABS', '1e-30')), timeout=float(os.environ.get(f'PSD_TIMEOUT_J{j}', '1e9')), points=float(os.environ.get('PSD_POINTS', '1e4')), shifts=int(os.environ.get('PSD_SHIFTS', '32')), number_of_presamples=float(os.environ.get('PSD_PRESAMPLES', '1e4')), format='json'); lib.close(); stat[j] = time.time() - t1
    for name, ser in res['integrals'].items():
        mono = tuple(int(c) for c in name.lstrip('I')[:4])
        val = {int(k[0]): complex(v) for k, (v, e) in ser.items()}; err = {int(k[0]): complex(e) for k, (v, e) in ser.items()}
        if j == 1: val = {o + 1: -v for o, v in val.items()}; err = {o + 1: x for o, x in err.items()}
        I[(mono, j)] = val; Ierr[(mono, j)] = err
F = {o: np.zeros(num.m, dtype=complex) for o in ORDS}; FE = {o: np.zeros(num.m) for o in ORDS}; missing = 0
KP = 16; rng = np.random.default_rng(zlib.crc32(f'{evn}|{gname}'.encode()))   # Addendum 2: Rademacher +-sigma on Re and Im of every raw integral coefficient
DL = [{key: {o: rng.choice([-1, 1]) * e.real + 1j * rng.choice([-1, 1]) * e.imag for o, e in sorted(Ierr[key].items())} for key in sorted(Ierr)} for q in range(KP)]
FP_ = [{o: np.zeros(num.m, dtype=complex) for o in ORDS} for q in range(KP)]
for a, mk in enumerate(num.mk):
    if not np.any(C[:, a]): continue
    key = (tuple(mk[:4]), mk[4] // 2)
    if key not in I: missing += 1; continue
    for o in ORDS:
        for k in range(0, min(o + 3, C.shape[0] - 1) + 1):
            F[o] += C[k, a] * I[key].get(o - k, 0); FE[o] += np.abs(C[k, a]) * abs(Ierr[key].get(o - k, 0.0))
            for q in range(KP): FP_[q][o] += C[k, a] * DL[q][key].get(o - k, 0)
FP = np.array([F[o] for o in ORDS]); FPE = np.array([FE[o] for o in ORDS]); DP = np.array([[FP_[q][o] for o in ORDS] for q in range(KP)])
shape = (6, 4 ** len(fc.open), 4, 4)
lb = np.load(f'evidence/lib/{evn}/{gname}.npz'); LT = lb[f'f{i}_LT']; LN = lb[f'f{i}_LN']; sc = float(np.max(np.abs(LT)))
cal = [float(np.max(np.abs(FP[k].reshape(shape[1:]) - LT[k])) / sc) for k in range(3)]
cal_ln = [float(np.max(np.abs(FP[k].reshape(shape[1:]) - LN[k])) / sc) for k in range(3)]
negC1 = [float(np.max(np.abs(FP[k].reshape(shape[1:]) + LT[k])) / sc) for k in range(3)]
negC2 = [float(np.max(np.abs(FP[k].reshape(shape[1:]) - np.conj(LT[k]))) / sc) for k in range(3)]
od = f'{SUPP}/evidence/ps/{tag}/{evn}'; os.makedirs(od, exist_ok=True)
np.savez(f'{od}/{gname}.npz', box=FP.reshape(shape), box_err=FPE.reshape(shape), box_delta=DP.reshape((KP,) + shape), box_index=i)
meta = dict(graph=gname, event=evn, box_index=i, key=fc.key, pattern=pat, params=par, invariants_snapped=inv, snap_precondition=pre, rank=R, open=len(fc.open),
            epsrel=epsrel, qmc=dict(points=os.environ.get('PSD_POINTS', '1e4'), shifts=os.environ.get('PSD_SHIFTS', '32'), presamples=os.environ.get('PSD_PRESAMPLES', '1e4'), timeout_j0=os.environ.get('PSD_TIMEOUT_J0'), timeout_j1=os.environ.get('PSD_TIMEOUT_J1')), missing=missing, cal_rel_vs_LT=cal, cal_rel_vs_LN=cal_ln, C1_rel_vs_minusLT=negC1, C2_rel_vs_conjLT=negC2,
            max_err_rel_by_order=[float(np.max(FPE[k]) / sc) for k in range(6)], max_abs_rel_by_order=[float(np.max(np.abs(FP[k])) / sc) for k in range(6)],
            integration_s=stat, seconds=time.time() - t0,
            raw_integrals={f'{"".join(map(str, m))}|{j}': {str(o): [v.real, v.imag, Ierr[(m, j)][o].real, Ierr[(m, j)][o].imag] for o, v in d.items()} for (m, j), d in I.items()})
json.dump(meta, open(f'{od}/{gname}.json', 'w'), indent=1)
print(gname, evn, 'pat', pat, 'miss', missing, 'cal vs LT', ['%.1e' % x for x in cal], 'C1', ['%.1e' % x for x in negC1], 'err/sc', ['%.1e' % x for x in meta['max_err_rel_by_order']], '%.1fs' % meta['seconds'], flush=True)
