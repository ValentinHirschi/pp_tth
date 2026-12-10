"""C3 integer-power control: dressed power set to exactly 1 (no bubble).  The projected, helicity- and colour-summed
numerator tables of each graph (r l-pairs, Feynman-parameter monomial w^mono, coefficient polynomial in D) are
contracted with COLLIER 1.2 three-point tensor coefficients C(n0=r, n1, n2) (libcollier of MG5_aMC 3.7.0 HEPTools,
through code/../collier/libcllcoefs.so), and compared with the same tables integrated by the producer's one-loop
integrator at gluon power 1 (int jobs, grids t3, t4).

Mapping (propagator 0 = gluon, r = 0, m = 0; propagators 1, 2 = the table's lines in order):
  J_producer(r, mono) = - (-1)^{|mono|} C_COLLIER(r, mono)   (three propagators -(k+r)^2+m^2 vs (q+p)^2-m^2;
  q = l - sum x_i p_i), COLLIER converted to the raw measure d^Dk/(i pi^{D/2}), mu^2 = 1:
  pole = C(Delta_UV=1) - C(0) (+ IR1 analogue), finite = C(0) - gamma_E * pole  (as collier_currents.py of b078495).
  V(eps) = sum c_{r,mono}(D) J(r,mono):  V_-1 = sum c(4) J_-1,   V_0 = sum [c(4) J_0 - 2 c'(4) J_-1].
usage: python3 -B check_c3.py RUNDIR OUT.json   (RUNDIR: the outputs of `compute.py int:NAME RUNDIR` for the 26 graphs)"""
import ctypes, json, glob, os, sys, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(HERE, '..', 'collier', 'libcllcoefs.so')
GE = 0.57721566490153286


def mdot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


class Coll:
    def __init__(self, rmax=4):
        rund = os.path.join(HERE, '..', 'collier', 'run')
        os.makedirs(rund, exist_ok=True)
        os.chdir(rund)
        self.lib = ctypes.CDLL(LIB)
        self.lib.cc_init.argtypes = [ctypes.c_int, ctypes.c_int]
        self.lib.cc_scales.argtypes = [ctypes.c_double] * 5
        self.lib.cc_c.argtypes = [ctypes.c_int, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
        self.lib.cc_init(4, rmax)
        self.rmax = rmax

    def C(self, minv, m2, delta_uv=0.0, delta_ir1=0.0):
        self.lib.cc_scales(1.0, 1.0, delta_uv, delta_ir1, 0.0)
        R = self.rmax
        mi = np.ascontiguousarray(np.array(minv, complex)); ms = np.ascontiguousarray(np.array(m2, complex))
        shape = (R // 2 + 1, R + 1, R + 1)
        Cc = np.zeros(shape, complex, order='F'); Cu = np.zeros(shape, complex, order='F')
        self.lib.cc_c(R, mi.ctypes.data, ms.ctypes.data, Cc.ctypes.data, Cu.ctypes.data)
        return Cc

    def raw(self, minv, m2):
        c00 = self.C(minv, m2)
        cuv = self.C(minv, m2, delta_uv=1.0)
        cir = self.C(minv, m2, delta_ir1=1.0)
        pole = (cuv - c00) + (cir - c00)
        return pole, c00 - GE * pole, cir - c00


def onshell_clean(val, m2s):
    sc = max(1.0, abs(val), *[abs(x) for x in m2s])
    if abs(val) < 1e-9 * sc:
        return 0.0
    for x in m2s:
        if x > 0 and abs(val - x) < 1e-9 * sc:
            return x
    return val


def contract(job, coll):
    r1, r2 = [np.array(v) for v in job['rvecs']]
    ms = job['masses']
    m2s = [0.0, ms[0] ** 2, ms[1] ** 2]
    minv = [onshell_clean(mdot(r1, r1), m2s), onshell_clean(mdot(r2 - r1, r2 - r1), m2s), onshell_clean(mdot(r2, r2), m2s)]
    pole, fin, irp = coll.raw(minv, m2s)
    Vm1 = 0j; V0 = 0j; irmax = float(np.max(np.abs(irp)))
    nterm = 0
    for rs, d in job['metric_table'].items():
        r = int(rs)
        for monos, arr in d.items():
            e = [int(x) for x in monos.split(',')]
            c = [complex(a, b) for a, b in arr]
            c4 = sum(ck * 4 ** k for k, ck in enumerate(c))
            dc4 = sum(k * ck * 4 ** (k - 1) for k, ck in enumerate(c) if k)
            sgn = -((-1) ** (e[0] + e[1]))
            Jm1 = sgn * pole[r, e[0], e[1]]; J0 = sgn * fin[r, e[0], e[1]]
            Vm1 += c4 * Jm1
            V0 += c4 * J0 - 2 * dc4 * Jm1
            nterm += 1
    return Vm1, V0, nterm, irmax, minv


def main(rundir, outp):
    rundir = os.path.abspath(rundir)
    coll = Coll(4)
    res = {}
    worst = dict(m1=0.0, f0=0.0)
    for fn in sorted(glob.glob(os.path.join(rundir, 'int--*.json'))):
        job = json.load(open(fn))
        if len(job['rvecs']) != 2:
            continue
        Vm1, V0, nterm, irmax, minv = contract(job, coll)
        row = dict(graph=job['graph'], native_id=job['native_id'], terms=nterm, collier_ir_pole_max=irmax, mominv=minv,
                   collier={'-1': [Vm1.real, Vm1.imag], '0': [V0.real, V0.imag]})
        for lab in ('t3', 't4'):
            t = job['rec']['int_' + lab]
            pm1 = complex(*t['-1']); p0 = complex(*t['0'])
            row['producer_' + lab] = {'-1': [pm1.real, pm1.imag], '0': [p0.real, p0.imag],
                                      '-2': t['-2']}
            # eps^-1: relative to |V^(-1)|, or to |V^(0)| when COLLIER's pole vanishes (|V^(-1)| < 1e-12 |V^(0)|:
            # the four-gluon triangles; normalisation changed after the first run, where tiny/tiny gave ~1)
            zero_pole = abs(Vm1) < 1e-12 * abs(V0)
            row['eps-1_normalised_to'] = 'V0' if zero_pole else 'V-1'
            row['rel_' + lab] = {'-1': abs(pm1 - Vm1) / (abs(V0) if zero_pole else abs(Vm1)),
                                 '0': abs(p0 - V0) / abs(V0)}
        worst['m1'] = max(worst['m1'], row['rel_t4']['-1']); worst['f0'] = max(worst['f0'], row['rel_t4']['0'])
        res[job['graph']] = row
        print('%s terms=%3d  eps^-1 rel=%.2e  eps^0 rel(t4)=%.2e (t3 %.2e)  |V0|=%.3e' % (
            job['graph'], nterm, row['rel_t4']['-1'], row['rel_t4']['0'], row['rel_t3']['0'], abs(V0)))
    out = dict(check='C3 integer-power control vs COLLIER', thresholds={'eps^0': 1e-7, 'eps^-1': 1e-9},
               changed_after_seeing_data='eps^-1 of graphs whose COLLIER pole is zero (< 1e-12 |V0|) is compared '
               'relative to |V0| instead of to |V-1| (first run: relative difference of two ~1e-15 numbers)',
               graphs=res, worst=worst, n_graphs=len(res),
               passed=all(r['rel_t4']['0'] <= 1e-7 and r['rel_t4']['-1'] <= 1e-9 for r in res.values()))
    json.dump(out, open(outp, 'w'), indent=1)
    print('worst', worst, 'passed', out['passed'])


if __name__ == '__main__':
    main(sys.argv[1], os.path.abspath(sys.argv[2]))
