"""Penta-bubble comparison exactly as PREREGISTRATION-pentabubbles.md (T1-T5, NC1-NC5, graph status).
Usage: python -B compare_pb.py OUT.json        (O_EXCL; reads runs/PBP, runs/PB, runs/ctrl-prod-archived500.json,
runs/poles-prod-archived500*.json, ref/crossline8/values.json)."""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.dirname(HERE)
RUNS = os.path.join(WD, 'runs')
G4 = ['D107', 'D108', 'D109', 'D110']
COL = {'D107': 7 / 6, 'D108': -1 / 3, 'D109': -1 / 3, 'D110': 7 / 6, 'D113': -1 / 3, 'D115': 7 / 6}
PAIRS = [('D108', 'D109'), ('D107', 'D110')]
KS = ['-3', '-2', '-1', '0']


def load(*p):
    f = os.path.join(RUNS, *p)
    return json.load(open(f)) if os.path.exists(f) else None


def C(x):
    return complex(x[0], x[1])


def chk(p, r, a, extra=0.0):
    """per Re/Im: |p - r| <= a + extra; returns dict with margins (a+extra - |d|) and pass."""
    d = p - r
    ok = [abs(d.real) <= a[0] + extra, abs(d.imag) <= a[1] + extra]
    return dict(P=[p.real, p.imag], R=[r.real, r.imag], diff=[d.real, d.imag], allow=[a[0] + extra, a[1] + extra], ok=bool(all(ok)))


def mx(z):
    return max(abs(z.real), abs(z.imag))


def longw(g, ev):
    a, b = load('PB', '%s_%s_longW_prod_n40.json' % (g, ev)), load('PB', '%s_%s_longW_prod_n32.json' % (g, ev))
    if a is None or b is None:
        return None
    L = {k: C(v) for k, v in a['laurent'].items()}
    al = {k: [3 * abs((C(a['laurent'][k]) - C(b['laurent'][k])).real), 3 * abs((C(a['laurent'][k]) - C(b['laurent'][k])).imag)] for k in L}
    return dict(L=L, a=al, cpu=[a['cpu_s'], b['cpu_s']])


def prod(g, ev, part):
    d = load('PBP', '%s_%s_%s_prod.json' % (g, ev, part))
    if d is None:
        return None
    return dict(L={k: C(v) for k, v in d['laurent'].items()}, a=d['allowance'], hot=d['hot'], cpu=d['cpu_s'], raw=d)


def main(out):
    res = dict(prereg_sha256=None, T1={}, T1b={}, T2={}, T3={}, T4={}, T5={}, NC={}, status={}, values={}, missing=[])
    ctrl = load('ctrl-prod-archived500.json')
    poles = load('poles-prod-archived500.json')
    M, I, LW = {}, {}, {}
    for g in G4:
        M[g], I[g], LW[g] = prod(g, 'archived500', 'metric'), prod(g, 'archived500', 'int'), longw(g, 'archived500')
        for nm, x in (('metric', M[g]), ('int', I[g]), ('longW', LW[g])):
            if x is None:
                res['missing'].append('%s %s archived500' % (g, nm))
    for g in G4:
        st = []
        # T1 / NC3 / NC4
        N = ctrl['results'].get('%s/archived500' % g, {}).get('libs', {}) if ctrl else {}
        nin = N.get('ninjars', {}).get('value')
        if I[g] is not None and nin:
            t1, nc3, nc4 = {}, {}, {}
            for k in ['-2', '-1', '0']:
                Nk = C(nin[k])
                t1[k] = chk(I[g]['L'][k], Nk, I[g]['a'][k], 1e-7 * mx(Nk))
                nc3[k] = chk(I[g]['L'][k], -Nk, I[g]['a'][k], 1e-7 * mx(Nk))
                k1 = str(int(k) + 1)
                if k1 in nin:
                    nc4[k] = chk(I[g]['L'][k], C(nin[k1]), I[g]['a'][k], 1e-7 * mx(C(nin[k1])))
            res['T1'][g] = dict(checks=t1, ok=all(v['ok'] for v in t1.values()))
            res['NC'].setdefault('NC3_library_sign_omitted', {})[g] = dict(failed_as_required=not all(v['ok'] for v in nc3.values()))
            res['NC'].setdefault('NC4_eps_shift', {})[g] = dict(failed_as_required=not all(v['ok'] for v in nc4.values()))
            st.append(res['T1'][g]['ok'])
        else:
            res['T1'][g] = dict(ok=None, note='missing int run or NinjaRS value'); st.append(False)
        tir = N.get('tirust', {})
        if nin and tir.get('value'):
            t = {k: chk(C(tir['value'][k]), C(nin[k]), [0, 0], 1e-7 * mx(C(nin[k]))) for k in ['-2', '-1', '0']}
            res['T1b'][g] = dict(checks=t, ok=all(v['ok'] for v in t.values()))
        else:
            res['T1b'][g] = dict(ok=None, unmet=True, error=tir.get('error', 'no TIRust value'))
        # T2 / NC2
        pr = poles['predictions'][g] if poles else None
        if pr and M[g] and I[g]:
            A3 = C(pr['metric']['value']); A2 = C(pr['int']['value'])
            t2m = chk(M[g]['L']['-3'], A3, M[g]['a']['-3'], 1e-9 * abs(A3))
            t2i = chk(I[g]['L']['-2'], A2, I[g]['a']['-2'], 1e-9 * abs(A2))
            t2n = chk(C(nin['-2']), A2, [0, 0], 1e-8 * abs(A2)) if nin else dict(ok=None)
            res['T2'][g] = dict(metric_m3=t2m, int_m2=t2i, ninjars_m2=t2n, ok=bool(t2m['ok'] and t2i['ok'] and t2n['ok'] is not False))
            An = C(poles['negative_control_dressed_weight_half'][g])
            res['NC'].setdefault('NC2_dressed_weight_half', {})[g] = dict(check=chk(M[g]['L']['-3'], An, M[g]['a']['-3'], 1e-9 * abs(An)))
            res['NC']['NC2_dressed_weight_half'][g]['failed_as_required'] = not res['NC']['NC2_dressed_weight_half'][g]['check']['ok']
            st.append(res['T2'][g]['ok'])
        else:
            res['T2'][g] = dict(ok=None); st.append(False)
        # T3
        if M[g] and I[g] and LW[g] and pr:
            A3 = abs(C(pr['metric']['value'])); A2 = abs(C(pr['int']['value']))
            z = {}
            def zc(name, v, a, ref):
                lim = [max(a[0], 1e-10 * ref), max(a[1], 1e-10 * ref)]
                z[name] = dict(value=[v.real, v.imag], limit=lim, ok=bool(abs(v.real) <= lim[0] and abs(v.imag) <= lim[1]))
            zc('metric_m4', M[g]['L']['-4'], M[g]['a']['-4'], A3)
            zc('int_m4', I[g]['L']['-4'], I[g]['a']['-4'], A2)
            zc('int_m3', I[g]['L']['-3'], I[g]['a']['-3'], A2)
            zc('longW_m4', LW[g]['L']['-4'], [0, 0], A3)
            zc('longW_m3', LW[g]['L']['-3'], [0, 0], A3)
            res['T3'][g] = dict(checks=z, ok=all(v['ok'] for v in z.values()))
            st.append(res['T3'][g]['ok'])
        else:
            res['T3'][g] = dict(ok=None); st.append(False)
        res['status'][g] = st
    # T4 / NC1
    for X, Y in PAIRS:
        XC_m, XC_l = prod(X, 'archived500C', 'metric'), longw(X, 'archived500C')
        if XC_m is None or XC_l is None or M[Y] is None or LW[Y] is None:
            res['T4'][X + '/' + Y] = dict(ok=None); res['missing'].append('C-check %s(E^C) vs %s(E)' % (X, Y))
            continue
        t, n = {}, {}
        for k in KS:
            t['metric' + k] = chk(XC_m['L'][k], M[Y]['L'][k], [XC_m['a'][k][i] + M[Y]['a'][k][i] for i in (0, 1)])
            t['longW' + k] = chk(XC_l['L'][k], LW[Y]['L'][k], [XC_l['a'][k][i] + LW[Y]['a'][k][i] for i in (0, 1)])
            n['metric' + k] = chk(M[X]['L'][k], M[Y]['L'][k], [M[X]['a'][k][i] + M[Y]['a'][k][i] for i in (0, 1)])
            n['longW' + k] = chk(LW[X]['L'][k], LW[Y]['L'][k], [LW[X]['a'][k][i] + LW[Y]['a'][k][i] for i in (0, 1)])
        res['T4'][X + '/' + Y] = dict(checks=t, ok=all(v['ok'] for v in t.values()), cpu=[XC_m['cpu']] + XC_l['cpu'])
        res['NC'].setdefault('NC1_C_without_conjugation', {})[X + '/' + Y] = dict(failed_as_required=not all(v['ok'] for v in n.values()))
    # NC5
    nu1 = load('PB', 'D108_archived500_longWnu1_prod_n40.json')
    if nu1 and LW['D108'] and poles:
        A3 = abs(C(poles['predictions']['D108']['metric']['value']))
        v3 = C(nu1['laurent']['-3']); v2 = C(nu1['laurent']['-2'])
        f3 = max(abs(v3.real), abs(v3.imag)) > 1e-10 * A3
        f2 = not chk(v2, LW['D108']['L']['-2'], LW['D108']['a']['-2'])['ok']
        res['NC']['NC5_longWnu1'] = dict(m3=[v3.real, v3.imag], m2=[v2.real, v2.imag], longW_m2=[LW['D108']['L']['-2'].real, LW['D108']['L']['-2'].imag],
                                         failed_as_required=bool(f3 or f2), note='informative if not failed (pre-registered)')
    # T5 builder convention
    rel = json.load(open(os.path.join(WD, 'ref', 'crossline8', 'values.json')))['results_per_graph']['archived500']
    for g in ('D113', 'D115'):
        r = {}
        for part, rp in (('metric', 'metric'), ('longW', 'long')):
            a, b = load('PB', '%s_archived500_%s_prod_n48.json' % (g, part)), load('PB', '%s_archived500_%s_prod_n40.json' % (g, part))
            if a is None or b is None:
                r[part] = dict(ok=None); continue
            cc = {}
            for k in KS:
                R = rel[g][rp]['raw_mu2=1'][k]
                p48, p40 = C(a['laurent'][k]) * COL[g], C(b['laurent'][k]) * COL[g]
                al = [3 * abs((p48 - p40).real) + R[2], 3 * abs((p48 - p40).imag) + R[3]]
                cc[k] = chk(p48, complex(R[0], R[1]), al)
            r[part] = dict(checks=cc, ok=all(v['ok'] for v in cc.values()))
        res['T5'][g] = r
    # status and values
    for g in G4:
        st = res['status'][g]
        pair = [p for p in PAIRS if g in p][0]
        t4 = res['T4'].get(pair[0] + '/' + pair[1], {}).get('ok')
        ok = all(x is True for x in st) and t4 is True
        res['status'][g] = 'pass' if ok else 'failed'
        if M[g] and LW[g]:
            v = {}
            for k in KS:
                mt, lw = M[g]['L'][k], LW[g]['L'][k]
                am, al = M[g]['a'][k], LW[g]['a'][k]
                tot = mt + lw
                at = [am[0] + al[0], am[1] + al[1]]
                v[k] = dict(metric=[mt.real, mt.imag, *am], longW=[lw.real, lw.imag, *al], total=[tot.real, tot.imag, *at],
                            total_with_colour=[tot.real * COL[g], tot.imag * COL[g], at[0] * abs(COL[g]), at[1] * abs(COL[g])])
            res['values'][g] = dict(colour=COL[g], hot_sectors_metric=M[g]['hot'], hot_sectors_int=I[g]['hot'] if I[g] else None,
                                    format='per order: [Re, Im, aRe, aIm], raw mu^2 = 1, colour stripped unless total_with_colour', orders=v,
                                    cpu_s=dict(metric=M[g]['cpu'], int=I[g]['cpu'] if I[g] else None, longW=sum(LW[g]['cpu'])))
    import hashlib
    res['prereg_sha256'] = hashlib.sha256(open(os.path.join(WD, 'PREREGISTRATION-pentabubbles.md'), 'rb').read()).hexdigest()
    with open(out, 'x') as f:
        json.dump(res, f, indent=1)
    print('status', res['status'])
    for t in ('T1', 'T1b', 'T2', 'T3', 'T4'):
        print(t, {g: v.get('ok') for g, v in res[t].items()})
    print('T5', {g: {p: v[p].get('ok') for p in v} for g, v in res['T5'].items()})
    print('NC', {n: ({g: x.get('failed_as_required') for g, x in v.items()} if 'failed_as_required' not in v else v['failed_as_required']) for n, v in res['NC'].items()})
    print('missing', res['missing'])


if __name__ == '__main__':
    main(sys.argv[1])
