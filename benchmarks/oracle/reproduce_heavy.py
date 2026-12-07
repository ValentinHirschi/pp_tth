#!/usr/bin/env python3
"""Regenerate the closed-top benchmarks, massive scalar masters and full literature-point virtuals."""
import argparse
import csv
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
from reproduce import HERE, close, evaluate, generate, paper_point, write_table
from reproduce_full import install_projections, POWERS


def no_closed_top_model(mg5, work):
    source = mg5.parent.parent/'models'/'loop_sm'
    model = work/'oracle_no_closed_top'
    model.mkdir()
    for path in [*source.glob('*.py'), source/'restrict_no_b_mass.dat']:
        shutil.copyfile(path, model/path.name)
    # Remove only the closed-top contribution to the strong coupling. The external
    # top keeps its wave-function, mass and Yukawa counterterms and all tree vertices.
    with (model/'CT_parameters.py').open('a') as f:
        f.write("\nG_UVt.value = {-1:'0.0', 0:'0.0'}\n")
    return str(model)+'-no_b_mass'


def buccioni_point():
    # Eq. (8.1) uses all-incoming s_ij=(p_i+p_j)^2 in GeV². Rotate p3 into xz.
    m2, energy = 175.**2, 1000.
    s13,s14,s23,s24,s34 = map(float, [Fraction(-15393705013,47152), Fraction(-39849685741,932940),
                                        Fraction(-21485226445,77264), Fraction(-48342263815,112029),
                                        Fraction(83218910153,383674)])
    e3, e4 = (2*m2-s13-s23)/(2*energy), (2*m2-s14-s24)/(2*energy)
    z3, z4 = (s13-s23)/(2*energy), (s14-s24)/(2*energy)
    x3 = math.sqrt(e3*e3-m2-z3*z3)
    x4 = (e3*e4-z3*z4-(s34-2*m2)/2)/x3
    y4 = math.sqrt(e4*e4-m2-z4*z4-x4*x4)
    return 'buccioni', 175., [[500,0,0,500], [500,0,0,-500], [e3,x3,0,z3],
                              [e4,x4,y4,z4], [energy-e3-e4,-x3-x4,-y4,-z3-z4]]


def scalar_checks(mg5, work, groups):
    lib = mg5.parent.parent/'vendor'/'CutTools'/'includects'
    subprocess.run(['gfortran','-I',str(lib),str(HERE/'massive_scalars.f90'),str(lib/'libcts.a'),
                    '-o',str(work/'scalar')],cwd=work,check=True)
    lines, names = [], []
    for points, mt, mh in groups:
        for name, _, momenta in points:
            incoming = [float(x)+float(y) for x,y in zip(momenta[0],momenta[1])]
            pair = [float(x)+float(y) for x,y in zip(momenta[2],momenta[3])]
            s, u = [(v[0]**2 -sum(w*w for w in v[1:]))/mt**2 for v in (incoming,pair)]
            names.append(name)
            lines.append(f'{len(names)} {s} {u} {(mh/mt)**2}')
    result = subprocess.run([str(work/'scalar')],cwd=work,input='\n'.join(lines)+'\n',text=True,
                            stdout=subprocess.PIPE,check=True)
    (work/'scalars.log').write_text(result.stdout)
    rows = {}
    for line in result.stdout.splitlines():
        if line.startswith('SCALAR '):
            _, idx, *v = line.split()
            rows[names[int(idx)-1],] = tuple(map(float,v))
    header = 'point A0 Bs_re Bs_im Bu_re Bu_im Bh_re Bh_im C_re C_im'.split()
    write_table(work/'closed-top-scalars.csv', header, rows, ('point',))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5', type=Path)
    parser.add_argument('complex', type=Path, help='generated complete processes from reproduce_full.py')
    parser.add_argument('work', type=Path, help='empty work directory for the heavy checks')
    parser.add_argument('--jobs', default=4, type=int)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    if any(work.iterdir()):
        parser.error('the benchmark work directory must be empty')
    os.environ['OMP_NUM_THREADS'] = '1'
    mg5 = args.mg5.resolve()
    models = args.complex.resolve()
    full_q, = (models/'quarks'/'SubProcesses').glob('P*_ddx_ttxh')
    full_g, = (models/'gluons'/'SubProcesses').glob('P*_gg_ttxh')
    heavy = generate(mg5,work,'heavy','d d~','set(loop_pdgs)==set([6])',args.jobs)
    matched = (heavy/'helas_calls_ampb_1.f').read_text()
    if matched.count(',R2_GGHT,AMPL(')!=1 or matched.count(',R2_GGQ,R2_GGT,AMPL(')!=2:
        raise ValueError('Unexpected rational terms for closed-top projection')
    without = generate(mg5,work,'without','d d~','set(loop_pdgs)!=set([6])',args.jobs,
                       model=no_closed_top_model(mg5,work))
    for name, sub in [('heavy',heavy), ('without',without)]:
        install_projections(sub,False,args.jobs,work/(name+'-projectors-build.log'))
    inputs = json.loads((HERE.parent/'one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
    physical = [(p['id'],1.,p['momenta_E_px_py_pz_GeV']) for p in inputs]
    with (HERE/'published.csv').open() as file:
        published = {r['point']:r for r in csv.DictReader(file)}
    paper = list(map(paper_point, published.values()))
    groups = [(physical,173.3,125.), (paper,1.,math.sqrt(12/23))]
    heavy_rows, literature = {}, {}
    for i, (points, mt, mh) in enumerate(groups):
        data = {}
        for name,sub,modes in [('heavy',heavy,[2,3]), ('without',without,[0,1]),
                               ('full',full_q, [0,1,2,3] if i==1 else [0,1])]:
            for mode in modes:
                data[name,mode] = evaluate(sub,points,mt,mh,work/f'{i}-{name}-{mode}.log',9,projector=mode)
        scales = {name:mu for name,mu,_ in points}
        for key, bare in data['heavy',2].items():
            born = bare[0]
            diff = [x-y for mode in (0,1) for x,y in zip(data['full',mode][key][1:],data['without',mode][key][1:])]
            imag = data['heavy',3][key][1:]
            mu = scales[key[0]]
            expected = [bare[1],bare[2]+born/(12*math.pi**2),bare[3]+born*math.log(mu**2/mt**2)/(12*math.pi**2),*imag]
            for got, ref in zip(diff,expected):
                close(got,ref,born,tol=1e-10)
            heavy_rows[key] = (*bare,*imag,*diff)
            if i==1:
                literature['qqbar',*key] = (born,*(x for mode in (2,3,0,1) for x in data['full',mode][key][1:]))
                if key[1]=='sum':
                    ref = published[key[0]]
                    c = 4*math.pi**2
                    bare_cdr = c*(bare[3]+bare[2]*(float(ref['A1'])/float(ref['A0'])+math.log(4*math.pi)
                                                   -0.5772156649015329-math.log(mu**2/mt**2)))
                    for got, label in [(c*bare[2],'B_h_m1'),(bare_cdr,'B_h_0'),(c*diff[2],'ren_B_h_0')]:
                        close(got,float(ref[label]),tol=6e-11)
    point = buccioni_point()
    gg = {mode:evaluate(full_g,[point],175.,125.,work/f'buccioni-{mode}.log',64,projector=mode)
          for mode in (2,3,0,1)}
    for key, val in gg[0].items():
        literature['gg',*key] = (val[0],*(x for mode in (2,3,0,1) for x in gg[mode][key][1:]))
    # The authors give y_t to four decimals in the paper. Their tutorial specifies this rational value.
    norm = (4*math.pi*0.118)**3*(82979727/120018599)**2/256
    _, double, single, finite = gg[0]['buccioni','sum']
    for a,b in zip([double,single,finite-math.pi**2*double/6],[-.75348873e-7,1.3691456e-7,.82613668e-7]):
        close(norm*a,b,tol=5e-8)
    for name, prefix, keys, rows in [('qq_heavy','heavy',['point','helicity'],heavy_rows),
                                     ('literature_madloop','full',['channel','point','helicity'],literature)]:
        cols = [f'{prefix}_{scheme}_{part}_eps_{k}' for scheme in ('bare','ren') for part in ('re','im') for k in POWERS]
        write_table(work/(name+'.csv'),[*keys,'born',*cols],rows,keys)
    scalar_checks(mg5,work,groups)
    print('Verified 136 closed-top rows, 68 full literature-point rows, the published values and eight scalar sets.')


if __name__ == '__main__':
    main()
