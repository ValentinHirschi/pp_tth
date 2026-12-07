#!/usr/bin/env python3
"""Full signed off/on-counterterm MadLoop references at the exact ancillary point."""
import argparse
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from reproduce import HERE, close, evaluate
from reproduce_bank import charts, mixed_charts, nearby_charts
from reproduce_full import POWERS


def kinematics(coordinates):
    m2 = Fraction(526133493760001, 17179869184)
    _, h, s, t13, t14, t23, t24 = coordinates
    mt, mh = math.sqrt(m2), math.sqrt(m2*h)
    energy = math.sqrt(s*m2)
    beam = energy/2
    def top(ta, tb):
        return float((2-ta-tb)*m2)/(2*energy), float((ta-tb)*m2)/(2*energy)
    et, zt = top(t13, t23)
    eu, zu = top(t14, t24)
    xt = math.sqrt(et*et-zt*zt-m2)
    dot = float((h+2-s-t13-t14-t23-t24)*m2/2)
    xu = (et*eu-zt*zu-dot)/xt
    yu = math.sqrt(eu*eu-zu*zu-xu*xu-m2)
    momenta = [(beam,0,0,beam),(beam,0,0,-beam),(et,xt,0,zt),
               (eu,xu,yu,zu),(energy-et-eu,-xt-xu,-yu,-zt-zu)]
    def minkowski(a,b):
        return a[0]*b[0]-sum(v*w for v,w in zip(a[1:],b[1:]))
    for leg,mass2 in zip(momenta,[0,0,m2,m2,h*m2]):
        if abs(minkowski(leg,leg)-mass2)>2e-10:
            raise ArithmeticError('off-shell generated leg')
    measured=[2*minkowski(momenta[0],momenta[1])/m2,
              *(1-2*minkowski(beam,top)/m2 for beam in momenta[:2] for top in momenta[2:4])]
    if any(abs(a-b)>2e-13*max(1,abs(b)) for a,b in zip(measured,[s,t13,t14,t23,t24])):
        raise ArithmeticError('generated momenta failed the invariant check')
    return mt,mh,momenta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('processes',type=Path,help='complete processes from reproduce_full.py')
    parser.add_argument('work',type=Path)
    events=parser.add_mutually_exclusive_group()
    events.add_argument('--mixed',action='store_true',help='three simultaneous five-invariant physical events')
    events.add_argument('--nearby',action='store_true',help='three nearby fixed-transfer events at mu=175 GeV')
    opt = parser.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    mt,mh,p = kinematics(charts()['authors'])
    displaced=opt.nearby or opt.mixed
    if displaced:
        charts_to_run=mixed_charts() if opt.mixed else nearby_charts(physical=True)
        pts = [(name,175.,kinematics(coords)[2]) for name,coords in charts_to_run.items()]
        filename='authors_mixed_madloop.csv' if opt.mixed else 'authors_nearby_madloop.csv'
    else:
        pts = [('mu_mt',mt,p),('mu_1GeV',1.,p)]
        filename='authors_madloop.csv'
    head = [f'full_{scheme}_{part}_eps_{k}' for scheme in ('bare','ren') for part in ('re','im') for k in POWERS]
    result = opt.work/filename
    with (HERE/'literature_madloop.csv').open() as f:
        literature = {a['helicity']:a for a in csv.DictReader(f) if a['point']=='buccioni' and a['channel']=='gg'}
    with result.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        keys = ['channel','point','helicity'] if displaced else ['point','channel','scale','mu_GeV','helicity']
        w.writerow([*keys,'born',*head])
        for channel,dirname,colors in [('qqbar','quarks',9),('gg','gluons',64)]:
            sub, = (opt.processes.resolve()/dirname/'SubProcesses').glob('P*_ttxh')
            modes={mode:evaluate(sub,pts,mt,mh,opt.work/f'{channel}-{mode}.log',colors,projector=mode)
                   for mode in (2,3,0,1)}
            for (scale,hel),values in modes[0].items():
                born=values[0]
                row=[born,*(v for mode in (2,3,0,1) for v in modes[mode][scale,hel][1:])]
                if channel=='gg' and scale=='mu_mt':
                    for value,field in zip(row,['born',*head]):
                        close(value,float(literature[hel][field]),born,tol=3e-11)
                keys = [channel,scale,hel] if displaced else ['authors',channel,scale,
                         format(next(mu for name,mu,_ in pts if name==scale),'.17g'),hel]
                w.writerow([*keys,*(format(v,'.16e') if v else '0' for v in row)])
    print(f'{result}: {len(pts)*34} signed rows for both complete channels.')


if __name__=='__main__':
    main()
