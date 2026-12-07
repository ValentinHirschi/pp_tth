#!/usr/bin/env python3
"""Compare the CDR leading linear-light pole with independently compiled tree amplitudes."""
import argparse
import csv
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from reproduce import evaluate


def momenta(point):
    s,a,c,b,d=map(Q,point['native_chart'])
    h=Q(point['higgs_mass_squared_over_mt_squared'])
    energy=math.sqrt(s)
    def top(t1,t2):
        return float(2-t1-t2)/(2*energy),float(t1-t2)/(2*energy)
    et,zt=top(a,b)
    eu,zu=top(c,d)
    xt=math.sqrt(et*et-zt*zt-1)
    xu=(et*eu-zt*zu-float(h+2-s-a-b-c-d)/2)/xt
    yu=math.sqrt(eu*eu-zu*zu-xu*xu-1)
    return [(energy/2,0,0,energy/2),(energy/2,0,0,-energy/2),(et,xt,0,zt),
            (eu,xu,yu,zu),(energy-et-eu,-xt-xu,-yu,-zt-zu)]


def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('madloop_processes',type=Path,help='separately compiled processes from ../reproduce_full.py')
    pa.add_argument('work',type=Path)
    args=pa.parse_args()
    args.work.mkdir(parents=True,exist_ok=True)
    pointdata=json.loads((HERE/'amplitude_points.json').read_text())['points']
    with (HERE/'linear_light_interference.csv').open() as f:
        published={(r['point'],r['channel']):float(r['per_light_nh1']) for r in csv.DictReader(f)
                   if r['source']=='chen' and r['epsilon_power']=='-3'}
    results=[]
    for id,point in pointdata.items():
        if not id.startswith('chen'):
            continue
        mh=math.sqrt(Q(point['higgs_mass_squared_over_mt_squared']))
        for channel,process,colors,factor in [('qqbar','quarks',9,-8/3),('gg','gluons',64,-14)]:
            sub,=(args.madloop_processes.resolve()/process/'SubProcesses').glob('P*_ttxh')
            output=evaluate(sub,[(id,1.,momenta(point))],1.,mh,args.work/f'{id}-{channel}.log',colors)
            born=output[id,'sum'][0]
            measured=published[id,channel]/born
            discrepancy=abs(measured-factor)
            if discrepancy>3e-8:
                raise ValueError(f'{id}/{channel}: {measured} vs {factor}')
            results.append([id,channel,born,published[id,channel],factor,measured,discrepancy])
    with (args.work/'leading_born_check.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['point','channel','compiled_born','published_per_light_eps_m3','expected_ratio',
                    'published_over_compiled_born','abs_difference'])
        for point,channel,*numbers in results:
            w.writerow([point,channel,*(format(v,'.16g') for v in numbers)])
    print(f'{len(results)} Born-normalized triple poles, worst absolute ratio discrepancy {max(row[-1] for row in results):.3g}')


if __name__=='__main__':
    main()
