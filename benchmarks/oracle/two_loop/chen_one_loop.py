#!/usr/bin/env python3
"""Generate signed lower-loop gg inputs for testing two-loop infrared subtraction."""
import argparse
from fractions import Fraction as Q
import csv
import json
import math
from pathlib import Path
import sys

sys.dont_write_bytecode=True
from check_leading_poles import HERE, momenta
from reproduce import evaluate


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('processes',type=Path,help='reproduce_full.py outputs including the four-flavour model')
    p.add_argument('work',type=Path)
    opt=p.parse_args()
    opt.work.mkdir(parents=True,exist_ok=True)
    points=json.loads((HERE/'amplitude_points.json').read_text())['points']
    rows=[]
    for id,point in points.items():
        if not id.startswith('chen'):
            continue
        mh=math.sqrt(Q(point['higgs_mass_squared_over_mt_squared']))
        pts=[(id,1.,momenta(point))]
        data={}
        for name in ['gluons','four']:
            sub,=(opt.processes.resolve()/name/'SubProcesses').glob('P*_ttxh')
            for part,mode in [('re',0),('im',1)]:
                data[name,part]=evaluate(sub,pts,1.,mh,opt.work/f'{id}-{name}-{part}.log',64,projector=mode)
        for key,five_real in data['gluons','re'].items():
            row={'point':id,'helicity':key[1],'born':five_real[0]}
            for part in ['re','im']:
                five=data['gluons',part][key][1:]
                four=data['four',part][key][1:]
                for k,z5,z4 in zip(['m2','m1','0'],five,four):
                    row[f'five_light_one_top_{part}_{k}']=z5
                    row[f'zero_light_one_top_{part}_{k}']=5*z4-4*z5
            rows.append(row)
    with (opt.work/'chen_gg_one_loop.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({key:(format(v,'.16e') if isinstance(v,float) and v else v) for key,v in row.items()})
    print(f'{len(rows)} signed four-point gg lower-loop helicity and sum inputs')


if __name__=='__main__':
    main()
