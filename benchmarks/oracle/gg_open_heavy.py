#!/usr/bin/env python3
"""Isolate massive closed QCD triangles/bubbles with H attached to the open ttbar line."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import sys

sys.dont_write_bytecode = True
from reproduce import HERE, close, edit_once, evaluate, generate
from reproduce_full import POWERS, install_projections


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5',type=Path)
    parser.add_argument('work',type=Path)
    parser.add_argument('--jobs',type=int,default=4)
    opt = parser.parse_args()
    work=opt.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    if any(work.iterdir()):
        parser.error('use an empty output directory')
    mg5=opt.mg5.resolve()
    source=mg5.parent.parent/'models'/'loop_sm'
    model=work/'massive_spectator'
    model.mkdir()
    for path in source.glob('*.py'):
        shutil.copyfile(path,model/path.name)
    # A massive bottom fermion carries the same colour and QCD vertices as a top.
    # Setting its Yukawa to zero excludes H insertions on the closed line at generation.
    restrict=edit_once((source/'restrict_default.dat').read_text(),
                       r'^(\s*5\s+)\S+(\s+# ymb\b)',r'\g<1>0.0\2')
    (model/'restrict_open_h.dat').write_text(restrict)
    os.environ['OMP_NUM_THREADS']='1'
    sub=generate(mg5,work,'restricted','g g','set(loop_pdgs)==set([5])',opt.jobs,model=str(model)+'-open_h')
    matched=(sub/'helas_calls_ampb_1.f').read_text()
    if matched.count(',R2_GGQ,R2_GGB,AMPL(')!=2 or matched.count(',R2_3GQ,AMPL(')!=2:
        raise ValueError('Unexpected rational terms in the massive open-H filter')
    install_projections(sub,True,opt.jobs,work/'bare-projectors-build.log')
    card=sub.parent.parent/'Cards'/'param_card.dat'
    card.write_text(edit_once(card.read_text(),r'^(\s*5\s+)\S+(\s+# MB\b)',r'\g<1>173.3\2'))
    inputs=json.loads((HERE.parent/'one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
    pts=[(p['id'],1.,p['momenta_E_px_py_pz_GeV']) for p in inputs]
    data={mode:evaluate(sub,pts,173.3,125.,work/f'bare-{mode}.log',64,projector=mode,zero_tolerance=1.e-25)
          for mode in (2,3)}
    with (work/'gg_open_heavy.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['point','helicity','born',*(f'open_heavy_bare_{part}_eps_{k}' for part in ('re','im') for k in POWERS)])
        for key,real in data[2].items():
            numbers=(*real,*data[3][key][1:])
            for i in (1,2,4,5):
                close(numbers[i],0,real[0],2e-10)
            if key[1]!='sum' and key[1][0]!=key[1][1]:
                for i in (3,6):
                    close(numbers[i],0,real[0],1e-25)
            w.writerow([*key,*(format(x,'.16e') if x else '0' for x in numbers)])
    print('85 signed bare open-line Higgs, massive closed QCD-loop rows')


if __name__=='__main__':
    main()
