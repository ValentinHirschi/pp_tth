"""Sew the fixed events directly from their Feynman-parameter kernels and verify the results."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import assemble as a
from map_graphs import read


def compare(event, count, run, result):
    source = read(a.FIX/'production-and-refinements.json.gz')[a.CASE[event][0]]
    orbits = result['flavour_orbits']
    expected_ids = set(orbits) if count=='one' else {u for f in orbits.values() for u in f.values()}
    identity = {other:one for one,flavours in orbits.items() for other in flavours.values()}
    n = 1 if count=='one' else 5
    a.require(set(run['scales'])==set(source['scales']) and run['orders']==list(range(-4,2)), 'regenerated scales/depth differ')
    maximum = 0.
    for mu,sc in run['scales'].items():
        label='mu2_1' if float(mu)==1. else 'mu_mt'
        ref=result['events'][event][label]
        a.require(set(sc['graphs'])==expected_ids and sc['closed_flavours']==n, 'regenerated directed flavour set differs')
        a.require(abs(sc['born_colour_summed']-ref['born'])<2e-14*ref['born'], 'regenerated Born differs')
        for uid,graph in sc['graphs'].items():
            base=ref['graphs'][identity[uid]]
            a.require(graph['word']==base['top_word'] and abs(complex(*graph['kappa'])-complex(*base['kappa']))<1e-14 and graph['weight']==base['weight'],
                      'regenerated directed colour/weight assignment differs')
            for scheme in ('raw','exp'):
                for j in range(5):
                    obs=complex(graph['two_re_'+scheme][j],graph['two_im_'+scheme][j]); v=complex(*base[scheme][j]); diff=abs(obs-v)
                    a.require(diff<5e-8*abs(v)+1e-17, 'regenerated graph coefficient differs')
                    maximum=max(maximum,diff)
        for scheme in ('raw','exp'):
            target=ref['schemes'][scheme]['unit_nl_2B_M2' if count=='one' else 'nl5_2B_M2']
            for j,v in enumerate(target):
                native=sc['total_native']; obs=complex(native['two_re_'+scheme][j],native['two_im_'+scheme][j]); expect=complex(*v)
                a.require(abs(obs-expect)<5e-8*abs(expect)+1e-17, 'regenerated class total differs')
        for word,current in sc['one_loop_current_per_word'].items():
            ref_h=source['scales'][mu]['currents'][word]
            expected={j:2*complex(*v) for j,v in enumerate(ref_h,-4)}
            ex=a.shift(expected,a.GAMMA,powers=range(-4,2))
            for p in range(-4,2):
                actual=complex(current['two_re_exp'][p+4],current['two_im_exp'][p+4]);
                a.require(abs(actual-ex[p])<5e-8*abs(ex[p])+2e-16, 'wrong single-loop Euler factor')
    return maximum


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new output directory')
    parser.add_argument('--event',choices=['archived','authors','both'],default='both')
    parser.add_argument('--flavours',choices=['one','five','both'],default='one')
    parser.add_argument('--fresh',action='store_true',help='integrate central N44 kernels once per event before sewing')
    args=parser.parse_args()
    out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    reference=read(HERE/'results.json')
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def run(cmd):
        t=time.monotonic();subprocess.run([str(x) for x in cmd],check=True,env=env,cwd=ROOT);return time.monotonic()-t
    census=out/'census.json'
    timing={'census':run([sys.executable,'-B',HERE/'census.py',a.FIX/'qqbar-native-one.json.gz',a.FIX/'qqbar-native-five.json.gz',census])}
    for ev in (('archived','authors') if args.event=='both' else (args.event,)):
        point='archived' if ev=='archived' else a.FIX/'authors-point.json'
        kernel=ROOT/'benchmarks/gg-factorized-top-current/fixtures/archived-weights.json.gz' if ev=='archived' else a.FIX/'authors-kernels.json.gz'
        for i,count in enumerate(('one','five') if args.flavours=='both' else (args.flavours,)):
            stem=f'{ev}-{count}';dest=out/f'{stem}.json.gz'; extra=['--kernels',kernel]
            if args.fresh and i==0:
                kernel=out/f'{ev}-fresh-N44-kernels.json.gz';extra=['--fresh','44,prod','--save-kernels',kernel]
            timing[stem]=run([sys.executable,'-B',HERE/'bridge.py','--point',point,*extra,'--routes',a.FIX/f'qqbar-native-{count}.json.gz',
                              '--census',census,'--select',f'selected_{count}','--out',dest])
            diff=compare(ev,count,read(dest),reference)
            print(f'{stem} passed both measures, scales and signed projections. Largest graph difference {diff:.3e} GeV^-2.',flush=True)
    (out/'timing.json').write_text(json.dumps(timing,indent=2)+'\n')
    print(json.dumps(timing))


if __name__=='__main__':
    main()
