#!/usr/bin/env python3
"""Compare a candidate CDR Born–two-loop interference with a selected held-out reference."""
import argparse
import csv
from decimal import Decimal as D
from pathlib import Path

HERE=Path(__file__).resolve().parent
KEY=('point','channel','scheme','epsilon_power')


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scope',choices=('qq-bare','qq-uv-finite','qq-hard','qq-poles','gg-poles'))
    p.add_argument('candidate',type=Path)
    p.add_argument('--projection',choices=('five_light_one_top','n_l_only','n_l_n_h'),default='five_light_one_top')
    p.add_argument('--integration-errors',type=D,default=D(3),
                   help='allowed multiples of the Agarwal authors’ quoted numerical errors (default 3)')
    p.add_argument('--chen-tolerance',type=D,default=D('1e-7'),
                   help='extra Chen tolerance times max(1,|reference|), based on the independent pole replay')
    args=p.parse_args()
    if min(args.integration_errors,args.chen_tolerance)<0:
        p.error('tolerances must be nonnegative')
    cols={'five_light_one_top':'absolute_error_five','n_l_only':'abs_error_n_l_only','n_l_n_h':'abs_error_n_l_n_h'}
    raw=records(HERE/'linear_light_interference.csv')
    if args.scope=='qq-hard':
        refs=[dict(r,scheme='five_flavour_ms_hard',channel='qqbar',five_light_one_top=r['ms_hard_5light'],
                   n_l_only=r['ms_hard_n_l_only'],n_l_n_h=r['ms_hard_n_l_n_h'],
                   absolute_error_five=r['published_finite_abs_error'])
              for r in records(HERE/'qq_cdr_remainder.csv') if r['point'].startswith('paper') and r['epsilon_power']=='0']
    elif args.scope.startswith('qq-') and args.scope!='qq-poles':
        scheme='bare' if args.scope=='qq-bare' else 'five_flavour_uv_ren'
        refs=[r for r in raw if r['source']=='agarwal' and r['scheme']==scheme]
    else:
        channel='gg' if args.scope=='gg-poles' else 'qqbar'
        refs=[r for r in raw if r['source']=='chen' and r['channel']==channel]
    entries={}
    for r in records(args.candidate):
        key=tuple(r[n] for n in KEY)
        if key in entries:
            p.error(f'duplicate candidate key {key}')
        value=D(r[args.projection])
        if not value.is_finite():
            p.error(f'nonfinite candidate at {key}')
        entries[key]=value
    failed=[]
    peak=(D(0),None)
    for r in refs:
        key=tuple(r[n] for n in KEY)
        if key not in entries:
            p.error(f'missing candidate entry {key}')
        target=D(r[args.projection])
        error=D(r[cols[args.projection]])
        if r['point'].startswith('chen'):
            budget=error+args.chen_tolerance*max(1,abs(target))
        else:
            budget=args.integration_errors*error+D('2e-12')*max(1,abs(target))
        delta=abs(entries[key]-target)
        if delta>budget:
            failed.append((key,str(delta),str(budget)))
        score=delta/budget if budget else (D('Infinity') if delta else D(0))
        if score>peak[0]:
            peak=score,key
    print(f'{args.scope}: {len(refs)} entries; maximum fraction of comparison allowance {peak[0]:.5g}; {len(failed)} outside')
    for item in failed:
        print(item)
    raise SystemExit(bool(failed))


if __name__=='__main__':
    main()
