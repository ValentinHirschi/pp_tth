#!/usr/bin/env python3
"""Independent positive Laurent orders from equal-unit and massless A0/B0 Feynman parameters."""
import argparse
import csv
from functools import lru_cache
import json
from pathlib import Path
import sys

import mpmath as mp
sys.dont_write_bytecode = True
from reproduce_bank import HERE, charts, geometry, key_hash, mixed_charts, nearby_charts

mp.mp.dps = 75


def real(value):
    return mp.mpf(value.numerator)/value.denominator


def exp_series(log_series):
    out = [mp.mpf(1)]
    for n in range(1,len(log_series)):
        out.append(sum(k*log_series[k]*out[n-k] for k in range(1,n+1))/n)
    return out


GAMMA = exp_series([0,-mp.euler,*( (-1)**k*mp.zeta(k)/k for k in range(2,5))])


@lru_cache(maxsize=None)
def nodes(divisions):
    """Stable t and 1-t at both ends of the tanh-sinh map."""
    out=[]
    for i in range(-5*divisions,5*divisions+1):
        u=mp.mpf(i)/divisions
        w=mp.exp(-mp.pi*abs(mp.sinh(u)))
        lo,hi=w/(1+w),1/(1+w)
        t,v=(lo,hi) if i<0 else (hi,lo)
        out.append((t,v,mp.log(t),mp.log(v),mp.pi*mp.cosh(u)*t*v/divisions))
    return out


def bubble(s,m0,m1,divisions):
    logarithms=[mp.mpf(0)]*5
    if s==0:
        if m0==m1==0:
            return [mp.mpf(0)]*5
        if m0==m1:
            logarithms[0]=1
        else:
            logarithms=[(-1)**k*mp.factorial(k) for k in range(5)]
    else:
        # f(x)=m0*x+m1*(1-x)-s*x*(1-x). Factor exact endpoint zeros first.
        if m1==0:
            roots=[mp.mpf(0),1-m0/s]
        elif m0==0:
            roots=[mp.mpf(1),m1/s]
        elif 1-4/s>=0:
            d=mp.sqrt(1-4/s)
            roots=[(1-d)/2,(1+d)/2]
        else:
            roots=[]
        splits=sorted({mp.mpf(0),mp.mpf(1),*(r for r in roots if 0<r<1)})
        for start,end in zip(splits,splits[1:]):
            width=end-start
            mid=(end+start)/2
            fmid=m0*mid+m1*(1-mid)-s*mid*(1-mid)
            phase=-mp.pi*1j if fmid<0 else 0
            log_width=mp.log(width)
            for t,v,log_t,log_v,weight in nodes(divisions):
                if roots:
                    value=mp.log(abs(s))+phase
                    for r in roots:
                        if r==start:
                            value+=log_width+log_t
                        elif r==end:
                            value+=log_width+log_v
                        elif r<start:
                            value+=mp.log(start-r+width*t)
                        else:
                            value+=mp.log(r-end+width*v)
                else:
                    x=start+width*t
                    y=1-end+width*v
                    value=mp.log(m0*x+m1*y-s*x*y)+phase
                term=width*weight
                for k in range(5):
                    logarithms[k]+=term
                    term*=value
    integral=[(-1)**k*v/mp.factorial(k) for k,v in enumerate(logarithms)]
    return [sum(GAMMA[k]*integral[n-k] for k in range(n+1)) for n in range(5)]


@lru_cache(maxsize=None)
def scalar(m,q):
    # Entries are ordered ε^-1, ε^0, ε^1, ε^2, ε^3.
    if len(m)==1:
        return [sum(GAMMA[:n+1]) for n in range(5)], [mp.mpf(0)]*5
    s=real(q)
    a,b=map(real,m)
    old=bubble(s,a,b,8)
    for divisions in (16,32,64,128):
        current=bubble(s,a,b,divisions)
        errors=[abs(v-w) for v,w in zip(current,old)]
        if all(err<=mp.mpf('1e-43')*max(1,abs(v)) for err,v in zip(errors,current)):
            if a==b==0 and s!=0:
                # Γ(1+ε)Γ(1−ε)^2/Γ(1−2ε)/(1−2ε) × (−s−i0)^−ε.
                L=mp.log(abs(s))+(-mp.pi*1j if s>0 else 0)
                logs=[0,-mp.euler+2-L,*(((-1)**k+2-2**k)*mp.zeta(k)/k+mp.mpf(2)**k/k for k in range(2,5))]
                analytic=exp_series(logs)
                if max(abs(v-w)/max(1,abs(v)) for v,w in zip(current,analytic))>mp.mpf('1e-43'):
                    raise ValueError('Massless all-orders gamma-function check disagrees')
            return current,errors
        old=current
    raise ValueError(f'Log-moment quadrature failed for s={s}, masses {m}')


def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('output',type=Path)
    events=pa.add_mutually_exclusive_group()
    events.add_argument('--mixed',action='store_true',help='three simultaneous five-invariant displacements')
    events.add_argument('--nearby',action='store_true',help='three physical ds=k/1000 endpoints')
    pa.add_argument('--raw-table',type=Path,help='independent OneLOop table with the same point and column keys')
    args=pa.parse_args()
    banks=json.loads((HERE.parent/'master-bank-keys.json').read_text())
    if args.mixed:
        coordinates,default_table=mixed_charts(),'ordered_scalar_authors_mixed.csv'
    elif args.nearby:
        coordinates,default_table=nearby_charts(True),'ordered_scalar_authors_physical.csv'
    else:
        coordinates,default_table=charts(),'ordered_scalar_bank.csv'
    with (args.raw_table or HERE/default_table).open() as f:
        known={(r['point'],r['channel'],int(r['column'])):r for r in csv.DictReader(f)}
    results=[]
    for point,coords in coordinates.items():
        for channel in ('qqbar','gg'):
            for i,key in enumerate(banks[channel]):
                m,dist=geometry(key,coords)
                if len(m)>2:
                    continue
                q=dist[0][1] if len(m)==2 else 0
                values,errors=scalar(m,q)
                finite=known[point,channel,i]
                for word,v in zip(('m1','0'),values[:2]):
                    got=mp.mpc(finite[f'raw_{word}_re'],finite[f'raw_{word}_im'])
                    if abs(v-got)>mp.mpf('1e-28')*max(1,abs(v)):
                        raise ValueError(f'OneLOop lower order differs for {point}/{channel}/{i}')
                row=[point,channel,i,len(m),key_hash(key)]
                for v in values[2:]:
                    row.extend(mp.nstr(z,46) for z in (mp.re(v),mp.im(v)))
                # Empirical order-doubling differences plus a floor larger than rounding in the table.
                row.extend(mp.nstr(max(err,mp.mpf('1e-43')*max(1,abs(v))),5) for err,v in zip(errors[2:],values[2:]))
                results.append(row)
    with args.output.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['point','channel','column','lines','key_sha256',
          *(f'raw_p{k}_{p}' for k in (1,2,3) for p in ('re','im')),*(f'err_p{k}' for k in (1,2,3))]);w.writerows(results)
    print(f'{len(results)} elementary rows through epsilon^3, {scalar.cache_info().currsize} unique parameter polynomials')


if __name__=='__main__':
    main()
