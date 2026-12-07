#!/usr/bin/env python3
"""Compare raw ordered one-loop Laurent coefficients and record absolute numerical errors."""
import argparse
import csv
from decimal import Decimal as D
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
from reproduce_bank import HERE, COLS, PI, GAMMA, charts, collect_jobs, dec, geometry, key_hash, mixed_charts, nearby_charts, olo_args, raw, routes


def read_scalars(path):
    result = {}
    for line in path.read_text().splitlines():
        words=line.split()
        if words and words[0]=='SCALAR':
            values=tuple(map(D,words[2:]))
            if len(values)!=6 or any(not v.is_finite() for v in values):
                raise ValueError(f'invalid numerical result in {path}')
            result[int(words[1])]=values
    return result


def collier_jobs(banks,coordinates):
    jobs, indices = {}, {}
    for point,x in coordinates.items():
        for channel in ('qqbar','gg'):
            for col,key in enumerate(banks[channel]):
                m,sq = geometry(key,x)
                n=len(m)
                ids=list(range(n))
                if n<5:
                    order=routes(m,sq,ids)[0]
                    _,q,masses=olo_args(m,sq,order)
                    q=q+(0,)*4
                    masses=masses+(0,)
                else:
                    # Keep soft/collinear pairs on edges for the direct E-function's routing.
                    def quality(order):
                        diag=[(order[j],order[(j+2)%5]) for j in range(5)]
                        soft=sum((m[a]==0 or m[b]==0) and sq[a][b]==m[a]+m[b] for a,b in diag)
                        return soft,sum(sq[a][b]==0 for a,b in diag)
                    order=min(permutations(ids),key=quality)
                    q=tuple(sq[order[i]][order[(i+step)%5]] for step in (1,2) for i in ids)
                    masses=tuple(m[i] for i in order)
                indices[point,channel,col]=jobs.setdefault((n,q,masses),len(jobs))
    return jobs,indices


def run_collier(installation,work,jobs):
    binary=work/'scalar-collier'
    subprocess.run(['gfortran','-I',str(installation/'include'),str(HERE/'scalar_bank_collier.f90'),
                    str(installation/'libcollier.a'),'-o',str(binary)],cwd=work,check=True)
    lines=[f'{idx} {n} '+' '.join(format(dec(v),'.45E') for v in (*q,*m)) for (n,q,m),idx in jobs.items()]
    output=work/'collier.log'
    with output.open('w') as f:
        subprocess.run([str(binary)],cwd=work,input='\n'.join(lines)+'\n',text=True,stdout=f,
                       stderr=subprocess.STDOUT,check=True)
    result=read_scalars(output)
    if len(result)!=len(jobs):
        raise ValueError('incomplete direct COLLIER output')
    return result


def norm(x,y):
    return (x*x+y*y).sqrt()


def argmax(accum,key,value,where):
    if key not in accum or value>D(accum[key]['value']):
        accum[key]={'value':str(value),'at':where}


def formula_checks(rows,coords):
    tests={}
    for p,xx in coords.items():
        s=dec(xx[2])
        bubble=rows[p,'gg',1]
        target=[0,0,1,0,2-GAMMA-s.ln(),PI]
        beta=(1-4/s).sqrt()
        logarithm=((1+beta)/(1-beta)).ln()
        massive=rows[p,'gg',31]
        tri=[0,0,0,0,(logarithm*logarithm-PI**2)/(2*s),-PI*logarithm/s]
        for kind,observed,expected in [('timelike_massless_bubble',bubble,target),('two_on_shell_gluon_massive_triangle',massive,tri)]:
            difference=max(abs(D(a)-D(b))/max(1,abs(D(b))) for a,b in zip(observed,expected))
            if difference>D('1e-29'):
                raise ValueError(f'{p}/{kind} analytic check failed: {difference}')
            argmax(tests,kind,difference,p)
    return tests


def read_table(path):
    with path.open() as f:
        return {(r['point'],r['channel'],int(r['column'])):r for r in csv.DictReader(f)}


def compare_published(path,banks,table,positive):
    lines=path.read_text().splitlines()
    start=next((i for i,line in enumerate(lines) if line.strip()=='{'),None)
    if start is None:
        raise ValueError('the published export contains no JSON object')
    # A Symbolica build can print its startup notice before the JSON on stdout.
    published=json.loads('\n'.join(lines[start:]))
    masters=published['master_rows']
    if [m['key'] for m in masters]!=banks['gg']:
        raise ValueError('published sample order differs from the frozen manifest')
    result={}
    for power in range(-2,4):
        ids=range(82) if power<=0 else [i for i,k in enumerate(banks['gg']) if len(k['masses'])<=2]
        peaks, negative_weight_peaks, outliers={},{},[]
        reference_scale=D(0)
        for i in ids:
            sample=next(v for v in masters[i]['coefficients'] if v['power']==power)
            xr,xi=D(sample['re']),D(sample['im'])
            prefix={-2:'m2',-1:'m1',0:'0'}.get(power,f'p{power}')
            entry=(table if power<=0 else positive)['authors','gg',i]
            if entry['key_sha256']!=key_hash(masters[i]['key']):
                raise ValueError(f'published column mismatch at {i}')
            ar,ai=(D(entry[f'raw_{prefix}_{part}']) for part in ('re','im'))
            delta=norm(ar-xr,ai-xi)
            argmax(peaks,'absolute_complex',delta,i)
            argmax(peaks,'normalized_complex',delta/max(1,abs(xr),abs(xi)),i)
            error=D(sample['absolute_error'])
            if power>0 and i in [0,1,2,3,4,5,6,7,12]:
                argmax(negative_weight_peaks,'absolute_complex',delta,i)
                argmax(negative_weight_peaks,'normalized_complex',delta/max(1,abs(xr),abs(xi)),i)
            if delta>error:
                outliers.append(i)
            reference_scale=max(reference_scale,error)
        result[str(power)]={'columns':len(ids),'largest':peaks,'outliers':outliers,
                            'maximum_ancillary_absolute_error':str(reference_scale)}
        if negative_weight_peaks:
            result[str(power)]['nine_epsilon_minus_one_weight_columns']=negative_weight_peaks
        if outliers:
            raise ValueError(f'published error estimate exceeded at epsilon^{power}: {outliers}')
    return {'repository':published['repository'],'source_sha256':published['original_sha256'],
            'normalization':'abs(z_oracle-z_ancillary) / max(1, abs(Re z_ancillary), abs(Im z_ancillary))',
            'outlier':'absolute complex difference exceeds supplied ancillary absolute fit error',
            'orders':result}


def gram(x):
    _,h,s,a,c,b,d=x
    rt=(1-a)*(1-b)/s-1
    ru=(1-c)*(1-d)/s-1
    transverse=((1-a)*(1-d)+(1-b)*(1-c))/(2*s)-(h+2-s-a-c-b-d)/2
    return rt*ru-transverse**2


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('oneloop_work',type=Path,help='populated output from reproduce_bank.py')
    parser.add_argument('collier',type=Path,help='COLLIER installation containing include/ and libcollier.a')
    parser.add_argument('--set',choices=('base','physical','continuation','mixed'),default='base')
    parser.add_argument('--published-values',type=Path,help='master_bank published gg ... values JSON for the authors anchor')
    parser.add_argument('--positive',type=Path,default=HERE/'ordered_elementary_positive.csv')
    opts=parser.parse_args()
    work=opts.oneloop_work.resolve()
    configurations={'base':(charts(),'ordered_scalar_bank.csv','ordered_scalar_errors.csv','scalar_bank_validation.json'),
                    'mixed':(mixed_charts(),'ordered_scalar_authors_mixed.csv','ordered_scalar_authors_mixed_errors.csv','scalar_authors_mixed_validation.json'),
                    'physical':(nearby_charts(True),'ordered_scalar_authors_physical.csv','ordered_scalar_authors_physical_errors.csv','scalar_authors_physical_validation.json'),
                    'continuation':(nearby_charts(),'ordered_scalar_authors_nearby.csv','ordered_scalar_authors_nearby_errors.csv','scalar_authors_continuation_validation.json')}
    coords,name,error_name,report_name=configurations[opts.set]
    banks=json.loads((HERE.parent/'master-bank-keys.json').read_text())
    _,ordered=collect_jobs(banks,coords)
    table=read_table(work/name)
    if table.keys()!=ordered.keys():
        raise ValueError('unexpected ordered output coverage')
    low=read_scalars(work/'oneloop-8.log')
    high=read_scalars(work/'oneloop-16.log')
    cj,indices=collier_jobs(banks,coords)
    independent=run_collier(opts.collier.resolve(),work,cj)
    maxima,by_lines,base_values={},{},{}
    with (work/error_name).open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['point','channel','column','lines','key_sha256','err_m2','err_m1','err_0'])
        for id,(key,variants) in ordered.items():
            pos='/'.join(map(str,id))
            n=len(key['masses'])
            res=raw(variants[0],high)
            base_values[id]=res
            if table[id]['key_sha256']!=key_hash(key):
                raise ValueError(f'key mismatch at {pos}')
            if any(abs(x-D(table[id][c]))>D('1e-29')*max(1,abs(x)) for x,c in zip(res,COLS)):
                raise ValueError(f'checked-in precision mismatch at {pos}')
            trials={'oneloop_binary64':raw(variants[0],low),
                    'oneloop_permuted_binary128':raw(variants[1],high),
                    'collier_binary64':raw([(D(1),indices[id])],independent)}
            errors=[D('1e-28')*max(1,norm(x,y)) for x,y in zip(res[::2],res[1::2])]
            for method,other in trials.items():
                scaled=[abs(a-b)/max(1,abs(a)) for a,b in zip(res,other)]
                which=max(range(6),key=scaled.__getitem__)
                location=f'{pos}/{COLS[which]}'
                argmax(maxima,method,scaled[which],location)
                if method=='collier_binary64':
                    argmax(by_lines,str(n),scaled[which],location)
                for k in range(3):
                    errors[k]=max(errors[k],norm(res[2*k]-other[2*k],res[2*k+1]-other[2*k+1]))
            writer.writerow([*id,n,key_hash(key),*(format(err,'.10e') for err in errors)])
    if D(maxima['collier_binary64']['value'])>D('2e-12'):
        raise ValueError('direct COLLIER precision check failed')
    report={'raw_measure':'d^D k/(i*pi^(D/2)); D=4-2*epsilon; unit mt=mu; Feynman +i0',
            'one_loop_libraries':{'OneLOop':json.loads((work/'oneloop-provenance.json').read_text()),
              'COLLIER':next(line.strip().strip('*').strip() for line in (work/'collier.log').read_text().splitlines() if 'version' in line),
              'calls':'OneLOop binary64 and binary128; COLLIER DD binary64, direct E_cll for pentagons'},
            'scope':'complete independent complex Laurent orders -2 through 0 at each point',
            'points':list(coords),'transverse_gram_in_mt_units':{p:str(dec(gram(x))) for p,x in coords.items()},
            'rows':len(table),'columns':{'gg':82,'qqbar':33},'complex_comparisons_per_method':3*len(ordered),
            'relative_component_denominator':'abs(component_trial-component_OneLOop_quad) / max(1,abs(component_OneLOop_quad))',
            'maximum_scaled_component_difference':maxima,'collier_maximum_by_propagator_count':by_lines,
            'per_row_absolute_complex_errors':'max of three comparison distances and 1e-28*max(1,abs(z_OneLOop_quad)); empirical',
            'analytic_timelike_checks':formula_checks(base_values,coords),
            'analytic_denominator':'abs(component_OneLOop_quad-component_analytic) / max(1,abs(component_analytic))'}
    if opts.published_values:
        if opts.set!='base':
            parser.error('published comparison requires --set base')
        positive=read_table(opts.positive)
        report['positive_elementary']={'rows':len(positive),'powers':[1,2,3],'working_decimal_digits':75,'quadrature':'split at all real parameter roots, tanh-sinh, nested step-halving','absolute_error':'max(order-doubling absolute complex difference, 1e-43*max(1,abs(z))); empirical',
             'physical_coefficient_epsilon_minus_one_columns':{'gg':[0,1,2,3,4,5,6,7,12],'qqbar':[0,1,2,3,4,5,6,7,10]}}
        report['authors_ancillary']=compare_published(opts.published_values,banks,table,positive)
    (work/report_name).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(f'{len(ordered)} rows: {error_name}, {report_name}')


if __name__=='__main__':
    main()
