#!/usr/bin/env python3
"""Cross-check actual two-loop master data from the 2024 and 2026 arXiv ancillaries."""
import argparse
import ast
import csv
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
import operator
from pathlib import Path
import re
import sys

import mpmath as mp

sys.dont_write_bytecode=True
from extract_references import archive

mp.mp.dps=75
TOKEN=re.compile(r'(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z]\w*|[-+*/^()]')
OPS={ast.Add:operator.add,ast.Sub:operator.sub,ast.Mult:operator.mul,ast.Div:operator.truediv,ast.Pow:operator.pow}


def clean(txt):
    return re.sub(r'\(\*.*?\*\)','',txt.replace('\\\n',''),flags=re.DOTALL).strip()


def expression(txt,values=None):
    """Accept only arithmetic, constants and listed numerical F[w,n] values."""
    txt=re.sub(r'`{1,2}(?:[+-]?(?:\d+\.?\d*|\.\d+))?','',txt).replace('*^','e')
    txt=txt.replace(r'\[Pi]','Pi').replace('Zeta[3]','zeta3')
    txt=re.sub(r'F\[\s*(\d+)\s*,\s*(\d+)\s*\]',r'F\1_\2',txt)
    tokens=TOKEN.findall(txt)
    if ''.join(tokens)!=re.sub(r'\s+','',txt):
        raise ValueError(f'unrecognized Mathematica syntax in {txt[:100]}')
    symbols={'I':mp.j,'Pi':mp.pi,'zeta3':mp.zeta(3)}
    if values:
        symbols.update(values)
    translated=[]
    previous_factor=False
    for i,t in enumerate(tokens):
        isnumber=t[0].isdigit() or t[0]=='.'
        atomic=t[0].isalpha() or isnumber
        if previous_factor and (atomic or t=='('):
            translated.append('*')
        if isnumber:
            name=f'number{i}'
            symbols[name]=mp.mpf(t)
            translated.append(name)
        else:
            translated.append('**' if t=='^' else t)
        previous_factor=atomic or t==')'
    def evaluate(node):
        if isinstance(node,ast.Name) and node.id in symbols:
            return symbols[node.id]
        if isinstance(node,ast.UnaryOp) and type(node.op) in (ast.UAdd,ast.USub):
            v=evaluate(node.operand)
            return v if isinstance(node.op,ast.UAdd) else -v
        if isinstance(node,ast.BinOp) and type(node.op) in OPS:
            return OPS[type(node.op)](evaluate(node.left),evaluate(node.right))
        raise ValueError('unsupported ancillary arithmetic')
    return evaluate(ast.parse(''.join(translated),mode='eval').body)


def numeric_vector(content):
    rows=re.findall(r'\{([^{}]+)\}',clean(content))
    out=[[expression(v) for v in row.split(',')] for row in rows]
    if any(len(row)!=5 for row in out):
        raise ValueError('expected powers zero through four in canonical master data')
    return out


def ratio_point(t):
    return {k:str(Q(v.strip('()').replace('(','').replace(')',''))) for k,v in
            re.findall(r'(v12|v23|v34|v45|v15|mTsq|qsq)\s*->\s*([-()\d/]+)',t)}


def exponential(values):
    out=[mp.mpf(1)]
    for n in range(1,len(values)):
        out.append(sum(k*values[k]*out[n-k] for k in range(1,n+1))/n)
    return out


def sunset(q):
    # Three massless internal lines in T2 sector 50, including the canonical prefactor.
    s=mp.mpf(q.numerator)/q.denominator
    coefficients=[0,-2*(mp.log(s)-mp.j*mp.pi+mp.euler)]
    coefficients.extend(((-2)**k+3-3**k)*mp.zeta(k)/k for k in (2,3,4))
    return [-x/2 for x in exponential(coefficients)]


def convert_orders(series,gamma):
    return [sum(series[k]*gamma**(n-k)/mp.factorial(n-k) for k in range(n+1)) for n in range(5)]


def main():
    pa=argparse.ArgumentParser(description=__doc__)
    pa.add_argument('archives',type=Path)
    pa.add_argument('output',type=Path)
    pa.add_argument('--download',action='store_true')
    pa.add_argument('--all-t1-s4',type=Path,help='also export all 555 T1 entries from both sources at s4')
    arg=pa.parse_args()
    arg.output.mkdir(parents=True,exist_ok=True)
    hashes={}
    def source(t,tag):
        data=t.extractfile(tag).read()
        hashes[tag]=sha256(data).hexdigest()
        return data.decode()
    ranks={'T1':111,'T2':19,'ZT2':19}
    with archive(arg.archives,'2312.08131v2',arg.download) as t:
        points=[ratio_point(r) for r in re.findall(r'\{([^{}]+)\}',clean(source(t,'anc/points.m')))]
        reference={(family,k):numeric_vector(source(t,f'anc/{family}/benchmarks/s{k}.m'))
                   for family in ranks for k in (1,2,3,4)}
        for family,count in ranks.items():
            if any(len(reference[family,k])!=count-int(family=='ZT2' and k==4) for k in (1,2,3,4)):
                raise ValueError('master ordering/rank mismatch')
        for family in ranks:
            source(t,f'anc/{family}/basis.m')
    with archive(arg.archives,'2611.12661v1',arg.download) as t:
        funcs=clean(source(t,'ancillary/funcs.m'))
        fv={f'F{a}_{b}':expression(expr) for a,b,expr in
            re.findall(r'F\[\s*(\d+)\s*,\s*(\d+)\s*\]\s*->\s*([^,}]+)',funcs)}
        if len(fv)!=211:
            raise ValueError('expected all 211 published function values')
        projected={}
        for w in range(5):
            filename='pentagonbasis_weight0.m' if w==0 else f'pentagonBasis_weight{w}.m'
            body=clean(source(t,'ancillary/'+filename)).strip()[1:-1]
            tags=list(re.finditer(r'master\[(T0|T1|T2|ZT2),(\d+),(\d+)\]->',body))
            for j,tag in enumerate(tags):
                family,n,weight=tag.groups()
                if family=='T0':
                    continue
                stop=tags[j+1].start() if j+1<len(tags) else len(body)
                projected[family,int(n),int(weight)]=expression(body[tag.end():stop].rstrip(','),fv)
        if len(projected)!=sum(ranks.values())*5:
            raise ValueError('incomplete 2026 two-loop function projection')
        for family in ranks:
            # The recent authors explicitly identify these as the earlier input benchmarks.
            repeated=numeric_vector(source(t,f'ancillary/numeric/{family}.m'))
            earlier=reference[family,4]
            if repeated[:len(earlier)]!=earlier or len(repeated)!=ranks[family]:
                raise ValueError('2026 numeric comparison input disagrees with the independent archive')
            if family=='ZT2':
                # The 2024 v2 archive really stops at row 18 here. Preserve the separate provenance.
                earlier.append(repeated[-1])
        source(t,'ancillary/benchmark.m')
    worst={'scaled':mp.mpf(0),'absolute':mp.mpf(0)}
    locations={}
    by_family={}
    converted={}
    for family,rank in ranks.items():
        for n in range(1,rank+1):
            series=[projected[family,n,w] for w in range(5)]
            converted[family,n]=convert_orders(series,-2*mp.euler)
            for w,(got,ref) in enumerate(zip(converted[family,n],reference[family,4][n-1])):
                delta=abs(got-ref)
                scaled=delta/max(1,abs(ref))
                by_family[family]=max(by_family.get(family,mp.mpf(0)),scaled)
                for key,x in [('scaled',scaled),('absolute',delta)]:
                    if x>worst[key]:
                        worst[key],locations[key]=x,[family,n,w]
    if worst['scaled']>mp.mpf('1e-10'):
        raise ValueError(f'2026 independent evaluation failed {worst}, {locations}')
    analytic_max=mp.mpf(0)
    for k,p in enumerate(points,1):
        expected=sunset(Q(p['v45']))
        residual=max(abs(g-w)/max(1,abs(w)) for g,w in zip(reference['T2',k][0],expected))
        analytic_max=max(analytic_max,residual)
    if analytic_max>mp.mpf('1e-26'):
        raise ValueError(f'analytic two-loop sunset normalization/branch disagreement {analytic_max}')
    # T2 is a complete penta-bubble family, with selected eight-line T1 and crossed ZT2 top sectors.
    selection={'T2':range(1,20),'T1':range(109,112),'ZT2':(18,19)}
    def write_samples(path,points_to_write,families):
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open('w',newline='') as f:
            writer=csv.writer(f,lineterminator='\n')
            writer.writerow(['point','family','one_based_master','weight','source_numeric','ancillary_re','ancillary_im',
                             'pentagonfunctions_re','pentagonfunctions_im'])
            for k,family in product(points_to_write,families):
                indices=families[family]
                for n in indices:
                    for w,z in enumerate(reference[family,k][n-1]):
                        other=converted[family,n][w] if k==4 else None
                        origin='2611.12661v1/numeric' if (family,k,n)==('ZT2',4,19) else '2312.08131v2'
                        writer.writerow([f's{k}',family,n,w,origin,mp.nstr(z.real,27),mp.nstr(z.imag,27),
                                         mp.nstr(other.real,17) if other is not None else '',
                                         mp.nstr(other.imag,17) if other is not None else ''])
    write_samples(arg.output/'planar_master_samples.csv',(1,2,3,4),selection)
    if arg.all_t1_s4:
        write_samples(arg.all_t1_s4,(4,),{'T1':range(1,ranks['T1']+1)})
    report={'sources':['https://arxiv.org/src/2312.08131v2','https://arxiv.org/src/2611.12661v1'],
            'counts':{'T1':111,'T2':19,'ZT2':19,'independent_two_loop_masters':127,
                      '2026_function_inputs':len(fv),'weights_compared_against_2024_ancillary':len(projected)-5,'additional_weights_against_2026_numeric_missing_from_2024':5},
            'weight_range':[0,4],'points':{f's{i}':p for i,p in enumerate(points,1)},
            'chart':'all incoming p1=top,p2=H,p3=antitop,p4,p5=incoming partons; vij=2*pi.pj',
            'measure':'one factor d^D l/(i*pi^(D/2)) per loop and +i0; published canonical numerator factors included; 2024 gives no exp(EulerGamma*epsilon) per loop',
            '2026_normalization':'multiply its master series by exp(-2*EulerGamma*epsilon) before comparison with the 2024 two-loop raw measure',
            'independent_2026':'arithmetic reconstruction from funcs.m and pentagonBasis_weight*.m; numeric/*.m repeats the 2024 input except ZT2 master 19 at s4, absent from the earlier v2 archive and reported separately',
            'max_scaled':float(worst['scaled']),'max_absolute':float(worst['absolute']),'worst_locations':locations,
            'maximum_scaled_by_family':{key:float(v) for key,v in by_family.items()},
            'denominator':'abs(z_2026-z_2024)/max(1,abs(z_2024))',
            'analytic_sunset_all_4_points_all_5_weights_max_scaled':float(analytic_max),
            'analytic_sunset':'T2 master 1, rho2*rho5*rho6, times epsilon*(1-3eps)*(2-3eps)*(1-2eps)/v45. Equals -1/2*(-v45-i0)^(-2eps)*Gamma(1+2eps)*Gamma(1-eps)^3/Gamma(1-3eps).',
            'sha256_archived_members':hashes}
    (arg.output/'planar_master_validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(f'{len(projected)-5} weights compared across both releases and 5 against the later comparison input. '
          f'Maximum scaled difference {float(worst["scaled"]):.4g}. Exact sunset {float(analytic_max):.4g}.')


if __name__=='__main__':
    main()
