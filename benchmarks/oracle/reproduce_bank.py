#!/usr/bin/env python3
"""Compute raw dimensionally regulated unit corners through epsilon^0 with OneLOop."""
import argparse
import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
import json
import re
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
getcontext().prec = 75
GAMMA = D('0.577215664901532860606512090082402431042159335939923598805767234884867726')
PI = D('3.141592653589793238462643383279502884197169399375105820974944592307816406')
COLS = ['raw_m2_re','raw_m2_im','raw_m1_re','raw_m1_im','raw_0_re','raw_0_im']


def dec(r):
    return D(r.numerator)/D(r.denominator)


def charts():
    events = json.loads((HERE.parent/'one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
    result = {}
    mt = F('173.3')
    def dot(u,v):
        return u[0]*v[0] - sum(x*y for x,y in zip(u[1:],v[1:]))
    for event in events:
        a,b,t,u,_ = [[F(x)/mt for x in p] for p in event['momenta_E_px_py_pz_GeV']]
        result[event['id']] = [1,(125/mt)**2,2*dot(a,b),*(1-2*dot(beam,top) for beam in (a,b) for top in (t,u))]
    # Exact authors' AMF input, including its rationalized mt² (Eq. 8.1 is rounded to mt=175).
    m2 = F(526133493760001,17179869184)
    s12,s13,s14,s23,s24,s34 = [F(1000000),-F(15393705013,47152),-F(39849685741,932940),
                                -F(21485226445,77264),-F(48342263815,112029),F(83218910153,383674)]
    h = (s12+s13+s14+s23+s24+s34)/m2 - 4
    result['authors'] = [1,h,*(v/m2 for v in (s12,s13,s14,s23,s24))]
    return result


def nearby_charts(physical=False):
    anchor = charts()['authors']
    result = {}
    for step in (1,2,3):
        coordinates = anchor.copy()
        coordinates[2] += F(step,1000 if physical else 50)
        label = 's' if physical else 'cont'
        result[f'authors_{label}{step}'] = coordinates
    return result


MIXED_DIRECTION = (F(1), F(1,3), -F(1,4), F(1,5), -F(1,6))


def mixed_charts():
    anchor = charts()['authors']
    return {f'authors_mix{k}':[*anchor[:2],*(v+F(k,1000)*d for v,d in zip(anchor[2:],MIXED_DIRECTION))]
            for k in (1,2,3)}


def key_hash(key):
    return sha256(json.dumps(key,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def geometry(key, x):
    masses = tuple(F({'zero':0,'top':1}[m]) for m in key['masses'])
    sq = [[F(0) for _ in masses] for _ in masses]
    for (i,j), coeffs in zip(combinations(range(len(masses)),2),key['intervals'],strict=True):
        sq[i][j] = sq[j][i] = sum(c*v for c,v in zip(coeffs,x,strict=True))
    return masses,sq


def cayley(m,sq):
    n = len(m)
    matrix = [[sq[i][j]-m[i]-m[j] for j in range(n)] for i in range(n)]
    rows = [r+[F(1)] for r in matrix]
    for col in range(n):
        pivot = next((i for i in range(col,n) if rows[i][col]),None)
        if pivot is None:
            raise ValueError('singular modified Cayley at pentagon point')
        rows[col],rows[pivot] = rows[pivot],rows[col]
        factor = rows[col][col]
        rows[col] = [v/factor for v in rows[col]]
        for i in range(n):
            if i != col:
                factor = rows[i][col]
                rows[i] = [a-factor*b for a,b in zip(rows[i],rows[col])]
    weights = [r[-1] for r in rows]
    if any(sum(a*b for a,b in zip(r,weights))!=1 for r in matrix):
        raise ArithmeticError('modified Cayley solution failed exact residual check')
    return weights


def olo_args(m,sq,slots):
    n = len(slots)
    # q1..q4 follow adjacent propagator differences. The last two box inputs are s12,s23.
    pairs = {1:[],2:[(0,1)],3:[(0,1),(1,2),(2,0)],
             4:[(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)]}[n]
    q = [sq[slots[i]][slots[j]] for i,j in pairs]
    return n,tuple(q+[F(0)]*(6-len(q))),tuple([m[i] for i in slots]+[F(0)]*(4-n))


def routes(m,sq,slots):
    if len(slots)<4:
        return slots, slots[::-1]
    # OneLOop assumes hard box diagonals. Put soft/collinear on-shell pairs
    # on polygon edges; a generic permutation can otherwise select the wrong IR formula.
    safe=[]
    for order in permutations(slots):
        diagonals = ((order[0],order[2]),(order[1],order[3]))
        if all(sq[i][j] and (m[i]*m[j] or sq[i][j]!=m[i]+m[j]) for i,j in diagonals):
            safe.append(order)
    if not safe:
        raise ValueError('No hard-diagonal ordering for box')
    return safe[0],safe[-1]


def collect_jobs(banks,coordinates):
    jobs, rows = {}, {}
    for name,x in coordinates.items():
        for channel in ('qqbar','gg'):
            for col,key in enumerate(banks[channel]):
                m,sq = geometry(key,x)
                ids = list(range(len(m)))
                if len(m)==5:
                    terms = [(weight,[i for i in ids if i!=j]) for j,weight in enumerate(cayley(m,sq))]
                else:
                    terms = [(F(1),ids)]
                variants = []
                for permute in (False,True):
                    expansion = []
                    for weight,slots in terms:
                        order = routes(m,sq,slots)[int(permute)]
                        args = olo_args(m,sq,order)
                        idx = jobs.setdefault(args,len(jobs))
                        expansion.append((dec(weight),idx))
                    variants.append(expansion)
                rows[name,channel,col] = (key, variants)
    return jobs,rows


def run_library(mg5,work,jobs,kind):
    lib = mg5.parent.parent/'vendor'/'CutTools'/'includects'
    executable = work/f'scalar-{kind}'
    subprocess.run(['gfortran',f'-DREAL_KIND={kind}','-I',str(lib),str(HERE/'scalar_bank.F90'),
                    str(lib/'libcts.a'),'-o',str(executable)],cwd=work,check=True)
    lines = [f'{idx} {n} '+ ' '.join(format(dec(v),'.45E') for v in (*q,*m)) for (n,q,m),idx in jobs.items()]
    path = work/f'oneloop-{kind}.log'
    with path.open('w') as output:
        subprocess.run([str(executable)],cwd=work,input='\n'.join(lines)+'\n',text=True,stdout=output,
                       stderr=subprocess.STDOUT,check=True)
    out = {}
    for line in path.read_text().splitlines():
        parts = line.split()
        if parts and parts[0]=='SCALAR':
            out[int(parts[1])] = tuple(map(D,parts[2:]))
    if len(out)!=len(jobs) or any(not x.is_finite() for row in out.values() for x in row):
        raise ValueError(f'Incomplete or nonfinite OneLOop output in {path}')
    return out


def raw(expansion, integral):
    v = [sum(weight*integral[idx][i] for weight,idx in expansion) for i in range(6)]
    # OneLOop normalizes by 1/r_Gamma. Undo it before the independent contraction.
    r2 = GAMMA**2/2 - PI**2/12
    return [*v[:2],*(v[i+2]-GAMMA*v[i] for i in (0,1)),
            *(v[i+4]-GAMMA*v[i+2]+r2*v[i] for i in (0,1))]


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('mg5',type=Path,help='MG5 bin/mg5_aMC with bundled CutTools/OneLOop built')
    args.add_argument('work',type=Path,help='empty output directory for tables and diagnostic logs')
    points = args.add_mutually_exclusive_group()
    points.add_argument('--mixed',action='store_true',help='three physical simultaneous five-invariant displacements')
    points.add_argument('--nearby',action='store_true',help='three off-anchor ds=k/50 events at fixed h and transfers')
    points.add_argument('--physical-nearby',action='store_true',help='three real off-anchor ds=k/1000 events')
    opts = args.parse_args()
    work=opts.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    if any(work.iterdir()):
        args.error('use an empty output directory')
    banks=json.loads((HERE.parent/'master-bank-keys.json').read_text())
    if (len(banks['qqbar']),len(banks['gg']))!=(33,82):
        raise ValueError('Unexpected common-bank rank')
    if opts.mixed:
        coords,name = mixed_charts(),'ordered_scalar_authors_mixed.csv'
    elif opts.physical_nearby:
        coords,name = nearby_charts(True),'ordered_scalar_authors_physical.csv'
    elif opts.nearby:
        coords,name = nearby_charts(),'ordered_scalar_authors_nearby.csv'
    else:
        coords,name = charts(),'ordered_scalar_bank.csv'
    jobs,rows=collect_jobs(banks,coords)
    source=opts.mg5.resolve().parent.parent/'vendor'/'CutTools'/'src'/'avh'/'avh_olo.f90'
    content=source.read_bytes()
    version=re.search(rb'This file is part of OneLOop-([0-9.]+[0-9])',content)
    if not version:
        raise ValueError('unable to identify the bundled OneLOop release')
    (work/'oneloop-provenance.json').write_text(json.dumps({
        'version':version.group(1).decode(),'source':'vendor/CutTools/src/avh/avh_olo.f90',
        'source_sha256':sha256(content).hexdigest()},indent=2)+'\n')
    low = run_library(opts.mg5.resolve(),work,jobs,8)
    high = run_library(opts.mg5.resolve(),work,jobs,16)
    results = work/name
    worst = {'double':(D(0),''),'permuted_quad':(D(0),'')}
    with results.open('w',newline='') as file:
        writer = csv.writer(file,lineterminator='\n')
        writer.writerow(['point','channel','column','lines','key_sha256',*COLS])
        for (point,channel,col),(key,variants) in rows.items():
            base=raw(variants[0],high)
            for method,other in [('double',raw(variants[0],low)),('permuted_quad',raw(variants[1],high))]:
                error=max(abs(x-y)/max(D(1),abs(x)) for x,y in zip(base,other))
                if error>worst[method][0]:
                    worst[method]=(error,f'{point}/{channel}/{col}')
            writer.writerow([point,channel,col,len(key['masses']),key_hash(key),*(format(x,'.30e') if x else '0' for x in base)])
    print(f'{len(rows)} ordered rows, {len(jobs)} distinct OneLOop argument lists in each precision')
    print({k:(str(e),w) for k,(e,w) in worst.items()})


if __name__=='__main__':
    main()
