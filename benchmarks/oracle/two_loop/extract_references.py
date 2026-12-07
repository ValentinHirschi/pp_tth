#!/usr/bin/env python3
"""Extract and flavour-project CDR Born–two-loop interferences from primary source TeX."""
import argparse
import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re
import tarfile
from urllib.request import urlopen

getcontext().prec=45
ARCHIVES={
 '2402.03301v3':'d4d817df08d59602e03763874174baf2a8749ad11e3697ea018f61f2ae5c993f',
 '2202.02913v2':'3151e429b076dd798d29b0c57bcfe1da441ba261e6b5392c6f5ad04091a2cff2',
 '2312.08131v2':'9af1a2f774494b50a40d1d73c247a6c3b452712aba8fdf26f3152c6eeef46ba4',
 '2611.12661v1':'e1db32edd27cd888b6d383d115e7a8192f57fb7c094bc7b8569e739fa41381b3'}


def archive(directory,version,download):
    file=directory/(version+'.src')
    if not file.is_file() and download:
        directory.mkdir(parents=True,exist_ok=True)
        with urlopen('https://arxiv.org/src/'+version,timeout=60) as response:
            data=response.read()
        if sha256(data).hexdigest()!=ARCHIVES[version]:
            raise ValueError(f'checksum mismatch for arXiv:{version}')
        file.write_bytes(data)
    if sha256(file.read_bytes()).hexdigest()!=ARCHIVES[version]:
        raise ValueError(f'checksum mismatch for {file}')
    return tarfile.open(file)


def as_dec(x):
    return D(x.numerator)/D(x.denominator)


def table(path,fieldnames,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fieldnames,lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def number(text):
    if not text:
        return D(0),D(0)
    m=re.fullmatch(r'([+-]?\d+(?:\.\d+)?)(?:\((\d+)\))?',text)
    if not m:
        raise ValueError(f'cannot parse printed {text}')
    val=D(m[1])
    unit=D(1).scaleb(val.as_tuple().exponent)
    return val,(D(m[2])*unit if m[2] else unit/2)


def append(rows,point,channel,scheme,structure,k,printed):
    value,error=number(printed)
    rows.append(dict(point=point,channel=channel,scheme=scheme,structure=structure,epsilon_power=k,
                     value=str(value),absolute_error=str(error),printed=printed or 'blank'))


def agarwal(src,loop_order=2):
    result=[]
    modes=[('five_flavour_uv_ren',r'\$\{\\cal C\}_\{(.+)\}\$',False),
           ('bare',r'\$C_\{(.+)\}\$',True)]
    tabs=[t.split(r'\end{tabular}')[0] for t in src.split(r'\begin{tabular}')[1:]]
    if loop_order==2:
        names={'ll','lh','hh','lC_F','lC_A','ld_{33}','hC_F','hC_A','hd_{33}'}
        bare_powers=range(-4,1)
    else:
        names={'l','h','C_F','C_A','d_{33}'}
        bare_powers=range(-2,2)
    for mode,pattern,bare in modes:
        if loop_order==1:
            pattern=pattern.replace('C','B')
        inputs=tabs[-1] if bare else tabs[-2]
        raw={}
        active=None
        for line in inputs.splitlines():
            if not line.rstrip().endswith(r'\tabularnewline'):
                continue
            parts=line.split(r'\tabularnewline')[0].split('&')
            if len(parts)!=(5 if bare else 4):
                continue
            if parts[0].strip():
                matched=re.fullmatch(pattern,parts[0].strip())
                active=matched[1] if matched else None
            if active not in names:
                continue
            power=int(re.search(r'\\eps\^\{(-?\d+)\}',parts[1])[1]) if bare else 0
            raw[active,power]=[c.strip().strip('$') for c in parts[-3:]]
        if set(key[0] for key in raw)!=names:
            raise ValueError(f'Agarwal colour rows incomplete in {mode}')
        for name in sorted(names):
            for power in (bare_powers if bare else [0]):
                for i,pr in enumerate(raw.get((name,power),['','','']),1):
                    append(result,f'paper{i}','qqbar',mode,name,power,pr)
    return result


def chen(src):
    result,points=[],{}
    tables=[s for s in src.split(r'\begin{table}')[1:] if r'tab:num' in s.split(r'\end{table}')[0]]
    if len(tables)!=4:
        raise ValueError('expected four Chen tables')
    for i,t in enumerate(tables,1):
        t=t.split(r'\end{table}')[0]
        caption=t.split(r'\caption')[1]
        x={w:Q(num) for w,num in re.findall(r'x_\{(\d+)\}\s*=\s*([-\d/]+)',caption)}
        if len(x)!=6:
            raise ValueError('missing exact phase-space coordinates')
        points[f'chen{i}']={'native_chart':[str(x[w]) for w in ('12','13','14','23','24')],
                             'higgs_mass_squared_over_mt_squared':str(sum(x.values())-4),
                             's34_over_mt_squared':str(x['34']),'mu_squared_over_mt_squared':'1'}
        for line in t.splitlines():
            m=re.match(r'^\$([A-I])\^\{([gq])\}(?:_([lh])|_\{(lh)\})?\$&(.+)\\\\$',line)
            if not m:
                continue
            label=m[1]+('_'+(m[3] or m[4]) if m[3] or m[4] else '')
            vals=m[5].split('&')
            if len(vals)!=4:
                raise ValueError(f'invalid Chen row: {line}')
            for k,num in zip(range(-4,0),vals):
                append(result,f'chen{i}','qqbar' if m[2]=='q' else 'gg','six_flavour_uv_ren',
                       label,k,num.strip().strip('$'))
    if len(result)!=4*4*(10+16):
        raise ValueError(f'incomplete Chen rows ({len(result)})')
    return result,points


def project(rows,kind):
    # Numerically comparable output is 2Re<M0|M2> in units of (alpha_s/(4pi))^2.
    # For Agarwal, multiply Re by two, its loop expansion conversion by four,
    # and its common C_F*N*T_F colour factor by two.
    qweights=({'lC_F':Q(2,3),'lC_A':Q(3,2),'ld_{33}':Q(5,24)}, {'lh':Q(1,4)},16)
    cw={'qqbar':({'D_l':Q(3),'E_l':Q(1,3)},{'F_lh':Q(1)},16),
        'gg':({'E_l':Q(9),'F_l':Q(1),'G_l':Q(1,9)},{'H_lh':Q(3),'I_lh':Q(1,3)},8)}
    grouped={}
    for r in rows:
        key=(r['point'],r['channel'],r['scheme'],r['epsilon_power'])
        grouped.setdefault(key,{})[r['structure']]=r
    out=[]
    for (point,channel,scheme,k),parts in sorted(grouped.items()):
        light,mixed,prefactor=qweights if kind=='agarwal' else cw[channel]
        def combine(weights):
            value=error=D(0)
            for label,w in weights.items():
                rec=parts[label]
                value+=as_dec(prefactor*w)*D(rec['value'])
                error+=abs(as_dec(prefactor*w))*D(rec['absolute_error'])
            return value,error
        l,el=combine(light)
        lh,elh=combine(mixed)
        total=l+lh
        def fmt(v):
            return '0' if not v else format(v,'.18g')
        out.append(dict(source=kind,point=point,channel=channel,scheme=scheme,epsilon_power=k,
                        n_l_only=fmt(l),n_l_n_h=fmt(lh),per_light_nh1=fmt(total),
                        five_light_one_top=fmt(5*total),absolute_error_five=fmt(5*(el+elh)),
                        abs_error_n_l_only=fmt(el),abs_error_n_l_n_h=fmt(elh)))
    return out


def agarwal_charts():
    here=Path(__file__).resolve().parent.parent
    points={}
    with (here/'published.csv').open() as f:
        for row in csv.DictReader(f):
            s,a,u,v,c=[Q(row[k]) for k in ('x12','x23','x35','x45','x14')]
            # s45 = (p1+p2+p3)^2 and s35 = (p1+p2+p4)^2.
            chart=[s,1+v-s-a,1+c,1+a,1+u-s-c]
            points[row['point']]={'native_chart':list(map(str,chart)),
                'higgs_mass_squared_over_mt_squared':'12/23','mu_squared_over_mt_squared':str(s/4)}
    return points


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archives',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--download',action='store_true',help='retrieve the versioned arXiv sources if missing')
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    with archive(args.archives,'2402.03301v3',args.download) as f:
        appendix=f.extractfile('appendix.tex').read().decode()
        ar=agarwal(appendix)
        ar1=agarwal(appendix,loop_order=1)
    with archive(args.archives,'2202.02913v2',args.download) as f:
        ch,pts=chen(f.extractfile('paper.tex').read().decode())
    common=['point','channel','scheme','structure','epsilon_power','value','absolute_error','printed']
    table(args.output/'agarwal_components.csv',common,ar)
    table(args.output/'agarwal_one_loop_components.csv',common,ar1)
    table(args.output/'chen_components.csv',common,ch)
    result=project(ar,'agarwal')+project(ch,'chen')
    table(args.output/'linear_light_interference.csv',result[0].keys(),result)
    (args.output/'amplitude_points.json').write_text(json.dumps({'native_chart_order':['s12','t13','t14','t23','t24'],
        'units':'mt squared','points':{**agarwal_charts(),**pts}},indent=2)+'\n')
    print(f'{len(ar)} Agarwal coefficients, {len(ch)} Chen coefficients, {len(result)} projected Laurent entries')


if __name__=='__main__':
    main()
