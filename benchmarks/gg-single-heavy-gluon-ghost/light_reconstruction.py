"""Rebuild the heavy interference from the independent 28 massless sibling diagrams and one-loop form factors."""
import argparse
import json
import math
import sys
import time
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import mpmath as mp
from census import select
from files import FIXTURES, OPEN, load_json
import evaluate28


def light_packet():
    """Read the separately generated down-flavour numerator tensors and their native graph identifiers."""
    data=load_json(FIXTURES/"light-kernels.json.gz")
    data["conventions"]["massless_control"]=True
    members={g["light_id"]:g for g in select()["graphs"]}
    for graph in data["graphs"]:
        if graph["class"]!={"ghost":"ghost_light","pure_gluon":"pure_gluon_partner"}[members[graph["id"]]["subset"]]:
            raise ValueError("light class disagrees with directed graph matching")
        graph.update(name=graph["name_in_this_generation"],subset=members[graph["id"]]["subset"],
                     closed_top=members[graph["id"]]["closed_top"])
        for branch in graph["branches"]:
            for _,coefficient in branch["expr"]:
                for key,terms in coefficient.items():
                    coefficient[key]=[[d,s,0,c] for d,s,c in terms]
    return data


def light_factors(s,mu2):
    """Timelike massless bubble and full vertex, in the independent ordered convention."""
    k = mp.mpf(1)/(32*mp.pi**2)
    def epsilon_bubble(e):
        return mp.gamma(1+e)*mp.gamma(1-e)**2/mp.gamma(2-2*e)*(mu2/s)**e*mp.expj(mp.pi*e)
    P=mp.taylor(lambda e:k*epsilon_bubble(e)*(-2*(2-2*e)/(3-2*e)),0,3)
    W=mp.taylor(lambda e:k*epsilon_bubble(e)*(-4/((3-2*e)*(2-2*e))),0,2)
    return {i-1:complex(v) for i,v in enumerate(P)},dict(enumerate(map(complex,W)))


def quotient(a,b,leading):
    q={}
    for i in range(3-leading):
        q[i]=(a[i+leading]-sum(q[j]*b[i+leading-j] for j in range(i)))/b[leading]
    return q


def factors(key,point):
    pv=load_json(OPEN/"fixtures/closed-pv.json.gz")[key]
    b={int(k):complex(*v) for k,v in pv['B'].items()}
    w={int(k):complex(*v) for k,v in pv['sum'].items()}
    p=evaluate28.load_point(point)
    m=p['mt_exact']
    mu2=(mp.mpf(m.numerator)/m.denominator)**2
    pl,wl=light_factors(p['s'],mu2)
    return quotient(b,pl,-1),quotient(w,wl,0),quotient({k:complex(*v) for k,v in ((int(k),v) for k,v in pv['T'].items())},
                                                       {k:wl.get(k,0)-pl[k] for k in pl},-1)


def project(series,ratio):
    return [sum(ratio.get(i,0)*complex(*series[str(k-i)]) for i in range(k+5)) for k in range(-4,1)]


def run(key,point,mu2):
    t=time.perf_counter()
    packet=light_packet()
    result=evaluate28.run(packet,point,mu2)
    rb,rw,rt=factors(key,point)
    members=select()['graphs']
    output={}
    helicity={}
    for m in members:
        light=result['graphs'][m['light_name']]
        factors_used=rt if m['closed_top']=='triangle' else rb
        helicity[m['id']]=[[[z.real,z.imag] for z in project(h['complex'],factors_used)] for h in light['helicity_raw']]
        output[m['id']]={tag:[[z.real,z.imag] for z in project(light[tag]['complex'],factors_used)] for tag in ('raw','exp')}
    return {'light':result,'triangle_ratio':[[v.real,v.imag] for v in rt.values()],
            'closed_vertex_ratio':[[v.real,v.imag] for v in rw.values()],
            'bubble_ratio':[[v.real,v.imag] for v in rb.values()],
            'heavy_from_light':output,'undoubled_helicity_raw':helicity,'wall_s':time.perf_counter()-t}


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--event',choices=('500','500mu1','1000','640','700'),required=True);ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    key=a.event.removesuffix('mu1')
    data=run(key,{'500':'archived','1000':'authors1TeV','640':'le4','700':'q5zr'}[key],'1' if a.event.endswith('mu1') else 'mt2')
    with a.out.open('x') as f: json.dump(data,f,allow_nan=False)
