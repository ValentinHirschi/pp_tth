#!/usr/bin/env python3
"""Compute CDR qq poles and MS-pole-subtracted finite parts from the published colour operator."""
import argparse
import cmath
import csv
from fractions import Fraction as Q
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
PI=math.pi
ZETA3=1.2020569031595942854


def born_eps1(chart,h):
    s,a,c,b,d=chart
    v35=s-2+c+d
    v45=s-2+a+b
    t3h,t4h=(v35-h)/2,(v45-h)/2
    t34=(h+2-s-a-b-c-d)/2
    # One extra polarization direction contracts two fermion currents. D-4=-2eps.
    trace=16*(1+t34+t3h+t4h)+4*(2*t3h*t4h+(1-t34)*h)
    return -4*(1/v35+1/v45)**2*trace/s


def pole_and_subtraction(chart,h,mu2,a0,a1):
    s,a,c,b,d=chart
    sp34=h+2-s-a-b-c-d
    beta=cmath.acosh(complex(-sp34/2,-0.0))
    s_log=complex(math.log(s/mu2),-PI)
    transfers=[x-1 for x in (a,c,b,d)]
    kf=s_log+beta/cmath.tanh(beta)
    ka=(math.log(math.prod(transfers)/mu2**2)-2*kf)/4
    kd=math.log((a-1)*(d-1)/((c-1)*(b-1)))
    # One-loop, and the part of the two-loop anomalous dimension per T_F n_l.
    gamma1=[2*kf-5,2*ka,2*kd]
    gamma2=[-20*kf/9+2*(65/54+PI**2/6+10/9),-20*ka/9,-20*kd/9]
    logf=[0,5/3-s_log]
    for n,zeta in [(2,PI**2/6),(3,ZETA3)]:
        logf.append((((-1)**n+2-2**n)*zeta-1+(2/3)**n+2**n)/n)
    f=[1]
    for n in (1,2,3):
        f.append(sum(k*logf[k]*f[n-k] for k in range(1,n+1))/n)
    light=[-2*a0*f[1]/3,
           -2*(a0*f[2]+a1*f[1])/3,
           -2*(a0*f[3]+a1*f[2])/3]
    # Z2_nl times the CDR tree plus Z1 times the finite light-fermion one-loop amplitude.
    result={k:0j for k in range(-4,1)}
    for i,(g1,g2,color) in enumerate(zip(gamma1,gamma2,[2/3,3/2,5/24])):
        z2={-3:-.5 if i==0 else 0.,-2:g1/6+(5/18 if i==0 else 0.),-1:g2/4}
        z1={-2:-1 if i==0 else 0.,-1:g1/2}
        for k in result:
            val=0j
            for p,z in z2.items():
                val+=z*{0:a0,1:a1}.get(k-p,0.)
            for p,z in z1.items():
                if 0<=k-p<=2:
                    val+=z*light[k-p]
            # Common 2Re colour-/spin-summed, alpha_s/(4pi)² per one light flavour.
            result[k]+=16*color*val
    return result,light[0],gamma1


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output',type=Path)
    opt=ap.parse_args()
    opt.output.parent.mkdir(parents=True,exist_ok=True)
    pts=json.loads((HERE/'amplitude_points.json').read_text())['points']
    with (HERE/'leading_born_check.csv').open() as f:
        born={r['point']:float(r['compiled_born'])/2 for r in csv.DictReader(f) if r['channel']=='qqbar'}
    with (HERE.parent/'published.csv').open() as f:
        ar={r['point']:r for r in csv.DictReader(f)}
    with (HERE/'linear_light_interference.csv').open() as f:
        data={(r['point'],int(r['epsilon_power'])):r for r in csv.DictReader(f) if r['channel']=='qqbar' and r['scheme']!='bare'}
    rows=[]
    one_loop=[]
    for id,p in pts.items():
        chart=list(map(Q,p['native_chart']))
        h=Q(p['higgs_mass_squared_over_mt_squared'])
        a0=float(ar[id]['A0']) if id in ar else born[id]
        a1=float(born_eps1(chart,h))
        if id in ar and abs(a1-float(ar[id]['A1']))>1e-13:
            raise ValueError('CDR Born trace disagrees with the published tree')
        series,bl,gamma1=pole_and_subtraction(list(map(float,chart)),float(h),float(Q(p['mu_squared_over_mt_squared'])),a0,a1)
        if id in ar and abs(bl.real-float(ar[id]['ren_B_l_0']))>1e-10:
            raise ValueError('CDR one-loop light interference disagrees with Table 1')
        if id in ar:
            for label,pole2,g1 in zip(('C_F','C_A','d_{33}','l','h'),(-1,0,0,0,0),[*gamma1,0,0]):
                for power,coefficient in [(-2,pole2*a0),(-1,pole2*a1+g1.real*a0/2)]:
                    one_loop.append([id,'qqbar','five_flavour_uv_ren_derived',label,power,format(coefficient,'.16g')])
        for k in range(-4,1):
            def value(key):
                return float(data[id,k][key])
            if id.startswith('chen') and k<0:
                got=series[k].real
                target=value('per_light_nh1')
                if abs(got-target)>max(3e-8*max(1.,abs(target)),2e-7):
                    raise ValueError(f'{id}, {k}: {got}, published {target}')
            if id not in ar and k==0:
                continue
            uv=(5*series[k].real if k<0 else value('five_light_one_top'))
            ir=5*series[k].real
            # The five-flavour qq infrared operator has no n_l n_h term at two loops.
            hard_l=value('n_l_only')-series[k].real if k==0 else 0.
            hard_lh=value('n_l_n_h') if k==0 else 0.
            rows.append([id,k,a0,a1,ir,uv,uv-ir if k==0 else 0.,
                         (value('absolute_error_five') if k==0 else 0.),hard_l,hard_lh,
                         (value('abs_error_n_l_only') if k==0 else 0.),
                         (value('abs_error_n_l_n_h') if k==0 else 0.)])
    with (opt.output.parent/'agarwal_one_loop_ren_poles.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['point','channel','scheme','structure','epsilon_power','value'])
        w.writerows(one_loop)
    with opt.output.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['point','epsilon_power','A0_colour_stripped','A1_colour_stripped','ms_ir_subtraction_5light',
                    'uv_ren_5light','ms_hard_5light','published_finite_abs_error','ms_hard_n_l_only',
                    'ms_hard_n_l_n_h','abs_error_n_l_only','abs_error_n_l_n_h'])
        for id,k,*v in rows:
            w.writerow([id,k,*(format(x,'.16g') for x in v)])
    print('Verified full qq linear-light CDR pole set at four Chen points; extracted three MS hard finite interferences.')


if __name__=='__main__':
    main()
