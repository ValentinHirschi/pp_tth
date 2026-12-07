#!/usr/bin/env python3
"""Certify the simultaneous five-invariant path and print the MadLoop four-momenta."""
import json
from fractions import Fraction as F
import sys

sys.dont_write_bytecode = True
from authors_madloop import kinematics
from authors_nearby_path import labelled_determinants
from reproduce_bank import HERE, MIXED_DIRECTION, charts, key_hash, mixed_charts
from validate_bank import gram

RADIUS = F(31,10000)
MAX_STEP = F(3,1000)
MT_SQUARED = F(526133493760001,17179869184)


def cartesian_factors(anchor,z):
    _,h=anchor[:2]
    s,a,c,b,d=[v+z*dv for v,dv in zip(anchor[2:],MIXED_DIRECTION)]
    u=(1-a)*(1-b)-s
    v=(1-c)*(1-d)-s
    twice_xy=(1-a)*(1-d)+(1-b)*(1-c)-s*(h+2-s-a-b-c-d)
    # The Gram numerator is exactly 4 s² times the determinant of the transverse 2x2 Gram.
    return {'s':s,'top_energy_numerator':2-a-b,'antitop_energy_numerator':2-c-d,
            'higgs_energy_numerator':2*s-4+a+b+c+d,'s_times_top_pt_squared':u,
            's_times_antitop_pt_squared':v,'transverse_gram_numerator':4*u*v-twice_xy**2}


def interpolate(samples):
    """Exact power coefficients from equally spaced samples at 0 through 4."""
    coefficients=[F(0)]*len(samples)
    basis=[F(1)]
    for k in range(len(coefficients)):
        for j,v in enumerate(basis):
            coefficients[j]+=v*samples[0]
        samples=[b-a for a,b in zip(samples,samples[1:])]
        updated=[F(0)]*(len(basis)+1)
        for j,v in enumerate(basis):
            updated[j]-=F(k,k+1)*v
            updated[j+1]+=v/(k+1)
        basis=updated
    return coefficients


def physical_segment(anchor):
    sample=[cartesian_factors(anchor,F(k)) for k in range(5)]
    verified={}
    for name in sample[0]:
        coeff=interpolate([row[name] for row in sample])
        if sum(v*(-1)**k for k,v in enumerate(coeff))!=cartesian_factors(anchor,F(-1))[name]:
            raise ValueError('degree-four kinematic polynomial check failed')
        lower=coeff[0]-sum(abs(a)*MAX_STEP**k for k,a in enumerate(coeff) if k)
        if lower<=0:
            raise ValueError(f'positive-energy Gram certificate failed for {name}')
        verified[name]={'exact_lower_bound':str(lower),'lower_bound':float(lower)}
    return verified


def landau_disk(anchor,banks):
    gg_keys={key_hash(key) for key in banks['gg']}
    if not all(key_hash(key) in gg_keys for key in banks['qqbar']):
        raise ValueError('unaccounted qqbar scalar sector')
    counts={'identically_zero':0,'constant_nonzero':0,'varying':0}
    unique={}
    for label,poly in labelled_determinants(banks['gg'],anchor,MIXED_DIRECTION):
        if len(poly)<2:
            counts['constant_nonzero' if poly else 'identically_zero']+=1
            continue
        if not poly[0]:
            raise ValueError(f'non-structural singularity at source {label}')
        counts['varying']+=1
        # pi_i = |a_i/a_0|. Equal bounds from repeated pinches can share an evaluation.
        normalized=tuple(abs(a/poly[0]) for a in poly[1:])
        unique.setdefault(normalized,label)

    def worst(radius):
        powers=[radius**i for i in range(1,6)]
        return max((sum(a*b for a,b in zip(coeff,powers)),loc) for coeff,loc in unique.items())

    ratio,worst_label=worst(RADIUS)
    if ratio>=1:
        raise ValueError(f'Landau determinant bound failed at {worst_label}')
    lo,hi=0,10**6
    while hi-lo>1:
        mid=(lo+hi)//2
        if worst(F(mid,10**6))[0]<1:
            lo=mid
        else:
            hi=mid
    outer=F(lo,10**6)
    outer_ratio,outer_label=worst(outer)
    if outer<=MAX_STEP or outer_ratio>=1:
        raise ValueError('outer-disk radius does not enclose every endpoint')
    return {'ordered_parent_masters':{'gg':len(gg_keys),'qqbar_contained_in_gg':len(banks['qqbar'])},
            'labelled_determinants':counts,'unique_nonconstant_absolute_coefficient_patterns':len(unique),
            'method':'For P(z)=sum a_k z^k, prove sum_{k>0} |a_k/a_0| R^k < 1 using exact rationals. Include every nonempty propagator subset, its modified Cayley determinant, and its external chord Gram determinant.',
            'disk_radius':str(RADIUS),'maximum_ratio_exact':str(ratio),'maximum_ratio':float(ratio),
            'worst_parent_column_pinch_mask_kind':list(worst_label),
            'outer_zero_exclusion_radius':str(outer),'outer_radius_decimal':float(outer),
            'outer_maximum_ratio_exact':str(outer_ratio),'outer_worst_parent_column_pinch_mask_kind':list(outer_label),
            'minimum_distance_beyond_furthest_endpoint':str(outer-MAX_STEP),
            'causal_sheet':'The real path and the detour through z_target/2+i*z_target/4 are homotopic in the certified disk on the physical +i0 sheet of the source. The structurally vanishing infrared subdeterminants persist along the full path.'}


def main():
    banks=json.loads((HERE.parent/'master-bank-keys.json').read_text())
    anchor=charts()['authors']
    names=['s12','t13','t14','t23','t24']
    events=[]
    for k,(name,x) in enumerate(mixed_charts().items(),1):
        mt,_,momenta=kinematics(x)
        g=gram(x)
        if 4*x[2]**2*g!=cartesian_factors(anchor,F(k,1000))['transverse_gram_numerator']:
            raise ValueError('transverse Gram disagrees between the two calculations')
        eps4=-float(x[2])*float(g)**0.5/2
        direct=-2*momenta[0][0]**2*momenta[2][1]*momenta[3][2]/mt**4
        if eps4>=0 or abs(direct-eps4)>2e-11:
            raise ValueError('four-momentum orientation mismatch')
        events.append({'point':name,'parameter':str(F(k,1000)),'coordinates':list(map(str,x[2:])),
                       'momenta_E_px_py_pz_GeV':momenta,'transverse_gram_exact':str(g),
                       'transverse_gram':float(g),'oriented_epsilon_1234_over_mt4':eps4})
    result={'anchor':'authors','coordinate_order':names,'coordinate_units':'invariants divided by mt squared',
            'source_coordinates':list(map(str,anchor[2:])),'mt_squared_GeV2':str(MT_SQUARED),
            'higgs_mass_squared_over_mt_squared':str(anchor[1]),'scale_GeV':175,
            'direction':list(map(str,MIXED_DIRECTION)),'max_real_displacement':str(MAX_STEP),
            'orientation':'negative; beam one along +z; top px>0, top py=0, antitop py>0; all energies positive',
            'momentum_order':['incoming 1','incoming 2','top','antitop','Higgs'],'events':events,
            'physical_segment':physical_segment(anchor),'landau':landau_disk(anchor,banks)}
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
