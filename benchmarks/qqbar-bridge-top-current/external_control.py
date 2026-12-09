"""Compare archived independent one-loop controls directly to the primary qq octet projection."""
import math
import assemble as a
from map_graphs import read


def calculate():
    ext=read(a.FIX/'external-controls.json.gz'); sources=read(a.FIX/'production-and-refinements.json.gz'); out={}
    ml=ext['madloop-points.json']
    a.require(ml['generated']=={'born':2,'loops':11,'r2':6,'uv':32},'MadLoop loop-content selection')
    radial=ext['radial-projective-eps1.json']['rows']
    for ev,base in a.CASE.items():
        ref=sources[base[0]]['scales']; mlev='archived' if ev=='archived' else 'authors1tev'
        ctr=ext[f'controls-{mlev}.json']; coll=ext['collier-qq.json'][mlev]
        a.require(len(ctr['detected'])==6 and all(ctr['detected'].values()),'external mutation checks')
        a.require(max(ctr['transversality'].values())<3e-14,'longitudinal or gauge-shift control')
        at_mt=ref[max(ref,key=float)]; one=ref['1.0']; mlsum=ml['rows'][f'{mlev}|sum']; words=set(at_mt['currents'])
        a.require(set(coll['per_word'])==words and len(words)==11,'COLLIER directed-word coverage')
        a.require(abs(coll['born_dirac']-at_mt['born'])<1e-13*at_mt['born'],'COLLIER spin/colour Born')
        mismatch={}
        for p in (-1,0):
            diff=[]
            for word,r in coll['per_word'].items():
                h=complex(*at_mt['currents'][word][p+4]); c=complex(*r[str(p)]['collier'])
                a.require(abs(h-complex(*r[str(p)]['native']))<1e-17,'COLLIER source projection is inconsistent')
                diff.append(2*(h-c))
            mismatch[str(p)]={'maximum_per_graph_abs':max(map(abs,diff)), 'signed_eleven_sum':a.pair(a.csum(diff))}
            a.require(max(map(abs,diff))<(5e-17 if p==-1 else 2e-11),'independent COLLIER graph coefficient')
        hel=[v for k,v in ml['rows'].items() if k.startswith(mlev+'|') and not k.endswith('|sum')]
        a.require(len(hel)==16 and all(abs(sum(row[key][i] for row in hel)-mlsum[key][i])<1e-14 for key in ('mode2','mode3') for i in range(4)), 'MadLoop 16 helicity sum')
        ms={}; gam=[1,a.GAMMA,(a.GAMMA**2+math.pi**2/6)/2]
        for p in (-2,-1,0):
            helsum=a.csum(2*complex(*h[r+4])*gam[p-r] for h in one['currents'].values() for r in range(-2,p+1))
            oracle=complex(mlsum['mode2'][p+3],mlsum['mode3'][p+3]);s=helsum-oracle
            a.require(abs(s)<(1e-16 if p<0 else 3e-11),'independent MadLoop sum')
            ms[str(p)]=a.pair(s)
        result={'COLLIER_M1_kernel_minus_oracle_mu_mt':mismatch,'MadLoop_M1_kernel_minus_oracle_mu_1':ms,
                'physical_longitudinal_checks':ctr['transversality'],'producer_corruption_controls':ctr['detected']}
        if ev=='archived':
            src={g['word']:g for g in one['graphs'].values()}; rr={}
            for row in radial.values():
                k=row['word'];kap=complex(*src[k]['colour']);rr[k]={}
                for p in (-2,-1,0,1):
                    h=2*complex(*one['currents'][k][p+4])*(4/3)/kap
                    r,pj=complex(*row[str(p)]['radial']),complex(*row[str(p)]['projective'])
                    a.require(abs(h-complex(*row[str(p)]['native']))<1e-15 and abs(h-r)<1e-7*abs(h)+1e-16,
                              'independent C_F-projected radial comparison')
                    rr[k][str(p)]={'kernel_minus_radial':a.pair(h-r),'kernel_minus_projective':a.pair(h-pj),
                                  'radial_control_spread':row[str(p)]['radial_variation_abs']}
            result['eight_Abelian_CF_rescaled_mu_1']=rr
        out[ev]=result
    return out
