#!/usr/bin/env python3
"""Regenerate full complex bare/renormalized virtuals and the gg single-light-flavour sector."""
import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
from reproduce import HERE, FIVE, close, edit_once, evaluate, generate, write_table

POWERS = ('m2', 'm1', '0')
KINEMATICS = ('point', 'helicity')
GG_LIGHT = 'set(loop_pdgs)==set([2])'


def install_projections(sub, gluons, jobs, build_log):
    # Use the UFO's exported names to suppress every UV coupling, including UVtree,
    # exactly where the helicity routines consume them. R2 couplings are independent.
    couplings = (sub / 'coupl.inc').read_text().split('COMMON/COUPLINGS/')[1]
    uv_names = sorted(set(re.findall(r'\bUV[A-Z0-9_]+\b', couplings)))
    if 'UVWFCT_T_0' not in uv_names:
        raise ValueError('Missing expected UV couplings in model')
    declarations = '      INTEGER SELECTOR\n      COMMON /ORACLE_PROJECT/ SELECTOR\n'
    zero_uv = ('C     BEGIN CODE\n      IF(SELECTOR.EQ.2.OR.SELECTOR.EQ.3) THEN\n'
               + ''.join('        '+name+'=0\n' for name in uv_names) + '      ENDIF')
    for prefix in ('', 'mp_'):
        for kind in ('ampb','uvct'):
            source = sub / (prefix+'helas_calls_'+kind+'_1.f')
            text = edit_once(source.read_text(), '^C     BEGIN CODE$', declarations+zero_uv)
            if kind == 'ampb':
                text = edit_once(text, r'^(      CALL (?:MP_)?(?:FFV1|FFS1)_0\(.*?,(AMP\(\d+\))\))$',
                                 r'\1\n      IF (MOD(SELECTOR,2).EQ.1) \2=\2*(0D0,1D0)',
                                 8 if gluons else 2)
            source.write_text(text)
    if gluons:
        born = sub / 'born_matrix.f'
        text = edit_once(born.read_text(), '^      DATA DENOM/3/$', declarations+'      DATA DENOM/3/')
        # TaTb and TbTa each have δ_ab δ_ij overlap 4; the singlet tensor has norm 24.
        text = edit_once(text, r'^      RES\(:\) = RES\(:\)/DENOM$',
                         r'\g<0>\n      IF(SELECTOR.EQ.4) RES(1)=\n     $ (2D0/3D0)*ABS(JAMP(1,1)+JAMP(2,1))**2')
        born.write_text(text)
    with build_log.open('w') as out:
        subprocess.run(['make', f'-j{jobs}', 'SHELL=/bin/sh', 'check'], cwd=sub,
                       stdout=out, stderr=subprocess.STDOUT, check=True)


def check_soft_phase(point, channel, born, singlet, imag_single):
    if born == 0:
        close(imag_single, 0)
        return
    p = point[2]
    pair = [float(a)+float(b) for a,b in zip(p[2],p[3])]
    s_tt = pair[0]**2 - sum(x*x for x in pair[1:])
    beta = math.sqrt(1 - 4*173.3**2/s_tt)
    kappa = (1+beta**2)/(2*beta)
    c_pair = 3*(1-singlet/born)
    c_in = 3 if channel=='gg' else 4/3
    expected = born/(8*math.pi) * (c_pair-2*c_in + kappa*(c_pair-8/3))
    close(imag_single, expected, tol=3e-9)



def four_flavour_model(mg5, work):
    source = mg5.parent.parent / 'models' / 'loop_sm'
    model = work / 'oracle_no_up'
    model.mkdir()
    for path in [*source.glob('*.py'), source/'restrict_no_b_mass.dat']:
        shutil.copyfile(path, model/path.name)
    # MG5 attaches coupling renormalization to tree vertices independently of the loop filter.
    # In this UFO u,d,s share a counterterm coupling, with one occurrence per listed species.
    with (model/'CT_vertices.py').open('a') as output:
        output.write("\nfor vertex in all_CTvertices:\n"
                     "    if vertex.type == 'UV':\n"
                     "        for group in vertex.loop_particles:\n"
                     "            if [P.u] in group and len(group)>1:\n"
                     "                group.remove([P.u])\n")
    return str(model)+'-no_b_mass'

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5', type=Path)
    parser.add_argument('work', type=Path)
    parser.add_argument('--jobs', default=4, type=int)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error('the benchmark work directory must be empty')
    os.environ['OMP_NUM_THREADS'] = '1'
    inputs = json.loads((HERE.parent/'one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
    points = [(p['id'], 1., p['momenta_E_px_py_pz_GeV']) for p in inputs]
    point_map = {p[0]:p for p in points}
    full, light = {}, {}
    for name, channel, select in [('quarks', 'qqbar',''), ('gluons','gg',''),
                                  ('light','gg',GG_LIGHT), ('five','gg',FIVE)]:
        gluons = channel == 'gg'
        sub = generate(args.mg5.resolve(), work, name, 'g g' if gluons else 'd d~', select, args.jobs)
        install_projections(sub, gluons, args.jobs, work/(name+'-projectors-build.log'))
        if select:
            data = (sub/'helas_calls_ampb_1.f').read_text()
            expected = 2 if select == GG_LIGHT else 10
            if data.count(',R2_GGQ,AMPL(')!=expected or data.count(',R2_3GQ,AMPL(')!=expected:
                raise ValueError('Unexpected gg rational counterterms')
        modes = [2,3] if select else ([0,1,2,3,4] if gluons else [0,1,2,3])
        runs = {mode:evaluate(sub, points, 173.3, 125., work/f'{name}-{mode}.log',
                              64 if gluons else 9, projector=mode, zero_tolerance=1e-25 if select else None)
                for mode in modes}
        for key, bare in runs[2].items():
            born = bare[0]
            for mode in modes:
                if mode != 4:
                    close(runs[mode][key][0], born)
            if select:
                numbers = (*bare, *runs[3][key][1:])
                # Both Laurent poles vanish. Only equal incoming gluon helicities contribute.
                for idx in (1,2,4,5):
                    close(numbers[idx], 0, born, tol=2e-12)
                if key[1] != 'sum' and key[1][0]!=key[1][1]:
                    close(numbers[3], 0, born, tol=1e-25)
                    close(numbers[6], 0, born, tol=1e-25)
                if select == GG_LIGHT:
                    light[key] = numbers
                else:
                    for one,five in zip(light[key][1:],numbers[1:]):
                        close(5*one, five, born, tol=5e-11)
            else:
                full[channel,*key] = (born, *(x for mode in (2,3,0,1) for x in runs[mode][key][1:]))
                singlet = runs[4][key][0] if gluons else 0.
                check_soft_phase(point_map[key[0]], channel, born, singlet, runs[1][key][2])
    with (HERE.parent/'madloop-helicities.csv').open() as archived:
        for row in csv.DictReader(archived):
            h = ''.join('+' if row[k]=='1' else '-' for k in ('g1','g2','top','antitop'))
            bare = full['gg',row['point'],h]
            for actual,column in zip(bare, ('born_GeV_minus2', 'bare_mg_eps_minus2_GeV_minus2',
                                            'bare_mg_eps_minus1_GeV_minus2','bare_mg_eps_0_GeV_minus2')):
                close(actual, float(row[column]), tol=3e-9)
    full_columns = [f'full_{scheme}_{part}_eps_{k}' for scheme in ('bare','ren') for part in ('re','im') for k in POWERS]
    write_table(work/'full_laurent.csv', ['channel',*KINEMATICS,'born',*full_columns], full, ('channel',*KINEMATICS))
    light_columns = [f'light_bare_{part}_eps_{k}' for part in ('re','im') for k in POWERS]
    write_table(work/'gg_light.csv', [*KINEMATICS,'born',*light_columns], light)
    # A second complete amplitude isolates the UV-renormalized up contribution by subtraction.
    mg5 = args.mg5.resolve()
    sub = generate(mg5, work, 'four', 'g g', 'loop_pdgs.count(2)==0', args.jobs,
                   model=four_flavour_model(mg5, work))
    install_projections(sub, True, args.jobs, work/'four-projectors-build.log')
    four_quarks = [evaluate(sub, points, 173.3, 125., work/f'four-{mode}.log', 64, projector=mode)
                   for mode in (0,1)]
    ren_light = {}
    for key, bare in light.items():
        five = full['gg',*key]
        four = (*four_quarks[0][key][1:], *four_quarks[1][key][1:])
        diff = [v-w for v,w in zip(five[7:], four)]
        expected = list(bare[1:])
        expected[1] += bare[0]/(12*math.pi**2)
        for measured, target in zip(diff, expected):
            close(measured, target, bare[0], tol=1e-10)
        ren_light[key] = (bare[0], *diff)
    columns = [f'light_ren_{part}_eps_{k}' for part in ('re','im') for k in POWERS]
    write_table(work/'gg_light_ren.csv', [*KINEMATICS,'born',*columns], ren_light)
    print('Verified full complex Laurent series, soft phases and the gg light-flavour projection.')


if __name__ == '__main__':
    main()
