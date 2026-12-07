#!/usr/bin/env python3
"""Regenerate the benchmark tables with an independent MG5_aMC 3.7.0 installation."""
import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIGHT = 'loop_pdgs==[2,2]'
FIVE = 'set(loop_pdgs)<=set([1,2,3,4,5])'
QUARK_HEADER = 'point helicity born light_eps_m2 light_eps_m1 light_eps_0 light_im_eps_0 full_ren_eps_m2 full_ren_eps_m1 full_ren_eps_0'.split()
GLUON_HEADER = 'point helicity born full_ren_eps_m2 full_ren_eps_m1 full_ren_eps_0'.split()


def close(a, b, scale=0, tol=5e-9):
    if abs(a - b) > tol * max(abs(a), abs(b), abs(scale)) or not math.isfinite(a + b):
        raise ValueError(f'{a} differs from {b} (scale {scale}, tolerance {tol})')


def edit_once(src, pattern, new, expected=1):
    result, count = re.subn(pattern, new, src, flags=re.MULTILINE)
    if count != expected:
        raise ValueError(f'Expected {expected} matches of {pattern!r}; got {count}')
    return result


def generate(mg5, work, name, initial, selector, jobs, model='loop_sm-no_b_mass'):
    process = work / name
    card = work / (name + '.mg5')
    filtered = f' --loop_filter={selector}' if selector else ''
    card.write_text('set automatic_html_opening False --no_save\nset auto_update 0 --no_save\n'
                    'set output_dependencies external --no_save\nset fortran_compiler gfortran --no_save\n'
                    f'import model {model}\n'
                    f'generate {initial} > t t~ h QCD=2 QED=1 [virt=QCD]{filtered}\n'
                    f'output standalone {name}\n')
    with (work / (name + '-generation.log')).open('w') as log:
        subprocess.run([sys.executable, str(mg5), str(card)], cwd=work, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    sub, = (process / 'SubProcesses').glob('P*_ttxh')
    resources = sub / 'MadLoop5_resources'
    settings = resources / 'MadLoopParams.dat'
    text = settings.read_text()
    for key, val in dict(MLReductionLib='1', HelicityFilterLevel='0', MLStabThres='1.0d-9',
                         UseLoopFilter='.false.', CTModeRun='-1').items():
        text = edit_once(text, rf'^(#{key}\n)[^\n]+', lambda m: m[1] + val)
    settings.write_text(text)
    if selector in (LIGHT, FIVE) and initial == 'd d~':
        for prefix in ('', 'mp_'):
            uv = sub / (prefix + 'helas_calls_uvct_1.f')
            text = uv.read_text()
            # MG5 attaches top external-field UVtree diagrams to every filter.
            # These four slots carry no closed light flavour. Preserve every R2 vertex.
            uv.write_text(zero_top_field(text))
            amps = sub / (prefix + 'helas_calls_ampb_1.f')
            text = amps.read_text()
            if text.count(',R2_GGQ,AMPL(') != (2 if selector == LIGHT else 10):
                raise ValueError('Unexpected light-quark rational counterterm count')
            if selector == LIGHT:
                text = edit_once(text, '^C     BEGIN CODE$', '      INTEGER PROJECT_IMAG\n'
                                 '      COMMON /ORACLE_PROJECT/ PROJECT_IMAG\nC     BEGIN CODE')
                # This changes only the Born projector. Re[(i M0)* M1] = Im[M0* M1].
                text = edit_once(text, r'^(      CALL (?:MP_)?FFV1_0\(.*?,GC_5,(AMP\([12]\))\))$',
                                 r'\1\n      IF (PROJECT_IMAG.EQ.1) \2=\2*(0D0,1D0)', 2)
                amps.write_text(text)
    shutil.copyfile(HERE / 'driver.f', sub / 'check_sa.f')
    with (work / (name + '-build.log')).open('w') as log:
        subprocess.run(['make', f'-j{jobs}', 'SHELL=/bin/sh', 'check'], cwd=sub, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    return sub


def zero_top_field(text):
    # The label on both sides must agree; allow MG5 to number these slots after the R2 amplitudes.
    return edit_once(text, r'^(      )(AMPL\([12],\d+\))=\2\*\(2\.0D0\*UVWFCT_T_0(?:_1EPS)?\)$',
                     r'\1\2=0', 4)


def paper_point(row):
    s, x23, x35, x45, x14 = [float(Fraction(row[k])) for k in ('x12', 'x23', 'x35', 'x45', 'x14')]
    e = math.sqrt(s) / 2
    e3, e4 = (s - x45) / (4 * e), (s - x35) / (4 * e)
    e5 = 2 * e - e3 - e4
    z3, z4 = -x23 / (2 * e) - e3, e4 + x14 / (2 * e)
    x3 = math.sqrt(e3**2 - z3**2 - 1)
    p3_dot_p4 = (s + 12/23 - 2 - 4 * e * e5) / 2
    x4 = (e3 * e4 - z3 * z4 - p3_dot_p4) / x3
    y4 = math.sqrt(e4**2 - z4**2 - x4**2 - 1)
    return row['point'], e, [(e, 0, 0, e), (e, 0, 0, -e), (e3, x3, 0, z3),
                             (e4, x4, y4, z4), (e5, -x3-x4, -y4, -z3-z4)]


def set_parameters(sub, mt, mh):
    card = sub.parent.parent / 'Cards' / 'param_card.dat'
    text = card.read_text()
    gf = 1.16639e-5
    for key, value in dict(MU_R=1, MT=mt, MH=mh, Gf=gf, aS=1/(4*math.pi),
                           ymt=1/math.sqrt(math.sqrt(2)*gf), WT=0, WZ=0, WW=0, WH=0).items():
        # MG5's standalone LHA reader uses a fixed CHARACTER*20 field.
        text = edit_once(text, rf'^(\s*(?:DECAY\s+)?\d+\s+)\S+(\s+# {key}\b)',
                         lambda m: m[1] + format(value, '.16g') + m[2])
    card.write_text(text)


def evaluate(sub, points, mt, mh, log, initial_colors, projector=0, zero_tolerance=None):
    set_parameters(sub, mt, mh)
    lines = [f'{len(points)} {projector}']
    for _, scale, momenta in points:
        lines.extend([str(scale), *(' '.join(map(str, p)) for p in momenta)])
    with log.open('w') as stream:
        subprocess.run([str(sub / 'check')], cwd=sub, input='\n'.join(lines)+'\n', text=True,
                       stdout=stream, stderr=subprocess.STDOUT, check=True)
    hel_file = sub / 'MadLoop5_resources' / 'ML5_0_HelConfigs.dat'
    labels = {i: ''.join('+' if h=='1' else '-' for h in row.split()[:4])
              for i, row in enumerate(hel_file.read_text().splitlines(), 1)}
    labels[-1] = 'sum'
    rows = {}
    seen_checks = set()
    seen_params = set()
    for line in log.read_text().splitlines():
        parts = line.split()
        if not parts or parts[0] not in ('PARAM', 'RESULT', 'CHECK'):
            continue
        idx = int(parts[1]) - 1
        name, scale, _ = points[idx]
        if parts[0] == 'PARAM':
            for actual, expected in zip(map(float, parts[2:]), [mt, mh, scale, 1, 1]):
                close(actual, expected, tol=2e-14)
            seen_params.add(name)
            continue
        label = labels[int(parts[2])]
        key = (name, label)
        if parts[0] == 'RESULT':
            scale_out = initial_colors * (4 if label == 'sum' else 1)
            rows[key] = tuple(scale_out * float(x) for x in parts[3:])
        else:
            status, accuracy = int(parts[3]), float(parts[4])
            if status // 100 not in (2, 3) or not 0 <= accuracy <= 1e-9:
                values = rows[key]
                tiny = zero_tolerance is not None and max(map(abs, values[1:])) <= zero_tolerance*values[0]
                if status != 420 or not tiny:
                    raise ValueError(f'Unstable MadLoop evaluation {key}: {status}, {accuracy}')
            seen_checks.add(key)
    if set(rows) != seen_checks or len(rows) != 17*len(points) or len(seen_params) != len(points):
        raise ValueError(f'Incomplete MadLoop output in {log}')
    for name, _, _ in points:
        spins = [v for (p, h), v in rows.items() if p == name and h != 'sum']
        for actual, summed in zip(map(math.fsum, zip(*spins)), rows[name,'sum']):
            close(actual, summed, rows[name,'sum'][0])
    return rows


def write_table(path, header, rows, keys=('point', 'helicity')):
    with path.open('w', newline='') as file:
        writer = csv.writer(file, lineterminator='\n')
        writer.writerow(header)
        for key, numbers in rows.items():
            writer.writerow([*key, *(format(x, '.16e') if x else '0' for x in numbers)])
    with (HERE / path.name).open() as source:
        reference = list(csv.DictReader(source))
    if len(reference) != len(rows):
        raise ValueError(f'Incomplete reference table {path.name}')
    for ref in reference:
        row = rows[tuple(ref[k] for k in keys)]
        for value, column in zip(row, header[len(keys):]):
            close(value, float(ref[column]), row[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mg5', type=Path, help='path to MG5_aMC 3.7.0 bin/mg5_aMC')
    parser.add_argument('work', type=Path, help='new output directory for generated code and logs')
    parser.add_argument('--jobs', default=4, type=int, help='parallel compilation jobs')
    args = parser.parse_args()
    mg5, work = args.mg5.resolve(), args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error('the benchmark work directory must be empty')
    os.environ['OMP_NUM_THREADS'] = '1'
    pts = json.loads((HERE.parent / 'one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
    points = [(p['id'], 1., p['momenta_E_px_py_pz_GeV']) for p in pts]
    runs = {}
    for name, initial, select in [('light', 'd d~', LIGHT), ('five', 'd d~', FIVE),
                                  ('full', 'd d~', ''), ('gluons', 'g g', '')]:
        sub = generate(mg5, work, name, initial, select, args.jobs)
        runs[name] = evaluate(sub, points, 173.3, 125., work/(name+'.log'), 64 if name=='gluons' else 9)
        if name == 'light':
            runs['imag'] = evaluate(sub, points, 173.3, 125., work/'imag.log', 9, projector=1)
            with (HERE/'published.csv').open() as f:
                paper = list(csv.DictReader(f))
            paper_points = list(map(paper_point, paper))
            projected = evaluate(sub, paper_points, 1., math.sqrt(12/23), work/'published.log', 9)
            for ref, (point, scale, _) in zip(paper, paper_points):
                born, _, single, finite = projected[point,'sum']
                a0, a1 = float(ref['A0']), float(ref['A1'])
                pole = 4*math.pi**2*single
                ren_finite = 4*math.pi**2*finite
                bare_cdr = ren_finite + pole*(a1/a0 + math.log(4*math.pi) - 0.5772156649015329 - 2*math.log(scale))
                for value, target in [(born/2, a0), (pole, ref['B_l_m1']), (ren_finite, ref['ren_B_l_0']), (bare_cdr, ref['B_l_0'])]:
                    close(value, float(target), tol=2e-11)
    quark = {}
    for key, one in runs['light'].items():
        born, double, single, finite = one
        five, full, imag = (runs[x][key] for x in ('five','full','imag'))
        for actual in (five[0], full[0], imag[0]):
            close(actual, born)
        for x, y in zip(one[1:], five[1:]):
            close(5*x, y, born)
        close(double, 0, born)
        close(single, -born/(12*math.pi**2), born)
        close(imag[1], 0, born)
        close(imag[2], 0, born)
        close(imag[3], math.pi*single, born)
        close(full[1], -born/(3*math.pi**2), born)
        quark[key] = (*one, imag[3], *full[1:])
    write_table(work/'qqbar_madloop.csv', QUARK_HEADER, quark)
    write_table(work/'gg_madloop.csv', GLUON_HEADER, runs['gluons'])
    print('Verified the two 85-row tables, the five-flavour projection and three published points.')


if __name__ == '__main__':
    main()
