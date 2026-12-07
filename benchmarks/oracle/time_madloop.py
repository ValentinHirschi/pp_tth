#!/usr/bin/env python3
"""Time the two supported MadLoop helicity entry points on a single CPU."""
import argparse
import json
import os
import platform
from pathlib import Path
import shutil
import statistics
import subprocess
import sys
import time

sys.dont_write_bytecode = True
from reproduce import HERE, set_parameters


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('standard', type=Path, help='work directory from reproduce.py')
    ap.add_argument('complex', type=Path, help='work directory from reproduce_full.py')
    ap.add_argument('work', type=Path, help='directory for timings, build logs and independent verification')
    ap.add_argument('--cpu', type=int, help='pin the executable to a permitted logical CPU on Linux')
    ap.add_argument('--batches', type=int, default=7)
    ap.add_argument('--repetitions', type=int, default=10)
    args = ap.parse_args()
    if min(args.batches, args.repetitions) < 1:
        ap.error('batches and repetitions must be positive')
    if args.cpu is not None:
        os.sched_setaffinity(0, {args.cpu})
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        ap.error('use an empty timing directory')
    env = {**os.environ, 'OMP_NUM_THREADS':'1', 'OPENBLAS_NUM_THREADS':'1', 'MKL_NUM_THREADS':'1'}
    events = json.loads((HERE.parent/'one-loop-probes.json').read_text())['ttH_MadLoop']['runs']
    names = [e['id'] for e in events]
    paths = ['one_summed_call','sixteen_fixed_calls']
    results = {}
    scenarios = [('qqbar_light_bare', args.standard/'light', 0), ('gg_light_bare', args.complex/'light', 2),
                 ('qqbar_full_ren', args.standard/'full', 0), ('gg_full_ren', args.standard/'gluons', 0)]
    for scenario, process, selector in scenarios:
        sub, = (process.resolve()/'SubProcesses').glob('P*_ttxh')
        set_parameters(sub, 173.3, 125.)
        shutil.copyfile(HERE/'timing.f', sub/'oracle_timing.f')
        # Reuse MadLoop's ordinary standalone objects and linker settings.
        (sub/'oracle-timing.mk').write_text('oracle_timing: oracle_timing.o $(PROCESS) $(LIBS)\n'
                                            '\t$(FC) $(FFLAGS) -o $@ oracle_timing.o $(PROCESS) $(LINKLIBS)\n')
        with (work/(scenario+'-build.log')).open('w') as f:
            subprocess.run(['make','SHELL=/bin/sh','-f','makefile','-f','oracle-timing.mk','oracle_timing'],
                           cwd=sub, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
        lines = [f'{len(names)} {args.batches} {args.repetitions} {selector}']
        for e in events:
            lines.extend(' '.join(p) for p in e['momenta_E_px_py_pz_GeV'])
        log = work/(scenario+'.log')
        with log.open('w') as f:
            start = time.perf_counter()
            subprocess.run([str(sub/'oracle_timing')],cwd=sub,env=env,input='\n'.join(lines)+'\n',
                           text=True,stdout=f,stderr=subprocess.STDOUT,check=True)
            elapsed = time.perf_counter()-start
        stats = {p:{k:{'batch_mean_seconds':[], 'stable_calls':0,'rescued_calls':0,'zero_cancellation_calls':0}
                    for k in paths} for p in names}
        data = {'whole_process_seconds':elapsed,'points':stats}
        for line in log.read_text().splitlines():
            w = line.split()
            if not w:
                continue
            if w[0] == 'SETUP':
                data['set_parameters_seconds'] = float(w[1])
            if w[0] == 'FIRST':
                data['first_summed_call_seconds'] = float(w[1])
                data['first_summed_call_status'] = int(w[2])
            if w[0] == 'WARM':
                item = stats[names[int(w[2])-1]][paths[int(w[3])-1]]
                item['batch_mean_seconds'].append(float(w[4]))
                for key, value in zip(('stable_calls','rescued_calls','zero_cancellation_calls'),w[5:8]):
                    item[key] += int(value)
                if int(w[7]) and (scenario!='gg_light_bare' or float(w[8])>1e-25):
                    raise ValueError(f'Unqualified unstable point: {scenario}, {line}')
        for point in stats.values():
            for mode, item in point.items():
                if len(item['batch_mean_seconds'])!=args.batches:
                    raise ValueError(f'Incomplete timing: {scenario}')
                expected = args.batches * args.repetitions * (16 if mode==paths[1] else 1)
                if sum(item[k] for k in ('stable_calls','rescued_calls','zero_cancellation_calls'))!=expected:
                    raise ValueError(f'Inconsistent call count for {scenario}/{mode}')
                item['median_point_seconds'] = statistics.median(item['batch_mean_seconds'])
        results[scenario] = data
    cpu = platform.processor() or platform.machine()
    if Path('/proc/cpuinfo').exists():
        cpu = next((line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines()
                    if line.startswith('model name')), cpu)
    report = {'madloop':'MG5_aMC 3.7.0, CutTools, CTModeRun=-1, target 1e-9',
              'scope':'Born and virtual real interference through epsilon^0, massless and full QCD sectors',
              'cpu':cpu,'pinned_logical_cpu':args.cpu,'threads':1,'batches':args.batches,
              'repetitions_per_batch':args.repetitions,'results':results}
    (work/'madloop_timing.json').write_text(json.dumps(report,indent=2)+'\n')
    for channel, data in results.items():
        print(channel, *(f'{statistics.median(p[k]["median_point_seconds"] for p in data["points"].values())*1000:.4g} ms' for k in paths))


if __name__ == '__main__':
    main()
