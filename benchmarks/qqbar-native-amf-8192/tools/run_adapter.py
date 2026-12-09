#!/usr/bin/env python3
"""Re-assemble the archived q qbar amplitude from the text scalar bank with the public adapter.

Usage: python3 -B tools/run_adapter.py FULL_ONELOOP_BINARY TABLES_PARENT OUTPUT_DIRECTORY

FULL_ONELOOP_BINARY is a private copy of the release build of the public
example `full_oneloop` (examples/full_oneloop.rs); TABLES_PARENT holds the
directories tables-<mutation> written by tools/adapter_tables.py. Each run is
`full_oneloop qqbar archived --oracle-dir TABLES_PARENT/tables-<mutation>` with
one Rayon worker; Symbolica reads its licence from the environment (for
example through a local launcher) and no lock is taken here. Writes
<mutation>.jsonl, <mutation>.log and meta.json (exit codes, wall seconds, peak
RSS, binary SHA-256) to OUTPUT_DIRECTORY.
"""
import hashlib, json, os, resource, subprocess, sys, time
from pathlib import Path

RUNS = ('none', 'conjugate_i0', 'swap_4_5', 'drop_eps1')


def main():
    binary, tables, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    launcher = os.environ.get('PP_TTH_LAUNCHER')
    out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, SYMBOLICA_HIDE_BANNER='1', RAYON_NUM_THREADS='1')
    meta = {'binary_sha256': hashlib.sha256(binary.read_bytes()).hexdigest(),
            'command': 'full_oneloop qqbar archived --oracle-dir tables-<mutation>', 'runs': {}}
    for name in RUNS:
        cmd = ([launcher] if launcher else []) + [str(binary), 'qqbar', 'archived', '--oracle-dir', str(tables / f'tables-{name}')]
        before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        t = time.monotonic()
        with (out / f'{name}.jsonl').open('w') as o, (out / f'{name}.log').open('w') as e:
            code = subprocess.run(cmd, stdout=o, stderr=e, env=env, cwd=out, timeout=600).returncode
        wall = time.monotonic() - t
        meta['runs'][name] = {'exit': code, 'wall_seconds': round(wall, 3),
                              'peak_rss_kib_children': max(before, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)}
        print(name, code, f'{wall:.2f}s')
    meta['wall_seconds'] = meta['runs']['none']['wall_seconds']
    (out / 'meta.json').write_text(json.dumps(meta, indent=1) + '\n')


if __name__ == '__main__':
    main()
