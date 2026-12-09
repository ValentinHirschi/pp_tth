#!/usr/bin/env python3
"""Evaluate the 33 ordered q qbar corners with OneLOop at the native bank's exact binary64 points.

Usage: python3 -B tools/oneloop_at_anchor.py MG5_BIN/mg5_aMC EMPTY_WORK_DIRECTORY

This reuses the public driver ../oracle/reproduce_bank.py (OneLOop 3.6 from the
CutTools copy bundled with MG5_aMC 3.7.0, binary64 and binary128, two box
routings) without modifying it. Only the points differ: besides the archived
and nearby2 decimal events (which must reproduce the public table), it adds the
exact rational chart stored in the native bank (`binary64_anchor`) and that
anchor plus the stored transport direction (`binary64_nearby2`). It writes
`oneloop_points.csv` (binary128, both routings and binary64 differences) and
`oneloop-provenance.json` to the work directory. No solver, Symbolica or licence.
"""
import csv, importlib.util, json, sys
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location('reproduce_bank', HERE.parent / 'oracle' / 'reproduce_bank.py')
rb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rb)
sys.path.insert(0, str(HERE))
import amfbank  # noqa: E402


def main():
    mg5, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        sys.exit('use an empty work directory')
    bank = amfbank.decode((HERE / 'fixtures' / 'physical-boundaries.bin').read_bytes())
    dom = bank['identities'][0]['domain']
    anchor = [F(x) for x in dom['anchor']]
    direction = [F(x) for x in dom['directions'][0]]
    h = F(dom['h'])
    charts = rb.charts()
    coords = {'archived': charts['archived'], 'nearby2': charts['nearby2'],
              'binary64_anchor': [F(1), h, *anchor],
              'binary64_nearby2': [F(1), h, *(a + d for a, d in zip(anchor, direction))]}
    keys = json.loads((HERE.parent / 'master-bank-keys.json').read_text())
    jobs, rows = rb.collect_jobs({'qqbar': keys['qqbar'], 'gg': []}, coords)
    source = mg5.parent.parent / 'vendor' / 'CutTools' / 'src' / 'avh' / 'avh_olo.f90'
    content = source.read_bytes()
    version = rb.re.search(rb'This file is part of OneLOop-([0-9.]+[0-9])', content).group(1).decode()
    (work / 'oneloop-provenance.json').write_text(json.dumps({
        'oneloop_version': version, 'source': 'vendor/CutTools/src/avh/avh_olo.f90 of MG5_aMC 3.7.0',
        'source_sha256': rb.sha256(content).hexdigest(), 'driver': 'benchmarks/oracle/reproduce_bank.py',
        'points': {k: [str(v) for v in x] for k, x in coords.items()}}, indent=1) + '\n')
    low = rb.run_library(mg5, work, jobs, 8)
    high = rb.run_library(mg5, work, jobs, 16)
    with (work / 'oneloop_points.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['point', 'column', 'lines', 'key_sha256', *rb.COLS, 'routing_diff', 'binary64_diff'])
        for (point, channel, col), (key, variants) in rows.items():
            base = rb.raw(variants[0], high)
            perm = rb.raw(variants[1], high)
            dbl = rb.raw(variants[0], low)
            rdiff = max(abs(x - y) for x, y in zip(base, perm))
            ddiff = max(abs(x - y) for x, y in zip(base, dbl))
            w.writerow([point, col, len(key['masses']), rb.key_hash(key),
                        *(format(x, '.32e') if x else '0' for x in base),
                        format(rdiff, '.3e'), format(ddiff, '.3e')])
    print(len(rows), 'rows', len(jobs), 'OneLOop argument lists per precision')


if __name__ == '__main__':
    main()
