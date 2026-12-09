#!/usr/bin/env python3
"""Positive-order tadpoles and bubbles at the native bank's exact binary64 points.

Usage: python3 -B tools/elementary_at_anchor.py OUTPUT.csv   (needs mpmath)

Calls the public ../oracle/elementary_bank.py (Feynman-parameter log moments,
75 digits, order-doubling error estimate) unchanged, at the archived and
nearby2 decimal events (which must reproduce the public table
ordered_elementary_positive.csv) and at the two exact rational charts stored in
the native bank. Writes eps^-1 .. eps^1 for the 11 elementary q qbar columns.
"""
import csv, json, sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE.parent / 'oracle'))
sys.path.insert(0, str(HERE))
import elementary_bank as eb  # noqa: E402
import amfbank  # noqa: E402

mp = eb.mp


def main():
    out = Path(sys.argv[1])
    dom = amfbank.decode((HERE / 'fixtures' / 'physical-boundaries.bin').read_bytes())['identities'][0]['domain']
    anchor = [F(x) for x in dom['anchor']]
    direction = [F(x) for x in dom['directions'][0]]
    h = F(dom['h'])
    charts = eb.charts()
    coords = {'archived': charts['archived'], 'nearby2': charts['nearby2'],
              'binary64_anchor': [F(1), h, *anchor],
              'binary64_nearby2': [F(1), h, *(a + d for a, d in zip(anchor, direction))]}
    keys = json.loads((HERE.parent / 'master-bank-keys.json').read_text())['qqbar']
    rows = []
    for point, x in coords.items():
        for col, key in enumerate(keys):
            m, dist = eb.geometry(key, x)
            if len(m) > 2:
                continue
            q = dist[0][1] if len(m) == 2 else 0
            values, errors = eb.scalar(m, q)
            row = [point, col, len(m), eb.key_hash(key)]
            for v in values[:3]:
                row.extend(mp.nstr(z, 50) for z in (mp.re(v), mp.im(v)))
            row.append(mp.nstr(max(errors[2], mp.mpf('1e-43') * max(1, abs(values[2]))), 5))
            rows.append(row)
    with out.open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['point', 'column', 'lines', 'key_sha256', 'raw_m1_re', 'raw_m1_im', 'raw_0_re', 'raw_0_im',
                    'raw_p1_re', 'raw_p1_im', 'err_p1'])
        w.writerows(rows)
    print(len(rows), 'elementary rows')


if __name__ == '__main__':
    main()
