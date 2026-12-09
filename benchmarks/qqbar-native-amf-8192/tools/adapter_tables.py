#!/usr/bin/env python3
"""Write the native text scalar bank in the public adapter schemas.

Usage: python3 -B tools/adapter_tables.py EMPTY_DIRECTORY [--mutation none|conjugate_i0|swap_4_5|drop_eps1]

The output directory holds `ordered_scalar_bank.csv`, `ordered_scalar_errors.csv`
and `ordered_elementary_positive.csv` (the three schemas read by the public
`full_oneloop --oracle-dir`) with the 33 archived q qbar rows taken only from
`results/scalar_bank.csv`, plus byte copies of the public `full_laurent.csv`
and `authors_madloop.csv` that the adapter also opens. The binary bank is not
read. Mutations are the negative controls of README section "Negative controls".
"""
import csv, shutil, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
ORDERS = {-2: 'm2', -1: 'm1', 0: '0', 1: 'p1'}


def main():
    out = Path(sys.argv[1])
    mutation = sys.argv[3] if len(sys.argv) > 3 and sys.argv[2] == '--mutation' else 'none'
    if mutation not in ('none', 'conjugate_i0', 'swap_4_5', 'drop_eps1'):
        sys.exit('unknown mutation')
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        sys.exit('use an empty directory')
    rows = list(csv.DictReader((HERE / 'results' / 'scalar_bank.csv').open()))
    value = {(int(r['column']), int(r['order'])): r for r in rows}
    meta = {int(r['column']): (r['lines'], r['key_sha256']) for r in rows}
    source = {c: c for c in range(33)}
    if mutation == 'swap_4_5':
        source[4], source[5] = 5, 4

    def cell(col, order):
        r = value[source[col], order]
        im = r['im']
        if mutation == 'conjugate_i0':
            im = im[1:] if im.startswith('-') else ('-' + im if im != '0' else im)
        return r['re'], im, r['comparison_error']

    files = [(out / n).open('w', newline='') for n in
             ('ordered_scalar_bank.csv', 'ordered_scalar_errors.csv', 'ordered_elementary_positive.csv')]
    bank, errs, pos = (csv.writer(f, lineterminator='\n') for f in files)
    bank.writerow(['point', 'channel', 'column', 'lines', 'key_sha256', 'raw_m2_re', 'raw_m2_im', 'raw_m1_re',
                   'raw_m1_im', 'raw_0_re', 'raw_0_im'])
    errs.writerow(['point', 'channel', 'column', 'lines', 'key_sha256', 'err_m2', 'err_m1', 'err_0'])
    pos.writerow(['point', 'channel', 'column', 'lines', 'key_sha256', 'raw_p1_re', 'raw_p1_im', 'err_p1'])
    for col in range(33):
        head = ['archived', 'qqbar', col, *meta[col]]
        cells = {k: cell(col, k) for k in ORDERS}
        bank.writerow(head + [x for k in (-2, -1, 0) for x in cells[k][:2]])
        errs.writerow(head + [cells[k][2] for k in (-2, -1, 0)])
        if mutation != 'drop_eps1':
            pos.writerow(head + list(cells[1]))
    for f in files:
        f.close()
    for name in ('full_laurent.csv', 'authors_madloop.csv'):
        shutil.copyfile(HERE.parent / 'oracle' / name, out / name)


if __name__ == '__main__':
    main()
