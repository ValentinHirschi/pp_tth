#!/usr/bin/env python3
"""Exercise the normal point entry with small quadratures and a deliberate wrong contour."""
import argparse
import contextlib
import io
import json
import subprocess
import sys
import time
from pathlib import Path

import tl_release as release


def run_point(chart, jobs, out):
    args = argparse.Namespace(chart=','.join(chart), mt='1733/10', jobs=jobs, out=str(out))
    with contextlib.redirect_stdout(io.StringIO()):
        release.mode_point(args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True, help='new directory for the diagnostic outputs')
    parser.add_argument('-j', '--jobs', type=int, default=4)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    invariants = release.chart_of(0)[0][1:]
    cmd = [sys.executable, '-B', str(Path(release.__file__)), '--point', '--chart', ','.join(['2', *invariants])]
    invalid = subprocess.run(cmd, text=True, capture_output=True, timeout=10)
    if invalid.returncode == 0 or 'Invalid --point chart' not in invalid.stderr:
        raise RuntimeError('the CLI accepted the unphysical h=2 chart or failed outside the chart check')
    # Keep the production 24-point epsilon circle. Only the integration grids are reduced.
    for name, q, n in (('central', 2, 48), ('order', 3, 64)):
        release.R_SETTINGS[name].update(ladder=None, qv=q, qb=q, se=(n, 2))
        release.BOX_LADDER[name] = None
    chart = ['12/23', *invariants]
    t = time.perf_counter()
    good_path = args.out / 'physical-reduced-grid.json'
    run_point(chart, args.jobs, good_path)
    good = json.loads(good_path.read_bytes())
    if good['audit']['integration_tasks'] != 32 or good['audit']['bad_sign_points'] != 0:
        raise RuntimeError('physical contour failed the new-point audit')
    release.R_SETTINGS['central']['lam'] *= -1
    wrong_path = args.out / 'flipped-reduced-grid.json'
    try:
        run_point(chart, args.jobs, wrong_path)
    except SystemExit as exc:
        if not str(exc).startswith('POINT FAILED:'):
            raise
    else:
        raise RuntimeError('the point entry accepted a deliberately flipped contour')
    wrong = json.loads(wrong_path.read_bytes())
    counts = wrong['audit']['bad_sign_points_by_setting']
    if (wrong['status'] != 'failed_contour_sign' or 'class_central' in wrong or
            wrong['audit']['integration_tasks'] != 32 or counts['central'] <= 0 or counts['order'] != 0):
        raise RuntimeError('the failed point did not report the offending setting')
    print(json.dumps(dict(passed=True, purpose='reduced-grid chart and contour regression',
                          invalid_chart=invalid.stderr.strip(), physical=good['audit'],
                          flipped=wrong['audit'], wall_s=time.perf_counter() - t), indent=2))


if __name__ == '__main__':
    main()
