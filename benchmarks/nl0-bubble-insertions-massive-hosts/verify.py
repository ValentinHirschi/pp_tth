"""Verifier of the 108 n_l^0 gluon-loop / ghost-loop bubble insertions on massive two- and three-point hosts.
Standard library only; no numpy, mpmath, licence or private state.  Needs this directory and the pinned public
files of the repository listed in provenance.json.

  python -B verify.py                  all sections
  python -B verify.py --self-test      also corrupt results, controls and provenance in memory and require rejection
  python -B verify.py --write-controls     maintenance: write controls.json
  python -B verify.py --write-provenance   maintenance: write provenance.json

Sections (each prints what it compares and fails with a reason):
  files      sha256 of every package file and of every pinned public input against provenance.json
  rebuild    build.py regenerates results.json and results-pilot.json byte for byte (Python 3.14); on other versions
             every value, delta and label must be identical and the check figures (relative deviations) equal to
             1e-12 relative + 1e-15 absolute
  checks     every check in results.json passes; pass flags agree with measured vs threshold
  counts     108 graphs: 40 here (12 R-public, 28 S+L), 68 in results-pilot.json (pilot partners, both reviews in);
             pilot status per event: 68 reviewed at 500 GeV; at 1 TeV 16 reviewed (three-gluon pilot), 12 independently
             checked by this package's review, 40 own evaluation (engine 2, cross-checked by engine B), not reviewed
  floor      every non-zero entry of every graph has delta >= 1e-12 x graph scale (raw mu^2 = 1, per part); the
             deltas of the other charts are the linear transport of the raw ones
  relation   R-public graphs = (C_A/T_F)(a_X, b_X) x the public split, recomputed with exact fractions;
             every pair: a_gh x gluon = a_gl x ghost (metric) and b_gh x gluon = b_gl x ghost (long), i.e. both
             members imply the same partner; pair_* = gluon + ghost
  charts     every chart = (mu^2)^(2 eps) exp(2 gamma_E eps) transport of raw_mu2=1, per graph and pair
  colour     structure components add up to the full colour; fractions exact (-8/9 or 1 or single)
  zeros      analytic zeros (eps^-3 everywhere, eps^-2 on four-gluon hosts) printed as exact zeros
  labels     every graph labelled as a gauge-dependent piece; no aggregate other than gluon+ghost pairs
  privacy    no absolute filesystem path, e-mail address, compute-node name or scheduler option in any package file
             (every file, whatever its suffix, this verifier included)
  controls   every negative control (build.compute(variant)) fails its named checks; controls.json regenerated
"""
import copy
import hashlib
import json
import re
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build  # noqa: E402
import laurent as Lr  # noqa: E402

ROOT = build.ROOT
PACKAGE = ['README.md', 'build.py', 'verify.py', 'laurent.py', 'results.json', 'results-pilot.json', 'controls.json',
           'costs.json', 'review/independent-review.json'] + build.FIXTURES + sorted(
    str(q.relative_to(HERE)) for q in (HERE / 'native').rglob('*')
    if q.is_file() and '__pycache__' not in q.parts)
CONTROLS = [
    ('ghost_sign_flipped', 'ghost-loop coefficients with the wrong closed-loop sign', ['R1_direct_pair', 'R2_pair_transverse']),
    ('gluon_coefficient_at_D4', 'gluon-loop coefficients a, b frozen at D = 4 (eps dependence dropped)',
     ['R1_direct_pair', 'R2_pair_transverse']),
    ('no_colour_ratio', 'C_A/T_F replaced by 1', ['R1_direct_pair', 'R2_pair_transverse']),
    ('metric_long_swapped', 'partner metric and longitudinal parts exchanged', ['R1_direct_pair', 'R2_pair_transverse']),
    ('engine2_perturbed', 'engine-2 partner values scaled by 1 + 1e-9', ['P1_public_split_vs_engine2',
                                                                          'I1_independent_per_family']),
    ('exp_gamma_sign', 'exp measure with exp(-2 gamma_E eps)', ['C1_charts']),
    ('pilot_wrong_partner', 'the pilot value of D0434 used for the partner D0433', ['I1_independent_per_family']),
]
FAIL = []


def fail(sec, msg):
    FAIL.append('%s: %s' % (sec, msg))
    print('  FAIL', sec, msg)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def S(d):
    return {int(k): complex(v[0], v[1]) for k, v in d.items()}


def mulq(series, coeffs, lo=-3, hi=0):
    return {n: sum((series[m] * float(coeffs[n - m]) for m in series if 0 <= n - m < len(coeffs) and m >= lo), 0j)
            for n in range(lo, hi + 1)}


def close(a, b, tol, orders=(-2, -1, 0)):
    big = max(max(abs(b[k]) for k in orders), 1e-300)
    return max(abs(a[k] - b[k]) / (abs(b[k]) if abs(b[k]) > 1e-12 * big else big) for k in orders) <= tol


# ------------------------------------------------------------------ sections
def sec_files(prov):
    n = 0
    for f in PACKAGE:
        if prov['package_sha256'].get(f) != sha(HERE / f):
            fail('files', 'sha256 of %s' % f)
        n += 1
    for k, f in build.PUBLIC.items():
        if prov['public_inputs_sha256'].get(f) != sha(ROOT / f):
            fail('files', 'sha256 of public input %s' % f)
        n += 1
    print('files: %d sha256 compared' % n)


def same_numbers(x, y, rel, ab=0.0):
    """structural equality with floats equal to rel (relative to max(|x|, |y|)) or ab (absolute)"""
    if isinstance(x, dict):
        return isinstance(y, dict) and set(x) == set(y) and all(same_numbers(x[k], y[k], rel, ab) for k in x)
    if isinstance(x, list):
        return isinstance(y, list) and len(x) == len(y) and all(same_numbers(a, b, rel, ab) for a, b in zip(x, y))
    if isinstance(x, float) and isinstance(y, float):
        return abs(x - y) <= rel * max(abs(x), abs(y)) + ab
    return x == y


def sec_rebuild(res, pil):
    a, b = build.compute()
    if build.dumps(a) == (HERE / 'results.json').read_text() and build.dumps(b) == (HERE / 'results-pilot.json').read_text():
        print('rebuild: results.json and results-pilot.json regenerated byte for byte')
        return a, b
    # another Python version: summation order may change the last bits of check diagnostics
    ok = all(same_numbers(x[k], y[k], 0.0) for x, y in ((a, res), (b, pil)) for k in x if k != 'checks') and \
        set(a) == set(res) and set(b) == set(pil) and same_numbers(a['checks'], res['checks'], 1e-12, 1e-15)
    if not ok:
        fail('rebuild', 'build.py does not regenerate results.json / results-pilot.json (values, deltas or labels differ, '
                        'or check figures beyond 1e-12 relative + 1e-15 absolute)')
    print('rebuild: not byte for byte on Python %s; every value, delta and label identical, check figures (relative '
          'deviations) to 1e-12 relative + 1e-15 absolute' % sys.version.split()[0])
    return a, b


# checks that are reported as failed, with the reason in the results file; any other failure, or an
# acknowledgement on any other check, is an error
ACKNOWLEDGED_FAILURES = {'L2_deformation_scan'}


def sec_checks(res):
    nack = 0
    for c in res['checks']:
        ok = c['n_compared'] > 0 and c['measured'] <= c['threshold']
        if ok != c['pass']:
            fail('checks', '%s pass=%s measured %.3e threshold %.1e' % (c['name'], c['pass'], c['measured'], c['threshold']))
        elif 'acknowledged_failure' in c and (c['pass'] or c['name'] not in ACKNOWLEDGED_FAILURES):
            fail('checks', '%s carries an acknowledgement it may not carry' % c['name'])
        elif not c['pass'] and not (c['name'] in ACKNOWLEDGED_FAILURES and c.get('acknowledged_failure')):
            fail('checks', '%s FAILED: measured %.3e threshold %.1e' % (c['name'], c['measured'], c['threshold']))
        elif not c['pass']:
            nack += 1
            print('checks: %s FAILED as reported (measured %.3e, threshold %.1e): %s' % (
                c['name'], c['measured'], c['threshold'], c['acknowledged_failure']))
    print('checks: %d named checks, %d reported failure(s)' % (len(res['checks']), nack))


def sec_counts(res, pil):
    G = dict(res['graphs'])
    P = dict(pil['graphs'])
    modes = {}
    for g in list(G.values()) + list(P.values()):
        modes[g['mode']] = modes.get(g['mode'], 0) + 1
    st = {}
    for name, g in P.items():
        for ev in build.EVS:
            s_ = g['status'][ev] if isinstance(g['status'], dict) else 'single status for both events'
            key = (ev, 'reviewed' if s_ == 'reviewed' else 'review of this package' if s_ == build.STATUS_REVIEW
                   else 'own evaluation' if s_ == build.STATUS_OWN else s_)
            st[key] = st.get(key, 0) + 1
            light = g['pilot'] == 'gg-light-bubble-three-point54'
            want = 'reviewed' if (ev == 'archived500' or not light) else \
                (build.STATUS_REVIEW if name in build.REVIEW_SAMPLED else build.STATUS_OWN)
            if s_ != want:
                fail('counts', '%s %s status %r, expected %r' % (name, ev, s_, want))
    want_st = {('archived500', 'reviewed'): 68, ('authors1tev', 'reviewed'): 16,
               ('authors1tev', 'review of this package'): 12, ('authors1tev', 'own evaluation'): 40}
    if len(G) != 40 or len(P) != 68 or modes != {'R-public': 12, 'S+L': 28, 'R-pilot': 68} or st != want_st:
        fail('counts', 'graph counts %d/%d modes %s pilot status %s' % (len(G), len(P), modes, st))
    if set(G) & set(P):
        fail('counts', 'a graph appears in both parts')
    print('counts: %d + %d graphs, modes %s, pilot status per event %s' % (
        len(G), len(P), modes, {'%s/%s' % k: v for k, v in sorted(st.items())}))


def sec_relation(res, pil):
    pub = json.load(open(ROOT / build.PUBLIC['qq_split']))['results']
    n = 0
    for ev in build.EVS:
        for name, g in res['graphs'].items():
            if g['mode'] != 'R-public':
                continue
            X = build.BUBBLES[g['bubble']]
            k = [x for x in pub[ev]['raw_mu2=1'] if x.split()[0] == g['partner']][0]
            for part in ('metric', 'long'):
                p = S(pub[ev]['raw_mu2=1'][k]['full_colour_' + part])
                pred = mulq(p, [c * Lr.CA_OVER_TF for c in Lr.COEF[X][part]])
                val = S(res['results'][ev]['raw_mu2=1'][name][part])
                if not close(val, pred, 1e-14, orders=(-3, -2, -1, 0)) and max(abs(val[k]) for k in (-2, -1, 0)) > 0:
                    fail('relation', '%s %s %s vs public split' % (name, ev, part))
                n += 1
        for R in (res, pil):
            for pname, pm in R['pairs'].items():
                gl, gh = pm['gluon_loop_graph'], pm['ghost_loop_graph']
                v = R['results'][ev]['raw_mu2=1']
                for part in ('metric', 'long'):
                    A = S(v[gl][part])
                    B = S(v[gh][part])
                    lhs = mulq(A, Lr.COEF['ghost'][part])
                    rhs = mulq(B, Lr.COEF['gluon'][part])
                    if not close(lhs, rhs, 1e-13):
                        fail('relation', 'pair %s %s %s: members imply different partners' % (pname, ev, part))
                    s_ = {k: A[k] + B[k] for k in A}
                    pr = S(R['pair_results'][ev]['raw_mu2=1'][pname]['pair_' + part])
                    if not close(pr, s_, 1e-15, orders=(-3, -2, -1, 0)):
                        fail('relation', 'pair %s %s %s != gluon + ghost' % (pname, ev, part))
                    n += 2
    print('relation: %d comparisons' % n)


def sec_charts(res, pil, mt):
    n = 0
    for R in (res, pil):
        for blk in ('results', 'pair_results'):
            for ev in build.EVS:
                raw = R[blk][ev]['raw_mu2=1']
                for name, comps in raw.items():
                    for comp, d in comps.items():
                        s_ = S(d)
                        u = {int(k): (v[2], v[3]) for k, v in d.items()}
                        for ch in build.CHARTS[1:]:
                            v, _ = build.chart(s_, u, ch, mt[ev])
                            ref = S(R[blk][ev][ch][name][comp])
                            # round-off relative to the largest input order (the mu = m_t transport cancels)
                            sc = max(abs(s_[k]) for k in (-3, -2, -1, 0))
                            if comp == 'pair_total':   # metric + long, which can cancel strongly
                                sc = max([sc] + [abs(S(comps[c])[k]) for c in ('pair_metric', 'pair_long')
                                                 for k in (-3, -2, -1, 0)])
                            if sc and max(abs(ref[k] - v[k]) for k in (-3, -2, -1, 0)) > 1e-14 * sc:
                                fail('charts', '%s %s %s %s' % (name, ev, ch, comp))
                            n += 1
    print('charts: %d transports' % n)


def sec_floor(res, pil, mt):
    n = 0
    for R in (res, pil):
        for ev in build.EVS:
            raw = R['results'][ev]['raw_mu2=1']
            for name, comps in raw.items():
                for part in ('metric', 'long'):
                    d = comps[part]
                    sc = max(abs(complex(*d[str(k)][:2])) for k in build.CHK_ORDERS)
                    for k in build.OUT_ORDERS:
                        for i in (0, 1):
                            if (d[str(k)][i] != 0 or d[str(k)][2 + i] != 0) and \
                                    d[str(k)][2 + i] < build.FLOOR * sc * (1 - 1e-15):
                                fail('floor', '%s %s %s eps^%d delta %.3e < %.0e x scale %.3e' % (
                                    name, ev, part, k, d[str(k)][2 + i], build.FLOOR, sc))
                            n += 1
                    # the other charts carry the linear transport of these deltas
                    s_ = S(d)
                    u = {int(k): (v[2], v[3]) for k, v in d.items()}
                    for ch in build.CHARTS[1:]:
                        _, ut = build.chart(s_, u, ch, mt[ev])
                        got = R['results'][ev][ch][name][part]
                        for k in build.OUT_ORDERS:
                            for i in (0, 1):
                                if abs(got[str(k)][2 + i] - ut[k][i]) > 1e-14 * max(ut[k][i], 1e-300):
                                    fail('floor', '%s %s %s %s eps^%d delta not the transported one' % (name, ev, ch, part, k))
    print('floor: %d raw entries with delta >= %.0e x graph scale (or exact zeros); chart deltas transported' % (n, build.FLOOR))


def sec_colour(res, pil):
    n = 0
    for R in (res, pil):
        for ev in build.EVS:
            for ch in build.CHARTS:
                for name, comps in R['results'][ev][ch].items():
                    for part in ('metric', 'long'):
                        parts = [c for c in comps if c.endswith('_' + part) and c != part]
                        if not parts:
                            if R['graphs'][name]['host_kind'] != '4g':
                                fail('colour', '%s: no structure components' % name)
                            continue
                        tot = S(comps[part])
                        s_ = {k: sum(S(comps[c])[k] for c in parts) for k in tot}
                        if not close(s_, tot, 1e-14, orders=(-3, -2, -1, 0)):
                            fail('colour', '%s %s %s structures do not add up' % (name, ev, part))
                        if len(parts) == 2:
                            f = {c: S(comps[c])[0] / tot[0] for c in parts}
                            if abs(f['CA_CF_' + part] + 8) > 1e-12 or abs(f['CA_mCA2_' + part] - 9) > 1e-12:
                                fail('colour', '%s spanning-gluon fractions %s' % (name, f))
                        n += 1
    print('colour: %d structure sums' % n)


def sec_zeros(res, pil):
    n = 0
    for R in (res, pil):
        for blk in ('results', 'pair_results'):
            for ev in build.EVS:
                for ch in build.CHARTS:
                    for name, comps in R[blk][ev][ch].items():
                        zs = R['graphs'][name]['analytic_zeros'] if blk == 'results' else {'-3': ''}
                        for comp, d in comps.items():
                            for zk in zs:
                                if d[zk] != [0.0, 0.0, 0.0, 0.0]:
                                    fail('zeros', '%s %s %s %s eps^%s is not printed as an analytic zero' % (name, ev, ch, comp, zk))
                            v = d['-3']
                            big = max(abs(complex(*d[k][:2])) for k in ('-2', '-1', '0'))
                            if abs(v[0]) > v[2] + 1e-12 * big or abs(v[1]) > v[3] + 1e-12 * big:
                                fail('zeros', '%s %s %s %s eps^-3 = %s' % (name, ev, ch, comp, v))
                            n += 1
    print('zeros: %d eps^-3 entries' % n)


def sec_labels(res, pil):
    n = 0
    for R in (res, pil):
        for name, g in R['graphs'].items():
            if 'gauge-dependent' not in g['label']:
                fail('labels', '%s lacks the gauge-dependence label' % name)
            n += 1
        for pname, p in R['pairs'].items():
            if pname != '%s+%s' % (p['gluon_loop_graph'], p['ghost_loop_graph']) or 'not a channel total' not in p['label']:
                fail('labels', 'pair %s' % pname)
        for ev in build.EVS:
            for ch in build.CHARTS:
                if set(R['results'][ev][ch]) != set(R['graphs']) or set(R['pair_results'][ev][ch]) != set(R['pairs']):
                    fail('labels', 'entries other than graphs and pairs in %s %s' % (ev, ch))
    print('labels: %d graphs labelled; only graphs and gluon+ghost pairs present' % n)


# the patterns are assembled from pieces so that this file, which is scanned too, does not match itself
_SL = '/'
PRIV = [re.compile(r'(?<![\w.])' + _SL + r'(home|shared|Users|tmp|common|scratch|var' + _SL + 'folders)' + _SL),
        re.compile(r'[A-Za-z0-9._%+-]+' + '@' + r'[A-Za-z0-9.-]+\.[A-Za-z]{2,}'),
        re.compile(r'\b[a-z]' + 'node' + r'\d+\b'),
        re.compile('(?i)#' + 'SBATCH|--(account|partition|q' + 'os)='),
        re.compile('(?i)' + 'sk-' + 'ant-|gh' + 'p_[A-Za-z0-9]{20}')]


def sec_privacy(files=None):
    n = 0
    for f in sorted(HERE.rglob('*')) if files is None else files:
        if not f.is_file() or '__pycache__' in f.parts:
            continue
        t = f.read_bytes().decode('utf-8', errors='replace')
        for p in PRIV:
            m = p.search(t)
            if m:
                fail('privacy', '%s contains %r' % (f.relative_to(HERE), m.group(0)))
        n += 1
    print('privacy: %d files scanned, this verifier included (absolute paths, e-mail addresses, compute nodes, '
          'scheduler options, tokens)' % n)


def run_controls():
    out = []
    for name, mutation, must in CONTROLS:
        a, _ = build.compute(name)
        failing = sorted(c['name'] for c in a['checks'] if not c['pass'])
        out.append({'name': name, 'mutation': mutation, 'must_fail': must, 'all_failing_checks': failing,
                    'observed': {c['name']: '%.3e > %.0e' % (c['measured'], c['threshold']) for c in a['checks']
                                 if not c['pass']},
                    'fails_as_stated': all(m in failing for m in must)})
    return {'schema': 'nl0-bubble-insertions/controls/1',
            'note': 'each control is build.compute(name): one deliberate mutation of the release computation',
            'controls': out}


def sec_controls(ctrl_file):
    c = run_controls()
    for x in c['controls']:
        if not x['fails_as_stated']:
            fail('controls', '%s did not fail %s (failing: %s)' % (x['name'], x['must_fail'], x['all_failing_checks']))
    if build.dumps(c) != ctrl_file:
        fail('controls', 'controls.json is not regenerated byte for byte')
    print('controls: %d negative controls' % len(c['controls']))
    return c


def write_provenance():
    prov = json.load(open(HERE / 'provenance.json')) if (HERE / 'provenance.json').exists() else {}
    prov['schema'] = 'nl0-bubble-insertions/provenance/1'
    prov['package_sha256'] = {f: sha(HERE / f) for f in PACKAGE}
    prov['public_inputs_sha256'] = {f: sha(ROOT / f) for f in build.PUBLIC.values()}
    (HERE / 'provenance.json').write_text(json.dumps(prov, indent=1, sort_keys=True) + '\n')


def main():
    if '--write-controls' in sys.argv:
        (HERE / 'controls.json').write_text(build.dumps(run_controls()))
        return
    if '--write-provenance' in sys.argv:
        write_provenance()
        return
    prov = json.load(open(HERE / 'provenance.json'))
    res = json.load(open(HERE / 'results.json'))
    pil = json.load(open(HERE / 'results-pilot.json'))
    _, _, mt = build.load_inputs()
    sec_files(prov)
    sec_rebuild(res, pil)
    sec_checks(res)
    sec_counts(res, pil)
    sec_relation(res, pil)
    sec_charts(res, pil, mt)
    sec_floor(res, pil, mt)
    sec_colour(res, pil)
    sec_zeros(res, pil)
    sec_labels(res, pil)
    sec_privacy()
    sec_controls((HERE / 'controls.json').read_text())
    if '--self-test' in sys.argv:
        self_test(res, pil, prov, mt)
    print('\nVERIFY %s (%d failures)' % ('PASSED' if not FAIL else 'FAILED', len(FAIL)))
    sys.exit(1 if FAIL else 0)


def self_test(res, pil, prov, mt):
    """each corruption must be rejected by the named section"""
    global FAIL
    keep = FAIL
    cases = []
    r1 = copy.deepcopy(res)
    g = sorted(r1['graphs'])[0]
    r1['results']['archived500']['raw_mu2=1'][g]['metric']['0'][0] *= -1
    cases.append(('flip one eps^0 sign', lambda: sec_relation(r1, pil) or sec_charts(r1, pil, mt)))
    r2 = copy.deepcopy(res)
    r2['checks'][0]['pass'] = not r2['checks'][0]['pass']
    cases.append(('flip a check flag', lambda: sec_checks(r2)))
    r2b = copy.deepcopy(res)
    for c in r2b['checks']:
        c.pop('acknowledged_failure', None)
    cases.append(('drop the reason of a reported failure', lambda: sec_checks(r2b) if any(not c['pass'] for c in r2b['checks'])
                  else fail('checks', 'no reported failure to drop')))
    r2c = copy.deepcopy(res)
    c0 = [c for c in r2c['checks'] if c['pass']][0]
    c0['measured'], c0['pass'], c0['acknowledged_failure'] = 2 * c0['threshold'] + 1e-30, False, 'excuse'
    cases.append(('acknowledge a failure of a check not on the list', lambda: sec_checks(r2c)))
    r3 = copy.deepcopy(pil)
    n = sorted(r3['graphs'])[0]
    r3['graphs'][n]['label'] = 'individual graph'
    cases.append(('drop a gauge-dependence label', lambda: sec_labels(res, r3)))
    r4 = copy.deepcopy(res)
    for ev in build.EVS:
        for ch in build.CHARTS:
            r4['results'][ev][ch]['TOTAL'] = {}
    cases.append(('add an aggregate entry', lambda: sec_labels(r4, pil)))
    p5 = copy.deepcopy(prov)
    p5['package_sha256']['results.json'] = '0' * 64
    cases.append(('corrupt a provenance hash', lambda: sec_files(p5)))
    r6 = copy.deepcopy(pil)
    gg = sorted(r6['graphs'])[0]
    r6['results']['authors1tev']['exp_mu=mt'][gg]['long']['-1'][1] *= 1.001
    cases.append(('corrupt one exp chart value', lambda: sec_charts(res, r6, mt)))
    r7 = copy.deepcopy(pil)
    own = sorted(n for n, g in r7['graphs'].items() if g['status']['authors1tev'] == build.STATUS_OWN)[0]
    r7['graphs'][own]['status']['authors1tev'] = 'reviewed'      # the unmet point of the review (C1)
    cases.append(('change a pilot review status', lambda: sec_counts(res, r7)))
    r8 = copy.deepcopy(pil)
    z = sorted(r8['graphs'])[0]
    r8['results']['archived500']['raw_mu2=1'][z]['metric']['-3'][0] = 1e-30
    cases.append(('noise at an analytic zero', lambda: sec_zeros(res, r8)))
    ok = 0
    for name, fn in cases:
        FAIL = []
        fn()
        if FAIL:
            ok += 1
            print('  self-test: %-34s rejected' % name)
        else:
            keep.append('self-test: corruption "%s" not rejected' % name)
            print('  self-test: %-34s NOT rejected' % name)
    FAIL = keep
    print('self-test: %d/%d corruptions rejected' % (ok, len(cases)))


if __name__ == '__main__':
    main()
