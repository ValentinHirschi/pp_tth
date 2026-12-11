"""Offline verifier of the bubble-insertion massive-box stage-one release.  Standard library only.
Needs this directory and the pinned public files of the repository listed in provenance.json.

  python -B verify.py                    all sections
  python -B verify.py --self-test        also corrupt the results and inputs in memory; every corruption must be
                                         rejected by the section named for it
  python -B verify.py --write-provenance maintenance: write provenance.json

Sections (each fails with a reason):
  files      sha256 of every package file and every pinned public input against provenance.json; no unlisted file
  rebuild    build.py regenerates results.json byte for byte
  counts     48 graphs: 42 (14 light-quark, 14 ghost-loop, 14 gluon-loop), D0431/D0432 metric, D071 D072 D166 D167
  values     every central value equals the producer's value as received (no value changed)
  R1         42 graphs: u[chart][n] >= sum_k |l|^k/k! a_sup[raw_mu2=1][n-k] (relative tolerance 1e-9) and
             u >= the producer's supported allowance, for every graph, event, component, part and order
  R1_review  the review's own script review/allowance_table.py (byte copy), run on the restated allowances:
             entries_chart_allowance_below_transport = 0 in every cell; its needed_over_S equals section R2's maxima
  R2         every (event, family group, part, chart, order) cell of the review table is quoted, with a relative
             uncertainty >= the review's state_at_least_over_S and >= the largest u/S of the cell; the review's
             numbers are reproduced from the restated allowances (to its two-digit rounding); the correlated-method
             statement is in results.json and README.md
  R3         D0431/D0432 metric, all 320 compared entries: u >= |producer - reviewer| (diff_over_S x S),
             u >= review column x S, chart u >= transport of the raw u; colour zeros stay exact zeros (the
             reviewer's value there is its own rounding, <= 1e-14 S)
  R4         every graph key carries its cell and is unique; README names D0431, D0432, D1032, D1577 only with the cell
  relation   D071 D072 D166 D167 recomputed from the public D131/D132 split with exact rational rho series:
             bitwise equal
  charts     every chart = exp(l eps) x raw_mu2=1 within the stated uncertainty (42 graphs, D0431/D0432)
  colour     full = c_AB + c_BA + c_d and total = metric + long within the stated uncertainty
  privacy    no absolute path, e-mail address or campaign directory name in any package file
"""
import copy
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build  # noqa: E402

ROOT = build.ROOT
EVENTS, CHARTS = build.EVENTS, build.CHARTS
PACKAGE = ['README.md', 'build.py', 'verify.py', 'results.json', 'review/allowance_table.py'] + build.FIXTURES
PUBLIC = [build.PUBLIC_RESULTS] + [build.EVENT_FILES[e] for e in EVENTS]
REL_TOL = 1e-9


def sha(b):
    return hashlib.sha256(b).hexdigest()


def load(rel):
    return json.load(open(HERE / rel))


def cabs(v):
    return math.hypot(v[0], v[1])


class Ctx:
    def __init__(self):
        self.PF = load('fixtures/producer-F.json')['graphs']
        self.PS = load('fixtures/producer-S-metric.json')['graphs']
        self.PR = load('fixtures/producer-R-public.json')['graphs']
        self.gmeta = load('fixtures/graphs.json')['graphs']
        self.REV = load('review/independent-review-extract.json')
        self.CF = load('fixtures/review-compare-F.json')
        self.CS = load('fixtures/review-compare-S-metric.json')
        self.ELL = {}
        for ev in EVENTS:               # own chart exponents (not build.chart_l)
            mt = float(json.load(open(ROOT / build.EVENT_FILES[ev]))['mt_GeV'])
            L = 4 * math.log(mt)
            g2 = 1.1544313298030657     # 2 gamma_E
            self.ELL[ev] = {'raw_mu2=1': 0.0, 'raw_mu=mt': L, 'exp_mu2=1': g2, 'exp_mu=mt': L + g2}
        self.rowsF = [dict(zip(self.CF['columns'], r)) for r in self.CF['rows']]
        self.rowsS = [dict(zip(self.CS['columns'], r)) for r in self.CS['rows']]
        self.key = {m['name']: k for k, m in self.gmeta.items()}


# ------------------------------------------------------------------ sections
def sec_files(prov, overrides=None):
    bad = []
    for rel, h in prov['package_files'].items():
        b = (overrides or {}).get(rel)
        if b is None:
            p = HERE / rel
            if not p.is_file():
                bad.append('missing package file ' + rel)
                continue
            b = p.read_bytes()
        if sha(b) != h:
            bad.append('sha256 mismatch: ' + rel)
    for rel, h in prov['public_inputs'].items():
        p = ROOT / rel
        if not p.is_file() or sha(p.read_bytes()) != h:
            bad.append('public input missing or changed: ' + rel)
    listed = set(prov['package_files']) | {'provenance.json'}
    for p in HERE.rglob('*'):
        if p.is_file() and '__pycache__' not in p.parts and str(p.relative_to(HERE)) not in listed:
            bad.append('unlisted file in package: ' + str(p.relative_to(HERE)))
    if set(prov['package_files']) != set(PACKAGE):
        bad.append('provenance package list differs from verify.PACKAGE')
    return bad, '%d package files, %d public inputs' % (len(prov['package_files']), len(prov['public_inputs']))


def sec_rebuild(res_bytes):
    new = build.dumps(build.compute()).encode()
    return ([] if new == res_bytes else ['build.py output differs from results.json']), 'results.json %d bytes' % len(
        res_bytes)


def sec_counts(res, X):
    bad = []
    G = res['graphs']
    sets = {}
    for k, g in G.items():
        sets.setdefault(g['release_set'], []).append(g)
    want = {'F42': 42, 'S_metric': 2, 'R_public': 4}
    for s, n in want.items():
        if len(sets.get(s, [])) != n:
            bad.append('release set %s has %d graphs, expected %d' % (s, len(sets.get(s, [])), n))
    roles = {}
    for g in sets.get('F42', []):
        roles[g['role']] = roles.get(g['role'], 0) + 1
    if roles != {'light-quark': 14, 'ghost': 14, 'gluon': 14}:
        bad.append('roles of the 42: %s' % roles)
    if len(G) != 48:
        bad.append('%d graphs, expected 48' % len(G))
    for g in sets.get('F42', []):
        want_cell = 'gg-two_loop_born-1' if g['role'] == 'light-quark' else 'gg-two_loop_born-0'
        if g['cell'] != want_cell:
            bad.append('%s cell %s' % (g['name'], g['cell']))
    if len({g['graph_id'] for g in G.values()}) != 48:
        bad.append('graph ids not unique')
    for k, g in G.items():
        if X.gmeta.get(k, {}).get('graph_id') != g['graph_id']:
            bad.append('graph id of %s differs from fixtures/graphs.json' % k)
    return bad, 'F42 %d, S_metric %d, R_public %d' % tuple(len(sets.get(s, [])) for s in want)


def sec_values(res, X):
    bad = []
    n = 0
    for k, evd in X.PF.items():
        for ev in EVENTS:
            for ch in CHARTS:
                for comp, cc in evd[ev]['charts'][ch].items():
                    for part, oo in cc.items():
                        got = res['graphs'][k]['values'][ev][ch][comp][part]
                        if set(got) != set(oo):
                            bad.append('orders differ %s %s %s %s %s' % (k, ev, ch, comp, part))
                            continue
                        for o, v in oo.items():
                            n += 1
                            if got[o][:2] != v[:2]:
                                bad.append('value changed %s %s %s %s %s eps^%s' % (k, ev, ch, comp, part, o))
    for k, evd in X.PS.items():
        for ev in EVENTS:
            for ch in CHARTS:
                for comp, oo in evd[ev][ch].items():
                    got = res['graphs'][k]['values'][ev][ch][comp]['metric']
                    for o, v in oo.items():
                        n += 1
                        if got[o][:2] != v[:2]:
                            bad.append('value changed %s %s %s %s eps^%s' % (k, ev, ch, comp, o))
                    if set(res['graphs'][k]['values'][ev][ch][comp]) != {'metric'}:
                        bad.append('%s: a part other than metric is released' % k)
    for k, evd in X.PR.items():
        for ev in EVENTS:
            for ch in CHARTS:
                for comp, cc in evd[ev][ch].items():
                    for part, oo in cc.items():
                        for o, v in oo.items():
                            n += 1
                            if res['graphs'][k]['values'][ev][ch][comp][part][o] != v:
                                bad.append('value or delta changed %s %s %s %s %s eps^%s' % (k, ev, ch, comp, part, o))
    return bad[:20] + (['... %d more' % (len(bad) - 20)] if len(bad) > 20 else []), '%d coefficients compared' % n


def r1_entries(res, X):
    """yields (key, ev, ch, comp, part, n, u, a_sup, aT)"""
    for k, evd in X.PF.items():
        for ev in EVENTS:
            for ch in CHARTS:
                l = X.ELL[ev][ch]
                for comp, cc in evd[ev]['charts'][ch].items():
                    for part, oo in cc.items():
                        raw = {int(n): v[2] for n, v in evd[ev]['charts']['raw_mu2=1'][comp][part].items()}
                        got = res['graphs'][k]['values'][ev][ch][comp][part]
                        for o, v in oo.items():
                            n = int(o)
                            aT = sum(abs(l) ** (n - m) / math.factorial(n - m) * raw[m]
                                     for m in range(-3, n + 1) if m in raw)
                            yield k, ev, ch, comp, part, n, got[o], v[2], aT


def sec_R1(res, X):
    bad = []
    N = 0
    nz = 0
    for k, ev, ch, comp, part, n, got, a_sup, aT in r1_entries(res, X):
        N += 1
        u = got[2]
        if got[3] != u:
            bad.append('delta_Re != delta_Im %s %s %s %s %s eps^%d' % (k, ev, ch, comp, part, n))
        if u < aT * (1 - REL_TOL):
            bad.append('below transport %s %s %s %s %s eps^%d: %.3e < %.3e' % (k, ev, ch, comp, part, n, u, aT))
        if u < a_sup:
            bad.append('below producer supported allowance %s %s %s %s %s eps^%d' % (k, ev, ch, comp, part, n))
        nz += aT > a_sup * (1 + REL_TOL)
    # zero colour stays empty
    for k, evd in X.PF.items():
        for ev in EVENTS:
            for ch in CHARTS:
                for comp, cc in evd[ev]['charts'][ch].items():
                    for part, oo in cc.items():
                        if not oo and res['graphs'][k]['values'][ev][ch][comp][part]:
                            bad.append('exact colour zero not kept %s %s %s %s %s' % (k, ev, ch, comp, part))
    return bad[:20] + (['... %d more' % (len(bad) - 20)] if len(bad) > 20 else []), (
        '%d entries; violations %d; %d entries raised from the producer allowance to the transport' % (N, len(bad), nz))


SHIM = '''import json, os
ROOT = os.environ['RELEASE_REPO_ROOT']
FILES = %r
def load_event(name):
    d = json.load(open(os.path.join(ROOT, FILES[name])))
    return dict(name=name, mt=float(d['mt_GeV']))
'''


def restated_inputs(res, X):
    """producer-layout view of the restated allowances and the review rows with aP/S restated (same S)"""
    P = {'graphs': {}}
    for k, g in res['graphs'].items():
        if g['release_set'] != 'F42':
            continue
        ev_out = {}
        for ev in EVENTS:
            ev_out[ev] = {ch: {comp: {part: {'orders': {o: {'allowance_supported': v[2]} for o, v in oo.items()}}
                                      for part, oo in cc.items()}
                               for comp, cc in g['values'][ev][ch].items()} for ch in CHARTS}
        P['graphs'][g['name']] = dict(light_quark_graph=g['light_quark_graph'], events=ev_out)
    rows = []
    for r in X.rowsF:
        r = dict(r)
        n = int(r['n'])
        if not r['zero_colour'] and n >= -1 and r['aP_over_S']:
            k = X.key[r['graph']]
            a_orig = X.PF[k][r['event']]['charts'][r['chart']][r['comp']][r['part']][str(n)][2]
            S = a_orig / r['aP_over_S']
            r['aP_over_S'] = res['graphs'][k]['values'][r['event']][r['chart']][r['comp']][r['part']][str(n)][2] / S
        rows.append(r)
    return P, {'rows': rows}


def run_review_script(res, X):
    P, C = restated_inputs(res, X)
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        (td / 'allowance_table.py').write_bytes((HERE / 'review' / 'allowance_table.py').read_bytes())
        (td / 'rev.py').write_text(SHIM % dict(build.EVENT_FILES))
        json.dump(P, open(td / 'P.json', 'w'))
        json.dump(C, open(td / 'C.json', 'w'))
        env = dict(os.environ, RELEASE_REPO_ROOT=str(ROOT), PYTHONDONTWRITEBYTECODE='1')
        pr = subprocess.run([sys.executable, '-B', '-E', '-s', 'allowance_table.py', 'P.json', 'C.json', 'out.json'],
                            cwd=td, env=env, capture_output=True, text=True)
        if pr.returncode != 0:
            return None, pr.stderr[-2000:]
        return json.load(open(td / 'out.json'))['rows'], None


def sec_R1_review(res, X):
    out, err = run_review_script(res, X)
    if out is None:
        return ['review script failed: ' + err], ''
    bad = []
    below = sum(v['n_chart_allowance_below_transport'] for v in out.values())
    if below:
        bad.append('review script: %d entries with chart allowance below transport' % below)
    tab = {(r['event'], r['family_group'], r['part'], r['chart'], r['order']): r
           for r in res['uncertainty_table_42_graphs']['rows']}
    for kk, v in out.items():
        ev, grp, part, ch, n = kk.split(' | ')
        t = tab.get((ev, grp, part, ch, int(n)))
        if t is None:
            bad.append('review script cell missing in the table: ' + kk)
        elif abs(v['needed_over_S'] - t['max_u_over_S_review_rows']) > 1e-12 * t['max_u_over_S_review_rows']:
            bad.append('review script needed_over_S %.6e != table %.6e at %s' % (
                v['needed_over_S'], t['max_u_over_S_review_rows'], kk))
    return bad, '%d cells, %d entries, entries_chart_allowance_below_transport = %d' % (
        len(out), sum(v['N'] for v in out.values()), below)


def sec_R2(res, X, readme):
    bad = []
    REVT = X.REV['stated_uncertainty_per_chart_and_order']['the_42_graphs']
    tab = {(r['event'], r['family_group'], r['part'], r['chart'], r['order']): r
           for r in res['uncertainty_table_42_graphs']['rows']}
    # own recomputation of the cell maxima
    rowS = {}
    for r in X.rowsF:
        n = int(r['n'])
        if not r['zero_colour'] and n >= -1 and r['aP_over_S']:
            k = X.key[r['graph']]
            a_orig = X.PF[k][r['event']]['charts'][r['chart']][r['comp']][r['part']][str(n)][2]
            rowS[(k, r['event'], r['part'], r['chart'], r['comp'], n)] = a_orig / r['aP_over_S']
    mx_rows, mx_all = {}, {}
    for k, ev, ch, comp, part, n, got, a_sup, aT in r1_entries(res, X):
        grp = res['graphs'][k]['family_group']
        cell = (ev, grp, part, ch, n)
        S = rowS.get((k, ev, part, ch, comp, n))
        if S is not None:
            mx_rows[cell] = max(mx_rows.get(cell, 0.0), got[2] / S)
        oo = res['graphs'][k]['values'][ev][ch][comp][part]
        Sx = S or max(cabs(v) for v in oo.values())
        mx_all[cell] = max(mx_all.get(cell, 0.0), got[2] / Sx)
    ncell = 0
    for ev, a in REVT.items():
        for grp, b in a.items():
            for part, c in b.items():
                for ch, d in c.items():
                    for o, e in d.items():
                        ncell += 1
                        n = int(o.replace('eps^', ''))
                        cell = (ev, grp, part, ch, n)
                        t = tab.get(cell)
                        st = e['state_at_least_over_S']
                        if t is None:
                            bad.append('review cell not quoted: %s' % (cell,))
                            continue
                        q = t['quoted_relative_uncertainty']
                        if q < st:
                            bad.append('quoted %.2e < review %.2e at %s' % (q, st, cell))
                        if q < mx_all.get(cell, 0.0) or q < mx_rows.get(cell, 0.0):
                            bad.append('quoted %.2e below the largest u/S of the cell at %s' % (q, cell))
                        if float('%.1e' % mx_rows.get(cell, 0.0)) != st:
                            bad.append('review number not reproduced at %s: %.3e vs %.2e' % (cell, mx_rows.get(cell, 0),
                                                                                              st))
    if len(tab) != ncell:
        bad.append('table has %d cells, review %d' % (len(tab), ncell))
    if res.get('correlated_methods') != build.CORRELATED:
        bad.append('correlated-method statement missing in results.json')
    if build.CORRELATED.split('. ')[0] not in ' '.join(readme.split()):
        bad.append('correlated-method statement missing in README.md')
    return bad, '%d cells, all quoted >= review and >= cell maxima' % ncell if not bad else ''


def sec_R3(res, X):
    bad = []
    COL = X.REV['stated_uncertainty_per_chart_and_order']['D0431_D0432_metric']
    N = nz = 0
    worst = 0.0
    for r in X.rowsS:
        N += 1
        k = X.key[r['graph']]
        ev, ch, comp, n = r['event'], r['chart'], r['comp'], int(r['n'])
        v = X.PS[k][ev][ch][comp][str(n)]
        got = res['graphs'][k]['values'][ev][ch][comp]['metric'][str(n)]
        if r['zero_colour']:
            nz += 1
            if any(x != 0.0 for x in got) or any(x != 0.0 for x in v):
                bad.append('colour zero not exact %s %s %s %s eps^%d' % (k, ev, ch, comp, n))
            if r['diff_over_S'] > 1e-14:
                bad.append('reviewer value at a colour zero above 1e-14 S: %s %s %s eps^%d' % (k, ev, ch, n))
            continue
        S = v[2] / r['aP_over_S']
        d = r['diff_over_S'] * S
        u = got[2]
        if not u >= d:
            bad.append('u < |P - R| %s %s %s %s eps^%d' % (k, ev, ch, comp, n))
        if u < COL[ch]['eps^%d' % n]['state_at_least_over_S'] * S * (1 - REL_TOL):
            bad.append('u < review column x S %s %s %s %s eps^%d' % (k, ev, ch, comp, n))
        if u < v[2]:
            bad.append('u < producer allowance %s %s %s %s eps^%d' % (k, ev, ch, comp, n))
        worst = max(worst, d / u)
        raw = {int(o): x[2] for o, x in res['graphs'][k]['values'][ev]['raw_mu2=1'][comp]['metric'].items()}
        l = X.ELL[ev][ch]
        aT = sum(abs(l) ** (n - m) / math.factorial(n - m) * raw[m] for m in range(-3, n + 1) if m in raw)
        if u < aT * (1 - REL_TOL):
            bad.append('chart u below transport of raw u %s %s %s %s eps^%d' % (k, ev, ch, comp, n))
    if N != 320:
        bad.append('%d compared entries, expected 320' % N)
    return bad, '%d entries (%d non-zero: u >= |P-R|, largest |P-R|/u = %.2f; %d exact colour zeros); transport ok' % (
        N, N - nz, worst, nz)


def sec_R4(res, readme):
    bad = []
    seen = set()
    for k, g in res['graphs'].items():
        if k != '%s [%s]' % (g['name'], g['cell']):
            bad.append('graph key without its cell: ' + k)
        if k in seen:
            bad.append('duplicate label ' + k)
        seen.add(k)
    for m in re.finditer(r'D(0431|0432|1032|1577)\b(?! \[(gg-two_loop_born-[01])\])', readme):
        bad.append('README names %s without its cell tag' % m.group(0))
    return bad, '%d unique labels, each carries its cell' % len(seen)


def rho_series(X, part, order=6):
    """exact Taylor coefficients of (cg_X/c) or (cL_X/c) in eps, D = 4 - 2 eps"""
    NT = order

    def mul(a, b):
        out = [Fr(0)] * NT
        for i in range(NT):
            for j in range(NT - i):
                out[i + j] += a[i] * b[j]
        return out

    def inv(a):
        out = [Fr(0)] * NT
        out[0] = 1 / a[0]
        for n in range(1, NT):
            out[n] = -sum(a[k] * out[n - k] for k in range(1, n + 1)) / a[0]
        return out

    def lin(p, q):           # p D + q as a series in eps
        s = [Fr(0)] * NT
        s[0] = Fr(4 * p + q)
        s[1] = Fr(-2 * p)
        return s

    def const(c):
        s = [Fr(0)] * NT
        s[0] = Fr(c)
        return s
    four_Dm1 = mul(const(4), lin(1, -1))
    c = mul(mul(const(-2), lin(1, -2)), inv(lin(1, -1)))
    if X == 'gluon':
        cg, cL = mul(lin(6, -5), inv(four_Dm1)), mul(lin(7, -6), inv(four_Dm1))
    else:
        cg, cL = inv(four_Dm1), mul(lin(-1, 2), inv(four_Dm1))
    return mul(cg if part == 'metric' else cL, inv(c))


def sec_relation(res, X):
    bad = []
    pub = json.load(open(ROOT / build.PUBLIC_RESULTS))['results']
    CA_TF = 3.0 / 0.5
    n_entries = 0
    rhos = {(Xx, p): rho_series(Xx, p) for Xx in ('gluon', 'ghost') for p in ('metric', 'long')}
    # spot values of the series (documented in the review): gluon metric -19/16, -7/16; long -11/8, -1/2;
    # ghost metric -1/16; long 1/8, 0
    if rhos[('gluon', 'metric')][:2] != [Fr(-19, 16), Fr(-7, 16)] or rhos[('gluon', 'long')][:2] != [Fr(-11, 8), Fr(-1, 2)] \
            or rhos[('ghost', 'metric')][0] != Fr(-1, 16) or rhos[('ghost', 'long')][:2] != [Fr(1, 8), Fr(0)]:
        bad.append('rho series do not match the documented leading coefficients')
    for k, g in res['graphs'].items():
        if g['release_set'] != 'R_public':
            continue
        Xx = g['role']
        src = g['public_partner']
        for ev in EVENTS:
            for ch in CHARTS:
                rec = {}
                for comp in ('CF', 'mCA2'):
                    parts = {}
                    for part in ('metric', 'long'):
                        q = pub[ev][ch][src]['%s_%s' % (comp, part)]
                        out = {}
                        for n in range(-3, 2):
                            re_ = im_ = dre = dim = 0.0
                            for j, r in enumerate(rhos[(Xx, part)]):
                                m = n - j
                                if str(m) not in q:
                                    continue
                                qq = q[str(m)]
                                rf = float(r) * CA_TF
                                re_ += rf * qq[0]
                                im_ += rf * qq[1]
                                dre += abs(rf) * qq[2]
                                dim += abs(rf) * qq[3]
                            out[str(n)] = [re_, im_, dre, dim]
                        parts[part] = out
                    parts['total'] = {n: [a + b for a, b in zip(parts['metric'][n], parts['long'][n])]
                                      for n in parts['metric']}
                    rec[comp] = parts
                rec['full_colour'] = {p: {n: [a + b for a, b in zip(rec['CF'][p][n], rec['mCA2'][p][n])]
                                          for n in rec['CF'][p]} for p in ('metric', 'long', 'total')}
                for comp, cc in rec.items():
                    for part, oo in cc.items():
                        n_entries += 1
                        got = g['values'][ev][ch][comp][part]
                        if got != oo:
                            bad.append('relation not reproduced bitwise: %s %s %s %s %s' % (k, ev, ch, comp, part))
    return bad[:20], '%d series (graph, event, chart, component, part) bitwise equal' % n_entries if not bad else ''


def sec_charts(res, X):
    bad = []
    N = 0
    worst = 0.0
    for k, g in res['graphs'].items():
        if g['release_set'] == 'R_public':
            continue
        for ev in EVENTS:
            V = g['values'][ev]
            for comp, cc in V['raw_mu2=1'].items():
                for part, raw in cc.items():
                    if not raw:
                        continue
                    lo = min(int(o) for o in raw)
                    for ch in CHARTS[1:]:
                        l = X.ELL[ev][ch]
                        for o, v in V[ch][comp][part].items():
                            n = int(o)
                            zr = sum(l ** (n - m) / math.factorial(n - m) * complex(*raw[str(m)][:2])
                                     for m in range(lo, n + 1))
                            dz = abs(complex(*v[:2]) - zr)
                            N += 1
                            if v[2] > 0:
                                worst = max(worst, dz / v[2])
                            if dz > v[2]:
                                bad.append('chart %s not the transport of raw within u: %s %s %s %s eps^%d (%.2e > %.2e)'
                                           % (ch, k, ev, comp, part, n, dz, v[2]))
    return bad[:20], '%d entries, largest |chart - transport(raw)|/u = %.3f' % (N, worst)


def sec_colour(res, X):
    bad = []
    N = 0
    for k, g in res['graphs'].items():
        if g['release_set'] == 'R_public':
            continue                      # covered bitwise by 'relation'
        comps = ('c_AB', 'c_BA', 'c_d')
        for ev in EVENTS:
            for ch in CHARTS:
                V = g['values'][ev][ch]
                for part, full in V['full'].items():
                    for o, v in full.items():
                        z = sum(complex(*V[c][part][o][:2]) for c in comps if V[c].get(part))
                        N += 1
                        if abs(complex(*v[:2]) - z) > v[2]:
                            bad.append('full != sum of components %s %s %s %s eps^%s' % (k, ev, ch, part, o))
                if g['release_set'] == 'F42':
                    for comp, cc in V.items():
                        if not cc.get('total'):
                            continue
                        for o, v in cc['total'].items():
                            z = complex(*cc['metric'][o][:2]) + complex(*cc['long'][o][:2])
                            N += 1
                            if abs(complex(*v[:2]) - z) > v[2]:
                                bad.append('total != metric + long %s %s %s %s eps^%s' % (k, ev, ch, comp, o))
    return bad[:20], '%d sums checked' % N


PRIV = [(re.compile(r'(?<![\w.])/(?:shared|home|common|scratch|nix|tmp|Users|mnt|net)/\w'), 'absolute path'),
        (re.compile(r'[\w.+-]+@[\w-]+\.[A-Za-z]{2,}'), 'e-mail address'),
        (re.compile(r'native-campaign|post-maintenance-\d|bubble-wp3-[A-Za-z0-9]{8}|checks/native'), 'campaign path')]


def sec_privacy(texts=None):
    bad = []
    if texts is None:
        texts = {}
        for p in sorted(HERE.rglob('*')):
            if p.is_file() and '__pycache__' not in p.parts:
                texts[str(p.relative_to(HERE))] = p.read_text(errors='replace')
    for rel, t in texts.items():
        if rel == 'verify.py':
            t = t.replace(VERIFY_PATTERNS, '')
        for rx, what in PRIV:
            m = rx.search(t)
            if m:
                bad.append('%s in %s: %r' % (what, rel, m.group(0)[:60]))
    return bad, '%d files scanned' % len(texts)


VERIFY_PATTERNS = "".join(open(__file__).read().partition('PRIV = [')[1:2]) + \
    open(__file__).read().partition('PRIV = [')[2].partition('\n\n\n')[0]


def write_provenance():
    prov = dict(
        note='sha256 of every file of this package (provenance.json excluded) and of the public repository files it '
             'reads; sources are identified by hash only',
        package_files={rel: sha((HERE / rel).read_bytes()) for rel in PACKAGE},
        public_inputs={rel: sha((ROOT / rel).read_bytes()) for rel in PUBLIC},
        sources=json.load(open(HERE / 'provenance.json')).get('sources', {}) if (HERE / 'provenance.json').exists()
        else {})
    (HERE / 'provenance.json').write_text(json.dumps(prov, indent=1, sort_keys=True) + '\n')


def run_all(res, res_bytes, X, prov, readme, only=None, overrides=None, texts=None):
    secs = [('files', lambda: sec_files(prov, overrides)), ('rebuild', lambda: sec_rebuild(res_bytes)),
            ('counts', lambda: sec_counts(res, X)), ('values', lambda: sec_values(res, X)),
            ('R1', lambda: sec_R1(res, X)), ('R1_review', lambda: sec_R1_review(res, X)),
            ('R2', lambda: sec_R2(res, X, readme)), ('R3', lambda: sec_R3(res, X)),
            ('R4', lambda: sec_R4(res, readme)), ('relation', lambda: sec_relation(res, X)),
            ('charts', lambda: sec_charts(res, X)), ('colour', lambda: sec_colour(res, X)),
            ('privacy', lambda: sec_privacy(texts))]
    out = {}
    for name, f in secs:
        if only and name not in only:
            continue
        out[name] = f()
    return out


def main():
    if '--write-provenance' in sys.argv:
        write_provenance()
        print('wrote provenance.json')
        return 0
    prov = load('provenance.json')
    res_bytes = (HERE / 'results.json').read_bytes()
    res = json.loads(res_bytes)
    readme = (HERE / 'README.md').read_text()
    X = Ctx()
    out = run_all(res, res_bytes, X, prov, readme)
    nfail = 0
    for name, (bad, info) in out.items():
        print('%-10s %s  %s' % (name, 'FAIL' if bad else 'ok  ', info))
        for b in bad:
            print('           - ' + b)
        nfail += bool(bad)
    if '--self-test' in sys.argv:
        nfail += self_test(res, res_bytes, X, prov, readme)
    print('verify: %s' % ('FAILED (%d)' % nfail if nfail else 'all sections passed'))
    return 1 if nfail else 0


def first(res, pred):
    for k, g in sorted(res['graphs'].items()):
        if pred(g):
            return k, g


def self_test(res, res_bytes, X, prov, readme):
    def m_r1(r):
        for k, ev, ch, comp, part, n, got, a_sup, aT in r1_entries(r, X):
            if aT > 2 * a_sup and ch == 'exp_mu=mt':
                got[2] = got[3] = a_sup
                return

    def m_value(r):
        k, g = first(r, lambda g: g['release_set'] == 'F42' and g['role'] == 'ghost')
        e = g['values']['authors1tev']['raw_mu2=1']['full']['metric']['0']
        e[0] = e[0] * (1 + 1e-12)

    def m_r3(r):
        k = X.key['D0432']
        e = r['graphs'][k]['values']['authors1tev']['raw_mu2=1']['c_AB']['metric']['0']
        e[2] = e[3] = X.PS[k]['authors1tev']['raw_mu2=1']['c_AB']['0'][2]

    def m_r3_zero(r):
        k = X.key['D0431']
        r['graphs'][k]['values']['archived500']['raw_mu2=1']['c_d']['metric']['0'][2] = 1e-30

    def m_label(r):
        k = X.key['D0431']
        r['graphs']['D0431'] = r['graphs'].pop(k)

    def m_relation(r):
        k = X.key['D167']
        e = r['graphs'][k]['values']['authors1tev']['exp_mu=mt']['CF']['long']['1']
        e[0] = math.nextafter(e[0], math.inf)

    def m_r2(r):
        t = max(r['uncertainty_table_42_graphs']['rows'], key=lambda t: t['quoted_relative_uncertainty'])
        t['quoted_relative_uncertainty'] *= 0.5

    def m_r2_sentence(r):
        r['correlated_methods'] = 'routes A and B agree'

    def m_chart(r):
        k, g = first(r, lambda g: g['release_set'] == 'F42' and g['role'] == 'gluon')
        e = g['values']['archived500']['exp_mu2=1']['full']['metric']['1']
        e[1] += 10 * e[2]

    def m_colour(r):
        k, g = first(r, lambda g: g['release_set'] == 'S_metric')
        e = g['values']['archived500']['raw_mu=mt']['full']['metric']['-1']
        e[0] += 10 * e[2]

    def m_count(r):
        k, g = first(r, lambda g: g['release_set'] == 'F42')
        del r['graphs'][k]

    cases = [
        ('R1: one chart allowance left at the producer value', m_r1, None, ['R1', 'R1_review', 'rebuild']),
        ('one central value changed by 1e-12', m_value, None, ['values', 'rebuild']),
        ('R3: D0432 u back to the route A spread', m_r3, None, ['R3', 'rebuild']),
        ('R3: non-zero u on an exact colour zero', m_r3_zero, None, ['R3', 'rebuild']),
        ('R4: D0431 label without its cell', m_label, None, ['R4', 'counts']),
        ('relation: D167 one ulp off', m_relation, None, ['relation', 'values']),
        ('R2: largest quoted cell halved', m_r2, None, ['R2', 'rebuild']),
        ('R2: correlated-method sentence replaced', m_r2_sentence, None, ['R2', 'rebuild']),
        ('charts: exp chart moved by 10 u', m_chart, None, ['charts', 'values']),
        ('colour: full colour moved by 10 u', m_colour, None, ['colour', 'values']),
        ('counts: one graph dropped', m_count, None, ['counts']),
        ('files: one fixture byte changed', None, 'fixture', ['files']),
        ('privacy: an absolute path in the README', None, 'privacy', ['privacy']),
        ('R4: README names D0431 without its cell', None, 'readme', ['R4']),
    ]
    fails = 0
    for name, mut, special, expect in cases:
        r = copy.deepcopy(res)
        rb = res_bytes
        overrides = texts = None
        rd = readme
        if mut:
            mut(r)
            rb = build.dumps(r).encode()
        if special == 'fixture':
            b = bytearray((HERE / 'fixtures/producer-F.json').read_bytes())
            b[1000] ^= 1
            overrides = {'fixtures/producer-F.json': bytes(b)}
        if special == 'privacy':
            texts = {'README.md': readme + '\nsee ' + '/'.join(['', 'home', 'someone', 'x']) + '\n'}
        if special == 'readme':
            rd = readme + '\nD0431 is mentioned here.\n'
        out = run_all(r, rb, X, prov, rd, only=expect, overrides=overrides, texts=texts)
        missed = [s for s in expect if not out[s][0]]
        ok = not missed
        print('  self-test %-52s %s' % (name, 'rejected by ' + ', '.join(expect) if ok else
                                         'NOT rejected by ' + ', '.join(missed)))
        fails += not ok
    print('self-test: %d/%d corruptions rejected by every named section' % (len(cases) - fails, len(cases)))
    return fails


if __name__ == '__main__':
    sys.exit(main())
