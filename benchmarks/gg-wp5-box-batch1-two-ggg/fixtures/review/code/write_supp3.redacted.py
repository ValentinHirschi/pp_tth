# redacted copy (sha256 of the original: ce83b54969afcaa3b0f83e30d856bdce520b9d27ec75dfd8f4d490193b937f7a); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""(supplement-3) Write the O_EXCL record W/milestones/gg-wp5-box-production-batch1-independent-supplement-3.json:
the 18 two-ggg graph-events (X4a2ee4496e hosts) completed with the longitudinal piece, plus the unified 84-graph-event
release table for batch 1.  No values are produced here: it reads my assembled/compared outputs and producer's record.
usage: write_supp.py OUT.json [DRY]"""
import sys, os, json, glob, hashlib, re, datetime
OUT = sys.argv[1]
DRY = len(sys.argv) > 2
W = '<private path>'
R = os.path.join(W, '<review directory>')
REPO = '<private path>'
LLF = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1.json')
ADF = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1-addendum-r3.json')
BASEF = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1-independent.json')
PREF = os.path.join(R, 'prereg', 'PREREGISTRATION.md')
PIN = dict(base='5233311934b55fcb50ae2c066396d175f1f6ee2ea03e75212eb8d85b81f9831c',
           ll='79ece55777707a7afcbb1e95b7f101ee710a85260d7cb4382b328c9dfbdf93ba',
           addendum='e587f1311847b4417995b93933677f9cf9cc29aab2b6280d9b67269b50ac7831',
           prereg='63e8b2bfa1361fd32280d5535e51e753e00eb5956eb889d002e1021375d27c19',
           supp1='f0a53a08bf1e2b607432d349622c25327b45f230dbc53bcd2dee1fecacbedcf7',
           supp2='206efcb16d8e6205f8664c1079b022dd3480a5a40cfb643687be3b222ffca184',
           deviation='828843b96d92e0e733f7065ac5f940b2bb2c806de9cdd8aee4b0721422687ccf',
           quota='4627f45552c2c943b4a9669c593c0c983aedc13574bc8daf5bca2df79fbc9bac')
SUPP2F = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1-independent-supplement-2.json')
DEVF = os.path.join(R, 'prereg', 'DEVIATION-supplement3.md')
QF = os.path.join(W, '<quota receipt>')
SUPP1F = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1-independent-supplement.json')


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


for k, p in (('base', BASEF), ('ll', LLF), ('addendum', ADF), ('prereg', PREF), ('supp1', SUPP1F), ('supp2', SUPP2F), ('deviation', DEVF), ('quota', QF)):
    assert sha(p) == PIN[k], k
ll = json.load(open(LLF))
base = json.load(open(BASEF))
LLg = {(g['graph'], g['event']): g for g in ll['per_graph']}
cmpF = json.load(open(os.path.join(R, 'out', 'cmp', 'compare-final.json')))
CSF = os.path.join(R, 'out', 'cmp', 'compare-supp.json')
UNMET_MODE = False
assert os.path.exists(CSF), 'supplement-2 needs out/cmp/compare-supp.json'
TWO = ['D0159', 'D0160', 'D0165', 'D0166']
if UNMET_MODE:
    cmpS = dict(graph_events={k: v for k, v in cmpF['graph_events'].items() if v['host'] in TWO}, controls={})
else:
    cmpS = json.load(open(CSF))


def load_mine(d):
    m, c = {}, {}
    for fn in glob.glob(os.path.join(R, 'out', d, '*.json')):
        x = json.load(open(fn))
        (m if x['ctrl'] is None else c)[(x['host'], x['event'], x['ctrl'])] = x
    return m, c


mineF, _ = load_mine('mine-final')
mineS, ctrlS = load_mine('mine-final' if UNMET_MODE else 'mine-supp')
TEV_WITHHOLD = ['D0466', 'D0477', 'D0464', 'D0471', 'D0160', 'D0166']
X3E = ['D0462', 'D0474', 'D0490', 'D0502']
TWO_EVENTS = [('D0159', 'archived'), ('D0160', 'archived'), ('D0165', 'archived'), ('D0166', 'archived'),
              ('D0159', 'authors1tev'), ('D0165', 'authors1tev')]
for h, ev in TWO_EVENTS:
    assert (h, ev, None) in mineS, (h, ev)
FULL = [(h, ev) for h, ev in TWO_EVENTS if not mineS[(h, ev, None)]['metric_only']]
NEW_GE = sorted(k for k, r in cmpS['graph_events'].items())
assert len(NEW_GE) == 18, NEW_GE


def mine_of(host, ev):
    return mineS[(host, ev, None)] if host in TWO else mineF[(host, ev, None)]


def ge_of(gname, ev, host):
    return (cmpS if host in TWO else cmpF)['graph_events'].get('%s|%s' % (gname, ev))


# ---------------------------------------------------------------- near-cancellation audit (same definition as base record)
NC_RE = r'(\w+)\|(mu=mt|mu2=1)\|(exp|raw) (graph|longitudinal|metric):'


def nc_audit(gname, ev):
    lg = LLg[(gname, ev)]
    m = mine_of(lg['host'], ev)['graphs'][gname]
    out = {}
    for ch in ('mu=mt|exp', 'mu=mt|raw', 'mu2=1|exp', 'mu2=1|raw'):
        for part in ('graph', 'longitudinal', 'metric'):
            v = m['charts'][ch][part]['value']
            c0 = abs(complex(*v['0']))
            Mg = max(abs(complex(*m['charts'][c2]['graph']['value'][n])) for c2 in m['charts'] for n in m['charts'][c2]['graph']['value'])
            L = lg['charts']['%s|%s' % (ev, ch)][part]
            lc0 = abs(complex(*L['value']['0']))
            lMg = max(abs(complex(*lg['charts'][k2]['graph']['value'][n])) for k2 in lg['charts'] for n in lg['charts'][k2]['graph']['value'])
            U = L['U_abs']
            out['%s|%s' % (ch, part)] = dict(
                producer_U_over_M_field=L['U_over_M'], mine_c0_over_Mgraph=c0 / Mg, producer_c0_over_Mgraph=lc0 / lMg,
                rel_diff_c0_over_Mgraph=abs(c0 / Mg - lc0 / lMg) / (lc0 / lMg) if lc0 else None,
                producer_U_over_Mgraph=U / lMg, producer_U_over_c0=U / lc0 if lc0 else None,
                producer_label_condition_met=(U / lMg <= 1e-3 and lc0 > 0 and U / lc0 > 1e-3))
    return out


near, missing = {}, []
for k in NEW_GE:
    g, ev = k.split('|')
    lg = LLg[(g, ev)]
    if (lg['host'], ev) not in FULL:
        continue
    au = nc_audit(g, ev)
    lab = sorted(set('%s|%s|%s' % (c, x, p) for e_, c, x, p in re.findall(NC_RE, lg['status']) if e_ == ev))
    met = sorted(a for a, v in au.items() if v['producer_label_condition_met'])
    missing += ['%s|%s' % (k, a) for a in met if a not in lab]
    if lab:
        near[k] = dict(producer_labelled_chart_parts=lab, condition_met_parts=met,
                       labelled_but_condition_not_met=[a for a in lab if a not in met],
                       condition_met_but_not_labelled=[a for a in met if a not in lab],
                       max_rel_diff_c0_over_Mgraph=max(v['rel_diff_c0_over_Mgraph'] or 0 for v in au.values()), audit=au)
nc_summary = dict(
    definition='as in the base record: label when U/M <= 1e-3 and U/|c0| > 1e-3 at eps^0, M = max |coefficient| of the GRAPH part over all four charts',
    scope='all newly completed (full-graph) graph-events of the 18; labelled ones audited in full, all scanned for missing labels',
    host_events_full=['%s|%s' % x for x in FULL],
    labelled_graph_events=sorted(near),
    labelled_but_condition_not_met=sum(len(v['labelled_but_condition_not_met']) for v in near.values()),
    condition_met_but_not_labelled=missing,
    max_rel_diff_c0_over_M=max([v['max_rel_diff_c0_over_Mgraph'] for v in near.values()] + [0.0]))
nc_ok = nc_summary['labelled_but_condition_not_met'] == 0 and not missing
nc_summary['verdict'] = ('CONFIRMED: every producer near-cancellation label on the 18 two-ggg graph-events satisfies the label condition with my independent values '
                         '(|c0|/M agrees to <= %.1e relative), and no unlabelled chart/part satisfies it' % nc_summary['max_rel_diff_c0_over_M']) if nc_ok else 'NOT CONFIRMED (see per_graph_event)'

# ---------------------------------------------------------------- exact release labels
KNOWN = [r'^ok$', r'^ok, labelled near-cancellation$', r'^flagged: sign control failed$']


def status_clauses(st):
    """split producer status into clauses; chart clauses 'EV|mu..|.. part: text' are returned separately"""
    st = st.replace('ok, labelled near-cancellation: ', 'ok, labelled near-cancellation; ')
    out, charts = [], []
    for c in [c.strip() for c in st.split('; ') if c.strip()]:
        if re.match(NC_RE, c):
            charts.append(c)
        else:
            out.append(c)
    return out, charts


def route_label(g):
    rl = g['route_label']
    if rl == 'two-route':
        return 'producer route: two-route (metric and longitudinal cross-checked by producer); values independently confirmed by this review'
    if rl == 'metric two-route, longitudinal single-route (route A)':
        return 'producer route: metric two-route, longitudinal single-route (route A); longitudinal piece independently confirmed only by this review'
    if rl == 'single-route (route A)':
        return 'producer route: single-route (route A; producer pySecDec metric QMC aborted at authors1tev, addendum r3); metric and longitudinal pieces independently confirmed only by this review'
    return None


def labels_for(g, r):
    labels, problems = [], []
    other, charts = status_clauses(g['status'])
    for c in other:
        if not any(re.match(p, c) for p in KNOWN):
            problems.append('unhandled producer status clause: ' + c)
    nck = set()
    for c in charts:
        if 'near-cancellation' not in c:
            problems.append('unhandled producer chart clause: ' + c)
            continue
        m = re.match(NC_RE, c)
        nck.add('%s|%s|%s %s' % m.groups())
    for ck in sorted(g['charts']):
        for part in ('graph', 'longitudinal', 'metric'):
            L = g['charts'][ck][part]
            if L.get('label'):
                labels.append('near-cancellation [%s %s]: %s' % (ck, part, L['label']))
                nck.discard('%s %s' % (ck, part))
    if nck:
        problems.append('status near-cancellation clause without per-chart label: %s' % sorted(nck))
    if not g['sign_control_pass']:
        labels.append('producer sign control (npts=24 perm) failed; overall sign independently confirmed by this review (sign confirmed, flipped hypothesis rejected)')
    rl = route_label(g)
    if rl is None:
        problems.append('unhandled producer route_label: ' + g['route_label'])
    else:
        labels.append(rl)
    if g['event'] == 'archived' and g['host'] in TEV_WITHHOLD:
        labels.append('archived only: authors1tev withheld (not converged)')
    if r['verdict'] == 'MARGINAL':
        labels.append('review comparison MARGINAL on %d entries' % r['n_marginal'])
    return labels, problems


table, base_rows = [], {(x['graph'], x['event']): x for x in base['release_table']}
for g in ll['per_graph']:
    gname, ev, host = g['graph'], g['event'], g['host']
    row = dict(graph=gname, graph_id=g.get('graph_id'), host=host, family=g.get('family') or ('X3e34784514 (producer record leaves family empty)' if host in X3E else None), bubble=g['bubble'], event=ev,
               producer_status_head=g['status'][:120], producer_max_U_over_M=g.get('max_U_over_M'))
    b = base_rows[(gname, ev)]
    if host in X3E:
        row.update(verdict='withhold', reason='family X3e34784514: not computed by producer (route A endpoint subtraction is second order, these hosts need third order; addendum r3); not computed by this review')
    elif ev == 'authors1tev' and host in TEV_WITHHOLD:
        row.update(verdict='withhold', reason='authors1tev not converged in producer (max U/M = %.3g > 1e-3 release threshold); not recomputed by this review' % g['max_U_over_M'])
    else:
        r = ge_of(gname, ev, host)
        assert r is not None, (gname, ev)
        labels, problems = labels_for(g, r)
        row.update(review_source='supplement' if host in TWO else 'base record', review_verdict=r['verdict'], parts_compared=r['parts_compared'],
                   sign_confirmed=r['sign_confirmed'], max_Delta_over_s=r['max_Delta_over_s'], u_producer_understated_entries=r['u_producer_understated_entries'])
        ok = (r['verdict'] in ('PASS', 'MARGINAL') and r['sign_confirmed'] and r['u_producer_understated_entries'] == 0
              and set(r['parts_compared']) >= {'graph', 'metric', 'longitudinal'} and g['max_U_over_M'] <= 1e-3 and not problems)
        if host in TWO and r['parts_compared'] == ['metric']:
            row.update(verdict='withhold', reason='UNMET for this review: metric piece independently verified (PASS, sign confirmed, flipped hypothesis rejected); '
                       'longitudinal piece not integrated in supplement-3 (see failed_or_unmet_first). Pre-registered rule: withhold when my route is UNMET.',
                       labels_if_completed=labels, label_problems=problems)
        elif ok:
            row.update(verdict='release-with-label' if labels else 'release', labels=labels)
        else:
            row.update(verdict='withhold', reason='review condition not met: verdict %s, sign %s, understated %d, parts %s, producer max U/M %.3g, problems %s' % (
                r['verdict'], r['sign_confirmed'], r['u_producer_understated_entries'], r['parts_compared'], g['max_U_over_M'], problems), labels_if_resolved=labels)
    row['base_record_verdict'] = b['verdict']
    row['changed_from_base'] = row['verdict'] != b['verdict']
    table.append(row)
assert len(table) == 84
summary = {}
for r in table:
    summary[r['verdict']] = summary.get(r['verdict'], 0) + 1
changed = ['%s|%s: %s -> %s' % (r['graph'], r['event'], r['base_record_verdict'], r['verdict']) for r in table if r['changed_from_base']]
by_host = {}
for r in table:
    by_host.setdefault('%s|%s' % (r['host'], r['event']), set()).add(r['verdict'])
by_host = {k: sorted(v) for k, v in sorted(by_host.items())}

# ---------------------------------------------------------------- controls, signs, u audit for the 18
ctrls = cmpS['controls']
nonbite = [k for k, v in ctrls.items() if not v['bites']]
fn = json.load(open(os.path.join(R, 'out', 'fits', 'D0159_archived_long.json')))
fm = json.load(open(os.path.join(R, 'out', 'fits', 'D0159_archived_long_ggg_mixed.json')))
ff = json.load(open(os.path.join(R, 'out', 'fits', 'D0159_archived_long_ggg_flip.json')))
meta = json.load(open(os.path.join(R, 'psd', 'X4a2ee4496e_longs.meta.json')))
sup = set(meta['support'])
amax = max(abs(x) for x in fn['a'])
numerator_level = dict(
    ggg_mixed_long=dict(max_abs_coeff_diff_over_max_nominal=max(abs(a - b) for a, b in zip(fm['a'], fn['a'])) / amax,
                        weight_outside_package_support_over_max_nominal=max([abs(x) for i, x in enumerate(fm['a']) if i not in sup] + [0.0]) / amax,
                        bites=True,
                        note='the mixed-momentum 3-gluon vertex moves the longitudinal numerator out of the fitted 74-monomial support, so it cannot be integrated with the '
                             'support-restricted package; it bites at the numerator level (coefficients differ at O(1) of max) and at graph level via its metric integral (see entries)'),
    ggg_flip_long=dict(max_abs_coeff_sum_over_max_nominal=max(abs(a + b) for a, b in zip(ff['a'], fn['a'])) / amax,
                       note='flipped 3-gluon vertex gives exactly -1 x the nominal longitudinal numerator; integrated end to end as control ggg_flip_long'))
signs = {k: dict(sign_confirmed=r['sign_confirmed'], flipped_hypothesis=r['flipped_verdict'], flipped_biting_entries=r['flipped_biting_entries'],
                 parts=r['parts_compared']) for k, r in cmpS['graph_events'].items()}
ua = dict(max_Delta_over_s=max(r['max_Delta_over_s'] for r in cmpS['graph_events'].values()),
          max_Delta_over_u_producer=max(r['max_Delta_over_u_producer'] for r in cmpS['graph_events'].values()),
          u_producer_understated_entries=sum(r['u_producer_understated_entries'] for r in cmpS['graph_events'].values()),
          max_rel_to_M=max(r['max_rel_to_M_raw'] for r in cmpS['graph_events'].values()))
psd = {}
for f in sorted(glob.glob(os.path.join(R, 'out', 'psd-long', '*.psd.json'))):
    d = json.load(open(f))
    if d['package'] == 'X4a2ee4496e_longs':
        J = {n: complex(*v) for n, v in d['J'].items()}; E = {n: complex(*v) for n, v in d['J_err'].items()}
        Jm = max(abs(v) for v in J.values())
        psd[os.path.basename(f)] = dict(wall_s=d['wall_s'], epsrel=d['epsrel'], dropped_coefficient_max_rel=d['dropped_coefficient_max_rel'],
                                        max_err_over_max_J=max(abs(v) for v in E.values()) / Jm)

# ---------------------------------------------------------------- costs (supplement-2)
def rc(f):
    d = json.load(open(f))
    return dict(receipt=os.path.basename(f), cpu_s=d['cpu_user_seconds'] + d['cpu_sys_seconds'], wall_s=d['wall_seconds'],
                exit_code=d['exit_code'], killed_by_wall_cap=d.get('killed_by_wall_cap'), cpus=d['command'][2])


L = os.path.join(R, 'logs')
build_rc = rc(os.path.join(L, 'rc-mkpl4-X4a2ee4496e_longs.json'))
watch = json.load(open(os.path.join(L, 'cpuwatch-mkpl4.json')))
build_cpu = max(build_rc['cpu_s'], watch['max_total_cpu_s'])
rows = [build_rc] + [rc(f) for f in sorted(glob.glob(os.path.join(L, 'rc-ints4-*.json')))] + \
       [rc(f) for f in glob.glob(os.path.join(L, 'rc-assemble-s.json'))]
tot = build_cpu + sum(r['cpu_s'] for r in rows[1:])
skips = [l.strip() for l in open(os.path.join(L, 'run_long_s4.log')) if l.startswith('SKIP')]
UNREC_H = 0.03
costs = dict(budget_cpu_h=4.0, hard_stop_cpu_h=3.85, receipts=rows,
             build_cpu=dict(rusage_s=build_rc['cpu_s'], proc_watch_max_s=watch['max_total_cpu_s'], used_s=build_cpu, watch_killed_at_cap=watch['killed_at_cap'],
                            cap_s=watch['cap_cpu_s'], method='cpuwatch.py: /proc utime+stime+cutime+cstime over run.py and the build session every 10 s; max(rusage, /proc) used'),
             total_cpu_s=tot, total_cpu_h=tot / 3600, unreceipted_estimate_cpu_h_upper=UNREC_H,
             unreceipted_note='driver shell + budget probes + /proc watchdog scans (10 s period) + this record writer (receipted afterwards in logs/rc-write-supp3.json)',
             within_budget=tot / 3600 + UNREC_H <= 3.85,
             budget_guard='run_long_s4.sh: build capped at 11700 CPU-s by the /proc watchdog; QMC wall limit per job W = min(300, ((13680 s - used)/jobs_left/4 - 60)/1.5) s, run.py wall cap 1.5 W + 60 s, skipped below 30 s',
             skipped_by_guard=skips,
             pinning='every command under taskset -c 0-7 (driver, watchdog, make, integrations); QMC threads 4',
             previous=dict(base_record_cpu_h=base['costs']['total_cpu_h'], supplement1_cpu_h=1.492, supplement2_cpu_h=1.266))

# ---------------------------------------------------------------- failed / unmet first
fu = []
if skips:
    fu.append('UNMET: integrations skipped by the CPU budget guard: %s' % skips)
if nonbite:
    fu.append('NON-BITING controls: %s' % nonbite)
if not nc_ok:
    fu.append('near-cancellation label audit NOT confirmed for the new graph-events (see near_cancellation_audit_new)')
new_rows = [r for r in table if r['host'] in TWO and not (r['event'] == 'authors1tev' and r['host'] in TEV_WITHHOLD)]
assert len(new_rows) == 18
wh_new = [r for r in new_rows if r['verdict'] == 'withhold']
if wh_new:
    fu.append('of the 18 two-ggg graph-events still WITHHELD: %s' % ['%s|%s: %s' % (r['graph'], r['event'], r['reason'][:160]) for r in wh_new])
fails = [k for k, r in cmpS['graph_events'].items() if r['verdict'] == 'FAIL']
if fails:
    fu.append('comparison FAIL: %s' % fails)
fu += [
    'Deviation (pre-registered in prereg/DEVIATION-supplement3.md before running): sectors 7 and 9 ONLY regenerated at FORM optimisation level 1 with WorkSpace 8e9 bytes '
    'pre-set in codegen/form.set (supplement-2 showed level 1 overflows 1.5e9); sectors 1-6, 8, 10 (level 2) reused unchanged. The optimisation level changes only the form of '
    'the generated C++ (Horner/CSE), not the integrand. Numerator not split.',
    'Longitudinal ggg_mixed control for X4a2ee4496e not integrated: its numerator lies outside the 74-monomial package support; judged at numerator level and at graph level with its integrated metric piece + nominal longitudinal piece.',
    'producer u not confirmable below ~1e-6 M (my integration errors are coarser); no u understated; Delta/u_producer up to %.3g (my error dominated).' % ua['max_Delta_over_u_producer'],
    'QMC integrations were wall-limited (budget-adaptive, <= 300 s, 4 threads) on cores shared with other load; achieved max err/max|J| per integral: %s. '
    'Integrals with coarser precision (e.g. D0159 archived, first in priority with the shortest wall limit) give a correspondingly weaker (but still pre-registered) check.'
    % ', '.join('%s %.1e' % (k.replace('.psd.json', ''), v['max_err_over_max_J']) for k, v in sorted(psd.items())),
    'Value-producing Python (numpy numerator fits, pySecDec driver) rather than pure Rust; same disclosed route as the base record.',
    'Supplement-3 CPU: %.3f CPU-h (build max of rusage and /proc watchdog + integration receipts) + <= %.2f unreceipted, of the 4.0 CPU-h authorisation (hard stop 3.85).' % (tot / 3600, UNREC_H),
]
summary18 = {}
for r in new_rows:
    summary18[r['verdict']] = summary18.get(r['verdict'], 0) + 1
rec = dict(
    failed_or_unmet_first=fu,
    schema='gg-wp5-b1-independent-review-supplement-3/1',
    reviewer='Claude Opus 5.5, fresh context, independent account',
    created_utc=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    dispatch='coordinator dispatch reviewer v5 (quota receipt <quota receipt> sha256 %s): <= 4.0 CPU-h local (hard stop 3.85) to finish the 18 two-ggg graph-events' % PIN['quota'],
    supplements=dict(base=dict(file='milestones/gg-wp5-box-production-batch1-independent.json', sha256=PIN['base']),
                     supplement1=dict(file='milestones/gg-wp5-box-production-batch1-independent-supplement.json', sha256=PIN['supp1']),
                     supplement2=dict(file='milestones/gg-wp5-box-production-batch1-independent-supplement-2.json', sha256=PIN['supp2']), note='none edited'),
    reviewed=dict(record=dict(file='milestones/gg-wp5-box-production-batch1.json', sha256=PIN['ll']),
                  addendum_r3=dict(file='milestones/gg-wp5-box-production-batch1-addendum-r3.json', sha256=PIN['addendum'])),
    preregistration=dict(file='<review directory>/prereg/PREREGISTRATION.md', sha256=PIN['prereg'], note='same pre-registered rules applied unchanged',
                         deviation=dict(file='<review directory>/prereg/DEVIATION-supplement3.md', sha256=PIN['deviation'], note='technical deviation filed O_EXCL before running')),
    verdict=None,
    release_table_new18_summary=summary18,
    release_table_new18=new_rows,
    unified_release_table_summary=dict(counts=summary, changed_from_supplement1=changed, per_host_event=by_host),
    unified_release_table=table,
    new_graph_event_comparisons=cmpS['graph_events'],
    sign_audit_new=dict(all_sign_confirmed=all(v['sign_confirmed'] for v in signs.values()), per_graph_event=signs,
                        note='D0159/D0165/D0166 producer perm sign failures: resolved at full-graph level (metric + longitudinal) for every completed host-event'),
    controls_new=dict(entries=ctrls, n=len(ctrls), n_biting=len(ctrls) - len(nonbite), non_biting=nonbite, numerator_level=numerator_level),
    u_audit_new=ua,
    near_cancellation_audit_new=dict(summary=nc_summary, per_graph_event=near),
    near_cancellation_audit_one_ggg_from_base=dict(source='base record 52333119 near_cancellation_audit.summary (unchanged)', summary=base['near_cancellation_audit']['summary']),
    psd_integrations=psd,
    method=dict(route='identical to the base record (own diagrammatic route, HV traces, fitted numerators, pySecDec 1.6.6 pylink QMC korobov3, epsrel target 1e-5); '
                      'supplement-3 regenerated sectors 7 and 9 of the already generated X4a2ee4496e support-restricted longitudinal package at FORM optimisation level 1 with WorkSpace 8e9, '
                      'built pylink incrementally, integrated the 6 two-ggg host-events + the D0159 archived longitudinal flipped-3-gluon-vertex control; assembly/comparison by '
                      'assemble_s.py / compare_s.py (supplement copies; only control-part selection added)',
                controls='NC1 flipped hypothesis (mine x -1) per graph-event; ggg_flip_long (nominal metric + integrated flipped-vertex longitudinal) judged on longitudinal and graph; '
                         'ggg_mixed (integrated mixed-vertex metric + nominal longitudinal) judged on metric and graph; NC2 wrong host (swap partner D0159<->D0165, D0160<->D0166); '
                         'NC3 wrong bubble relation (gluon<->ghost, light-quark as gluon) on all parts',
                comparison_rule='pre-registered: entry PASS when |Delta| <= max(3 s, 1e-7 M), s = hypot(u_producer, 3 err_mine); graph-event released only if all entries PASS/MARGINAL, '
                                'sign confirmed, no u understated, graph+metric+longitudinal compared, producer max U/M <= 1e-3, every producer status clause recognised',
                release_labels='exact: producer per-chart near-cancellation label fields, producer route_label, producer sign-control flag, archived-only flag'),
    costs=costs,
)
rec['verdict'] = ('supplement-3: %d of 18 two-ggg graph-events verified at full-graph level and released with label; signs %s; controls %d/%d bite; near-cancellation labels %s. '
                  'Unified batch-1 table: %s.' % (summary18.get('release-with-label', 0) + summary18.get('release', 0),
                                                  'all confirmed' if rec['sign_audit_new']['all_sign_confirmed'] else 'NOT all confirmed',
                                                  len(ctrls) - len(nonbite), len(ctrls), 'confirmed' if nc_ok else 'NOT confirmed', json.dumps(summary)))

pins = dict(base_record=PIN['base'], supplement1=PIN['supp1'], supplement2=PIN['supp2'], deviation_prereg=PIN['deviation'], quota_receipt=PIN['quota'], producer_record=PIN['ll'], producer_addendum_r3=PIN['addendum'], prereg=PIN['prereg'])
for sub, pat in [('code', 'code/*_s.py'), ('code', 'code/*_s.sh'), ('code', 'code/run_long_s4.sh'), ('code', 'code/cpuwatch.py'), ('code', 'code/write_supp3.py'),
                 ('code', 'code/integ_pl.py'), ('code', 'code/run.py'), ('code', 'code/assemble.py'), ('code', 'code/compare.py'),
                 ('outputs', 'out/cmp/compare-supp.json'), ('outputs', 'out/cmp/compare-final.json'), ('outputs', 'out/mine-supp/*.json'),
                 ('outputs', 'out/psd-long/D01*.json'), ('outputs', 'out/fits/D01*_long*.json'), ('outputs', 'psd/X4a2ee4496e_longs.meta.json'),
                 ('receipts', 'logs/rc-mkpl4-*.json'), ('receipts', 'logs/cpuwatch-mkpl4.json'), ('receipts', 'logs/rc-ints4-*.json'), ('logs', 'logs/run_long_s4.log'), ('receipts', 'logs/rc-assemble-s.json')]:
    for p in sorted(glob.glob(os.path.join(R, pat))):
        if os.path.isfile(p):
            pins.setdefault(sub, {})[os.path.relpath(p, W)] = sha(p)
rec['sha256_pins'] = pins
data = (json.dumps(rec, indent=1, default=str) + '\n').encode()
BAD = ['<user>', '<private path>', '<private path>', '<private path>', '<host>', '<private path>', ' at ']
hits = [b for b in BAD if b.encode() in data]
assert not hits, hits
if DRY:
    print(rec['verdict']); print('changed', changed); print('FU', json.dumps(fu, indent=0)[:3000]); print(len(data), 'bytes')
    sys.exit(0)
fd = os.open(OUT, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
with os.fdopen(fd, 'wb') as f:
    f.write(data)
print('wrote', os.path.basename(OUT), hashlib.sha256(data).hexdigest())
