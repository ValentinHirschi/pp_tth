# redacted copy (sha256 of the original: 5508bb7ca5fbdc6d07512f844525a4efcc6f564fdd8ecaa52cb08684ba38cb94); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""Write the O_EXCL supplement record W/milestones/gg-wp5-box-production-batch1-independent-supplement.json:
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
           prereg='63e8b2bfa1361fd32280d5535e51e753e00eb5956eb889d002e1021375d27c19')


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


for k, p in (('base', BASEF), ('ll', LLF), ('addendum', ADF), ('prereg', PREF)):
    assert sha(p) == PIN[k], k
ll = json.load(open(LLF))
base = json.load(open(BASEF))
LLg = {(g['graph'], g['event']): g for g in ll['per_graph']}
cmpF = json.load(open(os.path.join(R, 'out', 'cmp', 'compare-final.json')))
CSF = os.path.join(R, 'out', 'cmp', 'compare-supp.json')
UNMET_MODE = not os.path.exists(CSF)     # supplement build stopped at the CPU limit: no new integrals, no new comparison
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
            row.update(verdict='withhold', reason='UNMET for this review (unchanged from base record): metric piece independently verified (PASS, sign confirmed, flipped hypothesis rejected); '
                       'longitudinal piece not integrated - the supplement pylink build of the X4a2ee4496e longitudinal package was stopped at the 1.5 CPU-h authorisation; '
                       'FORM code generation of sectors 7 and 9 overflowed its WorkSpace and was being rerun at the maximum WorkSpace. Pre-registered rule: withhold when my route is UNMET.',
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

# ---------------------------------------------------------------- costs
rows = []
for f in sorted(glob.glob(os.path.join(R, 'logs', 'rc-mkpl2-*.json')) + glob.glob(os.path.join(R, 'logs', 'rc-ints-*.json'))
                + glob.glob(os.path.join(R, 'logs', 'rc-assemble-s.json'))):
    d = json.load(open(f))
    rows.append(dict(receipt=os.path.basename(f), cpu_s=d['cpu_user_seconds'] + d['cpu_sys_seconds'], wall_s=d['wall_seconds'],
                     exit_code=d['exit_code'], killed_by_wall_cap=d.get('killed_by_wall_cap'), cpus=d['command'][2]))
tot = sum(r['cpu_s'] for r in rows)
skips = [l.strip() for l in open(os.path.join(R, 'logs', 'run_long_s2.log')) if l.startswith('SKIP')]
UNREC_H = 0.01
costs = dict(budget_cpu_h=1.5, receipts=rows, total_cpu_s=tot, total_cpu_h=tot / 3600,
             unreceipted_estimate_cpu_h_upper=UNREC_H,
             unreceipted_note='driver shell loop + budget-guard probes + this record writer (receipted afterwards in logs/rc-write-supp.json, not included here)',
             within_budget=tot / 3600 + UNREC_H <= 1.5,
             budget_guard='run_long_s2.sh: QMC wall limit per job = min(240 s, ((1.47 CPU-h - receipted supplement CPU)/jobs_left - 40 s)/4 threads), job skipped below 30 s; the first driver run_long_s.sh (fixed 240 s, guard 1.40) was stopped by the reviewer before starting any job because the build used ~1.2 CPU-h',
             skipped_by_guard=skips,
             pinning='every supplement command ran under taskset -c 0-7 (run.py wrapper; driver itself under taskset -c 0-7); RAYON/OMP threads <= 4',
             cumulative_review_cpu_h=base['costs']['total_cpu_h'] + tot / 3600,
             note_base='base record receipted %.3f CPU-h (+ <= 0.15 unreceipted) of its 10 CPU-h' % base['costs']['total_cpu_h'])

# ---------------------------------------------------------------- failed / unmet first
fu = []
if skips:
    fu.append('UNMET: integrations skipped by the CPU budget guard: %s' % skips)
if nonbite:
    fu.append('NON-BITING controls: %s' % nonbite)
if not nc_ok:
    fu.append('near-cancellation label audit NOT confirmed for the new graph-events (see near_cancellation_audit)')
wh_new = [r for r in table if r['host'] in TWO and r['verdict'] == 'withhold' and not (r['event'] == 'authors1tev' and r['host'] in TEV_WITHHOLD)]
if wh_new:
    fu.append('graph-events of the 18 still withheld: %s' % ['%s|%s' % (r['graph'], r['event']) for r in wh_new])
fu += [
    'CORRECTION to the base record (52333119): its release-table label strings were truncated at 400 characters and used one generic route label '
    '("longitudinal piece verified only by this review") even for producer two-route graph-events; the unified table below supersedes them with exact labels built from '
    'producer per-chart label fields and producer route_label. Release verdicts of the 66 base-record rows are unchanged.',
    'Longitudinal ggg_mixed control for X4a2ee4496e not integrated: its numerator lies outside the 74-monomial package support; judged at numerator level and at graph level with its integrated metric piece + nominal longitudinal piece.',
    'producer u not confirmable below ~1e-6 M (my integration errors are coarser); no u understated; Delta/u_producer up to %.3g (my error dominated).' % ua['max_Delta_over_u_producer'],
    'Value-producing Python (numpy numerator fits from the base review, pySecDec driver) rather than pure Rust; same disclosed route as the base record.',
    'The host cores 0-7 were shared with other load (load average ~300), so the QMC integrations were wall-limited (240 s) at lower CPU share; achieved precision is listed under psd_integrations.',
    'authors1tev for D0160/D0166 not recomputed (not converged in producer; withheld). X3e34784514 hosts not computed (withheld).',
    'Supplement CPU: %.3f CPU-h receipted (+ <= %.2f unreceipted) of the 1.5 CPU-h authorisation.' % (tot / 3600, UNREC_H),
]

rec = dict(
    failed_or_unmet_first=fu,
    schema='gg-wp5-b1-independent-review-supplement/1',
    reviewer='Claude Opus 5.5, fresh context, independent account',
    created_utc=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    dispatch='coordinator approval 2026-12-11 (quota receipt <quota receipt> sha256 0d4cae665dd10c509e564f7c1898895709356c4750cc07bd62aef833e9c1e19c): <= 1.5 CPU-h local to complete the X4a2ee4496e longitudinal piece',
    supplements=dict(file='milestones/gg-wp5-box-production-batch1-independent.json', sha256=PIN['base'], note='not edited'),
    reviewed=dict(record=dict(file='milestones/gg-wp5-box-production-batch1.json', sha256=PIN['ll']),
                  addendum_r3=dict(file='milestones/gg-wp5-box-production-batch1-addendum-r3.json', sha256=PIN['addendum'])),
    preregistration=dict(file='<review directory>/prereg/PREREGISTRATION.md', sha256=PIN['prereg'], note='same pre-registered rules applied unchanged'),
    verdict=None,
    unified_release_table_summary=dict(counts=summary, changed_from_base=changed, per_host_event=by_host),
    unified_release_table=table,
    new_graph_event_comparisons=cmpS['graph_events'],
    sign_audit_new=dict(all_sign_confirmed=all(v['sign_confirmed'] for v in signs.values()), per_graph_event=signs,
                        note='D0159/D0165/D0166 producer perm sign failures: now resolved at full-graph level (metric + longitudinal)'),
    controls_new=dict(entries=ctrls, n=len(ctrls), n_biting=len(ctrls) - len(nonbite), non_biting=nonbite, numerator_level=numerator_level),
    u_audit_new=ua,
    near_cancellation_audit_new=dict(summary=nc_summary, per_graph_event=near),
    psd_integrations=psd,
    method=dict(route='identical to the base record (own diagrammatic route, HV traces, fitted numerators, pySecDec 1.6.6 pylink QMC korobov3 epsrel 1e-5); '
                      'this supplement completed the incremental build of the already generated X4a2ee4496e support-restricted longitudinal package and integrated '
                      'the 6 two-ggg host-events + the D0159 archived longitudinal flipped-3-gluon-vertex control; assembly/comparison by supplement copies '
                      'assemble_s.py / compare_s.py (only control-part selection added; base files unchanged and still match their base-record pins)',
                comparison_rule='pre-registered: entry PASS when |Delta| <= max(3 s, 1e-7 M), s = hypot(u_producer, 3 err_mine); graph-event released only if all entries PASS/MARGINAL, sign confirmed, no u understated, all parts compared, producer max U/M <= 1e-3'),
    costs=costs,
)
rec['verdict'] = ('18 two-ggg graph-events completed: %d PASS at full graph level; signs %s; controls %d/%d bite; near-cancellation labels %s. Unified batch-1 table: %s.' % (
    sum(r['verdict'] == 'PASS' for r in cmpS['graph_events'].values()), 'all confirmed' if rec['sign_audit_new']['all_sign_confirmed'] else 'NOT all confirmed',
    len(ctrls) - len(nonbite), len(ctrls), 'confirmed' if nc_ok else 'NOT confirmed', json.dumps(summary)))

if UNMET_MODE:
    # supplement build stopped at the CPU authorisation: no longitudinal integral exists for the 18 graph-events
    PROC_CPU_S = 2144 + 692 + 751 + 856 + 909     # /proc reading at 12:21:0xZ, ~10 s before the stop (see cpu_measurement)
    PROC_TAIL_S = 20                             # 2 running FORM processes x <= 10 s between reading and stop
    used_s = PROC_CPU_S + PROC_TAIL_S
    costs.update(
        rusage_receipt_undercounts=True,
        cpu_measurement=dict(
            method='rusage of run.py children under-counts when the process group is stopped (killed processes and their unreaped children are lost), '
                   'so CPU was read from /proc/<pid>/stat for all live processes of the build session ~10 s before the stop: '
                   'make (reaped children 2144 s) + two sector drivers (reaped FORM steps 692 s + 751 s) + two running FORM processes (856 s + 909 s)',
            proc_cpu_s=PROC_CPU_S, tail_allowance_s=PROC_TAIL_S, rusage_receipt_cpu_s=tot),
        total_cpu_s=used_s, total_cpu_h=used_s / 3600,
        within_budget='%.3f CPU-h measured + <= %.2f unreceipted: at the 1.5 CPU-h limit; the build was stopped for that reason' % (used_s / 3600, UNREC_H),
        budget_guard='integration driver (run_long_s2.sh) never started a job: the build did not finish',
        cumulative_review_cpu_h=base['costs']['total_cpu_h'] + used_s / 3600)
    fu = [
        'UNMET: the 18 two-ggg graph-events (X4a2ee4496e hosts D0159, D0160, D0165, D0166 archived; D0159, D0165 authors1tev) could NOT be completed. The incremental pylink build '
        'of the longitudinal package was stopped by the reviewer at the 1.5 CPU-h authorisation after 57 min wall; no longitudinal integral, no new comparison, no new control. '
        'All 18 remain WITHHELD (unchanged from the base record).',
        'Cause: pySecDec/FORM code generation of sectors 7 and 9 (of 10) exhausted the FORM WorkSpace (500 MB) after ~690 and ~750 CPU-s and was rerun automatically; for the second '
        'the generator reported that WorkSpace was already at its 1.5 GB maximum, so a plain rerun is expected to fail again. Sectors 1-6, 8, 10 are generated and compiled (incremental make keeps them).',
        'CPU: %.3f CPU-h measured from /proc (%d s) + <= %.2f unreceipted, i.e. at the 1.5 CPU-h limit; the run.py rusage receipt shows only %.0f s because the stopped processes were never reaped (disclosed).' % (
            used_s / 3600, used_s, UNREC_H, tot),
        'Recommended path (needs a new authorisation): regenerate only sectors 7 and 9 with a lower FORM optimisation level (pySecDec form_optimization_level 0 or 1) and/or larger '
        'form_work_space, or split the 74-monomial longitudinal numerator into 2-3 smaller packages; then compile and run the 6 integrations + the longitudinal flipped-vertex control. '
        'Estimate >= 0.5 CPU-h for the 2 sectors + ~0.1 compile + ~0.3-0.6 integrations; suggest a 2 CPU-h hard cap.',
        'CORRECTION to the base record (52333119): its release-table label strings were truncated at 400 characters and used one generic route label '
        '("longitudinal piece verified only by this review") even for producer two-route graph-events; the unified table below supersedes them with exact labels built from '
        'producer per-chart label fields and producer route_label. Release verdicts of all 84 rows are unchanged.',
        'Process handling: the first integration driver was recorded with the PID of its wrapper shell; it and its real process group were stopped by the reviewer before it started any job '
        '(replaced by run_long_s2.sh, which also never started a job). No process of this review is left running.',
        'Longitudinal ggg_mixed and ggg_flip controls not integrated (no package); only numerator-level evidence for the two-ggg longitudinal controls is given.',
        'Value-producing Python (numpy numerator fits, pySecDec driver) rather than pure Rust; same disclosed route as the base record.',
    ]
    numerator_level['ggg_flip_long']['note'] = 'flipped 3-gluon vertex gives exactly -1 x the nominal longitudinal numerator (numerator level only; not integrated)'
    numerator_level['ggg_mixed_long']['note'] = ('the mixed-momentum 3-gluon vertex moves the longitudinal numerator out of the fitted 74-monomial support; it bites at the numerator level '
                                                 '(numerator level only; not integrated)')
    rec.update(
        failed_or_unmet_first=fu,
        verdict='UNMET SUPPLEMENT: the 18 two-ggg graph-events could not be completed within the 1.5 CPU-h authorisation (FORM WorkSpace overflow in 2 of 10 sectors); '
                'they stay WITHHELD. Unified batch-1 table with exact labels: %s; release verdicts unchanged from the base record, label text corrected.' % json.dumps(summary),
        new_graph_event_comparisons='none: no longitudinal integral was produced; the metric-only comparisons of these 18 graph-events are in the base record (all PASS, signs confirmed)',
        sign_audit_new='no new sign evidence; base record: metric-level sign confirmed for all 18 (D0159/D0165/D0166 producer perm failures resolved at metric level only)',
        controls_new=dict(entries={}, n=0, numerator_level=numerator_level),
        u_audit_new='no new comparison',
        near_cancellation_audit_new='not possible: producer labels on D0159/D0263/D0545 archived concern graph and longitudinal parts, which were not computed',
        psd_integrations={},
        method=dict(route='identical to the base record; this supplement only attempted to finish the incremental pylink build of the already generated X4a2ee4496e '
                          'support-restricted longitudinal package (make -j8 under taskset -c 0-7) before integration; stopped at the CPU authorisation.',
                    release_table='unified 84-row table rebuilt from producer record + base-review comparisons with exact labels (producer per-chart label fields, producer route_label, '
                                  'producer sign-control flag, archived-only flag); every producer status clause of a released row is parsed and an unrecognised clause blocks release'),
        costs=costs)

pins = dict(base_record=PIN['base'], producer_record=PIN['ll'], producer_addendum_r3=PIN['addendum'], prereg=PIN['prereg'])
for sub, pat in [('code', 'code/*_s.py'), ('code', 'code/*_s.sh'), ('code', 'code/run_long_s2.sh'), ('code', 'code/write_supp.py'), ('code', 'code/integ_pl.py'), ('code', 'code/run.py'),
                 ('code', 'code/assemble.py'), ('code', 'code/compare.py'),
                 ('outputs', 'out/cmp/compare-supp.json'), ('outputs', 'out/cmp/compare-final.json'), ('outputs', 'out/mine-supp/*.json'),
                 ('outputs', 'out/psd-long/D01*.json'), ('outputs', 'out/fits/D01*_long*.json'), ('outputs', 'psd/X4a2ee4496e_longs.meta.json'),
                 ('receipts', 'logs/rc-mkpl2-*.json'), ('receipts', 'logs/rc-ints-*.json'), ('receipts', 'logs/rc-assemble-s.json')]:
    for p in sorted(glob.glob(os.path.join(R, pat))):
        if os.path.isfile(p):
            pins.setdefault(sub, {})[os.path.relpath(p, W)] = sha(p)
rec['sha256_pins'] = pins
data = (json.dumps(rec, indent=1, default=str) + '\n').encode()
BAD = ['<user>', '<private path>', '<private path>', '<private path>', '<host>', '<private path>', ' at ']
hits = [b for b in BAD if b.encode() in data]
assert not hits, hits
if DRY:
    print(rec['verdict']); print('changed', changed); print('FU', json.dumps(fu, indent=0)[:2500]); print(len(data), 'bytes')
    sys.exit(0)
fd = os.open(OUT, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
with os.fdopen(fd, 'wb') as f:
    f.write(data)
print('wrote', os.path.basename(OUT), hashlib.sha256(data).hexdigest())
