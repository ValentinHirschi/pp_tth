# redacted copy (sha256 of the original: 69762942a342d483c1aceb42e4fb4c432dbbb2db3e30ba5368a2624b93d6dd8b); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""Write the O_EXCL review record W/milestones/gg-wp5-box-production-batch1-independent.json.
usage: write_record.py COMPARE.json MINEDIR OUT.json [DRY]"""
import sys, os, json, glob, hashlib, math, subprocess, re, datetime
CMP, MINEDIR, OUT = sys.argv[1:4]
DRY = len(sys.argv) > 4
W = '<private path>'
R = os.path.join(W, '<review directory>')
LLF = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1.json')
ADF = os.path.join(W, 'milestones', 'gg-wp5-box-production-batch1-addendum-r3.json')


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


cmp_ = json.load(open(CMP))
ll = json.load(open(LLF))
LLg = {(g['graph'], g['event']): g for g in ll['per_graph']}
ge = cmp_['graph_events']
mine = {}
for fn in glob.glob(os.path.join(MINEDIR, '*.json')):
    d = json.load(open(fn))
    if d['ctrl'] is None:
        mine[(d['host'], d['event'])] = d
HOSTS10 = ['D0464', 'D0471', 'D0159', 'D0160', 'D0165', 'D0166', 'D0466', 'D0477', 'D0494', 'D0505']
TEV4 = ['D0505', 'D0494', 'D0159', 'D0165']
TEV_WITHHOLD = ['D0466', 'D0477', 'D0464', 'D0471', 'D0160', 'D0166']
X3E = ['D0462', 'D0474', 'D0490', 'D0502']

# ---------------------------------------------------------------- near-cancellation audit (my values)
def nc_audit(gname, ev):
    """producer labels a chart/part near-cancellation when U/M <= 1e-3 and U/|c0| > 1e-3, quoting |c0|/M with M = the graph's
    max |coefficient| of the GRAPH part over all charts, for every part (verified: this definition reproduces every quoted |c0|/M)."""
    lg = LLg[(gname, ev)]
    host = lg['host']
    m = mine[(host, ev)]['graphs'][gname]
    out = {}
    for ch in ('mu=mt|exp', 'mu=mt|raw', 'mu2=1|exp', 'mu2=1|raw'):
        for part in ('graph', 'longitudinal', 'metric'):
            if part not in m['charts'][ch]:
                continue
            v = m['charts'][ch][part]['value']
            c0 = abs(complex(*v['0']))
            mp = 'graph' if 'graph' in m['charts'][ch] else part
            Mg = max(abs(complex(*m['charts'][c2][mp]['value'][n])) for c2 in m['charts'] for n in m['charts'][c2][mp]['value'])
            L = lg['charts']['%s|%s' % (ev, ch)][part]
            lc0 = abs(complex(*L['value']['0']))
            lMg = max(abs(complex(*lg['charts'][k2]['graph']['value'][n])) for k2 in lg['charts'] for n in lg['charts'][k2]['graph']['value'])
            U = L['U_abs']
            out['%s|%s' % (ch, part)] = dict(M_part_used_mine=mp, producer_U_over_M_field=L['U_over_M'],
                mine_c0_over_Mgraph=c0 / Mg, producer_c0_over_Mgraph=lc0 / lMg,
                rel_diff_c0_over_Mgraph=abs(c0 / Mg - lc0 / lMg) / (lc0 / lMg) if lc0 else None,
                producer_U_over_Mgraph=U / lMg, producer_U_over_c0=U / lc0 if lc0 else None,
                producer_cond_U_over_M_le_1em3=U / lMg <= 1e-3, producer_cond_U_over_c0_gt_1em3=(U / lc0 > 1e-3) if lc0 else None,
                producer_label_condition_met=(U / lMg <= 1e-3 and lc0 > 0 and U / lc0 > 1e-3))
    return out


near = {}
for (g, ev), lg in LLg.items():
    if 'near-cancellation' in lg['status'] and (lg['host'], ev) in mine:
        au = nc_audit(g, ev)
        lab = sorted(set('%s|%s|%s' % (c, x, p) for e_, c, x, p in re.findall(r'(\w+)\|(mu=mt|mu2=1)\|(exp|raw) (graph|longitudinal|metric):', lg['status']) if e_ == ev))
        met = sorted(k for k, a in au.items() if a['producer_label_condition_met'])
        audited = [k for k in lab if k in au]
        near['%s|%s' % (g, ev)] = dict(producer_status=lg['status'][:300], producer_labelled_chart_parts=lab,
                                       labelled_parts_audited=audited, labelled_parts_not_audited=[k for k in lab if k not in au],
                                       condition_met_parts=met, labelled_but_condition_not_met=[k for k in audited if k not in met],
                                       condition_met_but_not_labelled=[k for k in met if k not in lab],
                                       max_rel_diff_c0_over_Mgraph=max(a['rel_diff_c0_over_Mgraph'] or 0 for a in au.values()),
                                       audit=au)

# ---------------------------------------------------------------- release table
labels_common = 'longitudinal piece verified only by this review (producer longitudinal single-route except gate hosts)'
table = []
for g in ll['per_graph']:
    gname, ev, host = g['graph'], g['event'], g['host']
    key = '%s|%s' % (gname, ev)
    row = dict(graph=gname, host=host, bubble=g['bubble'], event=ev, producer_status=g['status'][:200])
    if host in X3E:
        row.update(verdict='withhold', reason='family X3e34784514: not computed by producer (route A lacks 3rd-order endpoint subtraction); not computed by this review')
    elif ev == 'authors1tev' and host in TEV_WITHHOLD:
        row.update(verdict='withhold', reason='authors1tev not converged in producer (max U/M = %.3g >> 1e-3); never release with these uncertainties; not recomputed here' % g['max_U_over_M'])
    elif key in ge:
        r = ge[key]
        labels = []
        ok = r['verdict'] in ('PASS', 'MARGINAL') and r['sign_confirmed'] and r['u_producer_understated_entries'] == 0
        if r['verdict'] == 'MARGINAL':
            labels.append('MARGINAL entries present (see entries)')
        if 'near-cancellation' in g['status']:
            labels.append('near-cancellation: ' + g['status'].split('labelled near-cancellation:')[-1].strip()[:400])
        if not g['sign_control_pass']:
            labels.append('producer sign control (npts=24 perm) failed; overall sign and values independently confirmed by this review (pySecDec route, sign confirmed, flipped hypothesis rejected)')
        labels.append(labels_common)
        if ev == 'archived' and host in TEV_WITHHOLD:
            labels.append('archived only: authors1tev withheld (not converged)')
        if host in ('D0159', 'D0160', 'D0165', 'D0166', 'D0471') and ev == 'authors1tev':
            labels.append('producer metric single-route at 1 TeV (producer pySecDec aborted); metric independently verified by this review')
        row.update(review_verdict=r['verdict'], sign_confirmed=r['sign_confirmed'], max_Delta_over_s=r['max_Delta_over_s'],
                   u_producer_understated_entries=r['u_producer_understated_entries'])
        if r.get('parts_compared') == ['metric']:
            lc = LLg[(gname, ev)]['charts']['%s|mu2=1|raw' % ev]
            ratio = max(abs(complex(*lc['longitudinal']['value'][n])) for n in lc['longitudinal']['value']) / \
                max(abs(complex(*lc['graph']['value'][n])) for n in lc['graph']['value'])
            row.update(verdict='withhold', producer_max_long_over_max_graph_raw=ratio,
                       reason='UNMET for this review: metric piece independently verified (PASS, sign confirmed, flipped hypothesis rejected) '
                              'but the longitudinal piece (and hence the graph) was not integrated: the two-ggg longitudinal pySecDec package '
                              'was generated but its build/integration did not fit in the 10 CPU-h budget. Pre-registered rule: withhold when my '
                              'route is UNMET. Expected to become release-with-label after ~0.7 CPU-h (pylink build + 6 integrations).',
                       labels_if_completed=labels)
        elif ok:
            row.update(verdict='release-with-label', labels=labels)
        else:
            row.update(verdict='withhold', reason='review comparison %s / sign_confirmed %s / understated %d' % (r['verdict'], r['sign_confirmed'], r['u_producer_understated_entries']))
    else:
        row.update(verdict='withhold', reason='not verified by this review')
    table.append(row)

# ---------------------------------------------------------------- costs
rows = []
for f in sorted(glob.glob(os.path.join(R, 'logs', 'rc-*.json'))):
    d = json.load(open(f))
    rows.append(dict(receipt=os.path.basename(f), cpu_s=d['cpu_user_seconds'] + d['cpu_sys_seconds'], wall_s=d['wall_seconds'],
                     exit_code=d['exit_code'], killed_by_wall_cap=d.get('killed_by_wall_cap'), cpus=d['command'][2]))
costs = dict(receipts=rows, total_cpu_s=sum(r['cpu_s'] for r in rows), total_cpu_h=sum(r['cpu_s'] for r in rows) / 3600)
summary = {}
for r in table:
    summary[r['verdict']] = summary.get(r['verdict'], 0) + 1
ctrls = cmp_['controls']
nonbite = [k for k, v in ctrls.items() if not v['bites']]
rec = dict(
    failed_or_unmet_first=None,
    schema='gg-wp5-b1-independent-review/1',
    reviewer='Claude Opus 5.5, fresh context, independent account',
    created_utc=None,
    dispatch='coordinator 2026-12-11T08:22Z (quota receipt <quota receipt> sha256 37dbb41e3b56c28561ffdc0a2fb6b4787e7a1902d2a54428f8c4e834f96b5eeb)',
    reviewed=dict(record=dict(file='milestones/gg-wp5-box-production-batch1.json', sha256=sha(LLF)),
                  addendum_r3=dict(file='milestones/gg-wp5-box-production-batch1-addendum-r3.json', sha256=sha(ADF))),
    preregistration=dict(file='<review directory>/prereg/PREREGISTRATION.md', sha256=sha(os.path.join(R, 'prereg', 'PREREGISTRATION.md'))),
    release_table_summary=summary,
    release_table=table,
    graph_event_comparisons=ge,
    controls=dict(entries=ctrls, n=len(ctrls), n_biting=len(ctrls) - len(nonbite), non_biting=nonbite),
    near_cancellation_audit=near,
    costs=costs,
)

# ---------------------------------------------------------------- missing-label scan over every one-ggg graph-event I computed fully
missing = []
for (g, ev), lg in LLg.items():
    if (lg['host'], ev) in mine and 'graph' in mine[(lg['host'], ev)]['graphs'][g]['charts']['mu=mt|exp']:
        au = nc_audit(g, ev)
        lab = set('%s|%s|%s' % (c, x, p) for e_, c, x, p in re.findall(r'(\w+)\|(mu=mt|mu2=1)\|(exp|raw) (graph|longitudinal|metric):', lg['status']) if e_ == ev)
        for k, a in au.items():
            if a['producer_label_condition_met'] and k not in lab:
                missing.append('%s|%s|%s' % (g, ev, k))
nc_summary = dict(
    producer_definition_reconstructed='chart/part labelled when U/M <= 1e-3 and U/|c0| > 1e-3 at eps^0, with M = max |coefficient| of the GRAPH part over all four charts of that graph-event (U/M equals producer U_over_M field exactly)',
    graph_events_with_label=len(near),
    fully_audited=[k for k, v in near.items() if v['labelled_parts_audited']],
    not_audited_two_ggg_metric_only=[k for k, v in near.items() if not v['labelled_parts_audited']],
    labelled_but_condition_not_met=sum(len(v['labelled_but_condition_not_met']) for v in near.values()),
    condition_met_but_not_labelled_in_flagged=sum(len(v['condition_met_but_not_labelled']) for v in near.values()),
    condition_met_but_not_labelled_any_one_ggg=missing,
    max_rel_diff_c0_over_M_audited=max(v['max_rel_diff_c0_over_Mgraph'] for v in near.values() if v['labelled_parts_audited']),
    verdict='producer near-cancellation labels CONFIRMED for every audited (one-ggg) graph-event incl. D0464 and D0494 hosts: my independent |c0|/M agrees with producer to <= %.1e relative, every producer label satisfies the label condition, no unlabelled chart satisfies it' % max(v['max_rel_diff_c0_over_Mgraph'] for v in near.values() if v['labelled_parts_audited']),
)
rec['near_cancellation_audit'] = dict(summary=nc_summary, per_graph_event=near)

# ---------------------------------------------------------------- u audit summary
ua = dict(
    max_Delta_over_s=max(r['max_Delta_over_s'] for r in ge.values()),
    max_Delta_over_u_producer=max(r['max_Delta_over_u_producer'] for r in ge.values()),
    u_producer_understated_entries=sum(r['u_producer_understated_entries'] for r in ge.values()),
    max_rel_to_M=max(r['max_rel_to_M_raw'] for r in ge.values()),
    rule='pre-registered: entry PASS when |Delta| <= max(3 s, 1e-7 M), s = hypot(u_producer, 3 err_mine); u_producer understated when |Delta| > 3 s and > 1e-7 M with err_mine << |Delta|',
    interpretation='No entry contradicts producer u. My pySecDec precision (~1e-6 relative to M, epsrel 1e-5, 150 s/integration) is far coarser than producer quoted u '
                   '(down to U/M ~ 5e-9), so Delta/u_producer up to the value above is dominated by MY error: producer u is NOT refuted but is NOT confirmed below ~1e-6 M. '
                   'Pole bounds: the order -4..-2 entries agree with producer within s; where producer quotes ~1e-20 noise at orders -4/-3 my route gives zero or values far below the floor.')
rec['u_audit'] = ua

# ---------------------------------------------------------------- signs
SIGNHOSTS = {'D0159': ('D0159', 'D0263', 'D0545'), 'D0165': ('D0165', 'D0269', 'D0559'), 'D0166': ('D0166', 'D0270', 'D0560')}
signs = {}
for h in HOSTS10:
    for k, r in ge.items():
        if r['host'] == h:
            signs[k] = dict(sign_confirmed=r['sign_confirmed'], flipped_hypothesis=r['flipped_verdict'], flipped_biting_entries=r['flipped_biting_entries'], parts=r['parts_compared'])
rec['sign_audit'] = dict(
    all_hosts_sign_confirmed=all(v['sign_confirmed'] for v in signs.values()),
    n_graph_events=len(signs),
    producer_perm_failures_resolved={h: dict(producer_perm_npts24='failed (%s)' % x, review={g: signs.get('%s|archived' % g) for g in gs})
                                     for (h, gs), x in zip(SIGNHOSTS.items(), ('1.71', '0.85', '0.059'))},
    method='overall sign fixed by an independent diagrammatic route (explicit Peskin-Schroeder i-factors, HV Clifford traces, pySecDec E = exp(+i pi N_nu) J convention verified on analytic bubbles); '
           'flipped hypothesis (mine x -1) must FAIL on >= 1 entry beyond floor, and does for every graph-event; NC1 (flipped 3-gluon vertex) reproduces exactly -1 x the nominal numerator (fit check residual <= 2e-12) and FAILS',
    per_graph_event=signs)

# ---------------------------------------------------------------- withholds
rec['tev_withhold_confirmation'] = dict(
    hosts=TEV_WITHHOLD,
    producer_max_U_over_M={'%s|authors1tev' % g['graph']: g['max_U_over_M'] for g in ll['per_graph'] if g['host'] in TEV_WITHHOLD and g['event'] == 'authors1tev'},
    verdict='CONFIRMED WITHHOLD: every authors1tev graph of these 6 hosts has producer max U/M far above the 1e-3 release threshold (item-9/v23 standard); not recomputed (out of dispatch scope). Archived siblings of these hosts may be released archived-only with label (WP4/B1 precedent).')
rec['x3e_exclusion_confirmation'] = dict(
    hosts=X3E,
    producer_status={'%s|%s' % (g['graph'], g['event']): g['status'][:160] for g in ll['per_graph'] if g['host'] in X3E},
    verdict='CONFIRMED EXCLUDED/WITHHELD: producer did not compute the 4 X3e34784514 hosts (12 graphs, 24 graph-events); this review computed nothing for them; all withhold.')

# ---------------------------------------------------------------- method / calibration
fits = []
for f in sorted(glob.glob(os.path.join(R, 'out', 'fits', '*.json'))):
    d = json.load(open(f))
    fits.append(dict(file=os.path.basename(f), n_monomials=len(d['monomials']), max_val_rel_res=d['max_val_rel_res']))
supp = json.load(open(os.path.join(R, 'out', 'long_support.json')))
rec['method'] = dict(
    route='own diagrammatic route, written from scratch: host built from the light-quark graph native route (native-five, id lookup, cell gg-two_loop_born-1) with the bubble removed and its ends joined by '
          'T = g^{mu nu} (metric, propagator power 1+eps) or q^mu q^nu (longitudinal, power 2+eps); Peskin-Schroeder Feynman rules with explicit i factors; HV scheme via explicit even-D Clifford '
          'representations (Tr 1 = 4); N = 2 sum_pol B* L with colour projected on {AB, BA, s}; numerator fitted as a polynomial in (k.p1, k.p2, k.pt, k.ptb, k^2) at D = 6, 8 '
          '(metric exactly linear in D, longitudinal D-independent) and validated at D = 6, 8, 10, 12; one pySecDec 1.6.6 template package per class '
          '(X46cee4b052 <- D0464, X4a2ee4496e <- D0159, X4c509f1973 <- D0466), hosts mapped by label permutation + affine k shift (unique map per host); integrated with pySecDec IntegralLibrary (pylink, Qmc korobov3, epsrel 1e-5); '
          'assembly V = i T_F c(D) G(eps)/(16 pi^2)^2 mt^-2 E, bubble factors tau = (C_A/T_F)(c_g/c, c_L/c), charts mu2=1 = exp(-2 eps ln mt^2) (mu=mt), exp = x exp(2 gamma_E eps).',
    independence='no producer code, binary, intermediate or worktree used; producer record read only for comparison after the O_EXCL prereg; public inputs only',
    python_disclosure='Python used for the numerator algebra/fit (numpy), the pySecDec driver and assembly/comparison; this is a value-producing route but it is independent of producer code and was disclosed in the prereg (no Rust route was feasible in budget).',
    convention_tests='pySecDec sign/phase convention E_Euclid = exp(+i pi N_nu) J_psd checked against analytic massless bubbles with numerator ranks 0,1,2,3,5 and propagator power 2+eps (packages psd/bubtest, psd/bubtest2); '
                     'agreement to integration precision; the interactive comparison output was not archived to a file (disclosed).',
    fits=dict(n=len(fits), max_validation_rel_residual=max(x['max_val_rel_res'] for x in fits), long_support={k: len(v) if hasattr(v, '__len__') else v for k, v in supp.items()}, per_fit=fits),
    born_calibration=json.load(open(os.path.join(R, 'out', 'born_check.json'))),
    born_calibration_verdict='own Born sum |B|^2 reproduces public gg-factorized-top-current kin.py to 2e-16 (archived) / 2e-15 (authors1tev) relative, D-independent at D = 4, 6, 8',
)

# ---------------------------------------------------------------- costs
UNRECEIPTED_EST_H = 0.15
costs['unreceipted_estimate_cpu_h_upper'] = UNRECEIPTED_EST_H
costs['unreceipted_note'] = ('small parts not under run.py rusage: interactive one-off probes, children of killed make jobs reparented before reaping, and this record writer itself (seconds); upper estimate 0.15 CPU-h')
costs['total_cpu_h_upper'] = costs['total_cpu_h'] + UNRECEIPTED_EST_H
costs['budget_cpu_h'] = 10.0
costs['within_budget'] = 'receipted %.3f CPU-h <= 10; with the unreceipted upper estimate up to %.2f CPU-h (possible overrun <= %.2f CPU-h, disclosed)' % (
    costs['total_cpu_h'], costs['total_cpu_h'] + UNRECEIPTED_EST_H, max(0, costs['total_cpu_h'] + UNRECEIPTED_EST_H - 10))
costs['pinning'] = 'all heavy jobs taskset to cores 0-7 with RAYON/OMP/OPENBLAS threads <= 8 via run.py (killpg on wall cap); one 0.3 s Born check ran unpinned (cores 290-297) concurrently -> brief >8-core overlap, disclosed'
rec['costs'] = costs

# ---------------------------------------------------------------- failed / unmet first
fu = [
    'UNMET: longitudinal piece of the two-ggg class X4a2ee4496e (hosts D0159, D0160, D0165, D0166; 12 graphs, 18 graph-events: 4 hosts archived + D0159/D0165 authors1tev) not integrated: '
    'package generated (87 min wall) but pylink build killed at the budget limit; metric piece of all 18 verified (PASS, sign confirmed). Per prereg these 18 graph-events are WITHHELD by this review; '
    'estimated ~0.7 CPU-h (incremental make + 6 integrations) to complete -> expected release-with-label.',
    'CPU: receipted %.3f CPU-h of the 10 CPU-h budget; plus <= 0.15 CPU-h unreceipted (estimate) -> possible overrun up to %.2f CPU-h.' % (costs['total_cpu_h'], max(0, costs['total_cpu_h'] + UNRECEIPTED_EST_H - 10)),
    'producer u not confirmable below ~1e-6 M: my integration errors are coarser than producer quoted u; no u understated, but Delta/u_producer reaches %.3g (my error dominated).' % ua['max_Delta_over_u_producer'],
    'NC1b (flipped 3-gluon vertex at full graph level) judged on the metric part only; the longitudinal control part was not integrated (the numerator-level flip is exactly -1x).',
    'Longitudinal packages use the fitted monomial support (34 / 74 monomials) instead of the full rank-3/4 basis (full-basis generation hit the 1 h cap 3x, ~2 CPU-h lost); dropped coefficients < 1e-9 x max (asserted).',
    'disteval worker rejects > ~31 real parameters and hangs: 2 metric runs lost (one at the 20 min cap with ~0 CPU); replaced by pylink IntegralLibrary.',
    'Brief >8-core overlap: a 0.3 s unpinned Born check on cores 290-297 while pinned jobs used cores 0-7.',
    'Pre-prereg exposure: one output dump showed producer gate numbers and status strings (e.g. D0466 1 TeV U/M = 20) before filing the prereg; disclosed in the prereg.',
    'Value-producing Python (numpy numerator algebra, pySecDec driver) rather than pure Rust; independent of producer code; disclosed.',
    'Convention-test (analytic bubble) comparison output not archived to a file.',
    '1 TeV for the 6 non-converged hosts and the 4 X3e34784514 hosts were not recomputed (out of scope; withheld).',
]
rec['failed_or_unmet_first'] = fu
rec['created_utc'] = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
rec['verdict'] = ('PARTIAL-CONFIRM: all 42 compared graph-events PASS (24 one-ggg full graph incl. longitudinal, 18 two-ggg metric only), signs confirmed for all 10 hosts '
                  '(D0159/D0165/D0166 perm failures resolved: sign correct), 90/90 negative controls bite, near-cancellation labels confirmed, 1 TeV non-converged and X3e withholds confirmed. '
                  'Release: %d release-with-label, %d withhold (incl. 18 two-ggg UNMET for this review).' % (summary.get('release-with-label', 0), summary.get('withhold', 0)))

# ---------------------------------------------------------------- pins
NC = '<private path>'
REPO = '<private path>'
inputs = {
    'native-five': os.path.join(NC, '<private directory>', 'inputs', 'native-five.json.gz'),
    'hosts.jsonl': os.path.join(NC, '<private directory>', 'out', 'hosts.jsonl'),
    'public-common.py': os.path.join(REPO, 'benchmarks', 'qqbar-topline-eight-bubble', 'common.py'),
    'public-kin.py': os.path.join(REPO, 'benchmarks', 'gg-factorized-top-current', 'kin.py'),
    'kinS.py (own, sign-audit review)': os.path.join(W, '<private directory>', 'code', 'kinS.py'),
}
pins = dict(inputs={k: dict(path=os.path.relpath(p, REPO), sha256=sha(p)) for k, p in inputs.items()})
for sub, pat in [('code', 'code/*'), ('outputs', 'out/cmp/*.json'), ('outputs', 'out/mine-final/*.json'), ('outputs', 'out/fits/*.json'),
                 ('outputs', 'out/psd-metric/*.json'), ('outputs', 'out/psd-long/*.json'), ('outputs', 'out/*.json'), ('outputs', 'psd/*.meta.json'),
                 ('prereg', 'prereg/*'), ('receipts', 'logs/rc-*.json')]:
    for p in sorted(glob.glob(os.path.join(R, pat))):
        if os.path.isfile(p) and not p.endswith('.pid'):
            pins.setdefault(sub, {})[os.path.relpath(p, W)] = sha(p)
rec['sha256_pins'] = pins

order = ['failed_or_unmet_first', 'schema', 'reviewer', 'created_utc', 'dispatch', 'verdict', 'reviewed', 'preregistration', 'release_table_summary', 'release_table',
         'sign_audit', 'u_audit', 'near_cancellation_audit', 'tev_withhold_confirmation', 'x3e_exclusion_confirmation', 'controls', 'graph_event_comparisons', 'method', 'costs', 'sha256_pins']
rec = {k: rec[k] for k in order}
data = (json.dumps(rec, indent=1, default=str) + '\n').encode()
if DRY:
    print(json.dumps(summary)); print('non-biting', nonbite); print(json.dumps(nc_summary, indent=1)[:1500]); print(fu[1]); print(len(data), 'bytes')
    sys.exit(0)
fd = os.open(OUT, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
with os.fdopen(fd, 'wb') as f:
    f.write(data)
print('wrote', OUT, hashlib.sha256(data).hexdigest())
