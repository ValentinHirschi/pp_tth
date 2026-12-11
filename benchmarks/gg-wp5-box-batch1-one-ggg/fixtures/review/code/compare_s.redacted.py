# redacted copy (sha256 of the original: 3ab7842b525d17e29b1cac14e7525f0740c5bc6e0bde2b0b55fcdaf41386445d); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""Comparison with producer's per_graph charts under the pre-registered rules (prereg/PREREGISTRATION.md section 2).
usage: compare.py MINEDIR producer_RECORD OUT.json
Entry (graph, event, chart, part, order): Delta = |producer - mine|, s = sqrt(u_producer^2 + u_mine^2), u_mine = 3 x propagated
pySecDec error (+ fit residual bound), floor f = 1e-7 M_mine (M_mine = max_n |mine_n| for that graph/event/chart/part).
PASS Delta <= max(3s, f); MARGINAL <= max(10s, 10f); FAIL otherwise.  Flipped hypothesis: -producer vs mine."""
import sys, os, json, glob, math
MINEDIR, LLF, OUT = sys.argv[1:4]
ORD = [str(n) for n in range(-4, 1)]
CH = ('mu2=1|raw', 'mu2=1|exp', 'mu=mt|raw', 'mu=mt|exp')
PARTS = ('graph', 'metric', 'longitudinal')
FITRES = 1e-12


def cx(v):
    return complex(v[0], v[1])


def verdict(D, s, f):
    if D <= max(3 * s, f):
        return 'PASS'
    if D <= max(10 * s, 10 * f):
        return 'MARGINAL'
    return 'FAIL'


def rank(v):
    return {'PASS': 0, 'MARGINAL': 1, 'FAIL': 2}[v]


def compare_one(ll, mine_g, ev, sgn=1.0, parts=PARTS):
    """ll: producer per_graph entry; mine_g: my graph dict.  Returns list of entries and the worst verdict."""
    ents = []
    for ch in CH:
        key = '%s|%s' % (ev, ch)
        for part in parts:
            L = ll['charts'][key][part]
            Mv = mine_g['charts'][ch][part]
            M = {n: cx(Mv['value'][n]) for n in ORD}
            Mmax = max(abs(M[n]) for n in ORD)
            f = 1e-7 * Mmax
            for n in ORD:
                lv = sgn * cx(L['value'][n]); uL = L['u_abs'][n]
                um = 3 * Mv['err'][n] + FITRES * abs(M[n])
                D = abs(lv - M[n]); s = math.hypot(uL, um)
                ents.append(dict(chart=ch, part=part, order=int(n), producer=[lv.real, lv.imag], mine=[M[n].real, M[n].imag],
                                 Delta=D, u_producer=uL, u_mine=um, s=s, floor=f, M_mine=Mmax, verdict=verdict(D, s, f),
                                 Delta_over_s=D / s if s > 0 else None, rel_to_M=D / Mmax if Mmax else None))
    worst = max((e['verdict'] for e in ents), key=rank)
    return ents, worst


ll = json.load(open(LLF))
LLg = {(g['graph'], g['event']): g for g in ll['per_graph']}
mine = {}
for fn in sorted(glob.glob(os.path.join(MINEDIR, '*.json'))):
    d = json.load(open(fn))
    mine[(d['host'], d['event'], d['ctrl'])] = d
res = dict(entries={}, graph_events={}, controls={})
for (host, ev, ctrl), d in sorted(mine.items(), key=lambda x: (x[0][0], x[0][1], str(x[0][2]))):
    for gname, mg in d['graphs'].items():
        lg = LLg[(gname, ev)]
        another account = ('metric',) if d.get('metric_only') else PARTS
        if ctrl is None:
            ents, worst = compare_one(lg, mg, ev, parts=another account)
            entsF, worstF = compare_one(lg, mg, ev, sgn=-1.0, parts=another account)
            # sign confirmation: flipped hypothesis must FAIL on some order with |mine_n| > 10 s
            bite = [e for e in entsF if e['verdict'] == 'FAIL' and math.hypot(*e['mine']) > 10 * e['s']]
            ge = dict(graph=gname, host=host, event=ev, bubble=mg['bubble'], producer_status=lg['status'], verdict=worst, parts_compared=list(another account),
                      n_entries=len(ents), n_pass=sum(e['verdict'] == 'PASS' for e in ents),
                      n_marginal=sum(e['verdict'] == 'MARGINAL' for e in ents), n_fail=sum(e['verdict'] == 'FAIL' for e in ents),
                      flipped_verdict=worstF, flipped_biting_entries=len(bite),
                      sign_confirmed=(worst == 'PASS' or worst == 'MARGINAL') and len(bite) > 0,
                      max_Delta_over_s=max(e['Delta_over_s'] for e in ents if e['Delta_over_s'] is not None),
                      max_Delta_over_u_producer=max((e['Delta'] / e['u_producer']) for e in ents if e['u_producer'] > 0),
                      max_rel_to_M_raw=max(e['rel_to_M'] for e in ents if e['chart'] == 'mu2=1|raw' and e['part'] == another account[0]))
            # u audit: understated if Delta > 3 s and Delta > 3 u_mine
            und = [e for e in ents if e['Delta'] > 3 * e['s'] and e['Delta'] > 3 * e['u_mine']]
            ge['u_producer_understated_entries'] = len(und)
            ge['u_producer_understated_examples'] = und[:5]
            res['graph_events']['%s|%s' % (gname, ev)] = ge
            res['entries']['%s|%s' % (gname, ev)] = ents
        else:
            # supplement: ggg_mixed = mixed metric integral + nominal long (long numerator outside package support) -> judged
            # on metric and graph; ggg_flip_long = nominal metric + flipped long integral -> judged on longitudinal and graph
            CP = {'ggg_mixed': ('metric', 'graph'), 'ggg_flip_long': ('longitudinal', 'graph')}.get(ctrl, PARTS)
            if d.get('metric_only'):
                CP = ('metric',)
            ents, worst = compare_one(lg, mg, ev, parts=CP)
            res['controls']['%s|%s|%s' % (ctrl, gname, ev)] = dict(control=ctrl, graph=gname, event=ev, verdict=worst,
                                                                    bites=worst == 'FAIL', n_fail=sum(e['verdict'] == 'FAIL' for e in ents),
                                                                    parts_judged=list(CP), n_fail_by_part={p: sum(e['verdict'] == 'FAIL' and e['part'] == p for e in ents) for p in CP})
# NC1 overall sign is the flipped hypothesis above; NC2 wrong host; NC3 wrong rho
partner = {}
for (host, ev, ctrl) in mine:
    if ctrl is None:
        partner.setdefault(ev, []).append(host)
SWAP = {'D0464': 'D0471', 'D0471': 'D0464', 'D0159': 'D0165', 'D0165': 'D0159', 'D0160': 'D0166', 'D0166': 'D0160',
        'D0466': 'D0477', 'D0477': 'D0466', 'D0494': 'D0505', 'D0505': 'D0494'}
for (host, ev, ctrl), d in mine.items():
    if ctrl is not None:
        continue
    oh = SWAP[host]
    if (oh, ev, None) not in mine:
        continue
    od = mine[(oh, ev, None)]
    for gname, mg in d['graphs'].items():
        bub = mg['bubble']
        og = [g for g in od['graphs'].values() if g['bubble'] == bub][0]
        ents, worst = compare_one(LLg[(gname, ev)], og, ev, parts=('metric',) if (d.get('metric_only') or od.get('metric_only')) else PARTS)
        res['controls']['NC2_wrong_host|%s|%s' % (gname, ev)] = dict(control='NC2 wrong host (%s value used)' % oh, graph=gname,
                                                                      event=ev, verdict=worst, bites=worst == 'FAIL')
# NC3: wrong rho -- gluon <-> ghost relation swapped: compare producer gluon graph with my ghost graph value scaled? No: rebuild.
# Implemented as: producer's gluon graph vs my ghost-coefficient assembly and vice versa (the bubble value of the other X).
for (host, ev, ctrl), d in mine.items():
    if ctrl is not None:
        continue
    gs = {g['bubble']: (n, g) for n, g in d['graphs'].items()}
    for a, b in (('gluon loop', 'ghost loop'), ('ghost loop', 'gluon loop'), ('light-quark loop', 'gluon loop')):
        na, ga = gs[a]; nb, gb = gs[b]
        ents, worst = compare_one(LLg[(na, ev)], gb, ev, parts=('metric',) if d.get('metric_only') else PARTS)
        res['controls']['NC3_wrong_rho|%s|%s' % (na, ev)] = dict(control='NC3 wrong relation (%s assembled as %s)' % (a, b),
                                                                  graph=na, event=ev, verdict=worst, bites=worst == 'FAIL')
with open(OUT, 'x') as f:
    json.dump(res, f, indent=0)
for k, v in sorted(res['graph_events'].items()):
    print(k, v['bubble'][:5], v['verdict'], 'P/M/F', v['n_pass'], v['n_marginal'], v['n_fail'], 'sign', v['sign_confirmed'],
          'maxD/s %.3g' % v['max_Delta_over_s'], 'maxD/u_producer %.3g' % v['max_Delta_over_u_producer'], 'under', v['u_producer_understated_entries'], '|', v['producer_status'][:40])
nb = sum(v['bites'] for v in res['controls'].values())
print('controls biting %d / %d' % (nb, len(res['controls'])))
for k, v in sorted(res['controls'].items()):
    if not v['bites']:
        print('NON-BITING', k, v['verdict'])
