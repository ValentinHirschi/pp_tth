#!/usr/bin/env python3
"""Portable verifier for the independent six-box (D104,D105,D112,D113,D120,D121) class check in gg -> t tbar H.

Standard library only (Python >= 3.10).  Run from anywhere; paths resolve from this file.

  python -B verify.py                 rebuild results.json in memory, run every gate, require byte equality
  python -B verify.py --write         rewrite results.json (and provenance.json) after a deliberate change
  python -B verify.py --mutations     apply the corruption suite; every corruption must be rejected
  python -B verify.py --fresh-replay DIR      check a practical replay directory written by replay.sh
  python -B verify.py --fresh-fdx FILE        check a fresh producer fd_extra.py 500 GeV replay (optional run)

The verifier consumes the bundled producer and reviewer outputs and the public native/release inputs.  It does
not choose a reference by availability: REFERENCE_RULE below fixes the configuration of each method.
"""
import argparse
import copy
import csv
import hashlib
import io
import json
import math
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EVENTS = ('archived_500gev', 'authors_1tev')
LO = 16 * math.pi ** 2
C_LIGHT = 1 / (24 * math.pi ** 2)
GRAM = [[16 / 3, -2 / 3, 4], [-2 / 3, 16 / 3, 4], [4, 4, 24]]
EPS64 = 2.0 ** -52

# ----------------------------------------------------------------------------------------------- pinned digests
FREEZE_SHA256 = 'd134bf537328e71dedbd967589b9962b467f2a2dcc9acaaa150fc165811c818f'
CHECKPOINT_SHA256 = '805e3dcc72e1635ebee91cccd92295d79bc3790f81eebd34b1f267dab3ab744a'
REVIEW_SHA256 = 'd50a25aa1b806137f48208185772a8ef26db106032c82acd87fb15beffda8243'
PREDICTIONS_SHA256 = '32d19790a87fb7c4be51544a47ba4b10cb15db8da8559037b3a49e8585b90039'
# public inputs consumed directly (path -> sha256, last commit touching the file)
EXTERNAL = {
    'benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json':
        ('bff2e5e59cde33016a5430cc1a31b20602dffab5e7cb9b9bebbdeb7c0f42f80d', '0b0837e7e40906ad0d2dc2611b13143608517edd'),
    'benchmarks/renormalization/gg-heavy-mass-insertion/golden.json':
        ('548c2ddb8a9c3d9dd1a31616ccfd81451e2c60a35776535bb4292b46cbaff299', '0b0837e7e40906ad0d2dc2611b13143608517edd'),
    'benchmarks/renormalization/gg-heavy-mass-insertion/verification.json':
        ('64a0b8dd2a70d683d63868541cdec6eb206b1d597042959c74ec04017d74f0c1', '4f3bd362f2a93eff6cbd0ee2fcb43c2ee40c48a7'),
    'benchmarks/renormalization/gg-heavy-mass-insertion/independent_currents.py':
        ('8efa9cb5e4878604611da2c8d8cd6f9b4a26428c166812cc9757d645446db86e', '4f3bd362f2a93eff6cbd0ee2fcb43c2ee40c48a7'),
    'benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv':
        ('3bd0fc791f33cee28830013615b2ab3902908720bb2af966077f32f177744afc', '5babdb104545161d9d835f04837ce2610f6b617b'),
    'one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json':
        ('d99fea86b18f50725318bb3825fe20070fbe80fa3081572fb26f9e4f9245cc40', '5bff952f45ba1f1b5f73d498e81af937fa4ab0e6'),
    'one_loop_squared/fixtures/squared_amplitudes_1tev.json':
        ('c7c0c696638d85c5226296a9c67e2ca5f5ec9ce9bd08f18f5cc9d6e922ca2a7d', '06cd07ae7804bf5c465014caac8d6b4afff27b51'),
    'mixed_light_heavy_double_virtual/fixtures/gg-positive-cross.json':
        ('ef35739bb96a996d8b7070c8cbe52b3067925a59bbe9d1d49da3f20a569fae6a', '2e1eae1a09ddd9ff419bdefd5d22c4bcfe069a78'),
}
LIGHT = {'archived_500gev': 'one_loop_squared/fixtures/squared_amplitudes_500gev_positive.json',
         'authors_1tev': 'one_loop_squared/fixtures/squared_amplitudes_1tev.json'}
CROSS_EVENT = {'archived_500gev': 'archived', 'authors_1tev': 'authors'}

# --------------------------------------------------------------------------------- explicit reference rule
# Each method's central values and analytic D come from exactly one pinned configuration.  Radii come from the
# explicitly listed alternates and from |analytic - Richardson| of the listed same-rule stencils.  Any other
# configuration present in a file (for instance a later '12x32_lam1.0') is ignored and reported.
REFERENCE_RULE = {
    'producer': {
        'reference_config_key': '8x32_lam1.0',
        'alternate_config_keys': ['8x24_lam1.0', '8x24_lam1.5'],
        'derivative_stencil': {
            'archived_500gev': 'producer/out/fdx_archived_500gev.json (8x24 lam1, h=2.5e-4 and 5e-4, five-point + Richardson)',
            'authors_1tev': "producer/out/prod_authors_1tev.json fd (8x24 lam1, h=1e-3 and 4e-3)"},
        'excluded_stencil': {'archived_500gev': "prod_archived_500gev.json fd h=1e-3/4e-3: 2M within 0.5% of sqrt(Q^2) (threshold)"},
    },
    'reviewer': {
        'archived_500gev': {'file': 'archived_500gev_best.json', 'config': [8, 32, 1.0],
                            'alternates': ['archived_500gev_alt832_l1.5.json'],
                            'stencil': {'tag': 'fd832', 'config': [8, 32, 1.0], 'h': [1.25e-4, 2.5e-4]}},
        'authors_1tev': {'file': 'authors_1tev_best.json', 'config': [6, 32, 1.0],
                         'alternates': ['authors_1tev_alt832_l1.5.json'],
                         'stencil': {'tag': 'fd', 'config': [6, 24, 1.0], 'h': [1e-3, 4e-3]}},
    },
}
# committed release-side run records consumed by default (no optional file is picked up by existence)
CHEAP_FD_LIMIT = 1e-3  # 4x16 same-rule stencil: the contour moves with M, so agreement is quadrature-limited
RUN_RECORDS = {
    'practical': 'runs/practical-replay.json',
    'release_controls': 'runs/release-controls.json',
    'optional_fdx': 'runs/optional-fdx-500gev.json',
}


class Fail(Exception):
    pass


def sha(b):
    return hashlib.sha256(b).hexdigest()


def cz(p):
    return complex(p[0], p[1])


def czl(a):
    return [complex(x[0], x[1]) for x in a]


def L2(z):
    return [z.real, z.imag]


def r3(x):
    """Round floats for the deterministic report (12 significant digits)."""
    if isinstance(x, float):
        return float(f'{x:.12g}')
    if isinstance(x, complex):
        return [r3(x.real), r3(x.imag)]
    if isinstance(x, dict):
        return {k: r3(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [r3(v) for v in x]
    return x


# ------------------------------------------------------------------------------------------------- loading
def package_files():
    out = []
    for p in sorted(HERE.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts:
            out.append(p.relative_to(HERE).as_posix())
    return out


class State:
    """Bytes of every consumed file; parsed views are rebuilt from bytes unless a mutation edits them."""

    def __init__(self):
        self.pkg = {rel: (HERE / rel).read_bytes() for rel in package_files()}
        self.ext = {rel: (ROOT / rel).read_bytes() for rel in EXTERNAL}
        self.skip_hash = False
        self._j = {}

    def j(self, rel):
        if rel not in self._j:
            raw = self.pkg[rel] if rel in self.pkg else self.ext[rel]
            self._j[rel] = json.loads(raw)
        return self._j[rel]


# --------------------------------------------------------------------------------------------- gate helper
class Gates:
    def __init__(self):
        self.rows = []

    def add(self, name, value, limit, ok, note=''):
        self.rows.append({'gate': name, 'value': value, 'limit': limit, 'pass': bool(ok), **({'note': note} if note else {})})
        return ok

    def le(self, name, value, limit, note=''):
        return self.add(name, value, limit, value <= limit, note)

    def ge(self, name, value, limit, note=''):
        return self.add(name, value, limit, value >= limit, note)

    def eq(self, name, a, b, note=''):
        return self.add(name, a == b, True, a == b, note)

    def failures(self):
        return [r['gate'] for r in self.rows if not r['pass']]


# ------------------------------------------------------------------------------------------------- lineage
def lineage(S, G):
    rep = {}
    if not S.skip_hash:
        G.eq('lineage:producer FREEZE.json sha256', sha(S.pkg['producer/FREEZE.json']), FREEZE_SHA256)
        G.eq('lineage:producer checkpoint sha256', sha(S.pkg['producer/checkpoint.md']), CHECKPOINT_SHA256)
        G.eq('lineage:review milestone sha256', sha(S.pkg['reviewer/review.json']), REVIEW_SHA256)
        G.eq('lineage:reviewer PREDICTIONS_SHA256.json sha256', sha(S.pkg['reviewer/out/PREDICTIONS_SHA256.json']), PREDICTIONS_SHA256)
    fr = S.j('producer/FREEZE.json')
    bad = [rel for rel, h in fr['sha256'].items() if sha(S.pkg.get('producer/' + rel, b'')) != h]
    if not S.skip_hash:
        G.eq('lineage:all FREEZE entries bundled and byte-identical', bad, [])
    rep['freeze'] = {'frozen_utc': fr['frozen_utc'], 'entries': len(fr['sha256']), 'bundled_and_matching': len(fr['sha256']) - len(bad),
                     'evidence': 'self-attested: FREEZE.json, file mtimes and the producer checkpoint; checks/ is gitignored, so no external timestamp'}
    rv = S.j('reviewer/review.json')
    post = rv['lineage']['post_freeze_files_sha256']
    pf = {ln.split()[1]: ln.split()[0] for ln in S.pkg['producer/logs/post_freeze_hashes.txt'].decode().splitlines() if ln.strip()}
    badp = [k for k, h in post.items() if sha(S.pkg['producer/' + k]) != h or pf.get(k) != h]
    if not S.skip_hash:
        G.eq('lineage:post-freeze producer files match review and post_freeze_hashes.txt', badp, [])
    rf = rv['reviewer_files_sha256']
    badr = [k for k, h in rf.items() if sha(S.pkg.get('reviewer/' + k, b'')) != h]
    pins = S.j('reviewer/out/PREDICTIONS_SHA256.json')['sha256']
    badpin = [k for k, h in pins.items() if sha(S.pkg['reviewer/out/' + k]) != h]
    if not S.skip_hash:
        G.eq('lineage:all 85 reviewer files match the review digests', badr, [])
        G.eq('lineage:reviewer pinned predictions match PREDICTIONS_SHA256.json', badpin, [])
    badx = [k for k, (h, _) in EXTERNAL.items() if sha(S.ext[k]) != h]
    if not S.skip_hash:
        G.eq('lineage:public inputs match pinned digests', badx, [])
    # fixture regenerated from the public inputs (same logic as producer/src/extract_events.py)
    src = 'benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json'
    d = json.loads(S.ext[src])
    evs = {}
    for ev, n in d['native'].items():
        if isinstance(n, dict) and 'momenta' in n:
            evs[ev] = {'momenta_g1_g2_t_tbar_H': n['momenta'], 'top_mass': n['top_mass'], 'mu_squared': n['mu_squared']}
    regen = json.dumps({'source': src, 'source_sha256': sha(S.ext[src]), 'events': evs}, indent=1).encode()
    G.eq('lineage:fixture_events.json regenerates byte-identically from public inputs.json', regen == S.pkg['producer/fixture_events.json'], True)
    G.eq('lineage:reviewer replay fixture identical to producer fixture', S.pkg['reviewer/replay/fixture_events.json'] == S.pkg['producer/fixture_events.json'], True)
    rep['post_freeze_files'] = sorted(post)
    rep['not_in_freeze'] = rv['lineage']['not_in_freeze']
    rep['code_edit_during_production'] = rv['lineage']['code_edit_during_production']
    rep['replay_script_gaps'] = rv['lineage']['replay_script_gaps']
    rep['reviewer_pin'] = S.j('reviewer/out/PREDICTIONS_SHA256.json')['note']
    for k in ('producer_replay_1tev_8x24_l1.0.json', 'producer_replay_500_8x24_l1.0.json'):
        pr = S.j('reviewer/replay/' + k)
        fz = S.j(f"producer/out/prod_{pr['event']}.json")['configs']['8x24_lam1.0']
        same = pr['replay_central'] == fz['box_central'] and pr['replay_D'] == fz['box_D']
        G.eq(f'lineage:reviewer partial replay of frozen producer code bitwise ({pr["event"]} 8x24)', same, True)
    rep['external_inputs'] = {k: {'sha256': h, 'last_commit': c} for k, (h, c) in EXTERNAL.items()}
    return rep


# --------------------------------------------------------------------------------------- method extraction
def producer_values(S, ev):
    pr = S.j(f'producer/out/prod_{ev}.json')
    rule = REFERENCE_RULE['producer']
    ref = pr['configs'][rule['reference_config_key']]
    C, D = czl(ref['box_central'])[:3], czl(ref['box_D'])[:3]
    alts = [pr['configs'][k] for k in rule['alternate_config_keys']]
    rC = [max(abs(cz(a['box_central'][k]) - C[k]) for a in alts) for k in range(3)]
    rDs = [max(abs(cz(a['box_D'][k]) - D[k]) for a in alts) for k in range(3)]
    if ev == 'archived_500gev':
        fx = S.j('producer/out/fdx_archived_500gev.json')
        an, ri = czl(fx['analytic_D']), czl(fx['richardson'])
    else:
        an, ri = czl(pr['configs']['8x24_lam1.0']['box_D']), czl(pr['fd']['richardson'])
    rFD = [abs(an[k] - ri[k]) for k in range(3)]
    rD = [max(rDs[k], rFD[k]) for k in range(3)]
    ignored = sorted(set(pr['configs']) - {rule['reference_config_key'], *rule['alternate_config_keys']})
    return {'C': C, 'D': D, 'rC': rC, 'rD': rD, 'rD_spread': rDs, 'rD_fd': rFD, 'ignored_configs': ignored,
            'born_sum': pr['sum_absB2']}


def reviewer_file(S, name):
    return S.j('reviewer/out/' + name)


def reviewer_values(S, ev):
    rule = REFERENCE_RULE['reviewer'][ev]
    best = reviewer_file(S, rule['file'])
    if best['config'] != rule['config'] or best['M_over_m'] != 1.0 or best['sheet'] != 1 or best['drop'] or best['target'] != 'born':
        raise Fail(f'reviewer reference file {rule["file"]} does not carry the pinned rule')
    C, D = czl(best['total']['central'])[:3], czl(best['total']['D_analytic'])[:3]
    alts = [reviewer_file(S, f) for f in rule['alternates']]
    rC = [max(abs(cz(a['total']['central'][k]) - C[k]) for a in alts) for k in range(3)]
    rDs = [max(abs(cz(a['total']['D_analytic'][k]) - D[k]) for a in alts) for k in range(3)]
    st = stencil_reviewer(S, ev)
    rFD = [abs(st['analytic'][k] - st['richardson'][k]) for k in range(3)]
    rD = [max(rDs[k], rFD[k]) for k in range(3)]
    return {'C': C, 'D': D, 'rC': rC, 'rD': rD, 'rD_spread': rDs, 'rD_fd': rFD, 'best': best, 'born_sum': best['target_norm'],
            'max_sheet_signed_ImF': max([best['max_sheet_signed_ImF']] + [a['max_sheet_signed_ImF'] for a in alts])}


def five(v, h):
    return [(v[-2][k] - 8 * v[-1][k] + 8 * v[1][k] - v[2][k]) / (12 * h) for k in range(3)]


def stencil_reviewer(S, ev):
    """Five-point stencils and Richardson recomputed from the raw displaced-mass reviewer runs."""
    st = REFERENCE_RULE['reviewer'][ev]['stencil']
    tag, (h1, h2) = st['tag'], st['h']

    def run(rel):
        f = reviewer_file(S, f'{ev}_{tag}_M{rel:+.6g}.json')
        if f['config'] != st['config'] or abs(f['M_over_m'] - (1 + rel)) > 1e-15:
            raise Fail(f'stencil file {ev} {tag} {rel} has wrong rule or mass')
        return czl(f['total']['central'])

    fd = {}
    for h in (h1, h2):
        fd[h] = five({k: run(k * h) for k in (-2, -1, 1, 2)}, h)
    r = (h2 / h1) ** 4
    rich = [(r * fd[h1][k] - fd[h2][k]) / (r - 1) for k in range(3)]
    an = czl(reviewer_file(S, f'{ev}_{tag}_M+0.json')['total']['D_analytic'])[:3]
    sc = max(abs(an[0]), abs(an[1]))
    e1 = [abs(fd[h1][k] - an[k]) for k in range(3)]
    e2 = [abs(fd[h2][k] - an[k]) for k in range(3)]
    return {'h': [h1, h2], 'config': st['config'], 'fd': fd, 'richardson': rich, 'analytic': an,
            'analytic_minus_richardson_over_max|D|': [abs(an[k] - rich[k]) / sc for k in range(3)],
            'truncation_ratio_h2_over_h1': [e2[k] / e1[k] for k in range(3)]}


def native_values(S, ev):
    nat = S.j('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json')['native'][ev]
    b2 = 2 * nat['born_spin_colour_sum']
    pc, pt = nat['projections']['box:central'], nat['projections']['box:total']
    return {'C': [cz(x) / b2 for x in pc['2<B|.>_hv']][2:5], 'D': [cz(x) / b2 for x in pt['2<B|.>_hv']][2:5],
            'eC': [x / b2 for x in pc['abs_error']][2:5], 'eD': [x / b2 for x in pt['abs_error']][2:5],
            'poles_C': [abs(cz(x)) / b2 for x in pc['2<B|.>_hv']][:2], 'poles_D': [abs(cz(x)) / b2 for x in pt['2<B|.>_hv']][:2],
            'nat': nat, 'b2': b2}


# ---------------------------------------------------------------------------------------- class comparison
def class_comparison(S, G):
    rep = {}
    for ev in EVENTS:
        P, R, N = producer_values(S, ev), reviewer_values(S, ev), native_values(S, ev)
        e = {'reference_rule': {'producer': REFERENCE_RULE['producer']['reference_config_key'],
                                'reviewer': REFERENCE_RULE['reviewer'][ev]['config'],
                                'producer_configs_ignored': P['ignored_configs']},
             'born_sum': {'producer': P['born_sum'], 'reviewer': R['born_sum'], 'native_born_spin_colour_sum': N['nat']['born_spin_colour_sum']},
             'orders': {}}
        G.le(f'{ev}:producer Born sum vs native', abs(P['born_sum'] / N['nat']['born_spin_colour_sum'] - 1), 1e-14)
        G.le(f'{ev}:reviewer Born sum vs native', abs(R['born_sum'] / N['nat']['born_spin_colour_sum'] - 1), 1e-14)
        G.le(f'{ev}:native box poles (central, D) vanish', max(N['poles_C'] + N['poles_D']), 1e-15)
        # radii are recomputed from the bundled runs AND must equal the radii each method published, so a
        # corrupted reference value cannot widen its own tolerance through the configuration spread
        add = S.j('producer/out_addendum.json')[ev]
        rvo = S.j('reviewer/review.json')['results']['events'][ev]['orders']
        pub = {'P': {'C': add['radius_central_eps0..2'], 'D': add['radius_D_eps0..2']},
               'R': {'C': [rvo[f'eps{k}']['reviewer_radius_central_abs'] for k in range(3)],
                     'D': [rvo[f'eps{k}']['reviewer_radius_D_abs'] for k in range(3)]}}
        for k in range(3):
            for q in ('C', 'D'):
                G.le(f'{ev}:eps{k}:{q}:producer radius recomputed = published (out_addendum.json)', abs(P['r' + q][k] - pub['P'][q][k]) / pub['P'][q][k], 1e-9)
                rr_ = R['rC'][k] if q == 'C' else R['rD_spread'][k]
                G.le(f'{ev}:eps{k}:{q}:reviewer spread radius recomputed = published (review.json)', abs(rr_ - pub['R'][q][k]) / pub['R'][q][k], 1e-9)
        for k in range(3):
            o = {}
            for q in ('C', 'D'):
                lab = 'central' if q == 'C' else 'D'
                p, r, n = P[q][k], R[q][k], N[q][k]
                rp = pub['P'][q][k]
                rr = pub['R'][q][k] if q == 'C' else max(pub['R'][q][k], R['rD_fd'][k])
                en = N['e' + q][k]
                floor = 64 * EPS64 * abs(n)
                tol_pn, tol_rn, tol_pr = rp + en + floor, rr + en + floor, rp + rr + floor
                o[lab] = {'producer': p, 'reviewer': r, 'native': n,
                          'producer_radius': rp, 'reviewer_radius': rr, 'native_error': en,
                          'producer_minus_native_rel': abs(p - n) / abs(n), 'reviewer_minus_native_rel': abs(r - n) / abs(n),
                          'producer_minus_reviewer_rel': abs(p - r) / abs(r),
                          'ratio_to_tolerance': {'producer_native': abs(p - n) / tol_pn, 'reviewer_native': abs(r - n) / tol_rn,
                                                 'producer_reviewer': abs(p - r) / tol_pr}}
                G.le(f'{ev}:eps{k}:{lab}:producer vs native / (r_P + e_N)', abs(p - n) / tol_pn, 1.0)
                G.le(f'{ev}:eps{k}:{lab}:reviewer vs native / (r_R + e_N)', abs(r - n) / tol_rn, 1.0)
                G.le(f'{ev}:eps{k}:{lab}:producer vs reviewer / (r_P + r_R)', abs(p - r) / tol_pr, 1.0)
            e['orders'][f'eps{k}'] = o
        e['radii_detail'] = {'producer_D_spread': P['rD_spread'], 'producer_D_analytic_minus_FD': P['rD_fd'],
                             'reviewer_D_spread': R['rD_spread'], 'reviewer_D_analytic_minus_FD': R['rD_fd']}
        G.le(f'{ev}:reviewer causal sheet max signed Im F (best+alternate) < 0', R['max_sheet_signed_ImF'], -1e-3)
        e['reviewer_max_sheet_signed_ImF'] = R['max_sheet_signed_ImF']
        rep[ev] = e
    return rep


# --------------------------------------------------------------------------------------- derivative checks
def derivative_checks(S, G):
    rep = {}
    # producer 500 GeV small-step stencil (fd_extra.py output, 8x24 lam1)
    fx = S.j('producer/out/fdx_archived_500gev.json')
    pr5 = S.j('producer/out/prod_archived_500gev.json')
    f1, f2 = czl(fx['fd']['h=0.00025'])[:3], czl(fx['fd']['h=0.0005'])[:3]
    rich = [(16 * f1[k] - f2[k]) / 15 for k in range(3)]
    an = czl(fx['analytic_D'])[:3]
    sc = max(abs(an[0]), abs(an[1]))
    G.le('producer:500:stored Richardson equals (16 f(h) - f(2h))/15', max(abs(rich[k] - cz(fx['richardson'][k])) for k in range(3)) / sc, 1e-14)
    G.eq('producer:500:fdx analytic D equals frozen 8x24 lam1 configuration bitwise', fx['analytic_D'] == pr5['configs']['8x24_lam1.0']['box_D'], True)
    G.eq('producer:500:fdx central equals frozen 8x24 lam1 configuration bitwise', fx['central'] == pr5['configs']['8x24_lam1.0']['box_central'], True)
    dev = [abs(an[k] - rich[k]) / sc for k in range(3)]
    for k in range(3):
        G.le(f'producer:500:eps{k}:|analytic D - Richardson|/max|D| (h=2.5e-4,5e-4)', dev[k], 1e-8)
    trunc = [abs(f2[k] - an[k]) / abs(f1[k] - an[k]) for k in range(3)]
    excl = pr5['fd']
    rep['producer_archived_500gev'] = {'rule': [8, 24, 1.0], 'h': [2.5e-4, 5e-4], 'analytic_minus_richardson_over_max|D|': dev,
                                       'error_ratio_f(2h)_over_f(h)_vs_analytic': trunc,
                                       'excluded_threshold_stencil_h1e-3_4e-3': {
                                           'step_change_over_max|D|': excl['step_change_over_max|D|_eps0..2'],
                                           'analytic_minus_richardson_over_max|D|': excl['analytic_minus_fd_over_max|D|_eps0..2'],
                                           'reason': REFERENCE_RULE['producer']['excluded_stencil']['archived_500gev']}}
    pr1 = S.j('producer/out/prod_authors_1tev.json')
    g1, g4 = czl(pr1['fd']['h=0.001'])[:3], czl(pr1['fd']['h=0.004'])[:3]
    rich1 = [(256 * g1[k] - g4[k]) / 255 for k in range(3)]
    an1 = czl(pr1['configs']['8x24_lam1.0']['box_D'])[:3]
    sc1 = max(abs(an1[0]), abs(an1[1]))
    G.le('producer:1tev:stored Richardson equals (256 f(h) - f(4h))/255', max(abs(rich1[k] - cz(pr1['fd']['richardson'][k])) for k in range(3)) / sc1, 1e-14)
    dev1 = [abs(an1[k] - rich1[k]) / sc1 for k in range(3)]
    for k in range(3):
        G.le(f'producer:1tev:eps{k}:|analytic D - Richardson|/max|D| (h=1e-3,4e-3)', dev1[k], 1e-10)
    rep['producer_authors_1tev'] = {'rule': [8, 24, 1.0], 'h': [1e-3, 4e-3], 'analytic_minus_richardson_over_max|D|': dev1}
    for ev in EVENTS:
        st = stencil_reviewer(S, ev)
        lim = 1e-10 if ev == 'archived_500gev' else 1e-11
        for k in range(3):
            G.le(f'reviewer:{ev}:eps{k}:|analytic D - Richardson|/max|D| (raw displaced runs)', st['analytic_minus_richardson_over_max|D|'][k], lim)
        if ev == 'archived_500gev':
            for k in range(3):
                G.add(f'reviewer:500:eps{k}:five-point error ratio h=2.5e-4 vs 1.25e-4 is h^4 (16 +- 1)', st['truncation_ratio_h2_over_h1'][k], [15, 17],
                      15 <= st['truncation_ratio_h2_over_h1'][k] <= 17)
        rep[f'reviewer_{ev}'] = {'rule': st['config'], 'h': st['h'], 'richardson': st['richardson'],
                                 'analytic_minus_richardson_over_max|D|': st['analytic_minus_richardson_over_max|D|'],
                                 'error_ratio_f(h2)_over_f(h1)_vs_analytic': st['truncation_ratio_h2_over_h1']}
    # reviewer 6x24 stencils at 500 GeV (coarser rule, reported, not gated)
    for name in ('fd_archived_500gev_fd_h2.5e-4_5e-4.json', 'fd_archived_500gev_fd_h5e-4_1e-3.json'):
        f = reviewer_file(S, name)
        rep['reviewer_500_6x24_' + name[23:-5]] = {'h': f['h'], 'analytic_minus_richardson_over_max|D|': f['analytic_minus_richardson_over_max|D|_eps0..2']}
    return rep


# ---------------------------------------------------------------------------------------------- controls
def controls(S, G):
    rep = {}
    for ev in EVENTS:
        roles = S.j('reviewer/out/PREDICTIONS_SHA256.json')['roles'][ev]
        base = reviewer_file(S, roles['mut_base'])
        bc, bd = czl(base['total']['central'])[:3], czl(base['total']['D_analytic'])[:3]
        e = {}
        ws = reviewer_file(S, roles['mutations']['wrong_sheet_+i0'])
        wc, wd = czl(ws['total']['central'])[:3], czl(ws['total']['D_analytic'])[:3]
        conj = max([abs(wc[k] - bc[k].conjugate()) / abs(bc[k]) for k in range(3)] + [abs(wd[k] - bd[k].conjugate()) / abs(bd[k]) for k in range(3)])
        shift = min([abs(wc[k] - bc[k]) / abs(bc[k]) for k in range(3)] + [abs(wd[k] - bd[k]) / abs(bd[k]) for k in range(3)])
        G.le(f'reviewer:{ev}:wrong sheet (+i0) = complex conjugate of physical, all orders, central and D', conj, 1e-11)
        G.ge(f'reviewer:{ev}:wrong sheet moves every order', shift, 0.05)
        G.le(f'reviewer:{ev}:physical sheet has Im F < 0 at every node (c416)', base['max_sheet_signed_ImF'], -1e-3)
        e['wrong_sheet'] = {'max_rel_|wrong - conj(physical)|': conj, 'min_rel_shift': shift}
        de = reviewer_file(S, roles['mutations']['drop_eps_dim_rational_(D-4)_part'])
        dc, dd = czl(de['total']['central'])[:3], czl(de['total']['D_analytic'])[:3]
        G.eq(f'reviewer:{ev}:dropping the (D-4) rational part leaves eps0 central and D exactly unchanged', (dc[0], dd[0]) == (bc[0], bd[0]), True)
        G.ge(f'reviewer:{ev}:dropping the (D-4) rational part moves eps1 and eps2', min(abs(dc[k] - bc[k]) / abs(bc[k]) for k in (1, 2)), 1e-3)
        e['rational_part'] = {'central_rel_shift': [abs(dc[k] - bc[k]) / abs(bc[k]) for k in range(3)],
                              'D_rel_shift': [abs(dd[k] - bd[k]) / abs(bd[k]) for k in range(3)]}
        dn = reviewer_file(S, roles['mutations']['drop_numerator_mass_derivative'])
        nc, nd = czl(dn['total']['central'])[:3], czl(dn['total']['D_analytic'])[:3]
        G.eq(f'reviewer:{ev}:dropping numerator dM leaves central unchanged', nc == bc, True)
        G.ge(f'reviewer:{ev}:dropping numerator dM moves D at every order', min(abs(nd[k] - bd[k]) / abs(bd[k]) for k in range(3)), 1e-2)
        e['numerator_mass'] = {'D_rel_shift': [abs(nd[k] - bd[k]) / abs(bd[k]) for k in range(3)]}
        best = reviewer_file(S, REFERENCE_RULE['reviewer'][ev]['file'])['total']
        m = native_values(S, ev)['nat']['top_mass']
        pc = max(abs(cz(best['central'][k]) - cz(best['central_4dim'][k]) - cz(best['central_rational_eps_dim'][k])) for k in range(3))
        pdm = max(abs(cz(best['D_analytic'][k]) - m * (cz(best['dM_numerator'][k]) + cz(best['dM_denominator'][k]))) for k in range(3))
        G.le(f'reviewer:{ev}:central = 4-dim + (D-4) rational pieces', pc / abs(cz(best['central'][0])), 1e-14)
        G.le(f'reviewer:{ev}:D = m (numerator + denominator) pieces', pdm / abs(cz(best['D_analytic'][0])), 1e-14)
        fu = reviewer_file(S, roles['furry'])
        fsum, fdif = 0.0, 2.0
        for g in ('cabH', 'caHb', 'cHab'):
            rv = g[0] + g[1:][::-1]
            for key in ('central', 'dM'):
                a, b = czl(fu['graphs'][g][key])[:3], czl(fu['graphs'][rv][key])[:3]
                s = max(abs(a[k]) for k in range(3))
                fsum = max(fsum, max(abs(a[k] + b[k]) for k in range(3)) / s)
                fdif = min(fdif, max(abs(a[k] - b[k]) for k in range(3)) / s)
        G.le(f'reviewer:{ev}:Furry: C-conjugate pairs cancel with one common colour', fsum, 1e-13)
        G.ge(f'reviewer:{ev}:Furry difference control', fdif, 1.9)
        e['furry'] = {'max_pair_sum': fsum, 'min_pair_difference': fdif}
        gs = reviewer_file(S, roles['mutations']['polarisation_gauge_shift_e->e+c*p_(Born_invariant)'])
        gc, gd = czl(gs['total']['central'])[:3], czl(gs['total']['D_analytic'])[:3]
        G.le(f'reviewer:{ev}:gauge-shifted polarisations leave the Born sum unchanged', abs(gs['born_norm'] / base['born_norm'] - 1), 1e-12)
        gch = [abs(gc[k] - bc[k]) / abs(bc[k]) for k in range(3)] + [abs(gd[k] - bd[k]) / abs(bd[k]) for k in range(3)]
        G.ge(f'reviewer:{ev}:standalone box class changes under the gauge shift', min(gch), 0.1)
        e['gauge_shift_class_rel_change_central_eps0..2_D_eps0..2'] = gch
        mu = reviewer_file(S, roles['mu1'])
        ell = math.log(1.0 / base['mu2'])
        trn = [sum(bc[j] * ell ** (k - j) / math.factorial(k - j) for j in range(k + 1)) for k in range(3)]
        m1 = czl(mu['total']['central'])[:3]
        sdev = max(abs(m1[k] - trn[k]) for k in range(3)) / abs(m1[0])
        G.le(f'reviewer:{ev}:direct mu^2=1 integration vs (mu^2)^eps transport', sdev, 1e-12)
        e['scale_transport'] = sdev
        # producer archived controls
        pr = S.j(f'producer/out/prod_{ev}.json')
        neg = pr['negative_controls']
        G.ge(f'producer:{ev}:wrong sheet shifts eps0 central and D', min(neg['wrong_sheet_plus_i0_rel_shift_central_eps0'], neg['wrong_sheet_plus_i0_rel_shift_D_eps0']), 0.5)
        G.le(f'producer:{ev}:dropping the (-2eps)-dim rational part leaves eps0 unchanged', neg['drop_eps_dim_rational_central_rel_shift_eps0..2'][0] + neg['drop_eps_dim_rational_D_rel_shift_eps0..1'][0], 0.0)
        G.ge(f'producer:{ev}:dropping the rational part moves eps1', min(neg['drop_eps_dim_rational_central_rel_shift_eps0..2'][1], neg['drop_eps_dim_rational_D_rel_shift_eps0..1'][1]), 1e-2)
        G.ge(f'producer:{ev}:dropping the numerator mass derivative moves D', neg['drop_numerator_mass_derivative_D_rel_shift_eps0'], 0.05)
        fmax = max(max(v['central_eps0..2_rel_sum'], v['D_eps0..1_rel_sum']) for v in pr['furry'].values())
        fneg = min(v['negative_control_rel_difference'] for v in pr['furry'].values())
        G.le(f'producer:{ev}:Furry colour-stripped pairs cancel', fmax, 3e-8)
        G.ge(f'producer:{ev}:Furry difference control', fneg, 1.9)
        G.le(f'producer:{ev}:direct mu^2=1 vs transport', pr['scale_mu2_1']['max_rel_diff_eps0..2'], 1e-12)
        G.le(f'producer:{ev}:state checks (momentum, Dirac, transversality)', max(pr['state_checks'].values()), 1e-9)
        e['producer'] = {'negative_controls': neg, 'furry_max_pair_sum': fmax, 'scale': pr['scale_mu2_1']['max_rel_diff_eps0..2'],
                         'state_checks': pr['state_checks']}
        rep[ev] = e
    # release-added controls for the producer formulation (committed run record)
    rc = S.j(RUN_RECORDS['release_controls'])
    for ev in EVENTS:
        r = rc['events'][ev]
        cs = r['causal_sheet_production_grid']
        G.eq(f'release:{ev}:producer contour Im Delta <= 0 at every 8x32 node', cs['nodes_with_ImDelta_over_max|A|_gt_1e-14'], 0)
        G.le(f'release:{ev}:producer contour max Im Delta / max|A|', cs['max_ImDelta_over_max|A|'], 1e-14)
        w = r['wrong_sheet_minus_conj_physical_over_|X|_eps0..2']
        G.le(f'release:{ev}:producer wrong sheet = conj(physical), central and D eps0..2', max(w['central'] + w['D']), 1e-11)
        gsh = r['gauge_shift']
        G.le(f'release:{ev}:producer gauge shift leaves Born unchanged', max(gsh['born_amplitude_max_abs_change_over_max|B|'], gsh['born_sum_rel_change']), 1e-12)
        G.ge(f'release:{ev}:producer standalone class changes under gauge shift', min(gsh['class_central_rel_change_eps0..2'] + gsh['class_D_rel_change_eps0..2']), 0.1)
    rep['release_added_producer_controls'] = {ev: rc['events'][ev] for ev in EVENTS}
    rep['release_added_producer_controls_rule'] = {'cheap': rc['rule_cheap'], 'causal_grid': rc['grid_causal']}
    return rep


# ------------------------------------------------------------------------------- per graph and per helicity
def graphs_and_helicities(S, G):
    rep = {'scope': 'method-versus-method only: native exports class totals, and the map of the six cyclic orders '
                    '(cabH, caHb, cbaH, cbHa, cHab, cHba) to D104..D121 is not established'}
    lim = {'archived_500gev': (5e-9, 1e-6, 2e-6), 'authors_1tev': (1e-12, 5e-12, 1e-10)}
    for ev in EVENTS:
        best = reviewer_file(S, REFERENCE_RULE['reviewer'][ev]['file'])
        m = native_values(S, ev)['nat']['top_mass']
        pr = S.j(f'producer/out/prod_{ev}.json')
        pg = pr['graphs_8x24_lam1.5']
        C0, D0 = abs(cz(best['total']['central'][0])), abs(cz(best['total']['D_analytic'][0]))
        wc = wd = 0.0
        per = {}
        for g in sorted(best['graphs']):
            c = czl(best['graphs'][g]['central'])[:3]
            d = [x * m for x in czl(best['graphs'][g]['dM'])[:3]]
            a, b = max(abs(c[k] - cz(pg[g]['central'][k])) for k in range(3)) / C0, max(abs(d[k] - cz(pg[g]['D'][k])) for k in range(3)) / D0
            per[g] = {'central_diff_over_class_eps0': a, 'D_diff_over_classD_eps0': b}
            wc, wd = max(wc, a), max(wd, b)
        G.le(f'{ev}:per cyclic order central, reviewer vs producer (no native counterpart)', wc, lim[ev][0])
        G.le(f'{ev}:per cyclic order D, reviewer vs producer (no native counterpart)', wd, lim[ev][1])
        hel = reviewer_file(S, S.j('reviewer/out/PREDICTIONS_SHA256.json')['roles'][ev]['hel'])
        ph = pr['per_helicity_8x24_lam1.5']
        prod = {}
        for i, lab in enumerate(ph['labels_g1_g2_t_tbar']):
            key = (lab[0], lab[1])
            prod[key] = [prod.get(key, [0j] * 3)[k] + cz(ph['central'][i][k]) for k in range(3)]
        wh = 0.0
        for ic, key in enumerate([(-1, -1), (-1, 1), (1, -1), (1, 1)]):
            mine = [sum(cz(v['per_pol_central'][ic][k]) for v in hel['graphs'].values()) for k in range(3)]
            wh = max(wh, max(abs(mine[k] - prod[key][k]) for k in range(3)) / C0)
        G.le(f'{ev}:per gluon helicity central (summed over top spins), reviewer vs producer', wh, lim[ev][2])
        rep[ev] = {'per_cyclic_order': per, 'per_gluon_helicity_max_diff_over_class_eps0': wh,
                   'producer_rule': '8x24 lam1.5', 'reviewer_rule': {'graphs': best['config'], 'helicity': hel['config']}}
    return rep


# ----------------------------------------------------------------------------------------- MadLoop anchor
def madloop_anchor(S, G):
    sys.path.insert(0, str(ROOT / 'benchmarks/renormalization/gg-heavy-mass-insertion'))
    import independent_currents as IC  # stdlib public module (pinned digest)
    rows = {r['point']: r for r in csv.DictReader(io.StringIO(S.ext['benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv'].decode()))
            if r['helicity'] == 'sum'}
    rep = {'scope': 'external MadLoop closed-H finite part minus the independently computed non-box classes constrains '
                    'only the eps^0 central box class; it says nothing about D, eps^1 or eps^2'}
    for ev in EVENTS:
        N = native_values(S, ev)
        pred = IC.calculate(N['nat']['momenta'], N['nat']['top_mass'])[0]
        row = rows[CROSS_EVENT[ev]]
        closed = complex(float(row['finite_closed_higgs_re']), float(row['finite_closed_higgs_im']))
        mlbox = (closed - sum(pred[k][1] for k in IC.CLASSES if k != 'open_H')) / N['b2']
        P, R = producer_values(S, ev), reviewer_values(S, ev)
        dp, dr = abs(P['C'][0] - mlbox) / abs(mlbox), abs(R['C'][0] - mlbox) / abs(mlbox)
        G.le(f'{ev}:MadLoop eps0 central anchor vs producer', dp, 1e-9)
        G.le(f'{ev}:MadLoop eps0 central anchor vs reviewer', dr, 1e-9)
        rep[ev] = {'madloop_box_eps0': mlbox, 'producer_rel': dp, 'reviewer_rel': dr}
    return rep


# ------------------------------------------------------------------------------------------- propagation
def uv_finite(D, Lg):
    """Finite and simple-pole coefficients of l*delta^1*D_h in the README two-loop normalisation."""
    return LO * (-4 * (D[1] + 2 * Lg * D[0]) - (16 / 3) * D[0]), LO * (-4 * D[0])


def propagation(S, G):
    rep = {'uv_addition': {}, 'mixed_cross': {}}
    golden = S.j('benchmarks/renormalization/gg-heavy-mass-insertion/golden.json')
    ver = S.j('benchmarks/renormalization/gg-heavy-mass-insertion/verification.json')
    cross = S.j('mixed_light_heavy_double_virtual/fixtures/gg-positive-cross.json')
    for ev in EVENTS:
        N = native_values(S, ev)
        nat = N['nat']
        m2 = nat['top_mass'] ** 2
        allD = [cz(x) / N['b2'] for x in nat['projections']['all:total']['2<B|.>_hv']][2:4]
        P, R = producer_values(S, ev), reviewer_values(S, ev)
        e = {}
        for lab, gkey, vkey, mu2 in (('mu=m_t', 'mu=mt', 'mu=mt', m2), ('mu^2=1GeV^2', 'mu2=1GeV2', 'mu2=1GeV2', 1.0)):
            Lg = math.log(mu2 / m2)
            fin_all, pole_all = uv_finite(allD, Lg)
            gold = czl(golden[f'{ev}:{gkey}']['delta1_D_M1h_scaled'])
            G.le(f'{ev}:{lab}:normalisation reproduces released l*delta1*D_h (eps^-1, eps^0)', max(abs(fin_all - gold[4]), abs(pole_all - gold[3])) / abs(gold[4]), 1e-9)
            modelled = ver['reviewed_ledger'][ev]['scales'][vkey]['modelled_finite_abs_error']
            fbox, _ = uv_finite(N['D'], Lg)
            row = {'released_l_delta1_Dh_eps0': gold[4], 'modelled_finite_abs_error': modelled,
                   'native_box_share_of_finite': fbox, 'box_sign_flip_would_move_finite_by': 2 * abs(fbox)}
            for meth, X in (('producer', P), ('reviewer', R)):
                f, p = uv_finite([X['D'][k] - N['D'][k] for k in range(2)], Lg)
                rad = LO * (4 * (X['rD'][1] + 2 * abs(Lg) * X['rD'][0]) + (16 / 3) * X['rD'][0])
                row[meth] = {'finite_shift_vs_native': f, 'pole_shift_vs_native': p, 'finite_radius': rad,
                             'shift_over_modelled_error': abs(f) / modelled, 'radius_over_modelled_error': rad / modelled}
                G.le(f'{ev}:{lab}:{meth}:finite UV shift / released modelled error', abs(f) / modelled, 1e-2)
                G.le(f'{ev}:{lab}:{meth}:independent finite radius / released modelled error', rad / modelled, 0.5)
            G.ge(f'{ev}:{lab}:a box sign error would exceed the modelled error by >1e4', 2 * abs(fbox) / modelled, 1e4)
            e[lab] = row
        rep['uv_addition'][ev] = e
        # mixed n_l n_h cross at the release scale
        ce = [x for x in cross['events'] if x['event'] == CROSS_EVENT[ev]][0]
        d = S.j(LIGHT[ev])
        ch = d['channels']['gg']
        mu2L = d['kinematics']['mu_squared']
        G.le(f'{ev}:light packet scale equals released cross scale', abs(mu2L - ce['mu_squared_GeV2']) / mu2L, 1e-15)
        ell = math.log(mu2L / nat['mu_squared'])
        tr = lambda Sr: [sum(Sr[j] * ell ** (k - j) / math.factorial(k - j) for j in range(k + 1)) for k in range(len(Sr))]
        natC = [cz(x) for x in nat['projections']['box:central']['2<B|.>_hv']][2:5]
        allC = [cz(x) for x in nat['projections']['all:central']['2<B|.>_hv']][2:5]
        V2b, V2a = tr(natC)[2], tr(allC)[2]
        G.le(f'{ev}:native V2 (all classes) at the release scale equals released native_Born_heavy_eps2', abs(V2a - cz(ce['native_Born_heavy_eps2'])) / abs(V2a), 1e-12)
        ratios = {}
        for lab, mu2 in (('mu=m_t', nat['top_mass'] ** 2), ('mu^2=1GeV^2', 1.0)):
            el = math.log(mu2 / nat['mu_squared'])
            t2 = lambda Sr: sum(Sr[j] * el ** (2 - j) / math.factorial(2 - j) for j in range(3))
            ratios[lab] = abs(t2(natC)) / abs(t2(allC))
        out = {'release_scale_mu2': mu2L, '|V2_box|/|V2|': ratios, 'V2_box_native': V2b, 'V2_all_native': V2a}
        c_shift = {}
        for meth, X, bs in (('producer', P, P['born_sum']), ('reviewer', R, R['born_sum'])):
            V2m = 2 * bs * tr(X['C'])[2]
            c_shift[meth] = {'V2_box': V2m, 'V2_box_rel_vs_native': abs(V2m - V2b) / abs(V2b), 'c_times_dV2': C_LIGHT * (V2m - V2b),
                             'over_released_UV_radius': C_LIGHT * abs(V2m - V2b) / ce['conditional_absolute_sum']['renormalized']}
            G.le(f'{ev}:{meth}:V2_box vs native at release scale', abs(V2m - V2b) / abs(V2b), 1e-10)
            G.le(f'{ev}:{meth}:c|dV2_box| / released UV-cross radius', c_shift[meth]['over_released_UV_radius'], 1e-3)
        out['V2_box_independent'] = c_shift
        # X_bare[1] box share 2<L|H_box>[1] with L = W J_c (light-factor assumption)
        pw = ch['light']['epsilon_powers']
        ip = lambda a, b: sum(a[i].conjugate() * GRAM[i][j] * b[j] for i in range(3) for j in range(3))
        BL = {p: 0j for p in pw}
        LL = {(0, 0): 0j, (0, 1): 0j, (1, 1): 0j}
        for h in ch['helicities']:
            bv = [cz(x) for x in h['born']]
            lv = {p: [cz(x) for x in h['light_bare'][i]] for i, p in enumerate(pw)}
            for p in pw:
                BL[p] += ip(bv, lv[p])
            for (a, b) in LL:
                LL[(a, b)] += ip(lv[a], lv[b])
        shares = {}
        for meth in ('producer', 'reviewer'):
            if meth == 'producer':
                jc = S.j(f'producer/out/jc_{ev}.json')
                BJ, JJ, Hj = cz(jc['<B|J_c>'][0]), jc['<J_c|J_c>'], czl(jc['<J_c|box>_central_raw'])
                cfg = jc['config']
            else:
                jc = reviewer_file(S, S.j('reviewer/out/PREDICTIONS_SHA256.json')['roles'][ev]['jc'])
                BJ, JJ, Hj = cz(jc['<B|J_c>']), jc['<J_c|J_c>'], czl(jc['total']['central'])
                cfg = jc['config']
            W = {p: BL[p] / BJ for p in pw}
            Ht = tr(Hj)
            X1 = 2 * sum(W[p].conjugate() * Ht[1 - p] for p in pw if 0 <= 1 - p < len(Ht))
            X1_no3 = 2 * sum(W[p].conjugate() * Ht[1 - p] for p in pw if 0 <= 1 - p < 3)
            struct = max(abs(LL[(a, b)] / (W[a].conjugate() * W[b] * JJ) - 1) for (a, b) in LL)
            G.le(f'{ev}:{meth}:light factor L = W J_c (<L_a|L_b> = conj(W_a) W_b <J|J>, a,b in 0,1)', struct, 1e-12)
            shares[meth] = {'X_bare1_box_share': X1, 'rule': cfg, 'eps3_term_contribution': abs(X1 - X1_no3),
                            'W_minus2_abs': abs(W.get(-2, 0)), 'W_minus1_abs': abs(W.get(-1, 0)), 'structure_check': struct}
            G.le(f'{ev}:{meth}:eps^3 box coefficient does not enter X_bare[1] (W_-2=0, W_-1~0)', abs(X1 - X1_no3) / abs(X1), 1e-100)
        xd = abs(shares['producer']['X_bare1_box_share'] - shares['reviewer']['X_bare1_box_share']) / abs(shares['reviewer']['X_bare1_box_share'])
        G.le(f'{ev}:X_bare[1] box share, producer vs reviewer (both independent; no native per-class J_c export)', xd, 1e-7 if ev == 'archived_500gev' else 1e-10)
        out['X_bare1_box_share'] = shares
        out['X_bare1_box_share_producer_vs_reviewer_rel'] = xd
        xa = abs(shares['producer']['X_bare1_box_share'] - shares['reviewer']['X_bare1_box_share'])
        out['X_bare1_box_share_producer_vs_reviewer_abs_GeV^-2'] = xa
        out['X_bare1_box_share_abs_diff_over_released_bare_radius'] = xa / ce['conditional_absolute_sum']['bare_and_hard']
        out['X_bare1_box_share_over_released_|X_bare[1]|'] = abs(shares['producer']['X_bare1_box_share']) / abs(cz(ce['oriented_cross_eps1']['bare']))
        out['note'] = ('X_bare[1] = 2<L0|H1> + 2<L1|H0> uses the native heavy amplitudes; the box share is not exported natively. '
                       'Its two independent evaluations agree only to the coarser J_c rule, so this share tests the released '
                       'X_bare[1] at the quoted radius only where the abs difference is below it. X_UV[1] - X_bare[1] = c V2, '
                       'and the V2 box share is tested directly against native.')
        out['released_X_eps1'] = ce['oriented_cross_eps1']
        out['released_radius'] = ce['conditional_absolute_sum']
        rep['mixed_cross'][ev] = out
    # README statement 1.415 (500 GeV, mu=m_t) / 0.402 (500 GeV, mu^2=1) / 0.694 (1 TeV, mu=m_t)
    r5, r1 = rep['mixed_cross']['archived_500gev']['|V2_box|/|V2|'], rep['mixed_cross']['authors_1tev']['|V2_box|/|V2|']
    G.eq('README ratio 1.415 (500 GeV, mu=m_t)', f"{r5['mu=m_t']:.3f}", '1.415')
    G.eq('README ratio 0.402 (500 GeV, mu^2=1 GeV^2)', f"{r5['mu^2=1GeV^2']:.3f}", '0.402')
    G.eq('README ratio 0.694 (1 TeV, mu=m_t)', f"{r1['mu=m_t']:.3f}", '0.694')
    # released values and radii are unchanged by this check (pinned blob already; restate the numbers)
    released = {CROSS_EVENT[e]: {'X': x['oriented_cross_eps1'], 'radius': x['conditional_absolute_sum']} for e in EVENTS for x in cross['events'] if x['event'] == CROSS_EVENT[e]}
    rep['released_values_unchanged'] = released
    return rep


# --------------------------------------------------------------------------------------- run records
def run_records(S, G):
    rep = {}
    pr = S.j(RUN_RECORDS['practical'])
    for name, row in pr['bitwise'].items():
        G.eq(f'practical replay bitwise: {name}', row['identical'], True)
    rep['practical'] = {'bitwise': {k: v['identical'] for k, v in pr['bitwise'].items()}, 'fresh': pr.get('fresh_checks', {})}
    for name, row in pr.get('fresh_checks', {}).items():
        G.le(f'practical replay fresh: {name}', row['value'], row['limit'])
    opt = S.j(RUN_RECORDS['optional_fdx'])
    rep['optional_fdx'] = {k: v for k, v in opt.items() if k != 'replay'}
    if opt.get('status') == 'complete':
        G.eq('optional fd_extra 500 GeV replay reproduces the frozen stencil bitwise', fdx_compare(opt['replay'], S.j('producer/out/fdx_archived_500gev.json')), True)
    return rep


def fdx_compare(fresh, frozen):
    keys = ('event', 'config', 'analytic_D', 'central', 'fd', 'richardson', 'analytic_minus_richardson_over_max|D|_eps0..2', 'step_change_over_max|D|_eps0..2')
    return all(fresh.get(k) == frozen.get(k) for k in keys)


# ------------------------------------------------------------------------------------------- assemble
def build(S):
    G = Gates()
    res = {'schema': 'pp_tth.gg_heavy_six_boxes_check/1',
           'observable': 'Class sums over the six closed-top Higgs-on-loop boxes (D104,D105,D112,D113,D120,D121): '
                         'R = sum_{hel,col} conj(B) M_box / sum |B|^2 = 2<B|M_box>/2<B|B> including one l = 1/(16 pi^2), '
                         'and D = m dR/dM at M = m (every internal top propagator) at fixed external momenta, spins, '
                         'lab-transverse polarisations, unit Yukawa (vertex -i), unit g_s and mu; eps^0..eps^2 at the event scale',
           'conventions': {'measure': 'i l e^{eps gE} mu^{2eps} int d^Dk/(i pi^{D/2}), D = 4 - 2 eps', 'scheme': 'HV, Tr 1 = 4, four-dimensional external states',
                           'polarisations': 'lab-transverse (e^0 = 0) gluon states; the class alone is gauge dependent',
                           'units': 'R and D dimensionless (ratio to the Born); finite UV rows in the README two-loop normalisation; V2 and X in GeV^-2',
                           'events': {'archived_500gev': 'm_t = 173.3 GeV, mu^2 = 30032.89 GeV^2', 'authors_1tev': 'm_t = 175 GeV, mu^2 = 30625 GeV^2'}},
           'reference_rule': REFERENCE_RULE}
    res['lineage'] = lineage(S, G)
    res['class_sums'] = class_comparison(S, G)
    res['derivative_checks'] = derivative_checks(S, G)
    res['controls'] = controls(S, G)
    res['per_graph_per_helicity'] = graphs_and_helicities(S, G)
    res['madloop_eps0_anchor'] = madloop_anchor(S, G)
    res['propagation'] = propagation(S, G)
    res['run_records'] = run_records(S, G)
    res['gates'] = {'count': len(G.rows), 'failed': G.failures(), 'rows': G.rows}
    return r3(res), G


def dump(res):
    return (json.dumps(res, indent=1, sort_keys=True) + '\n').encode()


def provenance():
    files = {rel: sha((HERE / rel).read_bytes()) for rel in package_files() if rel != 'provenance.json'}
    return {'schema': 'pp_tth.gg_heavy_six_boxes_check.provenance/1', 'package_sha256': files,
            'external_inputs': {k: {'sha256': h, 'last_commit': c} for k, (h, c) in EXTERNAL.items()},
            'producer_freeze_sha256': FREEZE_SHA256, 'producer_checkpoint_sha256': CHECKPOINT_SHA256,
            'review_milestone_sha256': REVIEW_SHA256, 'reviewer_predictions_sha256': PREDICTIONS_SHA256}


# ------------------------------------------------------------------------------------------- mutations
def set_path(obj, path, fn):
    for p in path[:-1]:
        obj = obj[p]
    obj[path[-1]] = fn(obj[path[-1]])


def mut_json(rel, path, fn):
    def apply(S):
        S.j(rel)
        set_path(S._j[rel], path, fn)
    return apply


def scale_c(f):
    return lambda v: [v[0] * f, v[1] * f]


MUTATIONS = {
    'producer 500 GeV central eps1 imaginary part x(1+1e-6)': mut_json('producer/out/prod_archived_500gev.json', ['configs', '8x32_lam1.0', 'box_central', 1], lambda v: [v[0], v[1] * (1 + 1e-6)]),
    'producer 1 TeV D eps2 complex-conjugated': mut_json('producer/out/prod_authors_1tev.json', ['configs', '8x32_lam1.0', 'box_D', 2], lambda v: [v[0], -v[1]]),
    'reviewer 500 GeV D eps0 sign flipped': mut_json('reviewer/out/archived_500gev_best.json', ['total', 'D_analytic', 0], scale_c(-1)),
    'reviewer 1 TeV central eps2 x(1+1e-9)': mut_json('reviewer/out/authors_1tev_best.json', ['total', 'central', 2], scale_c(1 + 1e-9)),
    'reviewer loop factor l dropped (x 16 pi^2)': mut_json('reviewer/out/authors_1tev_best.json', ['total', 'central', 0], scale_c(LO)),
    'native box:total eps1 at 500 GeV x(1+1e-7) (native input is consumed)': mut_json('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json', ['native', 'archived_500gev', 'projections', 'box:total', '2<B|.>_hv', 3], scale_c(1 + 1e-7)),
    'native Born normalisation <B|B> used for 2<B|B>': mut_json('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json', ['native', 'authors_1tev', 'born_spin_colour_sum'], lambda v: v / 2),
    'events swapped in producer reference': None,
    'producer 500 GeV small-step Richardson altered (stored vs recomputed)': mut_json('producer/out/fdx_archived_500gev.json', ['richardson', 1], scale_c(1 + 1e-9)),
    'producer 500 GeV small-step f(h) altered (Richardson consumed)': mut_json('producer/out/fdx_archived_500gev.json', ['fd', 'h=0.00025', 2], scale_c(1 + 1e-7)),
    'reviewer displaced-mass run M+1.25e-4 central eps2 x(1+1e-9)': mut_json('reviewer/out/archived_500gev_fd832_M+0.000125.json', ['total', 'central', 2], scale_c(1 + 1e-9)),
    'reviewer wrong-sheet run replaced by physical-sheet run': None,
    'reviewer (D-4) control eps0 altered': mut_json('reviewer/out/authors_1tev_c416_dropE2.json', ['total', 'central', 0], scale_c(1 + 1e-12)),
    'reviewer gauge-shift run equal to base (no gauge dependence)': None,
    'reviewer per-graph values of cabH and cHba swapped (class sum unchanged)': None,
    'light packet bare eps1 amplitude perturbed (shared input of both methods)': None,
    'MadLoop closed-H finite perturbed 1e-8': None,
    'released modelled UV error shrunk x1e-6': mut_json('benchmarks/renormalization/gg-heavy-mass-insertion/verification.json', ['reviewed_ledger', 'archived_500gev', 'scales', 'mu=mt', 'modelled_finite_abs_error'], lambda v: v * 1e-6),
    'released native V2 altered in gg-positive-cross.json': mut_json('mixed_light_heavy_double_virtual/fixtures/gg-positive-cross.json', ['events', 0, 'native_Born_heavy_eps2'], scale_c(1 + 1e-9)),
    'release control: one producer contour node with Im Delta > 0': mut_json('runs/release-controls.json', ['events', 'archived_500gev', 'causal_sheet_production_grid', 'nodes_with_ImDelta_over_max|A|_gt_1e-14'], lambda v: 1),
    'practical replay record: one bitwise comparison failed': None,
    'optional fd_extra replay: analytic D eps1 altered 1e-12': mut_json('runs/optional-fdx-500gev.json', ['replay', 'analytic_D', 1], scale_c(1 + 1e-12)),
    'byte tamper in frozen producer/src/boxes.py': None,
    'byte tamper in pinned reviewer output': None,
    'byte tamper in public inputs.json': None,
}


def _swap_events(S):
    a, b = S.j('producer/out/prod_archived_500gev.json'), S.j('producer/out/prod_authors_1tev.json')
    a['configs']['8x32_lam1.0'], b['configs']['8x32_lam1.0'] = b['configs']['8x32_lam1.0'], a['configs']['8x32_lam1.0']


def _wrong_sheet_is_base(S):
    S.j('reviewer/out/archived_500gev_c416_wrongsheet.json')
    S._j['reviewer/out/archived_500gev_c416_wrongsheet.json'] = copy.deepcopy(S.j('reviewer/out/archived_500gev_c416_base.json'))


def _gauge_is_base(S):
    S.j('reviewer/out/authors_1tev_c416_gaugeshift.json')
    S._j['reviewer/out/authors_1tev_c416_gaugeshift.json'] = copy.deepcopy(S.j('reviewer/out/authors_1tev_c416_base.json'))


def _swap_graphs(S):
    g = S.j('reviewer/out/archived_500gev_best.json')['graphs']
    g['cabH'], g['cHba'] = g['cHba'], g['cabH']


def _madloop(S):
    rel = 'benchmarks/oracle/two_loop_gg/closed_higgs_colours.csv'
    lines = S.ext[rel].decode().splitlines(keepends=True)
    head = lines[0].split(',')
    i = head.index('finite_closed_higgs_re')
    for n, ln in enumerate(lines):
        c = ln.split(',')
        if c[0] == 'authors' and c[1] == 'sum':
            c[i] = repr(float(c[i]) * (1 + 1e-8))
            lines[n] = ','.join(c)
    S.ext[rel] = ''.join(lines).encode()
    S.skip_hash = True


def _light(S):
    d = S.j('one_loop_squared/fixtures/squared_amplitudes_1tev.json')['channels']['gg']
    i = d['light']['epsilon_powers'].index(1)
    h = max(d['helicities'], key=lambda x: abs(cz(x['light_bare'][i][0])))
    h['light_bare'][i][0] = [h['light_bare'][i][0][0] * 1.01, h['light_bare'][i][0][1]]


def _practical(S):
    pr = S.j(RUN_RECORDS['practical'])
    k = sorted(pr['bitwise'])[0]
    pr['bitwise'][k]['identical'] = False


def _tamper(rel, ext=False):
    def apply(S):
        store = S.ext if ext else S.pkg
        b = bytearray(store[rel])
        i = b.index(b'0.')
        b[i + 2] = ord('1') if b[i + 2] != ord('1') else ord('2')
        store[rel] = bytes(b)
        S._j.pop(rel, None)
    return apply


MUTATIONS.update({
    'events swapped in producer reference': _swap_events,
    'reviewer wrong-sheet run replaced by physical-sheet run': _wrong_sheet_is_base,
    'reviewer gauge-shift run equal to base (no gauge dependence)': _gauge_is_base,
    'reviewer per-graph values of cabH and cHba swapped (class sum unchanged)': _swap_graphs,
    'MadLoop closed-H finite perturbed 1e-8': _madloop,
    'practical replay record: one bitwise comparison failed': _practical,
    'light packet bare eps1 amplitude perturbed (shared input of both methods)': _light,
    'byte tamper in frozen producer/src/boxes.py': _tamper('producer/src/boxes.py'),
    'byte tamper in pinned reviewer output': _tamper('reviewer/out/authors_1tev_c416_furry.json'),
    'byte tamper in public inputs.json': _tamper('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json', ext=True),
})
PHYSICS_ONLY = {k for k in MUTATIONS if not k.startswith('byte tamper')}


def run_mutations():
    out = {}
    for name, fn in MUTATIONS.items():
        S = State()
        fn(S)
        if name in PHYSICS_ONLY:
            S.skip_hash = True  # show that the physics gates, not only the digests, reject the corruption
        try:
            _, G = build(S)
            fails = G.failures()
        except Fail as e:
            fails = [f'structural: {e}']
        except (KeyError, ValueError, ZeroDivisionError) as e:
            fails = [f'exception: {type(e).__name__}: {e}']
        out[name] = fails
    # reference-rule demonstration: an extra '12x32_lam1.0' configuration with different numbers is ignored
    S = State()
    S.j('producer/out/prod_archived_500gev.json')['configs']['12x32_lam1.0'] = {
        'box_central': [[9.0, 9.0]] * 4, 'box_D': [[9.0, 9.0]] * 4}
    S.skip_hash = True
    _, G = build(S)
    out['__control__ extra 12x32_lam1.0 configuration present (must be IGNORED, all gates pass)'] = G.failures()
    return out


# ------------------------------------------------------------------------------------- fresh comparisons
def fresh_replay(d):
    """Compare a replay.sh output directory with the bundled outputs (bitwise where the code is the same)."""
    d = Path(d)
    rows = {}

    def same(a, b, keys):
        return all(a.get(k) == b.get(k) for k in keys)

    for ev in EVENTS:
        for n in ('32_l0.5',):
            f = d / f'producer_scan_{ev}_n{n}.json'
            ref = json.loads((HERE / f'producer/out/scan_{ev}_n{n}.json').read_bytes())
            rows[f'producer scan1.py {ev} n{n}'] = same(json.loads(f.read_bytes()), ref, ('graphs', 'box_central', 'box_D', 'box_central_on_Bs', 'sum_absB2'))
        for tag in ('base', 'dropE2', 'dropdnum', 'wrongsheet', 'mu1', 'furry', 'hel', 'gaugeshift'):
            f = d / f'{ev}_c416_{tag}.json'
            ref = json.loads((HERE / f'reviewer/out/{ev}_c416_{tag}.json').read_bytes())
            rows[f'reviewer run.py {ev} c416_{tag}'] = same(json.loads(f.read_bytes()), ref, ('total', 'graphs', 'max_sheet_signed_ImF', 'target_norm', 'born_norm'))
    st = json.loads((d / 'reviewer_selftest.json').read_bytes())
    rows['reviewer selftest.py'] = st == json.loads((HERE / 'reviewer/out/selftest.json').read_bytes())
    rows['producer extract_events.py fixture'] = (d / 'fixture_events.json').read_bytes() == (HERE / 'producer/fixture_events.json').read_bytes()
    rc = d / 'release-controls.json'
    rows['release_controls.py'] = rc.read_bytes() == (HERE / RUN_RECORDS['release_controls']).read_bytes()
    fx = json.loads((d / 'fdx_cheap_archived_500gev.json').read_bytes())
    fresh = {'producer fd_extra.py 500 GeV 4x16 lam1 h=2.5e-4,5e-4: max |analytic D - Richardson|/max|D| (rule-limited)':
             {'value': max(fx['analytic_minus_richardson_over_max|D|_eps0..2']), 'limit': CHEAP_FD_LIMIT}}
    return rows, fresh


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--write', action='store_true')
    ap.add_argument('--mutations', action='store_true')
    ap.add_argument('--fresh-replay')
    ap.add_argument('--fresh-fdx')
    ap.add_argument('--record', help='with --fresh-replay: write the deterministic replay record to this file')
    a = ap.parse_args()
    if a.fresh_replay:
        rows, fresh = fresh_replay(a.fresh_replay)
        for k, v in rows.items():
            print(('identical ' if v else 'DIFFERS   ') + k)
        for k, v in fresh.items():
            print(f"fresh     {k}: {v['value']:.3e} (limit {v['limit']:.0e})")
        ok = all(rows.values()) and all(v['value'] <= v['limit'] for v in fresh.values())
        if a.record:
            rec = {'schema': 'pp_tth.gg_heavy_six_boxes_check.practical_replay/1',
                   'bitwise': {k: {'identical': v} for k, v in rows.items()}, 'fresh_checks': fresh}
            Path(a.record).write_text(json.dumps(r3(rec), indent=1, sort_keys=True) + '\n')
        print('fresh replay', 'PASS' if ok else 'FAIL')
        return 0 if ok else 1
    if a.fresh_fdx:
        ok = fdx_compare(json.loads(Path(a.fresh_fdx).read_bytes()), json.loads((HERE / 'producer/out/fdx_archived_500gev.json').read_bytes()))
        print('fresh fd_extra 500 GeV replay', 'bitwise identical to the frozen stencil' if ok else 'DIFFERS')
        return 0 if ok else 1
    if a.mutations:
        out = run_mutations()
        bad = []
        for name, fails in out.items():
            if name.startswith('__control__'):
                ok = not fails
            else:
                ok = bool(fails)
            if not ok:
                bad.append(name)
            print(('REJECTED ' if fails else 'accepted ') + name + (f'  [{len(fails)} gates, e.g. {fails[0]}]' if fails else ''))
        print('mutations', 'PASS' if not bad else 'FAIL ' + str(bad))
        return 1 if bad else 0
    S = State()
    res, G = build(S)
    blob = dump(res)
    if a.write:
        (HERE / 'results.json').write_bytes(blob)
        (HERE / 'provenance.json').write_text(json.dumps(provenance(), indent=1, sort_keys=True) + '\n')
        print('wrote results.json and provenance.json')
    fails = G.failures()
    prov = json.loads((HERE / 'provenance.json').read_text())
    now = provenance()
    pbad = [k for k in sorted(set(prov['package_sha256']) | set(now['package_sha256'])) if prov['package_sha256'].get(k) != now['package_sha256'].get(k)]
    same = blob == (HERE / 'results.json').read_bytes()
    print(f'{len(G.rows)} gates, {len(fails)} failed' + (': ' + '; '.join(fails[:5]) if fails else ''))
    print('results.json', 'reproduced byte for byte' if same else 'DIFFERS')
    print('provenance.json', 'PASS' if not pbad else 'DIFFERS ' + str(pbad[:5]))
    return 0 if (not fails and same and not pbad) else 1


if __name__ == '__main__':
    raise SystemExit(main())
