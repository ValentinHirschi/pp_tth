#!/usr/bin/env python3
"""Verify this package from its fixtures alone (Python standard library, no solver, no licence, no cache).

    python3 -B verify.py                    # run every check; exit status 1 on any failure
    python3 -B verify.py --write-manifest   # release step: record SHA-256 of every file and input

Steps: (1) hash-lock every package file and every public input; (2) regenerate
all tables with export.build() and compare them byte for byte with the shipped
files; (3) run the named checks; (4) run the negative controls, which mutate an
input inside the same build path and must make named checks fail; (5) check the
recorded amplitude-level controls of the public adapter; (6) scan every package
file for private strings.
"""
import hashlib, json, re, sys, time
from pathlib import Path

import export

PKG, ROOT = export.PKG, export.ROOT
MANIFEST = PKG / 'manifest.json'
TOOL_INPUTS = ['benchmarks/oracle/reproduce_bank.py', 'benchmarks/oracle/elementary_bank.py',
               'benchmarks/oracle/authors_madloop.csv', 'examples/full_oneloop.rs',
               'examples/support/ordered_scalar_bank.rs', 'examples/full_virtual.rs']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def package_files():
    return sorted(p.relative_to(PKG).as_posix() for p in PKG.rglob('*')
                  if p.is_file() and p.name != 'manifest.json' and '__pycache__' not in p.parts)


def write_manifest():
    m = {'schema': 'pp-tth/qqbar-native-amf-8192/manifest/1',
         'files': {f: sha(PKG / f) for f in package_files()},
         'public_inputs': {rel: sha(ROOT / rel) for rel in export.PUBLIC.values()},
         'tool_inputs': {rel: sha(ROOT / rel) for rel in TOOL_INPUTS}}
    MANIFEST.write_text(json.dumps(m, indent=1) + '\n')
    print(f"manifest: {len(m['files'])} package files, {len(m['public_inputs'])} public inputs, {len(m['tool_inputs'])} tool inputs")


class Checks:
    def __init__(self):
        self.results = []

    def __call__(self, name, ok, detail=''):
        self.results.append((name, bool(ok), detail))

    def failed(self):
        return [n for n, ok, _ in self.results if not ok]


def run_checks(d):
    c = Checks()
    sb, st, s = d['sb'], d['cmp_stats'], d['summary']
    # --- bank identity and portable export
    c('bank: AMFLOW-BOUNDARIES v9, one identity, one physical boundary, no endpoints',
      sb['envelope']['version'] == 9 and sb['boundaries'] == 1 and sb['endpoints'] == 0, sb['envelope']['version'])
    c('bank: +i0 prescription and raw measure normalization symbol', sb['plus_i0'] and sb['schema'] == 'ttH-physical-bank-v1')
    c('bank: Laurent window eps^-2..eps^1 at 415 bits, 12 verified digits',
      sb['range'] == (-2, 1) and sb['bits'] == [415] and sb['accuracy']['verified_digits'] == 12)
    c('bank: complete 33 x 4 cells', len(sb['coeff']) == 132 and not st['missing'], f"{len(sb['coeff'])} cells")
    c('keys: bank ordered keys equal public master-bank-keys.json["qqbar"]', sb['domain_keys'] == sb['keys'])
    flags = [r[-1] for r in csv_rows(d['files']['results/scalar_comparison.csv'])]
    c('keys: all 110 comparison rows (99 slots + 11 elementary eps^1) carry the public key SHA-256 of their column',
      len(flags) == 110 and all(f == 'True' for f in flags), f"{sum(f == 'True' for f in flags)} of {len(flags)}")
    a = d['anchor']
    c('anchor: all five invariants and h are exactly binary64',
      all(r['exactly_binary64'] for r in a['coordinates']) and float.fromhex(a['h_hex']) == float(export.Fraction(a['h_exact'])))
    c('anchor: binary64 nearby2 = anchor + stored direction is exactly binary64',
      all(r['binary64_nearby2_exactly_binary64'] for r in a['coordinates']))
    shift = max(abs(r['anchor_minus_decimal']) for r in a['coordinates'])
    c('anchor: |binary64 anchor - decimal event| <= 2e-15 per invariant', shift <= 2e-15, shift)
    # --- scalar closures
    clos = max(st['closure'])
    olo = export.load_anchor_references()[0]
    ref = [olo['binary64_anchor', col, k] for col in range(33) for k in (-2, -1, 0)]
    zeros, ones = sum(x == (0, 0) for x in ref), sum(x == (1, 0) for x in ref)
    c('scalars: native = binary128 OneLOop at the binary64 anchor, 99 slots eps^-2..eps^0 (55 non-trivial; 33 exact-0 and 11 exact-1 references), <= 1e-30',
      len(st['closure']) == 99 and clos[0] <= 1e-30 and (zeros, ones) == (33, 11), (clos, zeros, ones))
    ecl = max(st['elementary_closure'])
    c('scalars: native = 75-digit quadrature at the anchor, 11 elementary masters eps^-1..eps^1, <= 1e-40',
      len(st['elementary_closure']) == 33 and ecl[0] <= 1e-40, ecl)
    rows = csv_rows(d['files']['results/scalar_comparison.csv'])
    rep = max(float(r[10]) for r in rows)
    c('scalars: our OneLOop/quadrature replay reproduces the public tables at the decimal events (<= 1e-28)', rep <= 1e-28, rep)
    ex = st['exceed']
    c('scalars: each slot beyond the public bound closes at the anchor (<= 1e-30), so its difference is the shift of the '
      'shipped OneLOop fixture between decimal event and anchor (fixture needs MG5_aMC and GNU Fortran; not regenerated here)',
      all(x[4] <= 1e-30 for x in ex), f'{len(ex)} slots')
    c('scalars: 21 of 99 slots exceed the public bound at the decimal event', len(ex) == 21, len(ex))
    worst_dec = max(float(r[7]) for r in rows)
    c('scalars: |native - public decimal tables| <= 4e-14 everywhere', worst_dec <= 4e-14, worst_dec)
    # --- observables
    for e in export.EVENTS:
        header, orow, born_rows, ost, pt = d['obs'][e]
        ev = s['events'][e]
        zero_complex = sum(1 for r in orow if r[0] != 'sum' and r[3] == 0)
        zero_components = [x for r in orow if r[0] != 'sum' and r[3] == 0 for x in r[4:10]]
        c(f'{e}: 102 complex cells, 54 non-trivial; the 48 selection-zero complex cells are exactly 0 in native, MadLoop and external master',
          ost['complex_cells'] == 102 and ost['nontrivial_complex_cells'] == 54 and zero_complex == 48
          and len(zero_components) == 288 and all(x == 0 for x in zero_components), (ost['complex_cells'], zero_complex))
        bd = max(float(r[3]) for r in born_rows)
        c(f'{e}: Born per helicity equals MadLoop to 3e-18 GeV^-2', bd <= 3e-18, bd)
        w = ev['vs_madloop_worst_over_born']['value']
        c(f'{e}: native vs MadLoop (MS-bar finite conversion applied) <= {GATE_MADLOOP[e]:.1e} of the Born of each row '
          '(1.5 x observed worst, rounded up)', w <= GATE_MADLOOP[e], w)
        w2 = ev['vs_external_master_worst_over_born']['value']
        c(f'{e}: native vs public external-master assembly <= {GATE_EXT[e]:.1e} of the Born of each row '
          '(1.5 x observed worst, rounded up)', w2 <= GATE_EXT[e], w2)
        conv = ev['msbar_conversion_vs_public_reference_column_max_abs']
        c(f'{e}: our MS-bar conversion of MadLoop reproduces the public reference column exactly', conv == 0.0, conv)
        res = pt['result']
        hrows = res['helicities'] + [res]
        c(f'{e}: hard eps^0 interference equals renormalized eps^0 in all 17 rows (16 helicities and sum; minimal IR subtraction)',
          len(hrows) == 17 and all(h['hard_interference'][2] == h['renormalized_interference'][2] for h in hrows))
        mc = pt['madloop_comparison']
        c(f'{e}: producer self-reported MadLoop comparison equals ours',
          mc['maximum_absolute'] == ev['vs_madloop_max_abs']['value_GeV-2'] and mc['maximum_over_born'] == w)
        bl = ev['blind_directions']
        r = bl['interference_equals_common_constant_times_conj(octet double pole)_times_octet']
        c(f'{e}: 2<B|M1> is fixed by the octet amplitude alone (residual <= 1e-17 GeV^-2)', r['max_abs_residual_GeV-2'] <= 1e-17,
          r['max_abs_residual_GeV-2'])
        c(f'{e}: finite singlet amplitude is non-zero (blind direction, ~0.9 % of the octet)',
          1e-4 < bl['max_abs_singlet_finite_amplitude_ren_GeV-1'] and 0.005 < bl['max_singlet_over_octet_finite_ratio'] < 0.0095)
    c('producer: archived has no transport chart, nearby2 one chart; master digits 12 and 9',
      [p['result']['diagnostics']['charts'] for p in d['producer']['points']] == [0, 1] and
      [p['result']['diagnostics']['master_verified_digits'] for p in d['producer']['points']] == [12, 9])
    c('eps^1 demand: exactly columns 0-7 and 10 carry eps^1 weight, so 24 of 33 eps^1 slots are unused',
      s['eps1_demand']['columns_with_eps1_weight'] == [0, 1, 2, 3, 4, 5, 6, 7, 10] and s['eps1_demand']['eps1_slots_not_entering_eps^-2..eps^0'] == 24)
    # --- replays
    rp = d['replay']
    c('cache-hit replay: boundary cache hit, identical non-timing output at both events',
      rp['boundary_cache_hit'] is True and strip(rp['points']) == strip(d['producer']['points']))
    ad = d['adapter']
    c('recorded text-table re-assembly: exit 0, all 102 cells (54 non-trivial) bit-identical to the producer',
      ad and ad['none']['exit'] == 0 and ad['none']['per_helicity_cells_bit_identical_to_producer'] == 102 == ad['none']['per_helicity_cells'])
    c('recorded control: conjugated i0 table fails the adapter MadLoop gate (> 0.1 of Born)',
      ad and ad['conjugate_i0']['exit'] == 1 and ad['conjugate_i0']['madloop_maximum_over_born'] > 0.1)
    c('recorded control: swapped columns 4/5 fail the adapter MadLoop gate (> 0.1 of Born)',
      ad and ad['swap_4_5']['exit'] == 1 and ad['swap_4_5']['madloop_maximum_over_born'] > 0.1)
    c('recorded control: eps^1 dropped is refused with exactly the 9 demanded columns missing',
      ad and ad['drop_eps1']['exit'] == 1 and sorted(int(k) for k in ad['drop_eps1']['missing_scalar_orders']) == [0, 1, 2, 3, 4, 5, 6, 7, 10])
    # --- geometry and costs
    g = d['geo']
    c('geometry: same sqrt(s) = 500 GeV, same beams and Higgs 3-momentum; Higgs energies differ by < 1e-13 GeV',
      g['beams_identical'] and g['higgs_3momentum_identical'] and abs(g['archived']['sqrt_s_GeV'] - 500) < 1e-12
      and abs(g['nearby2']['sqrt_s_GeV'] - 500) < 1e-12 and abs(g['higgs_energy_difference_GeV']) < 1e-13)
    c('geometry: rigid rotation of t tbar in its rest frame by 1.7604e-3 rad', abs(g['rotation_rad'] - 1.7604e-3) < 1e-7, g['rotation_rad'])
    c('geometry: both events about 2 % above threshold in s_tt (1.05 % in m_tt)',
      all(0.02 < g[e]['s_tt_over_4mt2_minus_1'] < 0.022 for e in export.EVENTS))
    co = d['cost']
    c('costs: tiers re-summed from the logs: 13813.4 s, 54421.1 s, total 68234.5 s over 75 slices',
      (co['tier_a_default_step_campaign']['solver_wall_seconds'], co['tier_b_8192_step_campaign']['solver_wall_seconds'],
       co['tiers_a_plus_b_total_cold']['solver_wall_seconds'], co['tiers_a_plus_b_total_cold']['slices'])
      == ('13813.4', '54421.1', '68234.5', 75))
    ml16 = min(co['madloop_median_seconds'][e]['sixteen_fixed_calls'] for e in export.EVENTS)
    tiers = [float(co['tier_a_default_step_campaign']['solver_wall_seconds']),
             float(co['tier_b_8192_step_campaign']['solver_wall_seconds']),
             float(co['tiers_a_plus_b_total_cold']['solver_wall_seconds']),
             float(co['tier_c_final_incremental_epoch']['slice_wall_seconds']),
             *(v['sum'] for v in co['tier_d_warm_per_event']['in_event_seconds'].values())]
    c('costs: every tier (a, b, a+b, c, and d at both events) is slower than one 16-helicity MadLoop evaluation',
      len(tiers) == 6 and all(t > ml16 for t in tiers), min(tiers) / ml16)
    same = {e: co['tier_d_warm_per_event']['in_event_seconds'][e]['sum'] / co['madloop_median_seconds'][e]['sixteen_fixed_calls']
            for e in export.EVENTS}
    c('costs: warm native / 16-helicity MadLoop at the same event is 64.2 x (archived) and 58.8 x (nearby2)',
      round(same['archived'], 1) == 64.2 and round(same['nearby2'], 1) == 58.8, same)
    return c


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if not k.endswith('seconds') and k != 'master_source'}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def csv_rows(text):
    import csv, io
    return list(csv.reader(io.StringIO(text)))[1:]


# Per-event comparison gates: 1.5 x the observed worst Born-scaled difference, rounded up to two digits.
GATE_MADLOOP = {'archived': 1.2e-12, 'nearby2': 2.4e-12}
GATE_EXT = {'archived': 1.2e-13, 'nearby2': 8.5e-14}

NEGATIVE = {
    'drop_msbar_conversion': ['archived: native vs MadLoop (MS-bar finite conversion applied) <= 1.2e-12 of the Born of each row (1.5 x observed worst, rounded up)',
                              'nearby2: native vs MadLoop (MS-bar finite conversion applied) <= 2.4e-12 of the Born of each row (1.5 x observed worst, rounded up)'],
    'conjugate_i0': ['scalars: native = binary128 OneLOop at the binary64 anchor, 99 slots eps^-2..eps^0 (55 non-trivial; 33 exact-0 and 11 exact-1 references), <= 1e-30'],
    'swap_columns_4_5': ['scalars: native = binary128 OneLOop at the binary64 anchor, 99 slots eps^-2..eps^0 (55 non-trivial; 33 exact-0 and 11 exact-1 references), <= 1e-30'],
    'truncate_eps1': ['bank: complete 33 x 4 cells'],
    'corrupt_key_hash': ['keys: all 110 comparison rows (99 slots + 11 elementary eps^1) carry the public key SHA-256 of their column'],
}


def private_scan(words=()):
    """In-process scan for private paths, tokens and e-mail addresses.

    Host, account and provider names are not listed in this public file (a list
    or its hashes would disclose them); pass them at run time with
    --private-words FILE (one word per line, never committed). Secrets such as
    licence values can be passed the same way; they stay in process memory.
    """
    names = ['/' + 'shared' + '/', '/' + 'home' + '/', '/' + 'tmp' + '/', '/' + 'nix' + '/store', '.' + 't3/', 'scratch' + 'pad']
    token = re.compile(rb'(sk-[A-Za-z0-9_-]{16,}|gh[pousr]_[A-Za-z0-9]{20,}|xox[abprs]-|AKIA[0-9A-Z]{16}|-----BEGIN [A-Z ]*PRIVATE|Bearer [A-Za-z0-9._-]{12,})')
    email = re.compile(rb'[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}')
    hits = []
    for f in package_files() + ['manifest.json']:
        data = (PKG / f).read_bytes()
        low = data.lower()
        for n in names:
            if n.encode() in data:
                hits.append((f, 'path'))
        if token.search(data):
            hits.append((f, 'token'))
        if email.search(data):
            hits.append((f, 'email'))
        if any(w in low for w in words):
            hits.append((f, 'private word'))
    return hits


def main():
    if '--write-manifest' in sys.argv:
        write_manifest()
        return 0
    t0 = time.monotonic()
    out = Checks()
    m = json.loads(MANIFEST.read_text())
    listed = set(m['files'])
    present = set(package_files())
    out('manifest: package file list matches', listed == present, sorted(listed ^ present))
    bad = [f for f in listed & present if sha(PKG / f) != m['files'][f]]
    out('manifest: every package file hash matches', not bad, bad)
    badp = [r for r, h in {**m['public_inputs'], **m['tool_inputs']}.items() if sha(ROOT / r) != h]
    out('manifest: every public and tool input hash matches', not badp, badp)
    data = export.build()
    diff = [n for n, t in data['files'].items() if (PKG / n).read_text() != t]
    out(f"regeneration: all {len(data['files'])} published tables byte-identical", not diff, diff)
    checks = run_checks(data)
    out.results += checks.results
    for mutation, expected in NEGATIVE.items():
        failed = run_checks(export.build(mutation)).failed()
        out(f'negative control {mutation}: must fail {len(expected)} named check(s)', all(e in failed for e in expected),
            f'failed: {len(failed)}')
    words = ()
    if '--private-words' in sys.argv:
        src = Path(sys.argv[sys.argv.index('--private-words') + 1])
        words = tuple(w.strip().lower().encode() for w in src.read_text().splitlines() if w.strip())
    hits = private_scan(words)
    out(f'private-string scan of {len(package_files()) + 1} files ({len(words)} run-time words)', not hits,
        [(f, k) for f, k in hits])
    n_fail = 0
    for name, ok, detail in out.results:
        print(('PASS ' if ok else 'FAIL ') + name + ('' if ok else f'  [{detail}]'))
        n_fail += not ok
    print(f'{len(out.results)} checks, {len(out.results) - n_fail} passed, {n_fail} failed; '
          f'{len(NEGATIVE)} negative controls; {time.monotonic() - t0:.2f} s')
    return 1 if n_fail else 0


if __name__ == '__main__':
    sys.exit(main())
