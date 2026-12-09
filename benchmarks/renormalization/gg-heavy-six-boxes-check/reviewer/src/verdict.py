"""Assemble the reviewer's standalone verdict JSON from reviewer evidence.
Usage (pp_tth root): python -B verdict.py REVIEWDIR PRODUCERDIR OUT.json"""
import glob, hashlib, json, os, sys, time
RV, PD, OUTF = sys.argv[1], sys.argv[2], sys.argv[3]
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
ld = lambda p: json.load(open(p))
cmp_ = ld(os.path.join(RV, 'out', 'compare.json'))
st = ld(os.path.join(RV, 'out', 'selftest.json'))
fd = {os.path.basename(p): ld(p) for p in sorted(glob.glob(os.path.join(RV, 'out', 'fd_*.json')))}
rp = {os.path.basename(p): ld(p) for p in sorted(glob.glob(os.path.join(RV, 'replay', 'producer_replay_*.json')))}
timings = {}
for p in sorted(glob.glob(os.path.join(RV, 'out', '*_*.json'))):
    d = ld(p)
    if isinstance(d, dict) and 'timings_s' in d and 'config' in d:
        timings[os.path.basename(p)] = {'config': d['config'], 'numerators_s': round(d['timings_s']['numerators'], 2),
                                        'integration_s': round(d['timings_s']['integration'], 1), 'total_s': round(d['timings_s']['total'], 1)}
prod_t = {ev: ld(os.path.join(PD, f'out/prod_{ev}.json'))['timings_s'] for ev in ('archived_500gev', 'authors_1tev')}
prod_cfg_t = {ev: {k: round(v['time_s'], 1) for k, v in ld(os.path.join(PD, f'out/prod_{ev}.json'))['configs'].items()} for ev in ('archived_500gev', 'authors_1tev')}
frz = ld(os.path.join(PD, 'FREEZE.json'))
bad = [k for k, v in frz['sha256'].items() if sha(os.path.join(PD, k)) != v]
extra = json.load(open(os.path.join(RV, 'src', 'verdict_text.json')))
rep = {
    'schema': 'pp_tth.review.heavy_six_boxes/1',
    'written_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
    'subject': {'graphs': ['D104', 'D105', 'D112', 'D113', 'D120', 'D121'],
                'producer_campaign': PD, 'producer_checkpoint': 'checks/native-campaign/maintenance-20261209/checkpoints/gg-heavy-six-boxes-independent.md',
                'producer_checkpoint_sha256': sha('checks/native-campaign/maintenance-20261209/checkpoints/gg-heavy-six-boxes-independent.md'),
                'producer_FREEZE_sha256': sha(os.path.join(PD, 'FREEZE.json')),
                'distinct_from': ['factorised open-H 28/61 release', 'six light-quark two-loop boxes']},
    'verdict': extra['verdict'],
    'lineage': dict(extra['lineage'], **{
        'freeze_entries_verified': len(frz['sha256']), 'freeze_mismatches': bad,
        'post_freeze_files_sha256': {f: sha(os.path.join(PD, f)) for f in ('out_compare.json', 'out_addendum.json', 'src/addendum.py', 'replay.sh', 'logs/compare.log')},
        'inputs_json_sha256': sha('benchmarks/renormalization/gg-heavy-mass-insertion/inputs.json'),
        'producer_partial_replays': rp}),
    'independent_method': extra['independent_method'],
    'self_tests': st,
    'results': cmp_,
    'mass_derivative_reintegration': fd,
    'what_is_shared_and_what_is_independent': extra['sharing'],
    'claims_scope': extra['claims_scope'],
    'threshold_and_convergence': extra['threshold'],
    'propagation': extra['propagation'],
    'blinding_and_holdouts': extra['blinding'],
    'producer_findings': extra['findings'],
    'recommendations': extra['recommendations'],
    'timings': {'reviewer_runs': timings, 'producer_stage_s': prod_t, 'producer_config_s': prod_cfg_t, 'host_note': extra['host_note']},
    'reviewer_files_sha256': {os.path.relpath(p, RV): sha(p) for p in sorted(glob.glob(os.path.join(RV, 'src', '*')) + glob.glob(os.path.join(RV, 'out', '*.json')) + glob.glob(os.path.join(RV, 'replay', '*.json')))},
    'replay': extra['replay'],
}
json.dump(rep, open(OUTF, 'w'), indent=1)
print(sha(OUTF), OUTF)
