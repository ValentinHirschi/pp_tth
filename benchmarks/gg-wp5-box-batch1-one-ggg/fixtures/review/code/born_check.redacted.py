# redacted copy (sha256 of the original: 6d118e431204c897244628c53c492868536247d6faaad0a51c422a13d40aaaf8); redaction rule: a path under a private file-system root (including brace lists) -> '<private path>' | the reviewer's private working directory name -> '<review directory>' (its path continuation is kept) | the name of any other directory of the campaign's private checks tree, with any path continuation -> '<private directory>' | the campaign's checks-directory prefix -> removed | a quota-receipt file name -> '<quota receipt>' | the user name -> '<user>'; the host name -> '<host>' | the producer's two-letter account label -> 'producer' (also in key names and notation: <label>_x -> producer_x, u<label> -> u_producer, possessive -> "producer's"); the reviewer's -> 'reviewer'; any other account label -> 'another account' | the at-sign -> ' at '
"""Born calibration: my Born (wp5num, D = 4 and D = 6 embedding) against the public kin.py born_terms (colour, spin,
helicity sums), both events.  usage: born_check.py OUT.json"""
import sys, json, importlib.util, numpy as np
import wp5num as N
spec = importlib.util.spec_from_file_location('ggkin', '<private path>')
kin = importlib.util.module_from_spec(spec); spec.loader.exec_module(kin)
evs = N.events()
out = {}
for evn, ev in evs.items():
    pt = kin.custom_point(ev['P'], ev['mt'], ev['mh'], evn)
    tot = 0.0
    for hel in kin.HELICITIES:
        st = kin.states(pt, hel, 'helicity')
        B = kin.born_colour_vector(kin.born_terms(pt, st))
        tot += float(np.sum(np.abs(B) ** 2))
    mine = {D: N.Ctx(ev, D).born_sq().real / ev['mt'] ** 2 for D in (4, 6, 8)}
    arch = None
    if evn == 'archived':
        a = kin.load_point('archived')
        arch = max(float(np.max(np.abs(x - y))) for x, y in zip(a['momenta'], ev['P']))
    out[evn] = dict(public_sum_B2=tot, mine_sum_B2={str(D): v for D, v in mine.items()},
                    max_rel_dev=max(abs(v / tot - 1) for v in mine.values()), archived_point_vs_kin_load_point_max_abs_GeV=arch,
                    mt=ev['mt'], mh=ev['mh'], source=ev['source'])
    print(evn, out[evn])
json.dump(out, open(sys.argv[1], 'x'), indent=1)
