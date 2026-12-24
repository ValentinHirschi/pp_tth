#!/usr/bin/env python3
"""The finite n_l^1 part of the two-loop amplitude for q qbar -> t tbar H through the program and the Python module.

python -B tests/two_loop_light_finite.py target/release/pp_tth target/release/libpp_tth.so
"""
import importlib.util
import json
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction
from math import pi
from pathlib import Path

sys.dont_write_bytecode = True
binary, extension = (Path(s).resolve() for s in sys.argv[1:])
spec = importlib.util.spec_from_file_location('pp_tth', extension)
pp_tth = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pp_tth)

root = Path(__file__).resolve().parents[1]
line, *rows = [x for x in (root / 'quark_nl1/tests/stored_event.txt').read_text().splitlines() if not x.startswith('#')]
stored = {name: (Fraction(value), Fraction(error)) for name, value, error in map(str.split, rows)}
masses = (Fraction(1733, 10), 125, Decimal('30032.89'))


def as_stored(answer):
    assert answer['status'] == 'ok' and answer['digits']['event_line'] == line
    for name, (value, error) in stored.items():
        x = answer['digits']['sums'][name][0]
        assert abs(Fraction(x['value']) - value) <= Fraction(x['error']) + error, name
        assert answer[name] == {'value': float(x['value']), 'abs_error': float(x['error'])}, name


# One stored event: the default, and 8 digits.
default = pp_tth.two_loop_light_finite('qqbar', line, *masses)
as_stored(default)
assert default['digits']['requested_digits'] is None
eight = pp_tth.two_loop_light_finite('qqbar', line, *masses, digits=8)
as_stored(eight)
assert eight['digits']['requested_digits'] == 8 <= eight['digits']['reached_digits']


# The program and with_digits give the same strings as the function.
def program(**request):
    q = subprocess.run([binary], input=json.dumps(request), text=True, capture_output=True)
    return q.returncode, q.stdout, q.stderr


base = dict(contribution='two_loop_light_finite', channel='qqbar', top_mass=173.3, higgs_mass=125.0, mu_squared=173.3**2, points=[line])
code, out, err = program(**base)
assert (code, err) == (0, ''), err
assert json.loads(out)[0]['digits'] == default['digits']
assert pp_tth.with_digits(dict(base, digits=8))[0]['digits'] == eight['digits']

# The part Q against the squared one-loop amplitude S(n_l) of the program, a polynomial of degree 2, and the ratio against its Born.
sixteen = {name: value for name, (value, error) in stored.items()}
S, slack = [], 0
for n_light in range(3):
    x = pp_tth.with_digits(dict(contribution='one_loop_squared', channel='qqbar', top_mass='173.3', higgs_mass='125', mu_squared='30032.89', n_light=n_light, digits=18, points=[line]))[0]['digits']['sums']
    hard = next(y for y in x['hard'] if y['epsilon_power'] == 0)
    S.append(Fraction(hard['value']))
    slack += 4 * Fraction(hard['error'])
linear = (4 * S[1] - S[2] - 3 * S[0]) / 2
assert abs(linear - sixteen['square']) <= slack + stored['square'][1]
born = float(x['born'][0]['value'])
assert abs(float(sixteen['finite']) * (16 * pi**2) ** 2 / born / float(sixteen['ratio_to_tree']) - 1) < 1e-14

# Five momenta: the exact event is written in the answer, and its line gives the same numbers.
momenta = [[600.0, 0.0, 0.0, 600.0], [600.0, 0.0, 0.0, -600.0]]
top, antitop = [210.0, 40.0, 150.0], [-100.0, 160.0, -180.0]
higgs = [-a - b for a, b in zip(top, antitop)]
finals = [[(m * m + sum(x * x for x in p)) ** 0.5, *p] for m, p in ((173.3, top), (173.3, antitop), (125.0, higgs))]
beam = sum(p[0] for p in finals) / 2
momenta = [[beam, 0.0, 0.0, beam], [beam, 0.0, 0.0, -beam], *finals]
a = pp_tth.two_loop_light_finite('qqbar', momenta, 173.3, 125.0, 173.3**2)
assert a['status'] == 'ok' and a['digits']['input']['momenta'] == 'doubles' and float(a['digits']['input']['largest_change']) < 1e-12
assert pp_tth.two_loop_light_finite('qqbar', a['digits']['event_line'], *masses)['digits']['sums'] == a['digits']['sums']

# Refusals: no number, exit code 1, and the reason.
light = [[10.0, 0.0, 0.0, 10.0]] + momenta[1:]
for change, reason in ((dict(channel='gg'), 'only for channel qqbar'), (dict(top_mass=172.5), 'only m_t = 173.3 GeV'), (dict(higgs_mass=125.09), 'm_H = 125 GeV'),
    (dict(mu_squared=15625.0), 'mu = m_t'), (dict(digits=65), '64'), (dict(n_light=5), 'coefficient of n_l'), (dict(points=[line, light]), 'point 2')):
    code, out, err = program(**{**base, **change})
    assert code == 1 and out == '' and reason in err, (change, code, err)
    try: pp_tth.with_digits({**base, **change})
    except ValueError as e: assert reason in str(e)
    else: raise AssertionError(change)
for bad in (True, 8.5):
    try: pp_tth.two_loop_light_finite('qqbar', line, *masses, digits=bad)
    except (TypeError, ValueError): pass
    else: raise AssertionError(bad)
code, out, err = program(**{**base, 'points': []})
assert (code, out) == (0, '[]\n'), (code, out, err)
print('PASS')
