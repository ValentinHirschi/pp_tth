#!/usr/bin/env python3
"""`digits` through the program and the Python module.

python -B tests/digits.py target/release/pp_tth target/release/libpp_tth.so
"""
import importlib.util
import json
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
binary, extension = (Path(s).resolve() for s in sys.argv[1:])
spec = importlib.util.spec_from_file_location('pp_tth', extension)
pp_tth = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pp_tth)

LINE = 'NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1'
mt, mh, mu2 = Fraction(1733, 10), 125, Decimal('30625')
a = pp_tth.full_virtual('qqbar', LINE, mt, mh, mu2, last_epsilon_power=2, digits=25)
d = a['digits']
assert a['status'] == 'ok' and d['reached_digits'] >= 25 and d['requested_digits'] == 25
assert [x['epsilon_power'] for x in d['sums']['renormalized']] == [-2, -1, 0, 1, 2]

# The event that was used, as text, Decimal and Fraction: the same numbers.
p = d['event_used']['momenta']
for kind in (str, Decimal, Fraction):
    b = pp_tth.full_virtual('qqbar', [[kind(x) for x in v] for v in p], '173.3', '125', '30625', last_epsilon_power=2, digits=25)
    for name in ('born', 'renormalized', 'hard'):
        for x, y in zip(d['sums'][name], b['digits']['sums'][name]):
            if 'zero' in x: continue
            miss = abs(Fraction(x['value']) - Fraction(y['value']))
            allowed = sum(Fraction(z[k]) for z in (x, y) for k in ('error', 'input_error'))
            assert miss <= allowed, (kind, name, x, y)

# Doubles stay doubles; without digits nothing changes.
f = [[float(x) for x in v] for v in p]
old = pp_tth.full_virtual('qqbar', f, 173.3, 125.0, 30625.0, last_epsilon_power=1)
new = pp_tth.full_virtual('qqbar', f, 173.3, 125.0, 30625.0, last_epsilon_power=1, digits=16)
assert 'digits' not in old and new['digits']['input']['momenta'] == 'doubles'
for x, y, e in zip(old['hard_interference'], new['hard_interference'], old['hard_interference_abs_error']): assert abs(x['re'] - y['re']) <= 4 * e
for bad, error in (([[1, 2]], (ValueError, TypeError)), ('NL1v1 1', ValueError)):
    try: pp_tth.full_virtual('qqbar', bad, 173.3, 125.0, 1.0, digits=20)
    except error: pass
    else: raise AssertionError(bad)
try: pp_tth.full_virtual('qqbar', LINE, 173.3, 125.0, 1.0)
except (TypeError, ValueError): pass
else: raise AssertionError('a line without digits')
try: pp_tth.full_virtual('qqbar', LINE, 173.3, 125.0, 1.0, digits=300)
except ValueError as e: assert 'zeta(5)' in str(e)

for bad in (True, 0, 131, 16.5, '16'):
    for ask in (lambda: pp_tth.full_virtual('qqbar', LINE, 173.3, 125.0, 1.0, digits=bad), lambda: pp_tth.with_digits({'contribution': 'full_virtual', 'channel': 'qqbar', 'top_mass': mt, 'higgs_mass': mh, 'mu_squared': mu2, 'n_light': 5, 'digits': bad, 'points': [LINE]})):
        try: ask()
        except (TypeError, ValueError): pass
        else: raise AssertionError(('digits', bad))

# The two contributions that exist only with digits.
for c, names in (('one_loop_squared', ('bare', 'renormalized', 'hard')), ('light_squared_double_virtual', ('double_virtual_hard', 'born_two_loop_bare'))):
    r = pp_tth.with_digits({'contribution': c, 'channel': 'gg', 'top_mass': mt, 'higgs_mass': mh, 'mu_squared': mu2, 'n_light': 5, 'digits': 18, 'points': [LINE]})
    assert len(r) == 1 and r[0]['status'] == 'ok' and all(n in r[0]['digits']['sums'] for n in names), c

# The program: the same strings as the module, exit codes, and what is refused.
def program(**request):
    q = subprocess.run([binary], input=json.dumps(request), text=True, capture_output=True)
    return q.returncode, q.stdout, q.stderr

base = dict(contribution='full_virtual', channel='qqbar', top_mass='173.3', higgs_mass='125', mu_squared='30625', n_light=5, last_epsilon_power=2, points=[LINE])
code, out, err = program(**base, digits=25)
assert (code, err) == (0, ''), err
assert json.loads(out)[0]['digits'] == d
for change, reason in ((dict(digits=300), 'zeta(5)'), (dict(digits=25, contribution='born_and_poles'), 'contribution'), (dict(digits=25, points=[LINE.replace('36000000/3003289', '4/1')]), 'point 1'), (dict(), 'invalid input JSON')):
    code, out, err = program(**{**base, **change})
    assert code == 1 and out == '' and reason in err, (change, code, err)
no_contribution = {k: v for k, v in base.items() if k != 'contribution'}
code, out, err = program(**no_contribution, digits=20)
assert code == 1 and 'needs a contribution' in err
# A top 1e-6 GeV from the beam axis costs so many digits that 130 are not reached: said in the status and by exit code 4.
near = json.loads(Path(__file__).with_name('digits_not_reached.json').read_text())
code, out, err = program(**near)
x = json.loads(out)[0]
assert code == 4 and x['status'] == 'digits_not_reached' and 100 < x['digits']['reached_digits'] < 130 and x['digits']['limited_by'], (code, err)
print('PASS')
