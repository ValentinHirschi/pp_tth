#!/usr/bin/env python3
"""Requests that are wrong: the reason names the fault. Also the list of contributions, and what numbers mean in Python.

python -B tests/bad_requests.py target/release/pp_tth target/release/libpp_tth.so
"""
import importlib.util
import json
import re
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
root = Path(__file__).resolve().parents[1]


def program(text):
    q = subprocess.run([binary], input=text, text=True, capture_output=True)
    return q.returncode, q.stdout, q.stderr


# For the new and for an older contribution: empty, a missing bracket, a wrong type, an unknown entry.
line = 'NL1v1 36000000/3003289 -276357/50000 -158649/100000 -158287/100000 -100881/20000 1'
event = [[250.0, 0.0, 0.0, 250.0], [250.0, 0.0, 0.0, -250.0], [175.234269769833389, -4.43322667665581527, -23.7759465758058113, 9.44511341512341573],
         [181.811355022263882, -35.1209105970476330, -0.0825822378343623598, 42.2964967111916081], [142.954375207902785, 39.5541372737034393, 23.8585288136401701, -51.7416101263150097]]
masses = dict(top_mass=173.3, higgs_mass=125.0, mu_squared=30032.89)
light = dict(masses, channel='qqbar', contribution='two_loop_light_finite', points=[line])
born = dict(masses, channel='qqbar', contribution='born_and_poles', n_light=5, points=[event])
poles = dict(born, contribution='two_loop_light_poles')
full = dict(born, contribution='full_virtual')


def cut(request):
    return json.dumps(request)[:-1]


cases = [('', 'the input is empty'), ('\n', 'the input is empty'), ('[1]', 'must be a JSON object'), ('{"a":1,"a":2}', 'second entry a'), ('{"top_mass" 1}', 'line 1 column 13')]
for request in (light, born, poles, full):
    text = cut(request)
    cases += [(text, f'EOF while parsing an object at line 1 column {len(text)}'), (json.dumps(dict(request, top_mass=[1])), 'top_mass'), (json.dumps(dict(request, points=7)), 'points must be a list'),
              (json.dumps(dict(request, points=[*request['points'], 7])), 'point 2: five momenta'), (json.dumps(dict(request, channel='qq')), 'channel')]
cases += [(json.dumps(dict(light, masss=1)), 'unknown entry masss'), (json.dumps(dict(poles, masss=1)), 'unknown field "masss"'), (json.dumps(dict(full, masss=1)), '"masss"'),
          (json.dumps(dict(full, points=[dict(momenta=event, way=1)])), 'point 1: unknown field `way`'), (json.dumps(dict(born, top_mass='173.3')), 'top_mass: invalid type: string "173.3", expected f64; numbers as strings need digits'),
          (json.dumps({k: v for k, v in born.items() if k != 'top_mass'}), 'missing field `top_mass`'), (json.dumps(dict(born, contribution='born')), 'contribution must be one of')]
for text, reason in cases:
    code, out, err = program(text)
    assert code == 1 and out == '' and reason in err, (text[:200], reason, code, err)
# These two contributions ignore unknown entries, as before; now they say so.
good = program(json.dumps(born))
note = program(json.dumps(dict(born, masss=1)))
assert good[0] == note[0] == 0 and good[1] == note[1] and good[2] == '' and note[2] == 'note: unknown field "masss" has no effect\n', note

# An entry given twice is refused by name before any calculation: every contribution, at the top level and in a point.
CONTRIBUTIONS = ('born_and_poles', 'light_quark', 'full_virtual', 'two_loop_light_poles', 'full_gluon_poles', 'one_loop_squared', 'light_squared_double_virtual', 'two_loop_light_finite')
for name in CONTRIBUTIONS:
    request = dict(born, contribution=name, channel='gg' if name == 'full_gluon_poles' else 'qqbar', n_light=1 if name == 'two_loop_light_finite' else 5)
    text, momenta = cut(request), json.dumps(event)
    twice = [(text + f', "digits": {a}, "digits": {b}}}', 'digits') for a, b in ((12, 12), (12, 20), (12, 'null'), ('null', 12))]
    twice += [(text + ', "masss": 1, "masss": 1}', 'masss'), (text + ', "top_mass": 173.3}', 'top_mass'), (cut(dict(request, points=[])) + ', "digits": 12, "digits": 12}', 'digits')]
    twice += [(json.dumps(dict(request, points=['P'])).replace('"P"', f'{{"momenta": {momenta}, {more}}}'), entry) for more, entry in
              ((f'"momenta": {momenta}', 'momenta'), ('"digits": 12, "digits": 12', 'digits'), ('"warm_digits": 9, "warm_digits": 9', 'warm_digits'), ('"masss": 1, "masss": 1', 'masss'))]
    for text, entry in twice:
        code, out, err = program(text)
        assert code == 1 and out == '' and re.fullmatch(rf'invalid input JSON: second entry {entry} at byte \d+\n', err), (name, text[-80:], code, err)
# Once, digits gives the digits; null asks for none. digits is not lost when another entry cannot be read; the digits of the stored integrals are no digits here.
for request in (born, dict(born, contribution='light_quark')):
    code, out, err = program(json.dumps(dict(request, digits=12)))
    assert (code, err) == (0, ''), err
    assert json.loads(out)[0]['digits']['requested_digits'] == 12 <= json.loads(out)[0]['digits']['reached_digits']
    for more, reason in ((dict(digits=12, remark='\U0001f600'), 'bad \\u escape'), (dict(source_digits=30), 'source_digits has no effect'), (dict(warm_digits=30), 'warm_digits has no effect')):
        code, out, err = program(json.dumps(dict(request, **more)))
        assert code == 1 and out == '' and reason in err, (more, code, err)
assert program(json.dumps(dict(born, digits=None))) == good

# The contributions: the list of the program, that of the Python page, and what is accepted.
listed = program(json.dumps(dict(born, contribution='other')))[2].split('one of ')[1].strip().split(', ')
text = ' '.join(pp_tth.with_digits.__doc__.split())
documented = re.search(r'one contribution of: ([a-z_0-9, ]+)\.', text).group(1).split(', ')
assert sorted(listed) == sorted(documented) == sorted(CONTRIBUTIONS), (listed, documented)
for name in listed:
    channel, n_light = ('gg', 5) if name == 'full_gluon_poles' else ('qqbar', 1)
    assert pp_tth.with_digits(dict(masses, channel=channel, n_light=n_light, contribution=name, digits=10, points=[])) == [], name
for wrong in ('other', 'light'):
    try: pp_tth.with_digits(dict(masses, channel='qqbar', n_light=1, contribution=wrong, digits=10, points=[]))
    except ValueError as e: assert all(name in str(e) for name in listed), e
    else: raise AssertionError(wrong)
try: pp_tth.with_digits(dict(light, masss='x'))
except TypeError as e: assert 'masss' in str(e), e
else: raise AssertionError('masss')
for digits in (2**63, -10**30):
    try: pp_tth.with_digits(dict(light, digits=digits))
    except OverflowError as e: assert 'entry digits' in str(e) and '64 bits' in str(e), e
    else: raise AssertionError(digits)

# The page "From the rows to F": program and module give its numbers. 173.3 as a number, a string, a fraction: the event of the page.
page = (root / 'quark_nl1/README.md').read_text().split('## From the rows to F')[1].split('\n## ')[0]
request = json.loads(re.search(r"<<'END'\n(.*?)END", page, re.S).group(1))
rows = {name: (Fraction(value), Fraction(error)) for name, value, error in re.findall(r'^result (\S+) (\S+) error (\S+)$', page, re.M)}
assert len(rows) == 8 and request['points'] == [line]
answers = [json.loads(program(json.dumps(request))[1])[0]]
for top, higgs, mu in ((173.3, 125, 173.3**2), ('173.3', 125.0, '30032.89'), (Fraction(1733, 10), '125', Decimal('30032.89'))):
    answers.append(pp_tth.two_loop_light_finite('qqbar', line, top, higgs, mu))
for answer in answers:
    assert answer['digits']['event_line'] == line and answer['digits']['sums'] == answers[0]['digits']['sums']
    for name, (value, error) in rows.items():
        x = answer['digits']['sums'][name][0]
        assert abs(Fraction(x['value']) - value) <= Fraction(x['error']) + error, name
        assert answer[name] == {'value': float(x['value']), 'abs_error': float(x['error'])}, name
# digits: in JSON 8 and 8.0 are one number, in Python only a whole number is accepted.
for digits, ok in (('8', True), ('8.0', True), ('"8"', False), ('8.5', False)):
    code, out, err = program(json.dumps(dict(light, points=[]))[:-1] + f', "digits": {digits}}}')
    assert (code, out) == (0, '[]\n') if ok else code == 1 and 'digits must be a whole number' in err, (digits, code, err)
for digits in (8.0, '8', True):
    try: pp_tth.two_loop_light_finite('qqbar', line, 173.3, 125, 30032.89, digits=digits)
    except TypeError: pass
    else: raise AssertionError(digits)
print('PASS')
