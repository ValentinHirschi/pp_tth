"""Generate one pySecDec 1.6.6 template package (class, part).  usage (in R/psd): ../code/py ../code/gen_pkg.py CLASS PART   (PART: metric | long | longs = long on the fitted support)
metric: dressed power 1+eps, numerator sum_m (a_m + b_m*(4-2*eps)) mono_m (rank 3);
long:   dressed power 2+eps, numerator sum_m a_m mono_m (rank 5; D-independent, checked in the fit).
Integral returned by pySecDec: J = exp(-i pi N_nu) E (convention verified in psd_test against the analytic bubble)."""
import sys, json
import pySecDec as psd
sys.path.insert(0, '../code')
import wp5num as N, templ as T
cls, part = sys.argv[1:3]
routes = N.load_routes(); hr = N.load_hostrecs()
tn = N.TEMPLATE[cls]
H = N.Host(routes[hr[tn]['id']], hr[tn])
tp = T.template_props(H)
props = T.propagator_strings(tp)
rank = 3 if part == 'metric' else 5
monos = T.monomials(rank)
support = None
if part == 'longs':
    # long part restricted to the monomial support found by the fits (identical for every host/event of the class;
    # all other fitted coefficients are < 1e-9 x max, i.e. zero within the fit residual): out/long_support.json
    support = json.load(open('../out/long_support.json'))[cls]
    monos = [monos[i] for i in support]
    rank = max(sum(e) for e in monos)
if part == 'metric':
    terms = ['(a%d+b%d*(4-2*eps))*%s' % (i, i, T.mono_string(e)) for i, e in enumerate(monos)]
    coef = ['a%d' % i for i in range(len(monos))] + ['b%d' % i for i in range(len(monos))]
else:
    terms = ['a%d*%s' % (i, T.mono_string(e)) for i, e in enumerate(monos)]
    coef = ['a%d' % i for i in range(len(monos))]
power = '1+eps' if part == 'metric' else '2+eps'
assert part in ('metric', 'long', 'longs')
powerlist = [power if t['dressed'] else 1 for t in tp]
rules = [('p1*p1', 0), ('p2*p2', 0), ('pt*pt', 'mt2'), ('ptb*ptb', 'mt2'), ('p1*p2', 'p1p2'), ('p1*pt', 'p1pt'),
         ('p1*ptb', 'p1ptb'), ('p2*pt', 'p2pt'), ('p2*ptb', 'p2ptb'), ('pt*ptb', 'ptptb')]
name = '%s_%s' % (cls, part)
meta = dict(cls=cls, part=part, template_host=tn, propagators=props, powerlist=[str(p) for p in powerlist],
            monomials=monos, support=support, coefficient_params=coef, kin_params=list(T.KIN), dressed=[t['dressed'] for t in tp])
json.dump(meta, open(name + '.meta.json', 'x'), indent=0)
li = psd.loop_integral.LoopIntegralFromPropagators(
    propagators=props, loop_momenta=['k'], external_momenta=['p1', 'p2', 'pt', 'ptb'],
    Lorentz_indices=['m%d' % i for i in range(1, rank + 1)], numerator=' + '.join(terms),
    powerlist=powerlist, replacement_rules=rules, dimensionality='4-2*eps', regulators=['eps'])
print('N_nu', li.N_nu, 'U', li.U, flush=True)
psd.loop_integral.loop_package(name=name, loop_integral=li, requested_orders=[1],
    real_parameters=list(T.KIN) + coef, contour_deformation=True, form_threads=1, form_work_space='500M')
print('generated', name, flush=True)
