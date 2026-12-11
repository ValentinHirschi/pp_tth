"""timing probe: pySecDec numerator construction time vs number of rank-5 monomials (no package written)"""
import sys, time
import pySecDec as psd
sys.path.insert(0, '.')
import templ as T
props = ['(k-p2+ptb)**2 - mt2', '(k+ptb)**2 - mt2', '(k)**2', '(k+p1)**2']
monos = [e for e in T.monomials(5) if sum(e) == 5]
rules = [('p1*p1', 0), ('p2*p2', 0), ('pt*pt', 'mt2'), ('ptb*ptb', 'mt2'), ('p1*p2', 'p1p2'), ('p1*pt', 'p1pt'),
         ('p1*ptb', 'p1ptb'), ('p2*pt', 'p2pt'), ('p2*ptb', 'p2ptb'), ('pt*ptb', 'ptptb')]
for nm in [int(x) for x in sys.argv[1:]]:
    terms = ['a%d*%s' % (i, T.mono_string(e)) for i, e in enumerate(monos[:nm])]
    t = time.process_time()
    li = psd.loop_integral.LoopIntegralFromPropagators(propagators=props, loop_momenta=['k'], external_momenta=['p1', 'p2', 'pt', 'ptb'],
        Lorentz_indices=['m%d' % i for i in range(1, 6)], numerator=' + '.join(terms), powerlist=[1, 1, 1, '2+eps'],
        replacement_rules=rules, dimensionality='4-2*eps', regulators=['eps'])
    num = li.numerator
    print(nm, 'numerator cpu %.1fs' % (time.process_time() - t), 'nterms', len(num.coeffs) if hasattr(num, 'coeffs') else '?', flush=True)
