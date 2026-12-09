import json, sys, time
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
import boxes as B
fx = json.load(open(sys.argv[1]))
for name, e in fx['events'].items():
    ev = B.Event(e['momenta_g1_g2_t_tbar_H'], e['top_mass'], e['mu_squared'])
    print(name, ev.checks())
    b = B.born(ev)
    bb = sum(np.sum(abs(x)**2) for x in b)
    # gauge: eps1 -> p1 (per helicity, eps2 physical)
    g = B.born(ev, eps1_override=ev.p1.astype(complex))
    gmax = max(np.max(abs(x)) for x in g); bmax = max(np.max(abs(x)) for x in b)
    g2 = None
    print('  sum|B|^2 =', bb, ' gauge eps1->p1 max/|B|max =', gmax/bmax)
    # Furry: colour-stripped kinematic check later
