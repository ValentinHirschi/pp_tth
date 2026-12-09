"""Independent two-parameter simplex quadrature on the Feynman sheet and its projected numerical response."""
import math

import mpmath as mp
import numpy as np


def gauss_rule(n):
    """Gauss–Legendre nodes using symmetric Newton iteration, without a threaded eigensolver."""
    x=np.cos(np.pi*(np.arange(1,n//2+1)-0.25)/(n+0.5))
    for _ in range(12):
        a,b=np.ones_like(x),x
        for j in range(2,n+1):
            a,b=b,((2*j-1)*x*b-(j-1)*a)/j
        deriv=n*(a-x*b)/(1-x*x)
        dx=b/deriv
        x-=dx
        if np.max(abs(dx))<3e-16:
            break
    else:
        raise ArithmeticError("Gauss quadrature failed to converge")
    w=2/((1-x*x)*deriv**2)
    return np.concatenate((-x,x[::-1])),np.concatenate((w,w[::-1]))


class DirectSimplex:
    """Integrate the original N=2 and N=3 Feynman simplices before the v-variable reduction."""
    def __init__(self, s, mass_squared, mu2, nodes, deformation):
        self.s, self.m2, self.mu2 = map(float, (s, mass_squared, mu2))
        q, weights = gauss_rule(nodes)
        u, w = (q + 1) / 2, weights / 2
        # Im[x(1-x)] >= 0, and Re[x(1-x)] > 0. With Im(t)>0 the
        # triangle's x*y=x(1-x)*t stays on the physical side of the cut.
        x = u + 1j * deformation * u*(1-u)*(1-2*u)
        dx = w * (1 + 1j * deformation*(1-6*u+6*u*u))
        t = u + 1j * deformation * u*(1-u)
        dt = w * (1 + 1j * deformation*(1-2*u))
        self.axes = {2: (x, 1-x, None, dx), 3: (x[:,None], (1-x[:,None])*t, (1-x[:,None])*(1-t), (dx*(1-x))[:,None]*dt)}
        self.log_moments = {}
        self.gamma = [float(v) for v in mp.taylor(lambda e:mp.gamma(1+e),0,5)]

    def atom(self, name):
        N, ab, exponents, p = name.split("|")
        N, p = int(N[1:]), int(p)
        a,b = map(int, ab.split(","))
        powers = tuple(map(int, exponents.split(",")))
        if N==2:
            powers=(powers[a],powers[b],0)
        else:
            c=3-a-b
            powers=(powers[a],powers[b],powers[c])
        key=(N,p,powers)
        if key in self.log_moments:
            return self.log_moments[key]
        x,y,z,weight=self.axes[N]
        # For even node counts no nodes lie on a threshold, bank or contour endpoint.
        delta=self.m2-self.s*x*y
        if np.max(delta.imag)>0:
            raise ValueError("wrong Feynman boundary")
        integrand=weight*x**powers[0]*y**powers[1]*delta**p
        if N==3:
            integrand=integrand*z**powers[2]
        log=-np.log(delta/self.mu2)
        vals=[]
        cond=[]
        for k in range(6):
            terms=integrand*log**k/math.factorial(k)
            vals.append(np.sum(terms))
            cond.append(np.sum(np.abs(terms)))
        central={k-1:sum(self.gamma[j]*vals[k-j] for j in range(k+1)) for k in range(6)}
        absolute={k-1:sum(abs(self.gamma[j])*cond[k-j] for j in range(k+1)) for k in range(6)}
        self.log_moments[key]=central,absolute
        return central,absolute


def paired_projection(graphs, forms, ev, atoms, i2, prefactor):
    """Separate signed component response to atom quadrature and binary64 arithmetic.

    Sources shared by all graphs have one atom bank. Taking absolute values per graph/helicity
    before summing also covers independent changes to those same sources. The bounds are empirical.
    """
    values = {}
    grids = [DirectSimplex(ev.s,ev.M,ev.mu2,n,l) for n,l in [(72,.7),(112,1.05),(160,.85)]]
    for atom in sorted(atoms):
        central=ev.atom_series(atom)
        estimates=[g.atom(atom) for g in grids]
        source={}
        for k in (-1,0,1,2,3,4):
            production=complex(central[k])
            nz=[complex(z[k]) for z,_ in estimates]
            scale=max(a[k] for _,a in estimates)
            # Per-axis absolute variations and a magnitude-based roundoff allowance at each source.
            source[k]=(max(abs(z.real-production.real) for z in nz),
                       max(abs(z.imag-production.imag) for z in nz),64*math.ulp(1.)*scale)
        values[atom]=(estimates[-1][0],source)
    result={}
    for tag,gamma in [('raw',0),('exp',2*mp.euler)]:
        i2_eff={m:sum(v*gamma**(m-i)/mp.factorial(m-i) for i,v in i2.items() if i<=m) for m in range(-1,8)}
        for sub in ('pure_gluon','ghost','union28'):
            acc={k:[0j,0.,0.,0.,0.] for k in range(-4,1)}
            breakdown={}
            for g,h_forms in zip(graphs,forms,strict=True):
                if sub!='union28' and g['subset']!=sub:
                    continue
                for h in h_forms:
                    for atom,ser in h.items():
                        direct,source=values[atom]
                        term=breakdown.setdefault(atom,[[0.,0.,0.] for _ in range(5)])
                        weights={m:complex(2*prefactor*sum(c*i2_eff.get(m-l,0) for l,c in ser.items())) for m in range(-8,2)}
                        for k in range(-4,1):
                            for n in range(-1,5):
                                # Derivative of 2 B*M w.r.t. the undoubled complex massive atom coefficient.
                                w=weights[k-n]
                                if not w: continue
                                dr,di,roundoff=source[n]
                                acc[k][0]+=w*complex(direct[n])
                                acc[k][1]+=abs(w.real)*dr+abs(w.imag)*di
                                acc[k][2]+=abs(w.imag)*dr+abs(w.real)*di
                                radius=(abs(w.real)+abs(w.imag))*roundoff+64*math.ulp(1.)*abs(w*complex(direct[n]))
                                term[k+4][0]+=abs(w.real)*dr+abs(w.imag)*di
                                term[k+4][1]+=abs(w.imag)*dr+abs(w.real)*di
                                term[k+4][2]+=radius
                                acc[k][3]+=radius
                                acc[k][4]+=abs(w*complex(direct[n]))
            result.setdefault(sub,{})[tag]={'two_re':[float(x[0].real) for x in acc.values()],
                'two_im':[float(x[0].imag) for x in acc.values()],
                'quadrature_abs_2Re':[float(x[1]) for x in acc.values()],
                'quadrature_abs_2Im':[float(x[2]) for x in acc.values()],
                'roundoff_allowance':[float(x[3]) for x in acc.values()],
                'sum_abs_before_cancellation':[float(x[4]) for x in acc.values()],
                'by_atom_quadrature_re_im_roundoff':breakdown}
    result["uncertainty_at_raw_atom"]={name:{str(k):list(v) for k,v in block[1].items()} for name,block in values.items()}
    return result


def production_variation(graphs, forms, ev, alternates, atoms, i2, prefactor, orders=range(-4, 3)):
    """Propagate the 34-digit production atoms' contour and step variations to every Laurent order.

    For each atom and order the largest real and imaginary changes over the alternative contours/steps
    multiply the absolute real and imaginary Born-projected weights of every graph and helicity.
    """
    sources, relative = {}, {}
    for atom in sorted(atoms):
        central = ev.atom_series(atom)
        alt = [a.atom_series(atom) for a in alternates]
        sources[atom] = {n: (max(abs(mp.re(z[n] - central[n])) for z in alt),
                             max(abs(mp.im(z[n] - central[n])) for z in alt)) for n in range(-1, 7)}
        relative[atom] = float(max(abs(z[n] - central[n]) / abs(central[n]) for z in alt for n in range(-1, 7) if central[n]))
    result = {"largest_relative_atom_change": relative}
    for tag, gamma in [("raw", 0), ("exp", 2 * mp.euler)]:
        i2_eff = {m: sum(v * gamma ** (m - i) / mp.factorial(m - i) for i, v in i2.items() if i <= m) for m in range(-1, 10)}
        for sub in ("pure_gluon", "ghost", "union28"):
            acc = {k: [mp.mpf(0), mp.mpf(0)] for k in orders}
            for g, h_forms in zip(graphs, forms, strict=True):
                if sub != "union28" and g["subset"] != sub:
                    continue
                for h in h_forms:
                    for atom, ser in h.items():
                        source = sources[atom]
                        weights = {m: 2 * prefactor * sum(c * i2_eff.get(m - l, 0) for l, c in ser.items())
                                   for m in range(min(orders) - 6, max(orders) + 2)}
                        for k in orders:
                            for n in range(-1, 7):
                                w = weights.get(k - n, 0)
                                if not w:
                                    continue
                                dr, di = source[n]
                                acc[k][0] += abs(mp.re(w)) * dr + abs(mp.im(w)) * di
                                acc[k][1] += abs(mp.im(w)) * dr + abs(mp.re(w)) * di
            result.setdefault(sub, {})[tag] = {"two_re": [float(acc[k][0]) for k in orders],
                                              "two_im": [float(acc[k][1]) for k in orders]}
    return result
