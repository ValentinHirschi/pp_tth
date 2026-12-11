"""Convention test 2: massless bubble, powers (1, 2+eps), numerator c1 (k.p)^2 + c2 (k.p)^3 + c3 (k.p)^5 (distinct
index names per factor, as in the template packages).  usage (in R/psd): psd_test2.py NAME"""
import sys
import pySecDec as psd
name = sys.argv[1]
def kp(n, off):
    return '*'.join('k(m%d)*p(m%d)' % (off + i, off + i) for i in range(1, n + 1))
num = 'c1*%s + c2*%s + c3*%s' % (kp(2, 0), kp(3, 0), kp(5, 0))
li = psd.loop_integral.LoopIntegralFromPropagators(
    propagators=['k**2', '(k+p)**2'], loop_momenta=['k'], external_momenta=['p'],
    powerlist=[1, '2+eps'], numerator=num, Lorentz_indices=['m%d' % i for i in range(1, 6)],
    replacement_rules=[('p*p', 'psq')], dimensionality='4-2*eps', regulators=['eps'])
psd.loop_integral.loop_package(name=name, loop_integral=li, requested_orders=[1], real_parameters=['psq', 'c1', 'c2', 'c3'],
    contour_deformation=True, form_threads=1)
