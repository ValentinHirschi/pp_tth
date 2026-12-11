"""Convention test of pySecDec 1.6.6 (generation only here): massless bubble, powers (1, 1+eps) and (1, 2+eps),
numerator 1 and k.p, to fix the prefactor/sign map E = exp(+i pi N_nu) J_psd (E = Euclidean-sign integral).
usage: psd_test.py NAME  (run inside R/psd/)"""
import sys
import pySecDec as psd
name = sys.argv[1]
li = psd.loop_integral.LoopIntegralFromPropagators(
    propagators=['k**2', '(k+p)**2'], loop_momenta=['k'], external_momenta=['p'],
    powerlist=[1, '1+eps'], numerator='c0 + c1*k(mu)*p(mu) + c2*k(mu)*k(mu)*k(nu)*p(nu)', Lorentz_indices=['mu', 'nu'],
    replacement_rules=[('p*p', 'psq')], dimensionality='4-2*eps', regulators=['eps'])
psd.loop_integral.loop_package(name=name, loop_integral=li, requested_orders=[1], real_parameters=['psq'],
    complex_parameters=['c0', 'c1', 'c2'], contour_deformation=True, form_threads=1)
