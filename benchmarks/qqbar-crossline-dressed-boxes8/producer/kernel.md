# Dressed-line one-loop kernel: interface (pilot QQ-NL1-CROSS8)

What it computes: the Laurent coefficients (eps^-4..eps^2) of
  pref * b'(eps) * int d^Dk/(i pi^{D/2}) N(k; D) / prod_i D_i^{nu_i(eps)},   D_i = -(k+q_i)^2 + m_i^2 - i0,
for ONE loop with integer powers except one massless line at power 1+eps (metric part of a light-quark
bubble insertion) or 2+eps (longitudinal part), at a fixed real phase-space point, raw measure
(mu^2 = 1 GeV^2; scale and exp measure are transported analytically afterwards).

## Inputs
- props: list of {q (4-vector, GeV), m (GeV), nu = (integer part, eps coefficient)}; any number of lines
  (tested: 2, 3, 4; boxes with one massive top line, thresholds above and below).
- numerator: two Dirac traces as slot lists (src/numer.py): D-dimensional gluon indices, loop-momentum slots,
  constant 4x4 matrices, 4-dimensional labelled arrays (Born string, gamma^beta). HV is exact in D
  (tilde-gamma bookkeeping, (D-4)^c cycles). Output table {rank r: {Feynman-parameter monomial: polynomial in D}}.
  Built from a census route automatically for the q qbar boxes (src/amp.py: build, build_longW).
- settings: grid n per sector variable, node map (quintic, default), deformation strength lam (default 8),
  eps circle (K, rho), decomposition strategy.

## Outputs
- function values on the eps circle and Laurent coefficients; per-sector diagnostics (min |F|, sign of Im F on
  the contour), number of sectors, nearest eps where an integrated subtraction or a power integral is
  singular (the circle radius must stay well inside it).

## Method and validity
- Feynman parameters, primary sectors + iterated sector decomposition (minimal hitting sets), first-order endpoint
  subtraction of every t_j^(-1+B eps) direction with analytically integrated terms, contour deformation
  z = t - i lam t(1-t) dF/dt / scale applied consistently to all occurrences, exact Jacobian.
- Valid when every sector exponent is >= -1 with a nonzero eps part at -1 (log-type soft/collinear
  singularities). NOT valid (refuses) for t^(-2+B eps) directions: power-like regions, e.g. the direct
  longitudinal box with a massless quark propagator vanishing linearly in the soft region; there the
  Ward-reduced form must be used (done here) or second-order subtraction added.
- Requires a real Euclidean-or-physical point where the deformation clears all thresholds; diagnosed by
  min |F| on the contour.
- Not a reduction: no IBP, no master integrals; any numerator rank (tested to rank 2 after shift).

## Use for gluon-channel beam-vertex graphs
- Same interface if the gg graph is written as a one-loop integrand with the dressed gluon line (1+eps / 2+eps)
  and two trace strings (or one trace times the gluon polarisation sums / Born projector, needs a third string
  type: the numerator engine handles two traces; a three-gluon vertex is a constant-index tensor slot that has
  to be added).  Longitudinal parts attached to a three-gluon vertex do not reduce by the abelian Ward identity
  alone (ghost-like remainders); the power-like soft region must be checked per graph (window test in pair.window).

## Cost (measured, this host, one single-thread worker, loaded machine)
See the milestone 'costs' block: per graph per event about 1-2 CPU minutes (metric box at n = 80, 10 sectors,
24 eps points); longitudinal (Ward-reduced) under 1 s; table construction under 1 s.
