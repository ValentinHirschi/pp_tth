# Factorized single-light top current in gluon fusion

This package selects the 33 directed two-loop graphs in which a closed massless-quark loop on the incoming gluon vertex multiplies the one-loop open-top current in `gg → tt̄H`. The three light factors are the bubble and the two triangle orientations. Each attaches to the same eleven top-current corrections. Two of the 33 stable IDs already occur in the published 70-graph selection. The other 31 represent 155 labelled massless-flavour assignments.

## Generate the inputs

The selection uses the published flavour-orbit checker's normalized native routes and the full and one-flavour inventories at exactly their registered SHA-256 digests. The numerical calculation requires Python, NumPy, SymPy and mpmath. Run from the repository root with a fresh output path.

```sh
python -B benchmarks/gg-factorized-top-current/inventory.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B benchmarks/gg-factorized-top-current/generate.py --point archived --out /tmp/archived-top-current.json.gz
```

The generation writes individual Born projections, the complex helicity- and colour-summed weights before kernel contraction, and the dimensionful massive one-loop kernel sets. At 500 GeV there are eleven sets; at the supplied rational points the two outgoing top energies coincide and six distinct sets suffice. Each propagator uses the Feynman +i0 prescription. Four-dimensional external helicities, the HV internal algebra, explicit SU(3) generators and native graph weights give the bare, unaveraged $2\operatorname{Re}\sum_{h,c}B^* M$ per light flavour. Each loop contributes $(i/16\pi^2)(\mu^2)^\epsilon d^Dk/(i\pi^{D/2})$, $D=4-2\epsilon$, with $iM=\sum\mathrm{diagrams}$ and unit $g_s=|g_{Htt}|$. Physical polarizations use the opposite beam as reference. The two output measures are the raw series and its product with $\exp(2\gamma_E\epsilon)$.

The archived event has $\sqrt{s}=500$ GeV, $m_t=173.3$ GeV and $m_H=125$ GeV. The default scale is $\mu^2=m_t^2$. `--mu2 1` selects 1 GeV². `--point le4` and `--point q5zr` read the accompanying momenta and rational masses and invariants. `--scope shared` runs only the two common self-energy graphs, with their native weights. A prepared kernel file can be reused at the same event and quadrature order for a scale or polarization check.

## Independent controls

The two shared graph IDs end in `766e614` and `c9f701e`. The closed-form calculation contracts an analytic massless vacuum polarization with a massive one-loop quark self-energy expressed through a tadpole and a Gauss hypergeometric function. Its physical continuations are $(-s-i0)^{-\epsilon}$ and $Q^2/m_t^2+i0$ in the hypergeometric function. It covers both scales at 500 GeV and both rational events. The short-graph benchmark previously measured the first three cases.

A separate physical-current assembly computes each of three colour-dressed light tensors and eleven open-top tensors once. It combines these into all 33 directed products. The two assembly orders share physical integrals. The MadLoop control adds an independent one-loop implementation. It generates `d d~ → t t~ H` with `set(loop_pdgs)==set([6,21])`, two Born diagrams, eleven loop diagrams, six R2 diagrams and 32 UV diagrams. Modes 2 and 3 zero the UV couplings while retaining `R2_GQQ`, `R2_QQQ`, `R2_QQT` and `R2_TTH`. The independent control covers the real and imaginary projections through the finite order of the open-top current. The two-loop light vertex is outside this filter.

```sh
python -B benchmarks/gg-factorized-top-current/shared_analytic.py --out /tmp/shared-top-current.json.gz
python -B benchmarks/gg-factorized-top-current/madloop_control.py /path/to/MG5_aMC_v3_7_0/bin/mg5_aMC /tmp/fresh-madloop-top --jobs 1
python -B benchmarks/gg-factorized-top-current/physical_current.py --point archived --kernels /tmp/archived-top-current.json.gz --out /tmp/archived-current-grid.json.gz
```

The finite 31-graph result is provisional pending independent scientific review. The original integrations, alternate contraction and control receipts are being prepared for public replay.

## Independent box-moment check

At the archived 500 GeV event, three native light structures share an infrared-finite box with two massive and two massless propagators. The standalone checker reconstructs its dimensionful Feynman quadratic from each route and the physical four-momenta. It compares direct integration of $Q^{-2-\epsilon}$ with an integration-by-parts reduction to $Q^{-1-\epsilon}$ and its four triangle faces. Both routes use the Feynman $Q-i0$ boundary. The fixture contains every complex coefficient through Taylor order four for all 20 simplex monomials of degree three. The maximum individual relative difference is 8.34e−13 at order zero and 8.12e−12 over the five orders. Its denominator is the absolute value of the corresponding reduced moment. This check concerns a single scalar integral family.

```sh
p=benchmarks/gg-factorized-top-current
python -B -I "$p/box_moments.py" --controls
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -I "$p/box_moments.py" --regenerate /tmp/fresh-native-box-moments.json.gz
```

The first command uses the Python standard library. The second derives both quadratures from the archived native propagators and requires NumPy, SymPy and mpmath. The four corruption checks change a physical threshold, remove a moment, exchange moments while preserving their sum and reverse one calculation’s complex boundary. [Scalar moment data](fixtures/box-moments.json.gz)
