# Factorized single-light top current in gluon fusion

This package selects the 33 directed two-loop graphs in which a closed massless-quark loop on the incoming gluon vertex multiplies the one-loop open-top current in `gg → tt̄H`. The three light factors are the bubble and the two triangle orientations. Each attaches to the same eleven top-current corrections. Two of the 33 stable IDs already occur in the published 70-graph selection. The other 31 represent 155 labelled massless-flavour assignments.

## Generate the inputs

The selection uses the published flavour-orbit checker's normalized native routes and the full and one-flavour inventories at exactly their registered SHA-256 digests. The numerical calculation requires Python, NumPy, SymPy and mpmath. Run from the repository root with a fresh output path.

```sh
python -B benchmarks/gg-factorized-top-current/inventory.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B benchmarks/gg-factorized-top-current/generate.py --point archived --out /tmp/archived-top-current.json.gz
```

The generation writes individual Born projections, the complex helicity- and colour-summed weights before kernel contraction, and the eleven dimensionful massive one-loop kernel sets. Each propagator uses the Feynman +i0 prescription. Four-dimensional external helicities, the HV internal algebra, explicit SU(3) generators and native graph weights give the bare, unaveraged $2\operatorname{Re}\sum_{h,c}B^* M$ per light flavour. Each loop contributes $(i/16\pi^2)(\mu^2)^\epsilon d^Dk/(i\pi^{D/2})$, $D=4-2\epsilon$, with $iM=\sum\mathrm{diagrams}$ and unit $g_s=|g_{Htt}|$. Physical polarizations use the opposite beam as reference. The two output measures are the raw series and its product with $\exp(2\gamma_E\epsilon)$.

The archived event has $\sqrt{s}=500$ GeV, $m_t=173.3$ GeV and $m_H=125$ GeV. The default scale is $\mu^2=m_t^2$. `--mu2 1` selects 1 GeV². `--point le4` and `--point q5zr` read the accompanying momenta and rational masses and invariants. `--scope shared` runs only the two common self-energy graphs, with their native weights. A prepared kernel file can be reused at the same event and quadrature order for a scale or polarization check.

The finite 31-graph result is provisional pending independent scientific review. The original integrations, alternate contraction and control receipts are being prepared for public replay.
