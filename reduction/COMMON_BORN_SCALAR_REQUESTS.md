# Five gluon-fusion graphs on a common scalar basis

At the archived 500 GeV event, four graphs with one light loop and one graph with zero light loops share 925 direct scalar integrals. Projecting all 16 helicities and three ordered colours onto the Born amplitude and adding coefficients within each flavour gives the following bare partial interferences. Each entry sums spins and colours without averaging, uses unit couplings and has units of GeV$^{-2}$. There is one massive top, $\mu=m_t=173.3$ GeV and each integrated coefficient carries the physical phase $-i/[(16\pi^2)^2m_t]$. [Projected weights and scalar kernels](../benchmarks/two-loop-family-sharing-common-born-fixture.json.gz)

| Flavour and graphs | $\epsilon^{-2}$ | $\epsilon^{-1}$ | Finite | Finite with $e^{2\gamma_E\epsilon}$ |
|---|---:|---:|---:|---:|
| $n_\ell^1$, D0934, D0938, D0937, D0939 | $-0.000150345$ | $-0.00413650$ | $-0.0110607$ | $-0.0159362$ |
| $n_\ell^0$, D0496 | $-0.00217960$ | $-0.0207945$ | $-0.0161983$ | $-0.0416566$ |

The subset contains 68 three-line integrals, 851 four-line integrals and six five-line T1 integrals. All five graphs need every request at the same kinematic point. It covers 925 of their 13,434 canonical requests. Contributions induced from higher sectors and the other planar pair D0935/D0936 lie outside this calculation. The direct terms already present in previously integrated graphs overlap with this table. Combining the table with a previous subtotal requires subtracting those terms first. [Census, separate graph results and timings](../benchmarks/two-loop-family-sharing-common-born.json)

The map uses exact rational masses and scalar products at the specified event. Integer loop-momentum transformations and numerator expansion assign requests to a common chart. Each graph's ordered-colour weights are projected with $B_h^\dagger G$ before scalar contraction. The two planar orientations have different colour directions. Their ordered vectors relative to the singlet coefficient are $(42,0,1)$ and $(0,-6/5,1)$. The nonplanar light pair has $(-6,-6,1)$ and D0496 has $(0,0,1)$. Reusing a scalar across the two flavour coefficients preserves their separate weights.

**Checks.** For the recorded inputs, the merged and graph-by-graph contractions agree exactly in rational arithmetic. The scalar values in that calculation are finite-precision physical inputs. The two assembly routes therefore test the projection and sharing. A separate test rebuilds all 925 zero-light weights from the native 16-helicity packet. It propagates the complete difference $c(\epsilon+1)(\epsilon+2)$ between the unconstrained quadratic spin-dimension fit and the affine fit through $D_s=6,8$. The raw finite shift is $-5.49\times10^{-12}$ GeV$^{-2}$, including $+2.90\times10^{-14}$ from $c\epsilon^2$. The recorded planar colour and transport variations sum in absolute value to $5.98\times10^{-13}$ GeV$^{-2}$ for the single-light subset. A common fit error remains unmeasured. This is a new physical subtotal. The T1 part uses published scalar master transports. [Native fit comparison](../benchmarks/verify-two-loop-family-sharing-fit.py)

| One-thread timing at this event | Wall time |
|---|---:|
| Re-evaluate kernels for each graph and contract 4,625 products | 3.38 s |
| Evaluate each kernel once, then contract 1,850 products in two flavour blocks | 0.76 s |
| Read the event's cached exact kernel representations and contract | 0.30 s |
| Full campaign, including all source decoding, graph maps, three-way benchmark and checks | 225 s |

The first three rows give the best of three runs from prepared projected inputs. Constructing the registry took 4.8 s and mapping a graph took 6.5–10.6 s at this event. The five-graph result uses existing low-sector reductions and T1 transports. A five-invariant analytic interpolation and a fresh full-amplitude point transport were outside this measurement.

To replay the shared contraction and then the independent native fit test from the project root, run the following commands. Both use the Python standard library.

```sh
python -B -I benchmarks/verify-two-loop-family-sharing-common-born.py
python -B -I benchmarks/verify-two-loop-family-sharing-fit.py
```
