# Six light boxes with the sector-151 integrals at 500 GeV

Adding 309 disjoint massive factorised keys to the 1,740-key result below gives a raw finite subtotal of **−0.015150983683 GeV⁻²** per light flavour on 2,049 integrals. The cumulative replay checks the sector-151 nonplanar and separate zero-light overlaps on both stored boundaries. [2,049-key signed replay](massive-factorised/README.md)

The 63 additional five-propagator integrals bring the direct, bare Born interference of D0934–D0939 to **−0.01542013011 GeV⁻² per light flavour** at the archived 500 GeV event. The calculation now covers 1,740 distinct scalar requests and 7,950 nonzero graph–integral pairs. It sums 16 helicities and all colours in the ’t Hooft–Veltman scheme, with unit couplings, no initial-state average and μ = mₜ = 173.3 GeV. The table uses the s4 boundary. The last column multiplies the whole Laurent series by exp(2γ_E ε) before taking its finite part. [1,677-request calculation and conventions](README.md)

| Contribution | Raw finite (GeV⁻²) | Finite with exp(2γ_E ε) (GeV⁻²) |
| --- | ---: | ---: |
| D0934 + D0938 on the 63 integrals, new planar contribution | +0.000159884103112 | +0.000051382273079 |
| D0937 + D0939 on the same integrals, included in the sector-151 release | −0.000104070303315 | −0.000134392038809 |
| Total increase over the 1,677-request six-box subtotal | +0.000055813799797 | −0.000083009765729 |
| **Six light boxes on 1,740 distinct integrals** | **−0.015420130112460** | **−0.020804301594107** |
| D0496 on the 63 integrals, separate zero-light control | +0.000696543191076 | −0.000213716677729 |

The 1,740-request raw Laurent coefficients in GeV⁻², from ε⁻⁴ to ε⁰, are 0, −0.0000580787279541, −0.000310678686236, −0.00447168766269 and −0.01542013011246. D0935 and D0936 have zero direct weight on these 63 integrals. One further sector-151 request in the census is a previously counted corner. Combining the earlier six-box and sector-151 records gives the planar row as the additional contribution. The nonplanar and D0496 rows reproduce the direct native part of the independent sector-151 assembly at both boundaries and all five orders. Weights induced from higher sectors belong to that separate assembly. [Sector-151 reduction](../../reduction/NONPLANAR_SECTOR151.md)

## Verification

The 63 pairs of complex planar weights for each graph were computed in two orders. One route changed variables in the native helicity numerators and then applied the Born projector. The other reread all 48 helicity and colour components per graph, projected them at the native routing, and then changed variables. All 504 real rational coefficients agree exactly. The two calculations use the same original numerator fits. Restoring the cached common map also reproduced all 11,739 graph and integral entries of the earlier seven-graph fixture, including absent entries.

The scalar integrals come from the fixed-chart sector-151 reduction onto published T1 master rows 7, 8, 17, 20, 43 and 44. The regenerated 571-integral table has the SHA-256 recorded in the sector-151 manifest. The replay verifies the census, both planar weight sequences, the separate nonplanar light and zero-light controls, and equality of the graph-by-graph and shared-scalar sums. Tests with an altered planar coefficient, a duplicated corner and an exchanged flavour each failed the corresponding check. [Scalar-table manifest](../../reduction/fixtures/two-loop-gg-sector151-manifest.json)

For the four light graphs in the increment the raw finite s4 − s0 difference is +1.95×10⁻³¹ GeV⁻². Propagating the s4 scalar errors after summing all graph weights on each integral gives 4.80×10⁻²⁷ GeV⁻² raw and 5.05×10⁻²⁷ GeV⁻² with the exponential. These values cover the transport on the 63 integrals. A common bias in the native numerator fits has no measured bound. The seven-graph census, which includes D0496, still has 10,981 requests without evaluated kernels, plus 1,672 certified scaleless requests.

## Replay and cost

From the repository root, the Python standard library suffices to reproduce the signed result, its poles and the error propagation.

```sh
python -B -I benchmarks/six-light-boxes/sector151.py
```

To compare the portable extract against a freshly reconstructed full scalar table, run the following commands from the repository root. The two scalar stages reuse the archived transports at the same event.

```sh
out=$(mktemp -d)
uv run --offline --no-project --with mpmath --with numpy python -B reduction/cluster/sector151_tables.py "$out/tables-500.json.gz" --workers 6
uv run --offline --no-project --with mpmath --with numpy python -B reduction/cluster/sector151_scalars.py "$out/tables-500.json.gz" "$out/scalars-500.json.gz"
python -B -I benchmarks/six-light-boxes/sector151.py --scalars "$out/scalars-500.json.gz"
```

At the archived event, 32 regulator probes and reconstruction of the reduction table took 13.7 s on six workers. Applying the table to both transported boundaries for all 571 scalar integrals took 9.8 s. Loading the previously computed common numerator map took 30.7 s. Canonicalising the graph weights and checking the older 1,677 requests took 22.2 s. The alternative planar projection took 50.7 s for both graphs, including 25.1 s to read the native helicity and colour inputs. The portable contraction takes under one second on the same host. The sector-151 study measures the cost of rebuilding its reduction at additional fixed rational kinematics. A new phase-space point for these six-box amplitudes would also require new numerator fits and compatible scalar transports. [Per-chart reduction timings](../../reduction/NONPLANAR_SECTOR151.md)
