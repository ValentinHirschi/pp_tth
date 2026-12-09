# Closed-top mass insertion and the single-heavy UV addition in gluon fusion

For one closed top flavour in $gg\to t\bar tH$, the two-loop UV counterterm is complete through its finite coefficient at the two events below. Each entry is the signed complex HV projection $2\langle B|\Delta_{\rm UV}^{(2)}\rangle/[2\langle B|B\rangle (16\pi^2)^{-2}]$, summed over 16 helicities and SU(3) colour without an initial-state average. The physical $2\operatorname{Re}$ interference is its real part. The scheme uses five-flavour MS-bar $\alpha_s$, subtracts the top at zero momentum, and renormalizes its mass, Yukawa and residue on shell.

| Event | $\mu$ | $\epsilon^{-4}$ | $\epsilon^{-3}$ | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ | Modelled absolute error at $\epsilon^0$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Authors’ 1 TeV | $m_t$ | 0 | −4 | 14.561268 − 6.670210i | −75.825532 + 3.809855i | **50.269418 − 1.893157i** | 7.484e−5 |
| Authors’ 1 TeV | 1 GeV | 0 | −4 | 97.197843 − 6.670210i | −1230.249309 + 141.610691i | **9929.245430 − 1668.315404i** | 5.5222e−4 |
| Archived 500 GeV | $m_t$ | 0 | −4 | 11.241842 − 11.671638i | −0.954286 + 7.903396i | **58.095751 + 2.434174i** | 5.446e−5 |
| Archived 500 GeV | 1 GeV | 0 | −4 | 93.722230 − 11.671638i | −1083.138948 + 248.573705i | **8038.479841 − 2641.682585i** | 5.5833e−5 |

The bare two-loop $2\langle B|M^{(2)}_{n_h}\rangle$ at these events has no archived or native input. The full UV-renormalized coefficient requires adding that missing bare interference. Both have an explicit missing status and a null value in the report. The one-loop square is a separate double-virtual contribution. [Signed coefficients at full precision](golden.json) · [One-loop square](../../../ONE_LOOP_SQUARED.md)

## Replay

From the repository root, run the checker with Python 3.10 or newer. It reads only tracked files and uses the standard library.

```sh
python -B benchmarks/renormalization/gg-heavy-mass-insertion/check.py
```

The Rust assembly recomputes the Born spin/colour projection, analytic light loop, UV constants and their Laurent products. It writes each counterterm kind, all four error budgets, signed helicity projections and depth controls. A fresh Feynman-parameter control run takes about half a second after compilation. The following commands use the pinned native projections.

```sh
work=$(mktemp -d)
cargo run --locked --release --example gg_heavy_mass_insertion_controls -- "$work/controls.json"
cargo run --locked --release --example gg_heavy_mass_insertion_assembly -- \
    --controls "$work/controls.json" --out "$work/ledger.json"
python -B benchmarks/renormalization/gg-heavy-mass-insertion/check.py --report "$work/ledger.json"
```

Running the assembly without arguments writes the report to standard output. The Python checker independently contracts the colour/helicity vectors, evaluates the light loop and two-loop constants, shifts the scales, and recombines the six UV kinds. It checks the result against the unmodified producer golden. With access to the original campaign, `--verify-originals REPO` also verifies the original packets, binaries and producer hash log, and compares every compacted physics field to its original JSON value. [SHA-256 manifest](manifest.json) · [Fixed-event inputs](inputs.json)

## Internal mass derivative

$D=m\,\partial/\partial M|_{M=m}$ acts on **every internal top propagator** at fixed external momenta, on-shell external spinors and polarizations, $\mu$, unit Yukawa and unit QCD coupling. The native generation selects the 26 diagrams whose loop edges all carry a top quark, out of 164 generated one-loop graphs. It differentiates numerator masses, raises each loop top denominator with coefficient $2a_i m^2$ for original power $a_i$, and differentiates the open-line tree top denominators. The total agrees with the sum of these three operations. The seven classes consist of six open-H graphs, six boxes, two each of the $S,R_1,R_2$ triangles and four each of the two ordered Compton classes.

| Event | $2\langle B|B\rangle$ [GeV⁻²] | $DM_h^1$ at $\epsilon^0$ | $DM_h^1$ at $\epsilon^1$ | $DM_h^1$ at $\epsilon^2$ |
| --- | ---: | ---: | ---: | ---: |
| 1 TeV | 0.0003257336983734005 | −0.01213710 − 0.00168942i | −0.03160561 − 0.00857041i | +0.00226690 − 0.01027285i |
| 500 GeV | 0.005490147233293807 | −0.01238022 + 0.00342939i | −0.02775833 + 0.00844239i | −0.04499232 − 0.00077964i |

The derivative columns are $2\langle B|DM^1_h\rangle/2\langle B|B\rangle$ at $\mu=m_t$, including one factor $\ell=1/(16\pi^2)$. The benchmark masses are 175 GeV and 173.3 GeV respectively. The double pole is zero. The simple-pole cancellation leaves residuals of $4.10\times10^{-19}$ and $1.30\times10^{-18}$ GeV⁻². The original native field named `born_2BB_hv` held $\langle B|B\rangle$. The compact fixture calls it `born_spin_colour_sum` and the checker contracts the Born colours to verify the factor of two.

## What enters the finite term

Write $F=M^1_{\rm full}(n_l=5,n_h=1)$, $L=M^1_{\rm light}$, $H=M^1_h$, $G=F-5L-H$, and $D_h=DM^1_h$. The one-loop pieces in the unit-$n_h$ UV addition are $\ell[z_h G+z_g H+\delta^1 D_h]$. Here $z_h=(4/3)T_F A/\epsilon$, $z_g=2z_0+2\delta^1$, $z_0=-11/\epsilon$ in SU(3), and $A=e^{\gamma_E\epsilon}\Gamma(1+\epsilon)(\mu^2/m_t^2)^\epsilon$. The two Born pieces are $\ell^2[(Z^2)_{n_h}B+\delta^2_{n_h}DB]$. The terms $Z_h^1\delta^1DB$ and $(\delta^1)^2D^2B/2$ are structurally zero in this monomial. [Counterterm operator](../../../src/renormalization/two_loop.rs) · [Closed-top gluon residue](../closed-top-gluon-residue.md)

**All three one-loop factors have at most a simple pole.** Consequently, $G$, $H$ and $D_h$ through $\epsilon^1$ suffice for the finite UV coefficient at either scale. Their $\epsilon^2$ coefficients have identically zero response in every row displayed above. The checker and Rust report repeat the convolution at one-loop depths +1 and 0. Depth +1 reproduces every row. At depth 0 the finite row is null. Suppressing the derivative input entirely gives a labelled known-terms subtotal and a missing complete sum. Bare one-loop amplitudes at $\mu'=1$ GeV use $(\mu'^2/m_t^2)^\epsilon$ and the UV constants are reevaluated at that scale.

| Event, $\mu=m_t$ | $G$ at $\epsilon^1$ | $G$ at $\epsilon^2$ | $\ell\delta^1D_h$ at $\epsilon^{-1}$ | $\ell\delta^1D_h$ at $\epsilon^0$ |
| --- | ---: | ---: | ---: | ---: |
| 1 TeV | +0.02886414 − 0.06676930i | +0.27640879 − 0.00511006i | +7.666453 + 1.067133i | +30.185768 + 6.836382i |
| 500 GeV | +0.36780216 + 0.18431221i | +0.54475049 + 0.35034000i | +7.820026 − 2.166188i | +27.960382 − 8.220925i |

The $G$ values are divided by $2\langle B|B\rangle$. The last two columns use the two-loop normalization of the first table. Setting $D_h$ to zero, reversing its sign, varying the Yukawa, varying $\mu$ along with $M$, or dropping the open-line propagator insertion changes the finite counterterm. At $\mu=m_t$ the smallest of these shifts is 1.747 (1 TeV) or 3.436 (500 GeV).

## Numerical checks and their scope

- **26 graphs at integrand level.** Every native projection was compared with a five-point mass difference at three fresh loop momenta in each of spin dimensions 5 and 7. The worst relative discrepancies are $1.05\times10^{-9}$ (1 TeV) and $1.21\times10^{-5}$ (500 GeV). At 500 GeV the box D113 has a finite-difference step change of $1.37\times10^{-4}$ and a central-integrand discrepancy of at most $1.09\times10^{-12}$ over the event. These checks precede integration.
- **14 graphs after integration.** The open-H and both ordered Compton classes use explicit open-line currents, Feynman-parameter quadrature and a fresh mass variation. Dotted parameter integrands plus differentiated rational weights agree with a five-point difference of the complete blocks to $2.02\times10^{-11}$ of the block maximum. The native and control derivatives differ by at most $2.85\times10^{-12}$ on the same normalization. The two control routes share rational tensor coefficients, external states, quadrature tools and the open-H on-shell triangle value. The twelve box/triangle graphs have native reductions and integrand checks. These two control routes cover the other fourteen.
- **One-loop amplitudes.** The central $H$ agrees through $\epsilon^1$ with the separately decomposed mixed-flavour calculation to $3.63\times10^{-13}$ relative. MadLoop independently anchors its finite part and the signed gauge subtraction through $\epsilon^0$. At 1 TeV, the signed full renormalized packet through $\epsilon^1$ also agrees with the authors’ tensor projection to $2.0\times10^{-14}$ GeV⁻² with $\ell$ stripped. The tensor calculations share the published scalar measurements. The 500 GeV positive gauge orders come from the native full packet and flavour subtraction. [Mixed-flavour reference](../../two-loop-complete-mixed-gg.json) · [MadLoop subtraction](../gg-gauge-one-loop.md) · [Authors’ tensor comparison](../../full-gluon-ancillary-complex.json)

## Conditional errors

The report propagates each quoted source coefficient at its own scale. A full-packet error carries $z_h$, a central-heavy error carries the combined signed weight $z_g-z_h$, a derivative error carries $\delta^1$, and a light error carries $-5z_h$. The scale shift enters these weights before taking absolute values. The model adds absolute responses across source coefficients. Its totals are conditional numerical estimates.

| Event, $\mu$ | Full-packet scalar | Full numerator roundoff | Heavy central | Heavy derivative | Total at $\epsilon^0$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 TeV, $m_t$ | 3.49e−5 | 7.65e−7 | 2.25e−5 | 1.67e−5 | 7.484e−5 |
| 1 TeV, 1 GeV | 3.49e−5 | 2.97e−5 | 2.55e−4 | 2.33e−4 | 5.5222e−4 |
| 500 GeV, $m_t$ | 5.44e−5 | 1.34e−9 | 8.74e−9 | 6.40e−8 | 5.446e−5 |
| 500 GeV, 1 GeV | 5.44e−5 | 1.18e−7 | 1.45e−7 | 1.18e−6 | 5.5833e−5 |

The original assembly included the heavy central error inside the gauge subtraction. The release combines its two uses with their signed factor $z_g-z_h$ and adds all source responses for each output power. The totals also include full projection roundoff (at most $1.4\times10^{-12}$) and the analytic light comparison (at most $4.4\times10^{-14}$). The latter combines the discrepancy against the numerical light packet, its quoted scalar-weight error and a binary64 allowance at the packet's scale. The full-packet scalar input at $\epsilon^1$ supplies the dominant uncertainty at 500 GeV. The large packet uncertainty at $\epsilon^2$ applies to the reported gauge diagnostic at that order.

The heavy central and derivative errors each combine propagated scalar errors, projection roundoff and the numerator response to one binary64 epsilon. The original native export retained only their sum for each coefficient. At 1 TeV the heavy driver fits the authors' eight finite-regulator measurements. At $\epsilon^1$ and $\epsilon^2$, respectively, decimal input rounding gives maximum scalar errors of $1.195\times10^{-10}$ and $1.144\times10^{-6}$, divided by $\max(1,|I|)$. The corresponding maxima from twice the largest leave-one-regulator-out change are $6.009\times10^{-14}$ and $5.724\times10^{-10}$. These maxima refer to the 82 input columns before contraction. [Published-boundary fit diagnostics](../../full-virtual-buccioni.json)

At 500 GeV the solution records 107 working bits and two verified digits. Across its 82 columns the largest total scalar errors divided by $\max(1,|I|)$ are $4.702\times10^{-9}$ at $\epsilon^1$ and $4.502\times10^{-5}$ at $\epsilon^2$. The local transport contributions included in those totals reach $2.321\times10^{-20}$ and $4.444\times10^{-20}$ respectively. The inherited boundary uncertainty dominates at both orders. The stored bases reach $\epsilon^3$ and $\epsilon^2$ respectively. The actual central and derivative projections through $\epsilon^2$ required masters through $\epsilon^2$ at both events.

The full packet uses the conditioned 1 TeV scalar fit and elementary positive orders, or the 500 GeV hybrid OneLOop, elementary and transported inputs. The error model takes the quoted source errors and the Born projection as supplied. Graph holdout or integration checks, possible common scalar systematics, the decimal/binary64 kinematic offset, and the rounding of the final UV sum have no additional fitted uncertainty in these totals. No unrestricted higher-depth error or CDR result is inferred. [One-loop packet sources and depth checks](../../../ONE_LOOP_SQUARED.md)

## Production provenance

The archived native calculation took 104.363 s wall time (100.397 s CPU) and reached 95,232 KiB maximum RSS. The compact fixture retains the graph inventory, integrand diagnostics, seven class projections and the central and derivative amplitudes for each helicity/colour. The original producer controls and assembly were separately replayed. All control fields matched except seven measured times, and both the assembly and golden JSON matched byte for byte. The release updates the uncertainty breakdown and the depth/missing-input diagnostics. A separate independent review of the complete numerical ledger was pending at the time of this release.

The original native driver had SHA-256 `37b6e0ffa17526bb0a75c0bcd2b57135128bb2d3a36ffef3291334eab83da49d` and its output packet has SHA-256 `8980d323c433d3562c83c2e7f8600fc840288bd64efb7ca6c901cfdee7eb1243`. Its build used the shared mass-insertion implementation before the adaptive finite-difference step for the integrand diagnostic. The released native example uses the same central, numerator, tree and dotted calculation, accepts explicit hash-verified input paths and labels both Born normalizations. New graph-level step diagnostics may differ from the archived run. [Native driver](../../../examples/native_campaign_gg_heavy_mass_insertion.rs) · [Assembly](../../../examples/gg_heavy_mass_insertion_assembly.rs) · [Block controls](../../../examples/gg_heavy_mass_insertion_controls.rs) · [Source hashes](manifest.json)

For an optional regeneration, the preparation command downloads the three original measurement files at the immutable authors’ revision and extracts the 500 GeV gluon solution from the tracked transport archive. Pass `--published-boundary PATH/TO/one_loop_amflow` to use local measurement files. The lightweight `--check-inputs` entry verifies all hashes, the 500 GeV chart, channel, ordered master count and depth. Regenerating the graph projections requires the native Symbolica setup. [Published measurement files](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow)

```sh
work=$(mktemp -d)
python -B benchmarks/renormalization/gg-heavy-mass-insertion/prepare_native.py "$work/scalars"
cargo run --locked --release --example native_campaign_gg_heavy_mass_insertion -- --check-inputs "$work/scalars"
benchmarks/with-symbolica cargo run --locked --release --example native_campaign_gg_heavy_mass_insertion -- \
    "$work/native.json" --inputs "$work/scalars"
cargo run --locked --release --example gg_heavy_mass_insertion_controls -- "$work/controls.json"
cargo run --locked --release --example gg_heavy_mass_insertion_assembly -- \
    "$work/native.json" "$work/controls.json" "$work/ledger.json"
python -B benchmarks/renormalization/gg-heavy-mass-insertion/check.py --report "$work/ledger.json"
```
