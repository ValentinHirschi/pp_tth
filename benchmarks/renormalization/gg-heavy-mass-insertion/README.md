# Closed-top mass insertion and the single-heavy UV addition in gluon fusion

For one closed top flavour in $gg\to t\bar tH$, the two-loop UV counterterm is complete through its finite coefficient at the two events below. Each entry is the signed complex HV projection $2\langle B|\Delta_{\rm UV}^{(2)}\rangle/[2\langle B|B\rangle (16\pi^2)^{-2}]$, summed over 16 helicities and SU(3) colour without an initial-state average. The physical $2\operatorname{Re}$ interference is its real part. The scheme uses five-flavour MS-bar $\alpha_s$, subtracts the top at zero momentum, and renormalizes its mass, Yukawa and residue on shell.

| Event | $\mu$ | $\epsilon^{-4}$ | $\epsilon^{-3}$ | $\epsilon^{-2}$ | $\epsilon^{-1}$ | $\epsilon^0$ | Modelled absolute error at $\epsilon^0$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Authors’ 1 TeV | $m_t$ | 0 | −4 | 14.561268 − 6.670210i | −75.825532 + 3.809855i | **50.269418 − 1.893157i** | 7.484e−5 |
| Authors’ 1 TeV | 1 GeV | 0 | −4 | 97.197843 − 6.670210i | −1230.249309 + 141.610691i | **9929.245430 − 1668.315404i** | 5.5222e−4 |
| Archived 500 GeV | $m_t$ | 0 | −4 | 11.241842 − 11.671638i | −0.954286 + 7.903396i | **58.095751 + 2.434174i** | 5.446e−5 |
| Archived 500 GeV | 1 GeV | 0 | −4 | 93.722230 − 11.671638i | −1083.138948 + 248.573705i | **8038.479841 − 2641.682585i** | 5.5833e−5 |

The full bare two-loop $2\langle B|M^{(2)}_{n_h}\rangle$ and its UV-renormalized sum remain open. A separate benchmark now gives the bare contribution of 33 single-heavy graphs with a closed s-channel vertex and an open one-loop top current at both events. The null fields here refer to the full coefficient. The one-loop square is a separate double-virtual contribution. [Bare 33-graph interference](../../gg-single-heavy-open-current/README.md) · [Signed UV coefficients](golden.json) · [One-loop square](../../../ONE_LOOP_SQUARED.md)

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

Running the assembly without arguments writes the report to standard output. The Python checker independently contracts the colour/helicity vectors, evaluates the light loop and two-loop constants, shifts the scales, and recombines the six UV kinds. It also computes six signed class currents from the momenta, tests the two-scale renormalization group identity, and perturbs the one-loop inputs at $\epsilon^2$. It checks the result against the unmodified producer golden. With access to the original campaign, `--verify-originals REPO` also verifies the original packets, binaries and producer hash log, and compares every compacted physics field to its original JSON value. `--report FILE` checks the signed rows and strict upper bounds on every reported residual. It recognizes the immutable original assembly by SHA-256 and recomputes the superseding uncertainties from the released inputs. Every other supplied report must include the complete release error budget and missing-input statuses. [Verification receipt](verification.json) · [SHA-256 manifest](manifest.json) · [Fixed-event inputs](inputs.json)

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
- **Rust integrated controls for 14 graphs.** The open-H and both ordered Compton classes use explicit open-line currents, Feynman-parameter quadrature and a fresh mass variation. Dotted parameter integrands plus differentiated rational weights agree with a five-point difference of the complete blocks to $2.02\times10^{-11}$ of the block maximum. The native and control derivatives differ by at most $2.85\times10^{-12}$ on the same normalization. The two control routes share rational tensor coefficients, external states, quadrature tools and the open-H on-shell triangle value.
- **20 graphs in six independently integrated class sums.** A separate Python calculation constructs Weyl spinors, polarization vectors, SU(3) colour traces, and Feynman-parameter integrals directly from the event. It computes open-H (6), both Compton classes (4 each) and all three triangle classes (2 each) through $\epsilon^2$. Two five-point stencils on six distinct displaced masses give a Richardson-extrapolated derivative at fixed external states. The largest signed central/derivative differences divided by the largest class coefficient are $2.01\times10^{-12}$ / $8.96\times10^{-12}$ at 1 TeV and $1.81\times10^{-11}$ / $1.06\times10^{-8}$ at 500 GeV. The latter derivative is the $S$ triangle near its two-top threshold. The six boxes (`D104`, `D105`, `D112`, `D113`, `D120`, `D121`) have an integrated *central* check at $\epsilon^0$ from MadLoop's closed-H projection after subtracting the independently calculated Compton and triangle terms. Relative differences are $3.42\times10^{-11}$ and $1.63\times10^{-11}$. An independent integrated box mass derivative remains open. [Fixed-sign current calculation](independent_currents.py) · [MadLoop closed-H projections](../../oracle/two_loop_gg/closed_higgs_colours.csv)
- **Signs.** The ordered basis is $T^aT^b,T^bT^a,\delta^{ab}\mathbf1$ with $[T^a,T^b]=if^{abc}T^c$. The signed Higgs–two-gluon trace multiplies $r^\mu p^\nu-(r\!\cdot\!p)g^{\mu\nu}$ and its dimensionless low-energy form factor is $+8T_F\ell/3$ for unit Yukawa, with $\ell=1/(16\pi^2)$. Reversing the beam order reverses the commutator in the $R$ triangles. The calculations of both the central currents and their derivatives finish before the checker reads a reference amplitude. The initial review determined a phase from each native central ratio, all $+1$. The public replay fixes the signs in the currents themselves. Inverting a single reference class in either its central or derivative projection triggers that class's comparison at both events, covering 24 separate sign tests. [Signed coefficients and residuals](verification.json)
- **Scale identity.** Writing $C$ for the displayed UV series, $L=\log(\mu^2/m_t^2)$ and $H_{\rm ref}=2\langle B|M_h^1(m_t)\rangle/(2\langle B|B\rangle\ell)$, the two scales obey $C(\mu)=e^{2\epsilon L}C(m_t)+2\beta_0^{\rm pure}(e^{2\epsilon L}-e^{\epsilon L})H_{\rm ref}/\epsilon$, with $\beta_0^{\rm pure}=11$. Keeping the measured heavy simple-pole residual, the separate ledger review found a maximum absolute residual $3.64\times10^{-12}$ across both events. The largest signed UV discrepancy across the four reviewed series was $1.29\times10^{-12}$. Adding $10^6(1-i)$ separately to each of $G_2,H_2,(D_h)_2$ leaves every counterterm kind and every displayed Laurent coefficient exactly unchanged. [Scale and perturbation regression](check.py)
- **One-loop amplitudes.** The central $H$ agrees through $\epsilon^1$ with the separately decomposed mixed-flavour calculation to $3.63\times10^{-13}$ relative. MadLoop independently anchors its finite part and the signed gauge subtraction through $\epsilon^0$. At 1 TeV, the signed full renormalized packet through $\epsilon^1$ also agrees with the authors’ tensor projection to $2.0\times10^{-14}$ GeV⁻² with $\ell$ stripped. The tensor calculations share the published scalar measurements. The 500 GeV positive gauge orders come from the native full packet and flavour subtraction. [Mixed-flavour reference](../../two-loop-complete-mixed-gg.json) · [MadLoop subtraction](../gg-gauge-one-loop.md) · [Authors’ tensor comparison](../../full-gluon-ancillary-complex.json)

## Conditional errors

The report propagates each quoted source coefficient at its own scale. A full-packet error carries $z_h$, a central-heavy error carries the combined signed weight $z_g-z_h$, a derivative error carries $\delta^1$, and a light error carries $-5z_h$. The scale shift enters these weights before taking absolute values. The model adds absolute responses across source coefficients. Its totals are conditional numerical estimates.

| Event, $\mu$ | Full-packet scalar | Full numerator roundoff | Heavy central | Heavy derivative | Total at $\epsilon^0$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 TeV, $m_t$ | 3.49e−5 | 7.65e−7 | 2.25e−5 | 1.67e−5 | 7.484e−5 |
| 1 TeV, 1 GeV | 3.49e−5 | 2.97e−5 | 2.55e−4 | 2.33e−4 | 5.5222e−4 |
| 500 GeV, $m_t$ | 5.44e−5 | 1.34e−9 | 8.74e−9 | 6.40e−8 | 5.446e−5 |
| 500 GeV, 1 GeV | 5.44e−5 | 1.18e−7 | 1.45e−7 | 1.18e−6 | 5.5833e−5 |

The original assembly included the heavy central error inside the gauge subtraction. The release combines its two uses with their signed factor $z_g-z_h$ and adds all source responses for each output power. The totals also include full projection roundoff (at most $1.4\times10^{-12}$) and the analytic light comparison (at most $4.4\times10^{-14}$). The latter combines the discrepancy against the numerical light packet, its quoted scalar-weight error and a binary64 allowance at the packet's scale. The full-packet scalar input at $\epsilon^1$ supplies the dominant uncertainty at 500 GeV. The large packet uncertainty at $\epsilon^2$ applies to the reported gauge diagnostic at that order. The four quoted estimates retain the measured errors on the nominally vanishing simple poles of $H$ and $D_h$. An auxiliary calculation setting those pole errors to zero gives $2.8863\times10^{-4}$ and $5.4873\times10^{-5}$ at 1 GeV for the 1 TeV and 500 GeV events. The quoted estimates use the original errors.

The heavy central and derivative errors each combine propagated scalar errors, projection roundoff and the numerator response to one binary64 epsilon. The original native export retained only their sum for each coefficient. At 1 TeV the heavy driver fits the authors' eight finite-regulator measurements. At $\epsilon^1$ and $\epsilon^2$, respectively, decimal input rounding gives maximum scalar errors of $1.195\times10^{-10}$ and $1.144\times10^{-6}$, divided by $\max(1,|I|)$. The corresponding maxima from twice the largest leave-one-regulator-out change are $6.009\times10^{-14}$ and $5.724\times10^{-10}$. These maxima refer to the 82 input columns before contraction. [Published-boundary fit diagnostics](../../full-virtual-buccioni.json)

At 500 GeV the solution records 107 working bits and two verified digits. Across its 82 columns the largest total scalar errors divided by $\max(1,|I|)$ are $4.702\times10^{-9}$ at $\epsilon^1$ and $4.502\times10^{-5}$ at $\epsilon^2$. The local transport contributions included in those totals reach $2.321\times10^{-20}$ and $4.444\times10^{-20}$ respectively. The inherited boundary uncertainty dominates at both orders. The stored bases reach $\epsilon^3$ and $\epsilon^2$ respectively. The actual central and derivative projections through $\epsilon^2$ required masters through $\epsilon^2$ at both events.

The full packet uses the conditioned 1 TeV scalar fit and elementary positive orders, or the 500 GeV hybrid OneLOop, elementary and transported inputs. The error model takes the quoted source errors and the Born projection as supplied. Graph holdout or integration checks, possible common scalar systematics, the decimal/binary64 kinematic offset, and the rounding of the final UV sum have no additional fitted uncertainty in these totals. No unrestricted higher-depth error or CDR result is inferred. [One-loop packet sources and depth checks](../../../ONE_LOOP_SQUARED.md)

## Production provenance

The archived native calculation took 104.363 s wall time (100.397 s CPU) and reached 95,232 KiB maximum RSS. The compact fixture retains the graph inventory, integrand diagnostics, seven class projections and the central and derivative amplitudes for each helicity/colour. The original producer controls and assembly were separately replayed. All control fields matched except seven measured times, and both the assembly and golden JSON matched byte for byte. The release updates the uncertainty breakdown and the depth/missing-input diagnostics. The subsequent review reproduced all signed coefficients and all four conditional finite uncertainty estimates. Its original machine-readable outputs and scripts have immutable digests in the manifest.

The original native driver had SHA-256 `37b6e0ffa17526bb0a75c0bcd2b57135128bb2d3a36ffef3291334eab83da49d` and its output packet has SHA-256 `8980d323c433d3562c83c2e7f8600fc840288bd64efb7ca6c901cfdee7eb1243`. Its build used the shared mass-insertion implementation before the adaptive finite-difference step for the integrand diagnostic. The released native example uses the same central, numerator, tree and dotted calculation, accepts explicit hash-verified input paths and labels both Born normalizations. A fresh full native run of public commit `0b0837e7e40906ad0d2dc2611b13143608517edd` on the same masters took 114.788 s wall, 110.567 s CPU, and 67,584 KiB maximum RSS. At each event all 21 full projection objects were exactly identical to the original through $\epsilon^2$, including central, numerator, tree, dotted, combined derivative, class, colour/helicity, errors and direct reference-scale projections. The assembly reproduced the original signed golden byte for byte. At 500 GeV the adaptive step reduced the D113 integrand derivative discrepancy from $1.207\times10^{-5}$ to $3.4495\times10^{-12}$, with a step difference of $6.250\times10^{-11}$ and minimum step scale $0.0267924$. The new worst derivative discrepancy across all 26 graphs is $4.150\times10^{-12}$ there. Both Born fields match their stated normalizations. `largest_numerator_check` in a derivative reduction is inherited from the numerator polynomial and its zero value supplies no separate holdout test. The explicit graph-level finite differences provide the derivative checks. [Native driver](../../../examples/native_campaign_gg_heavy_mass_insertion.rs) · [Assembly](../../../examples/gg_heavy_mass_insertion_assembly.rs) · [Block controls](../../../examples/gg_heavy_mass_insertion_controls.rs) · [Source hashes](manifest.json)

For an optional regeneration, the preparation command downloads the three original measurement files at the immutable authors’ revision and extracts the 500 GeV gluon solution from the tracked transport archive. Pass `--published-boundary PATH/TO/one_loop_amflow` to use local measurement files. The lightweight `--check-inputs` entry verifies all hashes, the 500 GeV chart, channel, ordered master count and depth. `check.py --native FILE` checks both Born fields, every graph diagnostic and the exact canonical JSON SHA-256 of every full regenerated projection object at each event. The full native file hash also records run-specific paths and timings. Regenerating the graph projections requires the native Symbolica setup. [Native and independent numerical receipt](verification.json) · [Published measurement files](https://github.com/Philipp-Alexander-Kreer/TTH/tree/13118efec74c5bfc81fba7c3df6194fea185f748/one_loop_amflow)

```sh
work=$(mktemp -d)
python -B benchmarks/renormalization/gg-heavy-mass-insertion/prepare_native.py "$work/scalars"
cargo run --locked --release --example native_campaign_gg_heavy_mass_insertion -- --check-inputs "$work/scalars"
benchmarks/with-symbolica cargo run --locked --release --example native_campaign_gg_heavy_mass_insertion -- \
    "$work/native.json" --inputs "$work/scalars"
cargo run --locked --release --example gg_heavy_mass_insertion_controls -- "$work/controls.json"
cargo run --locked --release --example gg_heavy_mass_insertion_assembly -- \
    "$work/native.json" "$work/controls.json" "$work/ledger.json"
python -B benchmarks/renormalization/gg-heavy-mass-insertion/check.py \
    --native "$work/native.json" --report "$work/ledger.json"
```
