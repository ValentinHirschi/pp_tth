# Independent OneLOop check of the complete one-loop amplitude

The native numerator and IBP weights were assembled with independently measured scalar integrals at six events in each channel. The comparison covers 1,224 complex coefficients of the colour-summed interference $2\langle M_0|M_1\rangle$. At every event it includes 16 signed helicities and their sum, before and after UV renormalization, at $\epsilon^{-2}$, $\epsilon^{-1}$ and $\epsilon^0$. The quark channel uses 39 one-loop diagrams and 33 ordered scalar masters. The gluon channel uses 164 diagrams and 82 masters.

## Signed-helicity agreement

Each pole column gives the largest complex discrepancy across 17 entries and both renormalization choices, divided by the Born square of the same entry. The two finite columns show this quantity separately for bare and renormalized results. The final column is the largest unscaled discrepancy in the entire comparison, in GeV$^{-2}$. The denominator has a floor of $10^{-12}$ times the spin-summed Born square for helicities with a vanishing tree.

| Event | Channel | Double pole / Born | Single pole / Born | Bare finite / Born | Ren. finite / Born | Max. absolute |
|---|---|---:|---:|---:|---:|---:|
| archived | qqbar | 2.18e-15 | 5.09e-14 | 7.59e-13 | 7.08e-13 | 3.01e-16 |
| archived | gg | 4.79e-13 | 4.67e-12 | 1.94e-10 | 1.94e-10 | 3.71e-16 |
| nearby2 | qqbar | 7.51e-16 | 9.94e-15 | 1.62e-12 | 1.61e-12 | 2.67e-16 |
| nearby2 | gg | 1.08e-13 | 7.35e-12 | 2.68e-10 | 2.83e-10 | 5.53e-16 |
| sqrt490 | qqbar | 4.16e-15 | 6.43e-14 | 1.08e-12 | 1.08e-12 | 6.15e-17 |
| sqrt490 | gg | 6.77e-13 | 1.14e-11 | 8.3e-11 | 8.3e-11 | 1.26e-15 |
| sqrt750 | qqbar | 2.34e-16 | 5.93e-15 | 1.27e-13 | 1.28e-13 | 3.37e-18 |
| sqrt750 | gg | 3.17e-15 | 7.66e-14 | 3.15e-12 | 3.15e-12 | 2.78e-17 |
| sqrt1200 | qqbar | 5.79e-16 | 1.29e-14 | 2.86e-13 | 2.86e-13 | 4.67e-18 |
| sqrt1200 | gg | 7.71e-14 | 9.18e-13 | 5.71e-12 | 5.7e-12 | 8.62e-17 |
| authors | qqbar | 1.25e-14 | 1.9e-13 | 1.25e-12 | 1.25e-12 | 1.27e-17 |
| authors | gg | 6.99e-13 | 4.79e-12 | 3.77e-11 | 3.77e-11 | 2.73e-16 |

The largest scaled discrepancy is 2.83e-10 at `nearby2/gg/+---/ren/epsilon^0`. The largest absolute difference in the Born square is 3.04e-18 GeV$^{-2}$. The replay writes every signed computed and reference complex value, both residual components and the matching helicity.

At the authors’ point the real gluon spin sum also has the normalization of Eq. (8.2). The last column is the native result minus its printed reference, in GeV$^{-2}$. [Buccioni et al.](https://doi.org/10.1007/JHEP03(2024)093) · [Published inputs](renormalization/buccioni-one-loop.json)

| Power | Native | Published | Difference |
|---:|---:|---:|---:|
| -2 | -7.534887265841e-08 | -7.5348873e-08 | +3.416e-16 |
| -1 | 1.369145578262e-07 | 1.3691456e-07 | -2.174e-15 |
| 0 | 8.261366763621e-08 | 8.2613668e-08 | -3.638e-16 |

All three native coefficients agree with Eq. (8.2) to the precision printed by the authors.

## Real and imaginary components

The component resolution is $64\,\epsilon_{\rm mach}\max(B_h,10^{-12}B_{\rm sum},|V_{\rm ref}|)$, using the binary64 machine epsilon and the modulus of the complex reference at the same order. Relative error means $|x-x_{\rm ref}|/|x_{\rm ref}|$ for a single real or imaginary component. The CSV includes that quotient at every nonzero reference and leaves it undefined at an exactly zero reference. The table reports the maximum relative error above the resolution and the maximum absolute error below it. The pass criterion continues to use the complex error divided by the Born square.

| Scheme | Power | Part | Resolved | Max. relative error | Max. absolute, GeV$^{-2}$ | Below floor | Max. absolute below floor, GeV$^{-2}$ |
|---|---:|---|---:|---:|---:|---:|---:|
| bare | -2 | real | 156 | 6.14e-12 | 1.32e-18 | 48 | 0 |
| bare | -2 | imag | 9 | 5.65 | 4.05e-18 | 195 | 4.05e-18 |
| bare | -1 | real | 156 | 7.73e-12 | 6.68e-17 | 48 | 0 |
| bare | -1 | imag | 156 | 5.17e-11 | 3.64e-17 | 48 | 0 |
| bare | 0 | real | 156 | 2.74e-09 | 9.82e-16 | 48 | 0 |
| bare | 0 | imag | 156 | 1.54e-10 | 7.36e-16 | 48 | 0 |
| ren | -2 | real | 156 | 6.14e-12 | 1.32e-18 | 48 | 0 |
| ren | -2 | imag | 9 | 5.65 | 4.05e-18 | 195 | 4.05e-18 |
| ren | -1 | real | 156 | 2.54e-11 | 7.72e-17 | 48 | 0 |
| ren | -1 | imag | 156 | 5.18e-11 | 3.64e-17 | 48 | 0 |
| ren | 0 | real | 156 | 1.53e-09 | 1.02e-15 | 48 | 0 |
| ren | 0 | imag | 156 | 1.52e-10 | 7.37e-16 | 48 | 0 |

The largest resolved relative error is 5.6465 at `sqrt490/gg/+-+-/bare/ε^-2/imag`. Its signed reference, native coefficient and absolute error are 2.55144480327e-19, -1.18552399477e-18 and 1.4407e-18 GeV$^{-2}$. The ratio of the absolute reference to the same Born square is 8.2635e-14. This is the imaginary part of the universal double pole, whose analytic interference is zero.

For physically nonzero real components above the floor, the largest relative error is 2.7371e-09 at `authors/gg/-+++/bare/ε^0/real`. The signed reference is -4.87163715817e-08 and the absolute difference is 1.3334e-16 GeV$^{-2}$.

For physically nonzero imaginary components above the floor, the largest relative error is 1.538e-10 at `authors/gg/-+-+/bare/ε^0/imag`. The signed reference is -2.70306253026e-08 and the absolute difference is 4.1574e-18 GeV$^{-2}$.

Equal incoming quark helicities have a vanishing massless vector-current Born amplitude. The 576 corresponding components have maximum absolute native value 0, absolute MadLoop value 0 and absolute difference 0 GeV$^{-2}$.

The universal double pole is a real multiple of the Born amplitude, so its imaginary interference vanishes. The 312 corresponding components have maximum absolute native value 4.06e-18, absolute MadLoop value 6.18e-19 and absolute difference 4.05e-18 GeV$^{-2}$.

The strongest ordinary cancellation in a spin sum occurs at `authors/gg/sum/ren/ε^0/real`. The magnitude of its signed helicity sum is 0.41521 times the sum of the absolute helicity components. The maximum absolute closure error between a printed sum and the sum of its 16 signed helicities is 4.22e-16 GeV$^{-2}$ for MadLoop and 3.47e-18 GeV$^{-2}$ for the native calculation.

The strongest cancellation between a resolved bare component and its UV counterterm occurs at `authors/gg/++++/ren/ε^0/real`. Its renormalized magnitude is 0.045438 times the sum of the absolute bare and counterterm components. Its absolute error is 2.6587e-16 GeV$^{-2}$.

The following signed spin sums give the native finite coefficient and its native-minus-MadLoop difference in GeV$^{-2}$. Each pair lists the real component followed by the imaginary component. The component CSV includes the independent references and the signed sums at both pole orders.

| Event | Channel | Bare finite | Bare difference | Ren. finite | Ren. difference |
|---|---|---:|---:|---:|---:|
| archived | gg | -1.816936e-02, +6.799395e-03 | +1.87e-16, -3.12e-16 | -1.407584e-02, +6.799395e-03 | +2.01e-16, -3.11e-16 |
| archived | qqbar | -6.645982e-03, -1.012507e-03 | -2.98e-16, +4.38e-17 | -4.527480e-03, -1.012507e-03 | -2.94e-16, +4.38e-17 |
| authors | gg | +2.276800e-05, +7.708365e-05 | -1.65e-17, +5.30e-17 | +3.390494e-06, +7.708365e-05 | -1.65e-17, +5.30e-17 |
| authors | qqbar | -1.131490e-05, -1.442998e-05 | +1.32e-19, -1.27e-17 | -2.479311e-05, -1.442998e-05 | +1.12e-19, -1.27e-17 |
| nearby2 | gg | -1.816888e-02, +6.799187e-03 | -1.94e-16, -5.09e-16 | -1.407537e-02, +6.799187e-03 | -2.19e-16, -5.08e-16 |
| nearby2 | qqbar | -6.646147e-03, -1.012496e-03 | +2.32e-16, +1.25e-16 | -4.527624e-03, -1.012496e-03 | +2.36e-16, +1.25e-16 |
| sqrt1200 | gg | -2.457854e-03, +6.247501e-04 | +3.64e-17, +7.78e-17 | -2.143544e-03, +6.247501e-04 | +3.73e-17, +7.77e-17 |
| sqrt1200 | qqbar | -5.437785e-04, -4.992628e-05 | -1.08e-19, +4.64e-18 | -4.366876e-04, -4.992628e-05 | -1.08e-19, +4.67e-18 |
| sqrt490 | gg | -2.374812e-02, +8.199682e-03 | +9.82e-16, -7.36e-16 | -1.836212e-02, +8.199682e-03 | +1.02e-15, -7.37e-16 |
| sqrt490 | qqbar | -7.898551e-03, -1.007388e-03 | -2.26e-17, -6.51e-18 | -5.287842e-03, -1.007388e-03 | -1.73e-17, -6.51e-18 |
| sqrt750 | gg | -3.331991e-03, +9.844789e-04 | +2.21e-17, -1.58e-17 | -2.803873e-03, +9.844789e-04 | +2.30e-17, -1.56e-17 |
| sqrt750 | qqbar | -1.061293e-03, -1.291194e-04 | +1.52e-18, +2.95e-18 | -7.864269e-04, -1.291194e-04 | +1.63e-18, +2.95e-18 |

[Full component errors as CSV](oneloop-amplitude-components.csv) · [Component analysis script](analyze-oneloop-amplitudes.py)

## Positive scalar orders entering the finite coefficient

The amplitude weights can start at $\epsilon^{-1}$. Each elementary integral at such a column was used through $\epsilon^1$. To measure its finite contribution, the adapter projects a perturbation whose only nonzero entry equals the measured coefficient at that column. This is a linear response of the bare amplitude and also gives the change in the renormalized amplitude because its counterterms are independent of the scalar coefficients. The full-amplitude run uses every measured coefficient requested by the native weights.

| Channel | Zero-based columns with $\epsilon^1$ demand | Largest individual contribution / helicity Born | Largest combined contribution / helicity Born |
|---|---|---:|---:|
| qqbar | 0, 1, 2, 3, 4, 5, 6, 7, 10 | 31.9 | 26.4 |
| gg | 0, 1, 2, 3, 4, 5, 6, 7, 12 | 2.28e+03 | 2.87e+03 |

Every positive-order column has a resolved finite Born interference. The table gives the largest individual absolute contribution divided by its helicity Born square across the six events for each column.

| Quark column | Max. quark contribution / Born | Gluon column | Max. gluon contribution / Born |
|---:|---:|---:|---:|
| 0 | 3.28 | 0 | 451 |
| 1 | 31.9 | 1 | 2.28e+03 |
| 2 | 22.5 | 2 | 2.09e+03 |
| 3 | 8.43 | 3 | 1.83e+03 |
| 4 | 19 | 4 | 554 |
| 5 | 0.989 | 5 | 546 |
| 6 | 0.733 | 6 | 239 |
| 7 | 2.15 | 7 | 233 |
| 10 | 4.44 | 12 | 59.1 |

The per-event output records the complex spin sum, all helicity perturbations, colour-amplitude sensitivity and propagated scalar error at each required column. A floating-point response below its numerical resolution leaves exact cancellation undetermined.

## Inputs and replay

The first five events use $m_t=173.3$ GeV, $m_H=125$ GeV and $\mu=1$ GeV. The authors’ rationalized point uses the corresponding unrounded masses, the negative orientation and $\mu=175$ GeV. The validation compares full bare and five-light-flavour decoupled UV-renormalized QCD with HV internal states and four-dimensional external helicities. MadLoop supplies the signed complex references. To express its extracted loop measure in the native $e^{\gamma_E\epsilon}$ convention the adapter subtracts $(\pi^2/12)V_{-2}$ from its finite coefficient. [Physical events](one-loop-probes.json) · [MadLoop references](oracle/full_laurent.csv) · [Independent authors references](oracle/authors_madloop.csv)

The scalar bank uses raw $d^Dk/(i\pi^{D/2})$ at $m_t=1$. The adapter verifies each event, column, topology size and SHA-256 of the exact ordered master key. OneLOop supplies $\epsilon^{-2}$ through $\epsilon^0$ and its pentagons are reconstructed from boxes at these orders. Independent COLLIER integrals, including direct pentagons, check the bank. The positive tadpole and bubble coefficients use independent Feynman-parameter log moments with the physical cut. Their propagated uncertainties and those of the raw scalar bank accompany each individual coefficient. [Ordered keys](master-bank-keys.json) · [OneLOop bank](oracle/ordered_scalar_bank.csv) · [Scalar error comparisons](oracle/ordered_scalar_errors.csv) · [Elementary positive coefficients](oracle/ordered_elementary_positive.csv)

Compile in release mode from the repository root. The executable emits one JSON object per event and channel. Passing `--requirements` prints the positive-order demands and any missing inputs before assembly.

```sh
cargo build --locked --offline --release --example full_oneloop
SYMBOLICA_HIDE_BANNER=1 RAYON_NUM_THREADS=1 target/release/examples/full_oneloop both all > full-oneloop.jsonl
python3 benchmarks/analyze-oneloop-amplitudes.py full-oneloop.jsonl --components components.csv --summary component-summary.md
```

Median native projection times in this release replay on an AMD EPYC 9754 are shown in seconds, with one Rayon worker. The scalar input tables were read locally. The numerator and reduction columns cover each physical event. The preparation column is paid once per channel.

| Channel | Prepare process | Evaluate numerators | Reduce to ordered masters | Assemble interference |
|---|---:|---:|---:|---:|
| qqbar | 0.534 | 0.349 | 0.877 | 0.000608 |
| gg | 3.65 | 5 | 16 | 0.00154 |
