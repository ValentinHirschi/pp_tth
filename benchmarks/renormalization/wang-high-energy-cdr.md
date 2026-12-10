# Gluon-fusion CDR simple pole at 2, 5 and 10 TeV

The direct native CDR two-loop simple pole differs from the real entries marked “exact” in Wang et al. Tables 2, 4 and 6 at all three energies. The real differences at $\mu=m_t$ are −352.504, −60.9002 and −19.8930. The signs of the independently measured lower-loop interferences and the complex scale changes agree. At all three energies a direct colour decomposition locates the discrepancy in the $N$ and $1/N$ coefficients with zero closed quarks. The $N^3$ and $1/N^3$ coefficients agree with their printed intervals. All four simple-pole colour coefficients pass at held-out Chen point 1. Within printing and without a fitted parameter, the differences match the shift from evaluating the two-loop massive cusp on the unphysical side of its cut. Analytic continuation from the space-like region with $s+i0$ excludes that branch, as do Chen points 1 and 2. The native values are retained. How the published entries were produced is not known. [Reference discrepancy](../oracle/two_loop_gg/cdr_direct_scales.md#reference-discrepancy-at-the-wang-2-tev-point) [2 TeV colour projection](pure-gluon-simple.md) · [5 and 10 TeV colour projections](pure-gluon-boosted-simple.md) · [Wang et al., Tables 2, 4 and 6](https://arxiv.org/abs/2402.00431) · [Signed results, input hashes and uncertainty components](wang-all-energy-cdr.json)

| $\sqrt s$ | Native $2\langle M^{(0)}\vert M^{(2)}\rangle_{-1}$ | Wang, converted real | Native minus Wang | Difference / Born | Printed half-width | Geometry tolerance used | Propagated scalar bound |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 TeV | −4329.827450 + 13215.744226i | −3977.323816 | −352.503634 | −191.83366 | 0.001672 | 0.007955 | 2.73 × 10⁻⁵ |
| 5 TeV | −7836.193476 + 7632.190988i | −7775.293232 | −60.900245 | −91.64203 | 0.001499 | 0.015551 | 7.43 × 10⁻⁶ |
| 10 TeV | −4559.257573 + 3075.212722i | −4539.364588 | −19.892986 | −116.17914 | 0.000851 | 0.009079 | 1.79 × 10⁻⁶ |

The calculation uses five massless quarks, a decoupled top and on-shell top mass and Yukawa. It removes $[\alpha_s^{(5)}/(4\pi)]^2$, sets the remaining Born couplings to unity, and reports the interference in top-mass units. All colours and external spins are summed without averaging. CDR supplies $D-2$ polarizations on each incoming gluon and two normalized massive-top spins. Converting each unaveraged Wang component from its published units multiplies it by $2(0.173)^2$. At $\mu=m_t$ the six- to five-flavour conversion shifts the real single pole by $-4\pi^2B/3$ in the one-closed-top coefficient. The observable excludes the squared one-loop amplitude. The paper gives real pole targets. The complex values in the table also report the calculated imaginary parts. [Reference kinematics](../oracle/two_loop_gg/boosted_points.csv) · [Colour coefficients in the original units](../oracle/two_loop_gg/boosted_components.csv)

At 5 and 10 TeV, $\theta_t=5\pi/18$ is inferred from the published rounded invariants. The independent Born/leading-pole comparisons constrain this reconstruction to $1.14\times10^{-7}$ relative. The geometry column uses a flat tolerance of $2\times10^{-6}$ times the absolute converted reference. The off-scale comparison uses a factor of $10^{-6}$ on its largest input. Neither calculation propagates the caption rounding through the kinematic derivatives. The 2 TeV angles are given in the paper. A propagated geometry uncertainty for the 5 and 10 TeV reconstructed angles remains open. For the 102 signed helicity and spin-sum lower-loop pole/finite entries at each energy, the largest component difference from MadLoop divided by its helicity Born is $2.45\times10^{-11}$, $3.93\times10^{-9}$ and $3.60\times10^{-7}$. The simple-pole numerator sensitivities are $2.21\times10^{-9}$, $1.65\times10^{-9}$ and $7.12\times10^{-10}$. These numbers measure the effect of fitted numerators and binary64 arithmetic. [Born reconstruction](../oracle/two_loop_gg/boosted_born.json) · [MadLoop lower-loop controls](../oracle/two_loop_gg/boosted_gg_one_loop.csv)

| $\sqrt s$ | Native one-loop HV hard $H^{(1)}_{+1}$ | Native one-loop CDR hard $H^{(1)}_{+1}$ | CDR hard real required by Wang |
|---:|---:|---:|---:|
| 2 TeV | 74.886622 − 367.321796i | 291.117982 − 654.294506i | 232.367376 |
| 5 TeV | 182.350638 − 207.242518i | 407.593087 − 353.439188i | 397.443046 |
| 10 TeV | 115.366613 − 86.205261i | 214.243399 − 131.977999i | 210.927902 |

The second table gives the $\epsilon^1$ term of the doubled one-loop hard interference $2\langle M^{(0)}|H^{(1)}\rangle$ with one factor of $\alpha_s^{(5)}/(4\pi)$ stripped. Its real CDR difference enters the two-loop simple pole with multiplier $-6$. The HV column uses two physical beam polarizations. A separate contraction of the Buccioni one-loop form factors agrees with its signed values within $3.37\times10^{-11}B$, $2.88\times10^{-10}B$ and $2.11\times10^{-8}B$. The two helicity calculations share their 82 scalar functions. The last column inverts the two-loop subtraction using an independent Born spin density, colour-resolved finite MadLoop data and the published real pole. [Buccioni et al.](https://arxiv.org/abs/2312.10015) · [Independent Born and finite colour projections](wang-cdr-simple-parts.json)

Direct evaluations at $\mu/m_t=1/2,2$ give residuals of (−352.50499, −352.50200), (−60.90145, −60.89932) and (−19.89289, −19.89309) against the evolved real references. The scaled difference between direct complex scale changes and the renormalization-group identity using the central native coefficients is below $2.69\times10^{-10}$ at 10 TeV. The direct assemblies, their precision estimates and both scale comparisons are recorded for each energy. [2 TeV](full-gluon-cdr-boost1.json) · [5 TeV](full-gluon-cdr-boost2.json) · [10 TeV](full-gluon-cdr-boost3.json)

At fixed $n_h=1$ the report gives the constant, linear and quadratic coefficients in $n_l$. It also gives each of $1,n_l,n_h,n_l^2,n_ln_h,n_h^2$ separately. The five fermion-bearing coefficients have independent controls at every energy. Subtracting them from the full interference infers real discrepancies in the coefficient with zero closed fermions of −352.50357, −60.90023 and −19.89307. The printing half-widths on that coefficient are 0.001374, 0.001373 and 0.000726. These are table-printing widths. The inferred differences also inherit the scalar and numerator sensitivities of the subtracted terms. Recombining the six monomials checks the accounting. At 5 and 10 TeV a direct partition of the 164 one-loop evanescent numerators by closed-loop species now reproduces their respective inclusive spin corrections within $5.60\times10^{-11}$ and $6.32\times10^{-11}$ in absolute value. The independent one-light and one-top checks resolve the closed-species contributions at both points. The absolute two-loop difference is attributed to the published $B$ and $C$ entries, as described above. [Native graph-by-flavour comparison](boosted-evanescent-flavour-closure.md) At those points the linear coefficient in the joined report uses independent MadLoop finite helicities. Its value differs from the native finite-helicity calculation by at most $1.6\times10^{-9}$. [Flavour-resolved values and provenance](wang-all-energy-flavour-poles.json)

The native numerator interpolation misses its per-graph relative tolerance on nearly vanishing terms at each boosted point. The absolute held-out discrepancy divided by the largest colour-term sum is below $2.7\times10^{-15}$. The propagated projection sensitivity is recorded separately from that diagnostic.

## Reproduction

The scalar archive has SHA-256 `96d1e75f1697a994269c7e9913251268d54f221c710e24ea8376eed62a065c44`. The three gluon members in increasing energy order have hashes `d0c9d28ecb92821c8b62ebb4c310c32a67fc8840252bd5ac828e3c3a6b8077aa`, `e06009a3e7fdd926e34e5acc13a4af90d7d3dde15f9d9afc50334df15ed0c348` and `0e81bb6ab0a2661cdf164c5a9a5d0ea9f8c6c7a9dc7fc741bdf2c3bf5a9824a5`. Each member contains the ordered complex series through $\epsilon^2$ and its per-coefficient scalar uncertainty. [Physical scalar archive](../transport/six-invariant-master-solutions.tar.gz)

```sh
report=benchmarks/renormalization
python -B "$report/wang_heavy_comparison.py" "$report/wang-closed-heavy-one-loop.json" \
    --inclusive "$report/full-gluon-cdr-boost1.json" "$report/full-gluon-cdr-boost2.json" \
    "$report/full-gluon-cdr-boost3.json"
python -B "$report/wang_boosted_cdr.py" "$report/wang-all-energy-flavour-poles.json"
for event in boost1 boost2 boost3; do
    python -B tests/check_buccioni_transported.py "$report/$event-ancillary-hv-samples.json" \
        "$report/full-gluon-cdr-$event.json" benchmarks/oracle/two_loop_gg/boosted_gg_one_loop.csv
done
```

The two standard-library comparisons took 0.105 s and 0.100 s. Each eight-regulator HV interpolation with mpmath took about 0.13 s. All five outputs reproduced the archived reports byte for byte. The joined report SHA-256 is `f8e18fbd585e67d9139a9428bf8681216ac46050fd0a43c578158e19c6e987b9`.

To repeat the full native assembly for one event, extract its immutable scalar input into a fresh directory. The example writes the signed result and returns status 1 when the final real publication comparison fails. The measured native times were 137.99, 142.72 and 142.02 s excluding the scalar transport and shared-worker queue.

```sh
event=boost3
run_dir=$(mktemp -d)
tar -xOzf benchmarks/transport/six-invariant-master-solutions.tar.gz "$event-gg.json" > "$run_dir/source.json"
cargo build --locked --offline --release --example cdr_hard
flock "/tmp/pp-tth-symbolica-$UID.lock" env RAYON_NUM_THREADS=1 SYMBOLICA_HIDE_BANNER=1 \
    target/release/examples/cdr_hard "$run_dir/source.json" transported "$event" > "$run_dir/result.json"
```
