# All helicities of the two single-light boxes at 500 GeV

For the two light-quark box orientations D0937 and D0939, the selected finite contribution to the unaveraged Born interference is **$-0.00200253007926$ GeV$^{-2}$ per light flavour**. This is a bare result with one massive top, unit couplings, physical external helicities and loop measure $d^D k/(i\pi^{D/2})$. Including the measure factor $e^{2\gamma_E\epsilon}$ gives **$+0.000260346072879$ GeV$^{-2}$** at finite order. The sign changes because the measure multiplies the lower-order poles. [All helicity amplitudes, Laurent coefficients and interference](fixtures/two-loop-gg-light-box-all-helicity-projection.json)

| Laurent order | $2\operatorname{Re}\sum_h B_h^\dagger G M_h$ in GeV$^{-2}$, raw measure |
|---:|---:|
| $\epsilon^{-4}$ | $+5.46342787079\times10^{-6}$ |
| $\epsilon^{-3}$ | $+1.48133155327\times10^{-5}$ |
| $\epsilon^{-2}$ | $-2.82450368254\times10^{-4}$ |
| $\epsilon^{-1}$ | $+2.11955945915\times10^{-3}$ |
| $\epsilon^{0}$ | $-2.00253007926\times10^{-3}$ |

All 16 physical helicities and three SU(3) colour components enter. The integral coverage is every direct three- and four-propagator term, twelve five-line T1 terms, the current sector-31 contribution, and fourteen massive terms induced by the selected upper sectors. All 28 direct two-line words are scaleless. Higher sectors of these graphs and 1,488 massive daughters of the five-to-four substitutions remain open. The pair covers one family and two of 2,215 single-light labelled graphs. The quadratic-light coefficient at this event is available separately. Other single-light and zero-light finite terms and the cost of the full amplitude remain open. [Terms included in the selected sum](NONPLANAR_LIGHT_BOX_PAIR.md) · [Flavour and family inventory](../TWO_LOOP_LIGHT_FLAVOUR.md)

A subsequent calculation adds the induced weights of 110 massive integrals. Its finite raw Born interference is $-0.00169958448054$ GeV$^{-2}$ for the extended sum. [Updated result and sector coverage](NONPLANAR_UNDOTTED_DAUGHTERS.md)

## Spin, colour and normalization

The two box orientations have the same Fierz colour factor. In the ordered basis $(T^aT^b,T^bT^a,\delta^{ab}\mathbf 1)$ the amplitude for each helicity is its singlet coefficient times $(-6,-6,1)$. Both independent Cartesian fits satisfy the colour ratios to within $8.20\times10^{-12}$ in absolute value after imposing their common affine regulator dependence. All 32 native scalar conversions have the same 9,870 integral labels. The archive contains all 16 sums, including the low parts of the original binary64 coefficients, as exact binary rationals. Spin index bits in order are beam 1, beam 2, top and antitop, with one denoting positive helicity. [Reusable common numerator](../benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz) · [Native Cartesian, spin and colour checks](../benchmarks/oracle/reproduce_light_box_helicities.py)

For the ordered Born amplitude $(B_1,B_2,0)$, multiplication of the colour Gram matrix by $(-6,-6,1)$ gives $(-24,-24,-24)$. The projector on each native singlet numerator is therefore $-24(B_1^*+B_2^*)$. The reduction keeps both parts of this complex number. The physical interference takes twice the real part after multiplying the integrated sum by $-i/[m_t(16\pi^2)^2]$. Two independent colour vectors in the archived mixed amplitude reproduce both direct ordered Born coefficients at all helicities within $3.68\times10^{-16}$ relative to the larger component. The independent MadLoop Born squares agree within $2.22\times10^{-15}$ at each helicity. [Direct ordered Born data](fixtures/two-loop-gg-light-box-born.json) · [Born phase and normalization checks](cluster/light_box_born.py)

Projecting the complex native numerators onto the Born before reduction and contracting the 16 reduced helicities give 70,320 exact integer coefficient equalities on 2,376 higher-sector output labels. The independently assembled physical Laurent sums agree within $1.96\times10^{-38}$ when scaled by the sum of absolute helicity contributions or one, whichever is larger. This is the rounding level of the stored helicity results. Helicity 11 reproduces every previously archived complex Laurent coefficient. [Reduction and helicity-by-helicity checks](cluster/project_light_box_helicities.py)

## Sensitivity to the fitted input

An independent review reproduced the signed file byte for byte. Of the 694,272 complex colour comparisons, 462,848 check the fitted constant and linear coefficients. The affine spin certificate sets the other 231,424 quadratic comparisons to zero. For sector 31 the replay checks the pole depth of the real and imaginary coefficients at each helicity and on each of the two scalar masters before integration. It also compares each transported value with the unrounded analytic Gamma result. For example, the alternate-boundary Born fourth-order pole differs by $2.64\times10^{-82}$ in that comparison. Rounding the analytic value to the archive precision contributes $7.72\times10^{-38}$. The physical replay took 22.43 s and the separate fit and boundary check took 38.26 s. [Comparison counts, both boundaries and measured timings](fixtures/two-loop-gg-light-box-all-helicity-checks.json)

Replacing the two fitted orientations by twice D0937 shifts the raw finite interference by $4.89\times10^{-13}$ GeV$^{-2}$ in magnitude. With the exponential measure factor the shift is $3.65\times10^{-13}$ GeV$^{-2}$ or less. These shifts probe the orientation-dependent fit error. A common error in both fits is unmeasured. Changing the T1 boundary for the twelve five-line terms shifts the raw finite interference by $2.20\times10^{-31}$ GeV$^{-2}$ or less. The other terms use the same scalar input in this comparison. Separately, both T1 boundary transports reproduce the analytic sector-31 contribution for the Born-weighted and H11 sums and differences through all five Laurent orders. Rebuilding and testing these four combinations from the 32 individual scalar numerators took 40.98 s. [Per-order differences, propagated T1 errors and timings](fixtures/two-loop-gg-light-box-all-helicity-checks.json) · [Direct fit comparison](cluster/check_light_box_fit.py)

## Measured cost

The local command took **67.147 s** from the two existing Cartesian fits through the 32 scalar conversions, the combined numerator, all helicity integrals, both Born projections, checks and output. Preparing the reusable numerator took 42.107 s. Within that time the 32 conversion commands and readbacks took 21.813 s, including 14.383 s in the scalar substitutions. The phase from the packed numerator through the physical output took 23.514 s inside its own process. The original native graph generation, fitting and master transports were separate prerequisites. [Full measurements, input hashes and accounting](fixtures/two-loop-gg-light-box-all-helicity-checks.json)

| Timed operation | Local | One UBELIX gratis core |
|---|---:|---:|
| Project before reduction, median of three runs | 0.571 s | 0.981 s |
| Reduce all 16 helicities, then project the same outputs, median | 4.398 s | 6.587 s |
| Packed numerator through all physical results and three paired repetitions | 38.017 s in process, 38.711 s command wall | 61.227 s in process, 69 s Slurm elapsed |

The two medians cover the 713 decoded input labels that enter these higher-sector equations and produce the same 2,376 outputs. Both include complex spin and colour projection. Scalar integration, decoding and construction of the common equations lie outside the medians. The number of nonzero polynomial divisions falls from 77,056 for all spin columns to 4,816 for one Born projection. This gave factors of 7.70 locally and 6.71 on UBELIX for the measured operation. For an observable that needs all helicity amplitudes, their individual columns are still required. UBELIX job 24666048 checked 49 staged files and reproduced the full signed output byte for byte. The fitted numerator and scalar support of this family do not determine the reduction ranks or costs of other families. [One-core batch entry point](cluster/shared_triangle_chain.sbatch)

The generic five-to-four identities use exact polynomial division at rational masses with five free scattering invariants. Only $D,t_{14},t_{23}$ enter these particular operators. Symbolic construction took 0.03435 s with zero reconstruction probes. Cancellation of the common factors took 0.471 s and the polynomial certificate took 0.084 s. The reduced-table replay took 3.752 s including validation and the exact-mass paper1 specialization and evaluation, which took 0.0355 s and 0.0380 s. The physical spin sums use the 500 GeV event with its archived binary64 mass ratio. The separate 38-master T1 preparations and transports at that event took 1.809 + 24.062 s and 3.222 + 28.422 s from the two boundaries. [Five-invariant scalar calculation](NONPLANAR_FIVE_TO_FOUR.md) · [Endpoint conventions and master transports](NONPLANAR_FIVE_LINE_T1.md)

## Reproduction

The first command starts from the packed common numerator. The longer command generates both native fits, verifies their colour and spin, produces all 32 scalar numerators and evaluates the signed interference. Existing graph reports and Cartesian files can be supplied to the latter with `--native-inputs D0937_GRAPH D0937_CARTESIAN D0939_GRAPH D0939_CARTESIAN`.

~~~sh
work=$(mktemp -d)
uv run --offline --with mpmath python -B reduction/cluster/project_light_box_helicities.py \
  benchmarks/two-loop-D0937-D0939-all-helicity-numerator.json.gz "$work/signed.json" --benchmark
cmp "$work/signed.json" reduction/fixtures/two-loop-gg-light-box-all-helicity-projection.json
cargo build --release --offline --locked --example contract_graph
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --with numpy --with mpmath \
  python -B benchmarks/oracle/reproduce_light_box_helicities.py "$work/native" "$work/numerators.json.gz" \
  --physical-output "$work/rebuilt-signed.json"
cmp "$work/rebuilt-signed.json" "$work/signed.json"
uv run --offline --with mpmath python -B reduction/cluster/check_light_box_fit.py \
  "$work/native" "$work/rebuilt-signed.json" "$work/fit-check.json"
~~~
