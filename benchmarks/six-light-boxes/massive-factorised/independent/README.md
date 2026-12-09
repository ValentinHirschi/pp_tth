# Independent integration and phase controls at the 500 GeV event

An independent evaluation of all 309 additional integrals reproduces their signed raw finite Born interference to an absolute difference of **1.40×10⁻¹³ GeV⁻²**, and their finite coefficient after multiplication by exp(2γ_E ε) to **1.42×10⁻¹³ GeV⁻²**. Both differences have negative sign when subtracting the published values from the independent evaluation. Both calculations use the same pinned chart and fitted Born weights. The cumulative direct six-box selection contains 2,049 keys. A further 10,672 non-scaleless direct requests and the IBP-induced contributions remain open. [Signed subtotals and physical conventions](../README.md)

| Integrals compared | Count | Largest scaled complex difference across ε⁻⁴ through ε⁰ |
| --- | ---: | ---: |
| Massive triangle × massless bubble or null-leg triangle | 244 | 3.22×10⁻¹² |
| Massive box × massless bubble, mask 235 | 29 | 7.45×10⁻¹¹ |
| Massive box × null-leg triangle, mask 239 | 36 | 5.79×10⁻¹⁰ |

The scale for each word is max(1, maxₖ |Kₖ|) for the independent Laurent coefficients. A second independent rule changes the largest scaled box coefficients by 9.16×10⁻¹⁰ and 6.15×10⁻⁹ for masks 235 and 239. Its signed raw and exponential finite subtotals differ from the first independent rule by 2.42×10⁻¹² and 2.48×10⁻¹² GeV⁻² in magnitude. These changes measure numerical sensitivity. OneLOop checks the complex scalar finite values of the four distinct massive triangles and one box. The independent tensor comparison additionally exercises the positive-order logarithmic moments required for products with singular massless factors. All quantities refer to this event. A common bias of the native numerator fits has no measured bound. [Two sets of per-key complex coefficients](kernels.json.gz) · [Audit details, per-mask and per-graph comparisons](audit.json)

The independent code reconstructs the tensor integrand directly from the published D0934 routing, evaluates the angular averages and forms Laurent jets of the Gamma functions. For each massive triangle it splits the parameter interval at the threshold and surrounds the remaining simple pole with a root-centred semicircle. For the massive box it factorises the quadratic in a radial variable, then uses a semicircle around the physical root while integrating the other two parameters. Negative real logarithms use log|Δ|−iπ on the real sections. The production calculation uses deformed primary simplex sectors instead. The primary and secondary independent settings vary both the grid and contour radius. At this point the box rule dominates the cost. The reviewer’s two-rule run took 74.77 s, and the public code wrote both full kernel tables in 71.54 s on one thread. [Tensor and Laurent algebra](tensor_series.py) · [Integration rules](contours.py)

## Loop labels, phases and poles

Identifying a propagator by its loop, external shift and squared mass gives **96** massive-line cancellation identities. Removing one of the three massive-factor lines produces 72 comparisons with the earlier bubble/monomial code. Removing one of the four massive-box lines gives 24 box-to-triangle comparisons. An initial 108-row record included the companion L² slot in four masks because it shared a zero shift and mass with K². Each occurrence had three numerator choices. The corrected native test and a separate portable reconstruction agree on the 96 identities and yield the same largest scaled discrepancy, 4.034×10⁻¹¹. The fresh native program took 280.55 s with scalar, loop-frame and truncation checks. Rebuilding the dedicated portable pinch test took 52.85 s. The production logarithm now assigns its imaginary coordinate directly to select −i0 on the cut. Both signed zeros, nearby negative imaginary points, a clipped positive rounding residue and the opposing +π branch have regression checks. At P the production and alternative quadrature rules with the corrected logarithm each reproduced their previous 309-kernel coefficient file byte for byte. [Historical check record](../physics-checks.json.gz) · [Loop-aware reconstruction](pinches.py) · [Cut-side checks](check_sheet.py)

For D0934 and D0938 the reviewer rebuilt all 16 helicities from the native data and checked their unpolarised projections against the signed input. The archive includes all 32 pairs of original and globally conjugated helicity results, plus exact graph weights for the following four extremal cases. The portable checker repeats those four sign reversals directly on all 309 complex kernels and verifies the spin sums.

| Graph | Maximum relative change in raw ε⁰ | Maximum relative change in finite with exponential |
| --- | ---: | ---: |
| D0934 | 15.06, helicity 0 | 2.05, helicity 14 |
| D0938 | 8.33, helicity 10 | 49.45, helicity 8 |

The all-helicity change in raw ε⁰ under global conjugation is 3.60×10⁻¹² for D0934 and 9.06×10⁻¹³ for D0938. The two earlier crossed-graph raw helicity maxima are 25.66 for D0935 and 11.72 for D0936. Fixed-event single-helicity controls therefore resolve the absorptive phase that the unpolarised real interference largely suppresses. The separate rational calculation of 496 factorised third poles reproduces a residual of −4.30933×10⁻²³ GeV⁻² on the fitted weights. The individual rational-kernel residuals in GeV⁻² are +4.13642×10⁻²³ (D0934), −1.14905×10⁻²³ (D0938), −2.13565×10⁻²³ (D0935) and −5.16106×10⁻²³ (D0936). The production tables retain +5.49626×10⁻²⁰ GeV⁻². Both sector-151 boundaries add zero at that order. [Extremal helicity weights](helicity-weights.json.gz) · [Exact third-pole control and individual graphs](../leading-pole.json)

## Replay

The first command uses the Python standard library. It checks the separate independent coefficients and signed graph contractions, all 96 fresh cancellation records, the physical bridge invariants and four per-helicity weight witnesses. The second command repeats the complete 2,049-key signed assembly on both boundaries and the 1,986-key historical comparison. From the repository root, run

```sh
p=benchmarks/six-light-boxes/massive-factorised
python -B -I "$p/independent/check.py"
python -B -I "$p/replay.py" --controls
```

NumPy and mpmath suffice for fresh numerical integration. The first command writes a new complete two-rule coefficient packet and refuses an existing path. The last two commands recompute the pinches and exercise the explicitly signed physical sheet. The fixed-event tables and input hashes are included in Git.

```sh
out=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy --with mpmath python -B -I "$p/independent/reference.py" "$out/kernels.json.gz"
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy --with mpmath python -B -I "$p/independent/pinches.py"
uv run --no-project --with numpy python -B -I "$p/independent/check_sheet.py"
```

`archive_helicities.py /path/to/pp_tth/checks/native-campaign FRESH_OUTPUT` regenerates the four extremal graph-weight tables on the original host from the native fits. The clean signed replay reads those weights from Git. [Native extractor](archive_helicities.py)
