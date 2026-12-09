# CDR double-heavy and homogeneous quadratic double virtual

For q q̄ and gg → t t̄ H, this release gives the coefficient per two closed top traces, D_hh, and the full homogeneous quadratic flavour coefficient at (n_l,n_h)=(5,1). It reports the Born–two-loop interference I, the one-loop-square contribution S, and their signed sum for every Laurent coefficient from ε⁻⁴ through ε⁰. The data also expose each monomial per unit flavour multiplicity. The signed physical result is the real part. Complex 2⟨B|M₂,hh⟩ remains available as an orientation check. [Results and conditional absolute errors](fixtures/results.json) · [Independent frozen comparison](fixtures/independent.json)

The 500 GeV event uses m_t=173.3 GeV and μ=1 GeV. The 1 TeV event uses m_t=μ=175 GeV. All entries are in GeV⁻² with g_s=1 and y_t/√2=1, one 1/(16π²) per loop, and sums over spins and colours without an initial-state average. CDR uses D=4−2ε, D−2 external gluon polarizations and Tr 1=4 on each quark line. We use the physical +i0 sheet and conjugate the bra at real ε. The bare loop measure carries exp[ε(γ_E+ln(μ²/m_t²))] per loop. The five-flavour UV result uses MS-bar α_s, zero-momentum top decoupling and on-shell masses, Yukawa and residues. [Event momenta, scales and source provenance](fixtures/inputs.json)

## Finite D_hh per unit n_h²

| Event | Channel | Scheme | 2Re⟨B∣M₂,hh⟩ | ∣M₁,h∣² | Signed sum | Conditional radius of sum |
|---|---|---|---:|---:|---:|---:|
| 500 GeV | q q̄ | bare | +7.7191911773e-06 | +3.8031074505e-06 | +1.1522298628e-05 | 2.061e-18 |
| 500 GeV | q q̄ | 5F UV = minimal hard | +5.0056345714e-07 | +1.9379359042e-07 | +6.9435704757e-07 | 3.053e-18 |
| 500 GeV | gg | bare | +4.2084046096e-06 | +1.6515346976e-07 | +4.3735580793e-06 | 2.049e-14 |
| 500 GeV | gg | 5F UV = minimal hard | +2.7372999821e-08 | +1.6515346976e-07 | +1.9252646958e-07 | 5.826e-15 |
| 1 TeV | q q̄ | bare | -1.8579553388e-08 | +2.2989505972e-09 | -1.6280602791e-08 | 5.536e-19 |
| 1 TeV | q q̄ | 5F UV = minimal hard | -5.6145531831e-09 | +8.7814506999e-09 | +3.1668975168e-09 | 2.946e-19 |
| 1 TeV | gg | bare | +8.7178840888e-08 | +4.5210405551e-07 | +5.3928289640e-07 | 1.606e-11 |
| 1 TeV | gg | 5F UV = minimal hard | +1.0419977051e-08 | +4.5210405551e-07 | +4.6252403257e-07 | 1.436e-11 |

## Finite 25 D_ll + 5 D_lh + D_hh

| Event | Channel | Scheme | Weighted I | Weighted S | Signed sum | Conditional radius of sum |
|---|---|---|---:|---:|---:|---:|
| 500 GeV | q q̄ | bare | +4.3766412509e-04 | +2.3208953128e-04 | +6.6975365637e-04 | 6.009e-18 |
| 500 GeV | q q̄ | 5F UV = minimal hard | +1.3201900457e-04 | +7.9266971019e-05 | +2.1128597558e-04 | 4.234e-18 |
| 500 GeV | gg | bare | +1.7330562303e-05 | +5.4866831688e-07 | +1.7879230620e-05 | 2.408e-14 |
| 500 GeV | gg | 5F UV | +8.4857729879e-07 | -6.1544377081e-06 | -5.3058604093e-06 | 4.970e-14 |
| 500 GeV | gg | minimal hard | +5.1909124121e-06 | +5.4866831688e-07 | +5.7395807290e-06 | 9.265e-15 |
| 1 TeV | q q̄ | bare | -7.5859086421e-07 | +5.3762919440e-07 | -2.2096166980e-07 | 8.879e-19 |
| 1 TeV | q q̄ | 5F UV = minimal hard | -6.7726807155e-07 | +5.7829059073e-07 | -9.8977480820e-08 | 4.354e-19 |
| 1 TeV | gg | bare | +4.1363919859e-07 | +4.5611990685e-07 | +8.6975910544e-07 | 1.825e-11 |
| 1 TeV | gg | 5F UV | -1.3702347356e-07 | +2.1218255086e-07 | +7.5159077293e-08 | 2.504e-11 |
| 1 TeV | gg | minimal hard | +3.6911437589e-08 | +4.5611990685e-07 | +4.9303134444e-07 | 1.654e-11 |

The bare D_hh quark series has at most a double pole, the gluon bare series at most a single pole, and both UV-renormalized D_hh amplitudes are finite. The JSON preserves any residual of numerical pole cancellation. The gluon UV square shown here is a Laurent coefficient of ∣5L+H∣²; its finite coefficient can be negative. The full square of the complete one-loop amplitude contains these three flavour monomials already. Other flavour degrees, including the rest of the zero-light two-loop term, are separate. Data for ε¹ are explicitly marked unavailable or withheld. The gluon bare CDR coefficient at that order needs ΔV₂, an extra-polarization square coefficient and higher two-loop amplitudes. [Machine-readable coverage and depth](fixtures/results.json)

## Spin sums, counterterms and graph coverage

For the quark channel the six directed graphs give M₁,h=P_s B+T and M₂,hh=P_s² B+(P_s+P_K)T, with T=F_g S_g+F_p S_p. The program evaluates the massive vacuum polarizations across the physical top threshold by split tanh–sinh integration and evaluates the two triangle form factors on a deformed contour. It evaluates all nine spin-colour bilinears with Clifford matrices in D=4,6,8. D=8 holds out the linear-in-D projection. The reversed UV calculation uses the native massive form-factor weights and distinct, pinned extra-direction Born/metric overlaps. The momentum overlap in an extra direction vanishes. At both events the complex Born–heavy interference is checked against a separate native reduction, and its CDR shift is checked at both μ=1 and μ=m_t. The 500 GeV finite projection also has a signed MadLoop comparison. [Quark calculation](quark.py) · [Native and paper control inputs](fixtures/control-inputs.json.gz)

Write c=(4/3)T_F/(16π²) with T_F=1/2 and z=c exp[ε(γ_E+ln(μ²/m_t²))]Γ(1+ε)/ε. For each external quark spin tensor the UV map sends P_s and P_K to P_s+z and P_K+z. The pole cancels in each, making both renormalized heavy amplitudes finite before the CDR sum. For gluons the decoupling term and the two external-gluon residues cancel in M₁,h; M₂,hh^UV=M₂,hh^bare+z M₁,h. The heavy loops have no massless collinear singularities. After UV renormalization the minimal five-flavour infrared operator has no explicit n_h and its product with M₁ is at most linear in n_h. This holds for every transverse tensor, including extra polarizations. The finite spin sum of a per-state finite amplitude or square then has the same ε⁰ limit in HV and CDR; a helicity-summed zero pole alone would be insufficient. The numerical test covers 16 physical helicities per event and all three ordered gg colours. The all-state argument supplies the evanescent extension. The equality of D_hh^UV and D_hh^hard here is specific to this decoupling and minimal subtraction prescription. [UV map and directed 6/6 quark and 44/44 gluon coverage](https://github.com/ValentinHirschi/pp_tth/tree/2182f8bb61ff6820ab17510b7750af131def6161/double_heavy_double_virtual) · [Infrared operator convention](https://arxiv.org/html/2402.03301v3#S2.SS5)

In gg define V=2⟨B|M₁,h⟩ and ΔV₁=V_CDR[1]−V_HV[1]. The bare finite interference changes by **−c ΔV₁**, the square has no finite spin shift, and the surviving bare simple pole is −c V₀. At 500 GeV the complex finite shift is +4.9941995295e−7 + 2.8652763027e−10 i; at 1 TeV it is +6.4533348835e−8 + 1.2050861234e−8 i. Three oriented classes enter ΔV₁. The open-H current multiplies the commutator [Tᵃ,Tᵇ]; both beam orderings of the symmetric closed-H current carry the ½{Tᵃ,Tᵇ} projector. A direct D=4,5,6 contraction with transverse states and separate bubble/triangle quadratures checks both classes. The remaining closed-H commutator uses a separate finite scalar bank for its 20-parent projection and retains common numerators/reductions. Six bare gg boxes retain their archived ε¹ integrated input. The historical two-loop class projections offer another sign check at the native scale. [Direct spin and colour contraction](gluon_spin.py) · [Gluon and flavour controls](verify_components.py)

## Independent calculation

The direct checker forms ∣5L+H∣² before expanding in ε, and reconstructs the mixed coefficient from the difference of the squares for opposite heavy flavour weights. It uses all physical helicities, the SU(3) colour metric and the extra-state polynomial. It reconstructs the light Born–two-loop contraction from two amplitude weights and compares the mixed interference to the pinned native CDR projection with scale transport. The heavy part uses native M₂ helicities and an independent reversal of the UV map. It checks 720 signed real entries, comprising both summands and their sum, each unit monomial and the weighted polynomial in all 60 cells. The largest difference from the direct checker is 3.23e−18 GeV⁻². Common native amplitudes, their positive-order scalar banks and shared finite residues carry through these comparisons. [Independent contraction](verify_components.py) · [18 immutable Git inputs](fixtures/sources.json)

A separate reviewer froze a calculation from upstream data before opening the producer package. Its analytic currents, spin traces, alternate quadratures and variable-flavour expansion compare with the release in 180 complex D_hh and 720 real component entries. Maximum absolute differences are 9.74e−20 GeV⁻² for complex D_hh, 8.81e−20 for individual physical coefficients and 2.17e−19 for the weighted column. The regular replay checks these frozen values and all three gluon class signs. [Blind values, source hashes and correlated-error comparisons](fixtures/independent.json)

## Published comparisons

Agarwal et al. publish C_hh for the **CDR quark Born–two-loop interference** at three other points with m_t=1, m_H²=12/23 and μ²=s₁₂/4. Equation 19 factors C_F N_c T_F from Re⟨A₀|A₂⟩; inside it the coefficient is n_h² T_F² C_hh. With SU(3) and the physical interference convention above, multiplying the native interference by (8π²)² gives their coefficient. For bare quantities first multiply the Laurent series by exp[2ε(ln(4π)−γ_E−ln μ²)] in the m_t=1 chart. Table 1 supplies three independent UV finite quark anchors; Table 2 also checks the bare series. The two fixed-event sums and one-loop squares use the separate reconstruction above. The last column gives (calculation − paper)/quoted uncertainty, with an absolute signed difference for the two pole rows printed without uncertainties. [Agarwal et al., Eq. 19](https://arxiv.org/html/2402.03301v3#S2.E19) · [Appendix A.6, Tables 1–2](https://arxiv.org/html/2402.03301v3#A1.SS6)

| Paper point | Scheme | ε power | Calculated C_hh | Printed C_hh | Signed pull or difference |
|---|---|---:|---:|---:|---:|
| 1 | bare | -2 | +2.682593167445 | +2.682593167445276 | -6.22e-15 absolute |
| 1 | bare | -1 | +0.4087065379173 | +0.4087065(2) | +0.190 σ |
| 1 | bare | 0 | -45.35682451514 | -45.35684(2) | +0.774 σ |
| 1 | 5F UV | 0 | -19.97467281206 | -19.97468(2) | +0.359 σ |
| 2 | bare | -2 | +2.331250837328 | +2.3312508373279632 | +0.00e+00 absolute |
| 2 | bare | -1 | +3.481220654102 | +3.4812207(5) | -0.092 σ |
| 2 | bare | 0 | -35.29003536269 | -35.29000(3) | -1.179 σ |
| 2 | 5F UV | 0 | -19.18051502123 | -19.18048(3) | -1.167 σ |
| 3 | bare | -2 | +2.127686157623 | +2.127686157623(2) | -0.076 σ |
| 3 | bare | -1 | +6.430619440568 | +6.4306195(5) | -0.119 σ |
| 3 | bare | 0 | -18.74363061444 | -18.74365(2) | +0.969 σ |
| 3 | 5F UV | 0 | -14.51335118064 | -14.51338(2) | +1.441 σ |

Rows printed without an uncertainty reach the binary64 rounding floor under alternate evaluations; they have no statistical pull. Chen et al.’s four points provide 48 zero entries for the double-heavy UV poles. Those tables supply a pole check. The fixed-event CDR gg finite interference and both signed double virtuals come from this calculation. [Chen et al., Tables 1–4](https://arxiv.org/pdf/2202.02913) · [Primary-verification and normalization record](https://github.com/ValentinHirschi/pp_tth/blob/2182f8bb61ff6820ab17510b7750af131def6161/double_heavy_double_virtual/literature.md)

## Conditional uncertainties

All machine-readable radii are absolute per Laurent coefficient, in GeV⁻². They allow arbitrary correlations among the source perturbations included in the model. For quarks, the code propagates the native massive master-cell responses through the CDR amplitudes and both bilinears, including quadratic response products. It takes the larger of this radius and the native HV radius plus the explicit evanescent response. It then adds a binary64 allowance on the pre-cancellation term magnitudes. Alternate contour grids, the D=4/native comparison and the two-route differences are displayed separately as diagnostics. [Quark response propagation](radii.py) · [Source and grid components](fixtures/results.json)

The gluon finite heavy radius includes the native scalar, projection-roundoff, one-ulp numerator and fitted-numerator holdout sources. The bare simple-pole radius projects each of the six closed-H parent uncertainties through −c V₀ and includes a separate closed-form open-H bubble/triangle check with a pre-cancellation floating-point allowance. Its absolute size is 1.21e−15 at 500 GeV and 9.00e−13 at 1 TeV. The finite spin-shift radius uses the **sum** of the directly tabulated CDR and HV scalar radii of the mixed UV projection plus explicit commutator numerator, projection, holdout and roundoff terms. Those two native projections share inputs and their errors can have either relative sign. For −c ΔV₁ the radii are 3.23e−17 and 2.06e−15. Quoted holdout scaling is an empirical response model. Grid changes and common biases beyond these input models have a separate scope. [Per-source inputs and projections](radii.py) · [Native error scope](https://github.com/ValentinHirschi/pp_tth/blob/2182f8bb61ff6820ab17510b7750af131def6161/double_heavy_double_virtual/verification.md)

For the weighted polynomial the released radius is 25 e_ll+5 e_lh+e_hh plus roundoff on the absolute weighted terms. The mixed gg finite rows carry the additional commutator fit/projection allowances for each occurrence; the original scalar and one-ulp terms are retained once. The shared ΔV₁ enters the bare weighted sum with −6c and its UV sum with +10c. Independent coherent perturbations of the six shared heavy parents in the combined square lie inside the quoted linear radii at both events. Common positive-order errors outside the measured bank, holdout and projection responses have no separate bound. [Correlated square audit](fixtures/independent.json) · [Per-monomial errors and weighted sums](fixtures/results.json)

## Reproduce

The package runs by itself with the Python standard library. Run either command from the repository root.

```sh
make -C double_heavy_cdr_quadratic check
python3 -B double_heavy_cdr_quadratic/run.py --out /absolute/new/output --check
```

The first command checks every released file digest, the signed golden, the frozen blind comparison and the regression suite. The normal computation takes all inputs from this directory. An additional `make -C double_heavy_cdr_quadratic verify-upstream` in a Git checkout re-extracts the eighteen source blobs from the stated historical commits, checks the Git object IDs and SHA-256 digests and compares the frozen inputs and extracted contour functions. The newer mixed positive-order working data never enter this calculation. [Immutable source map](fixtures/sources.json) · [File SHA-256 ledger](fixtures/release-sha256.json)

## Measured execution

The recorded run unpacked only this package from a Git archive into a directory with no repository, sibling packages or campaign data. Times use one process at a time on a warm host filesystem. The independent command launches include interpreter startup.

| Stage | Wall seconds |
|---|---:|
| Git source extraction, decoding, portable-file reconstruction and verification (optional) | 0.358 |
| Read and verify local science inputs within the numerical run | 0.010 |
| D=4,6,8 quark spin sums at both events | 0.347 |
| Two-event quark contours, two scales, refinement and CDR assembly | 1.857 |
| Gluon heavy UV reversal and source propagation at both events | 0.003 |
| Three additional Agarwal paper points | 1.188 |
| Direct polynomial, D=4,5,6 gg spin sums and contour checks | 0.659 |
| Complete new numerical process with golden check | 4.218 |
| Full make check with regressions | 14.085 |

The full numerical process used 4.142 CPU seconds. The full check used 13.748 CPU seconds. The source receipt breaks down wall time per event and stage. These measurements use archived native inputs. Native graph generation, global scalar integration, all-symbolic reduction and a general-kinematics solve are outside the timed operations. The hash-identical scientific fixture passed CPython 3.11, 3.12, 3.13 and 3.14. [Timing receipt](fixtures/timings.json) · [Upstream native cold and warm metrics](https://github.com/ValentinHirschi/pp_tth/blob/2182f8bb61ff6820ab17510b7750af131def6161/double_heavy_double_virtual/verification.md)
