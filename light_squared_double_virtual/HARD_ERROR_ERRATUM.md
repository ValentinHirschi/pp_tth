# Erratum: gg hard-coefficient error of 2Re⟨H₀|H₂⟩

**Status.** Prospective documentation erratum. The published fixtures, central values and checks are unchanged. The erratum concerns only the scalar-only propagation of the measured-bubble error cells, with exact downstream algebra, that the `*_errors` fields model. It is not a total accuracy statement.

**Affected.** For `gg` only: `hard_errors.born_two_loop` (HV and CDR), the derived `hard_errors.double_virtual`, and the hard-scheme `double_virtual_hv_abs_error` in `fixtures/summary.json`. The hard interference copies the renormalized bound on complex 2⟨M₀|M₂⟩, which also bounds its real part in the renormalized scheme. The hard sum adds the hard square bound to that copy. The summary reports this sum bound in HV. They remain published as legacy values with **no general enclosure guarantee** on the documented input domain.

**Not changed by this erratum.** The bare, renormalized and hard central values, the pole and HV/CDR checks, the bare and renormalized bounds, all `one_loop_squared` bounds (hard ⟨H₁|H₁⟩ is propagated directly from H₁ = W J_c), and q q̄, where H equals the renormalized amplitude by construction.

## 1. Input domain

- **Documented domain.** The measured RustFlow bubble at the source point x₀ = 63/4 has four complex cells. Write ε B(x₀) = b₋₁ + b₀ ε + b₁ ε² + b₂ ε³ + …, so b₋₁ is the residue. The bound model lets every cell move independently inside its complex absolute-error disk |δbᵢ| ≤ eᵢ. At a finite nonzero virtuality the four-cell constructor accepts finite complex centres and finite nonnegative radii. The export checks the ε⁻² cell against its error and discards that analytically absent pole. It neither sets the residue to 1 nor its radius to 0.
- **Exact-residue slice.** The exact massless bubble has b₋₁ = 1, because ε Γ(ε) = Γ(1+ε). The conditional slice uses R = 1 and δb₋₁ = 0 in both factors, with the other disks still free. Enforcing it requires accounting for any displacement from the measured centre. The published calculation imposes no such constraint.
- **Outside the model.** Binary64 conversion and round-off, kinematics, missing orders, other flavour monomials and non-minimal IR subtractions.

## 2. Notation

ε is real for conjugation, which acts coefficientwise. c = 4K/3, C = c²/2 and z = c/ε are exact and error free. Following [the bubble and weight definitions](../benchmarks/two-loop-light-squared.md):

- S(ε) ≡ −εP/c = R + Aε + Dε² + …. From those definitions S = F(ε) · εB(x₀), with F = exp(ℓε)(1−ε)/(1−2ε/3) = 1 + fε + gε² + …, ℓ = γ_E + ln(μ²/mₜ²) + ln(−x₀−i0) − ln(−x−i0), f = ℓ − 1/3 and g = f²/2 − 5/18. For the exact bubble R = 1 and A = 5/3 + ln(μ²/s₁₂) + iπ.
- W = P ε/[2(1−ε)²] = −c h S/2 with h = (1−ε)⁻² = 1 + 2ε + 3ε² + ….
- Spin-summed overlaps: I(ε) = 2⟨M₀|J_c⟩, N(ε) = ⟨J_c|J_c⟩ and T(ε) = ⟨M₀|M₀⟩, with T₀ = ΣB. In HV they are constants. In CDR they are polynomials of degree 2 in ε.
- Schemes (m, r): bare (0, 0), renormalized (2, 1), hard (1, 0). L = W J_c + r z M₀ and M₂ = (P + m z) W J_c + r z² M₀. The hard amplitudes follow literally: H₁ = L_ren − z M₀ = W J_c and H₂ = M₂,ren − z L_ren = (P + z) W J_c.

## 3. Exact coefficients, ε⁻⁴ … ε¹

Since (P + mz)W = C h (S² − mS)/ε:

    2⟨M₀|M₂⟩ = C I h (S² − mS)/ε + 2r z² T
    ⟨L|L⟩    = (C/2) N h² |S|² − r Re[C I h S/ε] + r z² T
    sum      = Re[C I h (S² − (m+r)S)/ε] + (C/2) N h² |S|² + 3r z² T

The projector coefficients are J₀ = I₀, J₁ = I₁ + 2I₀ and J₂ = I₂ + 2I₁ + 3I₀, the coefficients of I h. For a number q put G₀ = (R−q)R, G₁ = (2R−q)A and G₂ = (2R−q)D + A². In the order ε⁻⁴ … ε¹:

    P_q = C [0, 0, 0, J₀G₀, J₀G₁ + J₁G₀, J₀G₂ + J₁G₁ + J₂G₀]
    Z   = c² [0, 0, T₀, T₁, T₂, 0]
    Q   = (C/2) [0, 0, 0, 0, N₀|R|², 2N₀ Re(R̄A) + (4N₀ + N₁)|R|²]

Then 2⟨M₀|M₂⟩ = P_m + 2rZ, ⟨L|L⟩ = Q + r Re(P₁ − P₀) + rZ, and sum = Re P_(m+r) + Q + 3rZ. The ε⁻⁴ and ε⁻³ entries vanish, and ε⁻² comes only from the exact tree counterterm. In particular sum_ren − sum_hard = 2z Re(I W) + 3z² T. The ε¹ entry needs S only through ε². The hard ε¹ entries are formal, as stated in the README.

At R = 1 the triples (G₀, G₁, G₂) are bare (1, 2A, 2D + A²), renormalized (−1, 0, A²) and hard (0, A, D + A²).

## 4. Responses on shared columns

Shifts (u, v, w, y) = (δb₋₁, δb₀, δb₁, δb₂) give δS = X + Yε + Z_s ε² + … with X = u, Y = v + fu and Z_s = w + fv + gu. y does not reach ε¹. The same X, Y and Z_s enter P and W, both NNLO pieces, every spin term and every power. Exact changes, including the quadratic terms, follow by replacing G in P_q with

    H₀ = (2R−q)X + X²
    H₁ = (2R−q)Y + 2AX + 2XY
    H₂ = (2R−q)Z_s + 2AY + 2DX + 2XZ_s + Y²

In Q, replace |R|² by U = 2Re(R̄X) + |X|² and 2Re(R̄A) by V = 2Re(R̄Y + X̄A + X̄Y). δZ = 0.

The product rule δ[(P + qz)W] = W δP + (P + qz) δW + δP δW gives, at every power and with all phases,

    δ 2⟨M₀|H₂⟩ − δ 2⟨M₀|M₂,ren⟩ = −z I δW.

The quadratic term δP δW is the same for every q. The copied bound omits the linear term −z I δW. The code comment that H₂ differs from M₂,ren "only by error-free counterterm multiples of L" overlooks that L = W J_c + z M₀ moves with W.

## 5. Why the copy fails

"Fails" means that, for some radii the construction accepts (for instance only the named cell uncertain), an admissible perturbation exceeds the copied bound for hard 2Re⟨H₀|H₂⟩ and for the hard signed sum. The copy is therefore not a valid general rule. This is a counterexample to a uniform bound. It is not an observed miss of a physical value. It also does not assert that a printed number is too small at a particular event, where all four radii act together and an event-specific check would be needed. "Zero" means an identically zero response. The witnesses below use I₀ ≠ 0. If I₀ vanishes, higher CDR coefficients of I can still contribute. At any order where the coefficient of −z I δW vanishes for every allowed shift, the copy suffices in this model.

| Domain | ε⁻⁴, ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ | ε¹ (formal) |
|---|---|---|---|---|---|
| independent complex disks, residue cell free (centre R = 1) | zero | zero | fails | fails | fails |
| residue fixed exactly to 1 (δb₋₁ = 0), other disks free | zero | zero | zero | fails | fails |

- **ε⁰, smallest witness.** Take R = 1 and shift only b₀ by v. The renormalized coefficients are H₀ = H₁ = 0, so its ε⁰ response C(J₀H₁ + J₁H₀) vanishes identically, including the nonlinear terms. The copied bound is therefore 0. The hard H₁ = v gives a response C I₀ v. The hard square at ε⁰ depends only on R, so the hard signed sum moves by Re(C I₀ v). With v = ρ Ī₀/|I₀| both move by C|I₀|ρ > 0, for any positive radius of b₀, however small. Phase alignment is exact: on independent disks the supremum of |Re Σ aᵢ δᵢ| is Σ |aᵢ| eᵢ. A shift aligned with i Ī₀ moves only the imaginary part of the complex 2⟨M₀|H₂⟩. The ε⁰ witness involves only I₀, so it is the same in HV and CDR.
- **ε⁻¹, full disks only.** Shift only b₋₁ by u. The renormalized response is C I₀ u², which is stationary at unit residue because G₀ = (R−2)R has zero derivative at R = 1. The hard response is C I₀ (u + u²). At u = e > 0 the complex modulus reaches C|I₀|(e + e²). For the real interference and signed sum take 0 < e < 1. At least one of u = ±e Ī₀/|I₀| gives an absolute real change of at least C|I₀|e, exceeding the copied C|I₀|e², because the linear terms are opposite and the quadratic terms coincide. The square has no ε⁻¹ term. On the exact-residue slice X = 0, so H₀ = 0 for every q and nothing moves at ε⁻¹.
- **ε¹ (formal).** Shift only b₁ by w. The renormalized response vanishes and the hard one is C I₀ w. The hard square has no w term at ε¹. Here J₁, J₂ and 4N₀ + N₁ carry the CDR projector shift, so the ε¹ entries depend on the spin continuation.
- **Signed sum versus B2 versus square.** On R = 1, δb₋₁ = 0, the ε⁰ changes are C I₀(2−m)v for 2⟨M₀|M₂⟩, −r Re(C I₀ v) for ⟨L|L⟩ and Re[C I₀(2−m−r)v] for the sum. The multipliers of the sum are 2 bare, −1 renormalized and 1 hard. The renormalized sum moves through its square cross term although its 2⟨M₀|M₂⟩ is stationary. A bound for one scheme therefore cannot be copied to another.

## 6. Corrected propagation (prospective, not applied to any fixture)

- **Direct.** Propagate the hard product with first factor P + z and second factor W on the same shared columns. Use the linear terms W δPᵢ + (P + z) δWᵢ, the diagonal δPᵢ δWᵢ and the mixed δPᵢ δWⱼ + δPⱼ δWᵢ for i < j. Project through I(ε), including the CDR shifts, before taking moduli. For unit source columns, sum the projected moduli weighted by eᵢ for linear terms, eᵢ² for diagonals and eᵢ eⱼ for mixed terms. This bounds the complex interference and hence its real part. This triangle bound is an upper bound, not necessarily the exact supremum. Keep the hard square bound. For the signed sum either add the two valid bounds, or combine real coefficients first and then bound every quadratic monomial, including the conjugate products.
- **Fallback.** bound_n(hard) ≤ bound_n(renormalized) + |c| Σᵢ |[εⁿ⁺¹] I(ε) δWᵢ(ε)|, where δWᵢ is the column of cell i scaled by its radius. This follows from the identity in section 4, because W is linear in the cells, so the difference adds no quadratic remainder. No fixed rescaling of the copied value can work, since that value vanishes where the hard response does not.
- **Resolution.** Shifts of 10⁻²² on order-one centres cannot be resolved by binary64 differencing, which can return a spurious zero. Use exact or series coefficients.

## 7. Synthetic exact check

`erratum_algebra/` is a stand-alone Rust crate that uses only the standard library. It has no dependencies and its own `Cargo.lock`. It works in Gaussian rationals with checked `i128` arithmetic on invented inputs and reads no files. It does not evaluate either event, and it produces no corrected event errors.

```sh
cargo run --offline --locked -j1 --manifest-path light_squared_double_virtual/erratum_algebra/Cargo.toml -- check                    # exit 0
cargo run --offline --locked -j1 --manifest-path light_squared_double_virtual/erratum_algebra/Cargo.toml -- check --mutant omit_dw   # exit 1
cargo run --offline --locked -j1 --manifest-path light_squared_double_virtual/erratum_algebra/Cargo.toml -- trace                    # frozen traces
```

- **Identities first.** A brute-force expansion of explicit two-component B(ε) and J(ε) vectors forms the hard amplitudes literally as L_ren − zM₀ and M₂,ren − zL_ren. It must equal the closed rules of sections 3 and 4 exactly for every scheme and power, centrally and for single, mixed, imaginary and signed shifts. The inputs have nonzero f, g, I₁, I₂, N₁, T₁, T₂ and a complex residue. The suite also checks the −z I δW identity, the sum difference, the unit-residue triples, the slice formulas, and that b₂ and higher evolution terms have no response.
- **Frozen traces.** The test treats f and g as independent formal coefficients outside the physical relation in section 2. The ε⁰ witness in section 5 works for any f and g. The primary trace uses c = 1, f = g = 0, R = A = 1, D = 0, I = 1, N = 1/2 and T = 1, with radius 1 on b₀ only. The copied hard bound for 2Re⟨H₀|H₂⟩ is [0,0,0,0,0,3/2] while the response at v = 1 is [0,0,0,0,1/2,5/2]. The copied sum bound is [0,0,0,0,0,7/4] against a sum response of [0,0,0,0,1/2,11/4]. Both corrected interference bounds are [0,0,0,0,1/2,5/2].
- **Expected red check.** `OldTransferViolated` reproduces the predicted failure powers for the b₀, b₋₁, b₁ and phase-aligned witnesses. `CorrectedCovered` checks nine unit phases per example against both bounds for the complex interference and against the direct interference bound plus the square bound for the real sum. Section 6 supplies the proof for the full disks. A nonrational modulus fails the check as `InconclusiveRounding` during coefficient extraction or `CorrectedNotCovered` in the fallback addition.
- **Mutants.** `omit_dw` is the old transfer. The others are `z_sign` (P − z), `column_order` (f and g swapped in Z_s), `projector_unshifted` (J₁ = I₁) and `square_no_conj`. Each must fail an identity or trace and differ from the reference. Otherwise `check` exits 2.
- **Exit codes.** 0 means all expected. 1 means an identity or trace failure. 2 means an undetected or equivalent mutant. 3 means a missing red check or a failed corrected bound. 4 means arithmetic overflow. 64 means a usage error.
