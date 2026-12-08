# D0409/D0410 words with a cancelled edge 9 and a surviving light bubble

At the archived 500 GeV event, helicity 5 and ordered colour 0, the **1,135 native D0409 words that cancel edge 9 but keep the light bubble e10,e11 give $-11546.7604813-136934.4438863i$ at finite order**. These words were outside the committed edge-9 and edge-12 faces. The calculation uses unit couplings, $m_t^2=\mu^2=1$, $D=4-2\epsilon$, two raw $d^Dk/(i\pi^{D/2})$ measures and the high binary64 component of the stored double-double numerator. The input uses the affine spin fit of the two faces. [Laurent table and both transports](fixtures/two-loop-gg-d0409-next-e9-daughters-physical.json) · [Checks, word accounting and timings](fixtures/two-loop-gg-d0409-next-e9-daughters-checks.json)

| Power of $\epsilon$ | Real | Imaginary | $s_4-s_0$ transport difference, real / imaginary | Propagated transport bound |
|---:|---:|---:|---:|---:|
| −4 | 0 (exact) | 0 (exact) | 0 | 0 |
| −3 | 1130.5585410 | 525.9399813 | 0 / 0 | $2.8\times10^{-26}$ |
| −2 | 8514.6937897 | 15499.5119761 | $-3.0\times10^{-25}$ / $-8.7\times10^{-26}$ | $1.6\times10^{-22}$ |
| −1 | −59980.4317023 | 24190.1772966 | $-4.8\times10^{-24}$ / $-4.5\times10^{-24}$ | $6.2\times10^{-21}$ |
| 0 | −11546.7604813 | −136934.4438863 | $-4.9\times10^{-23}$ / $-1.1\times10^{-22}$ | $1.4\times10^{-19}$ |

The exact canonical coefficients have at most a third-order pole, so the fourth-order pole of this class is exactly zero and canonical T2 masters through weight three suffice. Adding the committed affine two-face sum gives $-12878.0312-80962.7483i$ for the 1,240 evaluated non-scaleless words. Its third-order pole is $619.2397+633.8827i$. This is still a partial graph value.

## Word accounting

The classes partition all 5,309 signed words of the uncut numerator. Each word is assigned by its set of positive physical lines. The census reuses the archived scaleless certificate. [Census](fixtures/two-loop-gg-d0409-next-e9-daughters-census.json)

| Class | Words | Sectors | Status |
|---|---:|---:|---|
| Eight-line, edge-9 and edge-12 faces | 105 | 3 | Committed [two faces](D0409_COMPLETE_E9.md) |
| Scaleless | 1,294 | 136 | Committed [certificate](fixtures/two-loop-gg-d0409-scaleless-sectors.json) |
| **No e9, undotted e10 and e11** | **1,135** | **27** | **This calculation** |
| Full light triangle e9,e10,e11 below eight lines | 1,660 | 26 | Open |
| No e10, light bubble e9,e11 | 1,115 | 26 | [Integrated separately](D0409_E10_BUBBLE.md) |

The selected words have inner tensor rank at most two in $D_5=l^2$ and the three ISPs, and outer numerator degree at most three before the inner integration. The resulting outer words reach degree four. Of them, 650 carry a positive power of $D_4=k^2$ (native e8) and 485 do not.

## Native signed reduction

With $q=l+p_1$ the surviving inner lines are $A=q^2$ (e10) and $B=(q+k)^2$ (e11), so the bubble depends only on $X=k^2$. The numerator uses $D_5=A-2q\cdot p_1$ and $Z_i=2q\cdot p_i-2p_1\cdot p_i$. Terms that cancel $A$ or $B$ are scaleless, so $D_5^m$ contributes as $(-2q\cdot p_1)^m$. The exact transverse projection reuses the existing edge-9 tensor code with undotted inner powers. Each word keeps its own native outer powers on e5, e6, e7, e8 and e12, including zero and negative powers. All 1,135 tensors pass three exact Feynman-parameter comparisons at independent rational dimensions and outer points, 3,405 equalities in total. Weighting with the complex numerator gives 251 outer words $X^{-c}B_{11}(X)\prod T_i^{-a_i}$. Each outer word becomes a native T2 integral with $c$ dots on e10 or with an $X$ numerator. [Signed bubble integration and census](examples/d0409_next_bubble.rs)

The 251 outer words become 390 native T2 targets, including the shared transverse calibration. The ordinary search used all 14 nonzero T2 sectors with seed limits up to three dots, numerator degree six and total degree seven. It selected 12,139 equations for 354 non-scaleless sources. The exact rational reconstruction in $\epsilon$ required 256 primes, 7,654 CRT bits and 4,654 regulator probes. The transverse calibration reproduced the archived edge-9 calibration exactly over $\mathbb{Q}(\epsilon)$. The same canonical rotation as the edge-9 face passed its 228 literal basis-insertion checks. The table convolves the 19 canonical T2 rows from both published boundary transports. [Plans and exact fits](fixtures/two-loop-gg-d0409-next-e9-daughters-ordinary.json.gz) · [Canonical conversion and convolution](examples/d0409_t2_value.rs)

## Independent tests and controls

- **Unintegrated momentum IBP.** The 485 words without e8 were also reduced directly as native eleven-index integrals with their $D_5$ and ISP numerators. A shared 592-source plan reduced the integrated and unintegrated sources. Both reductions agree in all 38 raw-master components at $(p,\epsilon)=(1400000023,7/29)$ and $(1600000009,-5/19)$. **Falsifying control:** dropping the $(-1)^m$ sign from $D_5^m\to(-2q\cdot p_1)^m$ changes all 38 components at both points.
- **Separate standard-library differentiation.** `replay_d0409_deep.py` used the opposite inner dot placement, on e11 instead of e10, at two primes absent from the fit. It differentiated every selected native row again and reproduced the Rust probe. It also verified all 38 exact $\mathbb{Q}(\epsilon)$ coefficients. The second point used reversed source order.
- **Closed-form one-scale integrals.** In the massless sector with e7, e10 and e11, and the on-shell sector with e6, e10 and e11, the inner bubble leaves a one-loop integral with power $\epsilon+c-n$ of $-X$. Its gamma-function value gives the reduction coefficient exactly. Thirty-four words with up to two inner dots, $X^3$ numerators and cubic outer powers matched at both fields, for 68 checks. Their other 2,516 raw slots vanish. **Control:** using exponent $2\epsilon$, plus the massless formula in the on-shell sector, fails all 68. [Closed-form verifier](cluster/verify_d0409_next_one_scale.py)
- **Two boundary transports.** The $s_4$ and $s_0$ T2 master evaluations differ by at most $1.1\times10^{-22}$ in the finite part. The propagated master error is $1.4\times10^{-19}$.

## Both light-loop orientations

D0410 reverses the light triangle. After normalizing by their first ordered-colour components, D0409 has colour multipliers $(1,1/8,0)$ and D0410 has $(1,-1,3/2)$. The two fits use the same scalar labels. Their first components satisfy $M_{410}=M_{409}/8$ up to fit precision. For the finite class, $8M_{410}-M_{409}=-1.6\times10^{-7}+1.4\times10^{-7}i$. The pair projection uses each fitted numerator and its own transport from both boundaries. Replacing D0410 by the charge-conjugation prediction shifts the raw finite interference by $-4.80\times10^{-17}$ GeV$^{-2}$. [Orientation projection](cluster/project_d0409_next_pair.py)

| $\epsilon$ power | $2\,\mathrm{Re}(M_0^\dagger M_2)$ D0409 [GeV$^{-2}$] | D0410 | Pair |
|---:|---:|---:|---:|
| −3 | $-4.727993\times10^{-7}$ | $-1.350855\times10^{-7}$ | $-6.078849\times10^{-7}$ |
| −2 | $1.924988\times10^{-6}$ | $5.499967\times10^{-7}$ | $2.474985\times10^{-6}$ |
| −1 | $4.985101\times10^{-5}$ | $1.424315\times10^{-5}$ | $6.409415\times10^{-5}$ |
| 0 | $-5.772131\times10^{-5}$ | $-1.649180\times10^{-5}$ | $-7.421311\times10^{-5}$ |

The values are for helicity $(-,+,-,+)$, summed over colours and not averaged. They contain the factor $-i/[(16\pi^2)^2m_t]$, $n_l^1$, and no UV renormalization. With $e^{2\gamma_E\epsilon}$ the finite pair term is $1.2725336\times10^{-6}$ GeV$^{-2}$. The Born weights are again checked independently to $2.4\times10^{-16}$ relative. [Pair interference](fixtures/two-loop-gg-d0409-next-e9-daughters-pair.json)

For the two faces and this bubble, the combined bare finite Born interference is $-3.8904399\times10^{-5}$ GeV$^{-2}$, or $+7.4597705\times10^{-6}$ GeV$^{-2}$ with $e^{2\gamma_E\epsilon}$ at $\mu=m_t$. These three contributions cover 1,240 non-scaleless words per orientation. The cumulative check also includes the subsequent e10-cancelled bubble. The physical fourth-order pole of the two faces remains unresolved. [Cumulative check](cluster/combine_d0409_pair_projections.py) · [Second bubble](D0409_E10_BUBBLE.md)

## Rational masses and other kinematics

The reduction depends only on the exact chart $(m_H^2/m_t^2,s,t_{13},t_{14},t_{23},t_{24})$ with $m_t=1$. A synthetic chart $(13/25,17/2,-7/4,-4/3,-2,-11/4)$ was run through the same steps: bubble integration, 3,405 Feynman checks, T2 embedding, the ordinary plan, the direct native route and the unsigned control. The plan took about 60 s. The two routes again agreed in all 38 components, and the control again changed all 38. Physical values at another point still need the native numerator substituted there. They also need new T2 transports and a canonical rotation evaluated with that point's radicals. Only the archived event currently has both.

## Timings

The measurements come from one regenerate replay on a shared, heavily loaded login node, one core per step. [Per-step times](fixtures/two-loop-gg-d0409-next-e9-daughters-checks.json)

| Step | Seconds |
|---|---:|
| Census, tensor integration and 3,405 Feynman checks, per orientation | 0.13 |
| T2 embedding of the three composed sources | 0.17 |
| Ordinary search: physical plan for 354 sources and 12,139 rows | 90.5 |
| Ordinary search: plan for the direct and integrated routes, 592 sources | 61.3 |
| $\mathbb{Q}(\epsilon)$ fit for D0409: 256 primes, 4,654 probes | 60.1 |
| $\mathbb{Q}(\epsilon)$ fit for the D0410 numerator | 55.7 |
| Transverse calibration fit: 16 primes | 2.4 |
| Six finite-field route evaluations | 0.43 |
| Python momentum replays at two fields | 4.1 and 17.3 |
| Closed-form one-scale checks, including their own 384-source plan | 100.8 |
| Canonical projection and transports, per orientation | 4.3 |
| Orientation and Born projection | 0.8 |

The 27 component timings in the archived receipt sum to 403.05 s. A separate cold regeneration from the same numerator and prebuilt binaries took **456.49 s external wall time**, including 453.88 s in timed stages. It rebuilt both fits, compared the derived tables and projected the two independent orientations. A prior replay from archived plans and fits spent 33.15 s in its timed validation stages.

## Replay

Build the four examples and run from the repository root. `verify` reuses the archived plans and fits. It repeats the tensor integration, the route comparison, the Python differentiation, the closed-form checks, both transports and the orientation projection. `regenerate` also rebuilds all plans and fits and requires identical exact coefficients. The published T2 basis and weight-zero tables default to the extracted copies under `checks/oracle/two-loop`. Override them with `T2_BASIS` and `T1_WEIGHT0`.

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_next_bubble --example d0409_t2_input --example d0409_deep --example d0409_t2_value
work=$(mktemp -d)
bash reduction/examples/replay_d0409_next_e9_daughters.sh "$work" verify
bash reduction/examples/replay_d0409_next_e9_daughters.sh "$work/full" regenerate
```

`d0409_t2_input` now accepts this class's composed-source schema in addition to the edge-9 schema. Its handling of the edge-9 input is unchanged. [Replay script](examples/replay_d0409_next_e9_daughters.sh)
