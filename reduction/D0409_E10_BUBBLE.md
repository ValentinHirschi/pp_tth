# D0409/D0410 words with a cancelled edge 10 and the light bubble e9,e11

At the archived 500 GeV event, helicity 5 and ordered colour 0, the **1,115 native D0409 words that keep e9 and e11 but cancel the light line e10 give $-884.6746050562-445.7041735535i$ at finite order**. These words lie outside the committed edge-9 and edge-12 faces and outside the 1,135 words of the [e9-cancelled class](D0409_NEXT_E9_DAUGHTERS.md). Conventions follow that class: unit couplings, $m_t^2=\mu^2=1$, $D=4-2\epsilon$, two raw $d^Dk/(i\pi^{D/2})$ measures, and the stored binary64 numerator, which is the affine spin fit. [Laurent series for both orientations and the low-word shift](fixtures/two-loop-gg-d0409-e10-bubble-physical.json) · [Checks, word accounting and timings](fixtures/two-loop-gg-d0409-e10-bubble-checks.json)

| Power of $\epsilon$ | Real | Imaginary | $s_4-s_0$ transport difference, real / imaginary | Propagated transport bound |
|---:|---:|---:|---:|---:|
| −4 | 0 (exact) | 0 (exact) | 0 | 0 |
| −3 | −23.8861176961 | −22.5377492153 | $-9.4\times10^{-43}$ / $1.7\times10^{-42}$ | $3.1\times10^{-27}$ |
| −2 | 122.7707110351 | 1.2559055174 | $5.4\times10^{-27}$ / $5.1\times10^{-27}$ | $1.2\times10^{-22}$ |
| −1 | −370.1550489476 | 252.9680858998 | $-1.5\times10^{-26}$ / $1.9\times10^{-25}$ | $4.6\times10^{-21}$ |
| 0 | −884.6746050562 | −445.7041735535 | $-1.1\times10^{-24}$ / $7.4\times10^{-25}$ | $1.0\times10^{-19}$ |

All exact canonical coefficients have at most a third-order pole, so the fourth-order pole is exactly zero and canonical masters through weight three suffice. The finite value is small because of a cancellation: T1[78,79] contribute $41652.2704+68950.7704i$ and the 17 lower directions contribute $-42536.9450-69396.4746i$. Both pieces carry propagated bounds near $10^{-19}$.

Adding this class to the 1,240 words already evaluated gives $-13762.7058-81408.4525i$ at finite order for 2,355 non-scaleless words. Those 1,240 are the affine two-face sum plus the e9-cancelled class. The third-order pole of this sum is $595.3536+611.3450i$. This is still a partial graph value.

## Word accounting

The census uses the same partition of all 5,309 signed words and the same archived scaleless certificate as the e9-cancelled class. It reproduces every class count of that census. [Census](fixtures/two-loop-gg-d0409-e10-bubble-census.json)

| Class | Words | Sectors | Status |
|---|---:|---:|---|
| Eight-line, edge-9 and edge-12 faces | 105 | 3 | Committed [two faces](D0409_COMPLETE_E9.md) |
| Scaleless | 1,294 | 136 | Committed [certificate](fixtures/two-loop-gg-d0409-scaleless-sectors.json) |
| No e9, undotted e10 and e11 | 1,135 | 27 | Committed [e9-cancelled class](D0409_NEXT_E9_DAUGHTERS.md) |
| **No e10, undotted e9 and e11** | **1,115** | **26** | **This calculation** |
| Full light triangle e9,e10,e11 below eight lines | 1,660 | 26 | Open |

Every selected word has undotted e9, e11 and outer powers at most one. It carries $D_6^m$ (native e10) with $m=0,1,2$ in 784, 277 and 54 words. The e12 power is $1,0,-1,-2,-3$ in 635, 315, 125, 35 and 5 words. The inner tensor rank, counting $D_6$ and the three ISPs, is at most two. D0410 has the same 1,115 words and the same class counts.

## Routing: paper T1, not T2

With $K=k+p_1$ the surviving inner lines are $A=l^2$ (e9) and $B=(l+K)^2$ (e11). The bubble therefore sits on the massless line $K$ between the two gluon legs. Its scale is $Y=K^2=D_8$, native e12. The spectators are $D_1,D_2,D_3,D_4$. In the published crossed T1 penta-box routing this is native $D_1,D_2,D_3,D_4,D_7,D_5\to\rho_2,\rho_3,\rho_1,\rho_4,\rho_5,\rho_7$, with $D_6\to\rho_8$ and $D_8\to\rho_9$ as ISPs. That is T1 sector 95 and its subsectors. The T2 penta-bubble family of the e9-cancelled class puts the bubble on a line adjacent to a top propagator. It cannot contain these words, so this calculation evaluates the canonical T1 basis. The same $s_4$ and $s_0$ transports are used. This is the routing of the edge-12 sector-95 daughters in [the edge-12 calculation](D0409_E12.md).

## Native signed reduction

$D_6=(l+p_1)^2=A+2l\cdot p_1$. Any term with a power of $A$ cancels the undotted e9 and leaves a scaleless one-line integral. Hence $D_6^m\to(+2l\cdot p_1)^m$, with no sign, unlike the $(-2q\cdot p_1)^m$ of the e9-cancelled class. The ISPs $Z_i=2l\cdot p_i$ need no offset. The tensor bubble is projected perpendicular to $K$ in the sector-95 chart. An independent exact momentum test reconstructs the four longitudinal forms $2K\cdot e_i$ from explicit outer momenta in 12 checks. All 1,115 tensors pass three exact full-$D$ Feynman-parameter comparisons, 3,345 equalities per orientation. The complex weights give 4,451 outer terms that merge into 252 outer words $Y^{-c}B_{11}(Y)\prod T_i^{-a_i}$. [Bubble integration, census and promotion](examples/d0409_e10_bubble.rs)

Full-spectator words occur for $c=-4,\ldots,1$. This lies inside the archived exact sector-95 Cayley recurrence, which covers $c=-4,\ldots,2$. That recurrence reduces them to $U_{-1},U_0$ and proper spectators. The $\mu_{11}/D_7$ promotion of the edge-12 face then gives exact $\mathbb Q(\epsilon)$ coefficients of T1[78] and T1[79]. Six rational checks of the change of basis pass. Both coefficients have pole order three. The 306 remaining proper outer words return to the uncut native family with central dots on e9, or on e11 for the exchange test. This gives 431 native targets, and 918 uncancelled gamma ratios pass. [Native embedding](examples/d0409_s95_input.rs)

The ordinary search in the 12 nonzero subsectors of 95 selected 12,333 momentum-derivative equations and 17 master definitions for 370 non-scaleless sources. Another 61 sources are scaleless. The seed bounds were two dots, numerator degree five and total degree six. Sector 84 needed three dots, numerator degree six and total degree seven. The exact $\epsilon$ reconstruction used 256 primes, 7,654 CRT bits and 4,654 regulator probes, 768 of them off the training set. The 17 raw directions map onto T1[5–8,17–21,39–46]. Their literal published `Insertion` definitions passed 204 rational checks. The 190 complex canonical cells agree between the D0409 and D0937 exports. [Plans and exact fits](fixtures/two-loop-gg-d0409-e10-bubble-ordinary.json.gz)

## Independent tests and controls

- **Unintegrated momentum IBP.** 430 words have no e12 denominator and lack at least one spectator. They were also reduced directly as native eleven-index integrals with their $D_6$ and ISP numerators. A shared 490-source plan reduced the integrated and direct sources. Both reductions agree in all 34 raw-master components at $(p,\epsilon)=(1400000023,7/29)$ and $(1600000009,-5/19)$. **Falsifying control:** putting the e9-class sign $(-1)^m$ on $D_6^m$ changes all 34 components at both points.
- **Separate standard-library differentiation.** `replay_d0409_deep.py` used the opposite inner dot placement, on e11 instead of e9, at two primes absent from the fit. It differentiated every selected native row again, reproduced the Rust probe and verified all 34 exact $\mathbb Q(\epsilon)$ coefficients. The second point used reversed source order.
- **Closed-form massless triangle.** In T1 sector 89 (e7, e8, bubble) the integrated bubble leaves a massless triangle with two light-like legs. The line $K$ between them carries power $\epsilon+c-n$. The gamma-function formula gives the coefficient on S89_unit exactly. Fifty-five words with powers up to three on e7 and e8, up to two inner dots and up to $Y^3$ numerators matched at both fields, for 110 checks. Their other 1,760 raw slots vanish. Twelve words in the scaleless sectors 81 and 88 reduce to zero at both fields, for 24 checks. **Controls:** the two-point formula and the triangle with e8 between the legs each fail 108 of the 110 checks. The word with one inner dot and one $Y$ numerator leaves the $K$ exponent unchanged, so no control can distinguish it. [Closed-form verifier](cluster/verify_d0409_e10_one_scale.py)
- **Two boundary transports.** The $s_4$ and $s_0$ T1 evaluations differ by at most $1.3\times10^{-24}$ at finite order. The propagated master error is $1.0\times10^{-19}$.

## Both light-loop orientations

Each orientation was reduced from its own native numerator through the full pipeline, with the same plan and an independent fit. The D0410 ordered-colour-0 class value is $-110.5843256320-55.7130216942i$. Eight times it minus the D0409 value is $-3.5\times10^{-12}-4.1\times10^{-11}i$ at finite order and at most $1.7\times10^{-11}$ in any pole coefficient. The selected D0410 words equal one eighth of the D0409 words within $4.4\times10^{-8}$ for components up to $2.1\times10^4$. The physical pair uses each orientation's own value, with D0409 multipliers $(1,1/8,0)$ and D0410 multipliers $8\cdot(1/8,-1/8,3/16)$ relative to its own first component. The e9-cancelled convention, which uses D0409 weights for both orientations, agrees within $4.8\times10^{-21}$ GeV$^{-2}$. [Orientation and Born projection](cluster/project_d0409_e10_pair.py)

| $\epsilon$ power | $2\,\mathrm{Re}(M_0^\dagger M_2)$ D0409 [GeV$^{-2}$] | D0410 | Pair |
|---:|---:|---:|---:|
| −3 | $4.556875\times10^{-9}$ | $1.301964\times10^{-9}$ | $5.858839\times10^{-9}$ |
| −2 | $-7.789953\times10^{-8}$ | $-2.225701\times10^{-8}$ | $-1.001565\times10^{-7}$ |
| −1 | $3.569392\times10^{-7}$ | $1.019826\times10^{-7}$ | $4.589219\times10^{-7}$ |
| 0 | $3.537343\times10^{-7}$ | $1.010670\times10^{-7}$ | $4.548013\times10^{-7}$ |

The values are for helicity $(-,+,-,+)$, summed over colours and not averaged. They include the factor $-i/[(16\pi^2)^2m_t]$ and $n_l^1$. No UV renormalization is applied. With $e^{2\gamma_E\epsilon}$ the finite pair term is $9.193575\times10^{-7}$ GeV$^{-2}$. The independent Born weights agree to $2.4\times10^{-16}$ relative. The finite pair differs by $1.35\times10^{-33}$ GeV$^{-2}$ between transports. Adding the individual transported uncertainties with the absolute Born weights gives $1.43\times10^{-28}$ GeV$^{-2}$. [Pair interference](fixtures/two-loop-gg-d0409-e10-bubble-pair.json)

Adding both bubble classes and the two earlier faces gives **$-3.84495975\times10^{-5}$ GeV$^{-2}$ raw finite**, or **$+8.37912797\times10^{-6}$ GeV$^{-2}$** with $e^{2\gamma_E\epsilon}$. The sum first combines the three ordered-colour amplitudes at helicity $(-,+,-,+)$. Each bubble uses its two fitted orientations. Of 5,309 native words per orientation, 2,355 now have non-scaleless integrals evaluated and 1,294 vanish. The 1,660 open words in 26 sectors all retain the full light triangle. Both bubble classes vanish exactly at $\epsilon^{-4}$. The earlier faces carry a fit residual at that order. Run `python -B reduction/cluster/combine_d0409_pair_projections.py` to check the five Laurent coefficients and recount each word from both native numerators. [Combined projection](cluster/combine_d0409_pair_projections.py)

## Numerator sensitivity

The stored numerator is double-double. The low words were run separately through the same exact pipeline with an independent 272-prime fit. They shift the finite D0409 value by $2.67\times10^{-11}+5.89\times10^{-12}i$ and its Born interference by $-1.43\times10^{-20}$ GeV$^{-2}$. Extending that shift to the reversed orientation by charge conjugation gives an estimated pair shift of $-1.83\times10^{-20}$ GeV$^{-2}$. The D0410 orientation gives a second, independent native numerator, and its residual $8\cdot$D0410$-$D0409 is $4\times10^{-11}$ at finite order. Both measures are about $3\times10^{-14}$ relative to the finite value. That is far above the $10^{-19}$ transport bound, so numerator precision dominates the uncertainty of this class. Neither measure is a full numerator error, because the spin-fit uncertainty documented for [the two faces](D0409_AFFINE.md) is not reassessed here.

## Rational masses and other kinematics

The tensor integration, recurrence check and ordinary reduction depend only on the exact chart $(m_H^2/m_t^2,s,t_{13},t_{14},t_{23},t_{24})$ with $m_t=1$. A fresh rational chart $(13/25,23/3,-5/4,-7/5,-9/4,-12/7)$, different from the precursor's synthetic point, was run through several steps. These were the bubble integration with 3,345 Feynman checks and 12 chart checks, the embedding, a new 490-source plan of 9,601 equations, the direct native route and the flipped-$D_6$ control. The two routes agreed in all 34 components at both fields, and the control changed all 34. The exact sector-95 Cayley recurrence exists only at the archived event, so the 65 words with all four spectators cannot be promoted at the new chart. A physical value there would also need the native numerator at that point and new T1 transports.

## Timings

Single-core steps on a shared login node; the per-step table is in the checks fixture.

| Step | Seconds |
|---|---:|
| Census, tensor integration, 3,345 Feynman checks, recurrence and promotion, per orientation | 2.2–2.7 |
| Native embedding, per lane | 0.02–0.4 |
| Ordinary search: physical plan, 370 sources, 12,333 rows | 85.3 |
| Ordinary search: route plan, 490 sources | 60.3 (43.4 at the rational chart) |
| $\mathbb Q(\epsilon)$ fit, D0409: 256 primes, 4,654 probes | 100.1 |
| $\mathbb Q(\epsilon)$ fit, D0410 / low words | 75.4 / 75.0 |
| Fourteen finite-field route and probe evaluations | 0.07–0.11 each |
| Python momentum replays at two fields | 5.6 and 16.2 |
| Closed-form sector-89 checks, own 422-source plan included | 95.4 (10.4 with archived plan) |
| Canonical T1[78,79] and 17-direction convolution, per run | 0.1 |
| Orientation and Born projection | 0.3 |

The full `regenerate` replay took 545 s. It rebuilt the plans in 67.3, 59.8 and 47.9 s, the fits in 92.7, 75.4 and 75.9 s, and the closed-form plan in 97.7 s, and it reproduced every archived table. With the archived plans and fits, `verify` takes 40 s.

## Replay

Build the five examples and run from the repository root. `verify` reuses the archived plans and fits. It repeats the tensor integration, the promotion and embedding, the route comparison at both charts, the Python differentiation, the closed-form checks, both transports and the orientation projection. `regenerate` also rebuilds all four plans and three fits and requires identical exact coefficients and selected equations. The published T1 basis defaults to `checks/oracle/two-loop/2312.08131v2/anc/T1/basis.m`. Override it with `T1_BASIS`.

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_e10_bubble --example d0409_s95_input --example d0409_deep \
  --example d0409_e12_value --example d0409_deep_value
work=$(mktemp -d)
bash reduction/examples/replay_d0409_e10_bubble.sh "$work" verify
bash reduction/examples/replay_d0409_e10_bubble.sh "$work/full" regenerate
```

`d0409_s95_input` and `d0409_e12_value` are used unchanged. The new projection writes their edge-12 sector-95 schema. A one-line adapter supplies the empty sector-215 table that `d0409_e12_value` requires. [Replay script](examples/replay_d0409_e10_bubble.sh)
