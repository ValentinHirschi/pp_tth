# D0409 graph-level control of the four-class cancellation

At the archived 500 GeV event, helicity 5 and ordered colour 0, the four non-scaleless word classes of D0409 sum to $-3.28987186+0.15506817i$ at finite order. The classes themselves are of order $10^5$. The [full-triangle release](D0409_FULL_TRIANGLE.md) left open whether this reflects a structural zero of the light-triangle graph or a small physical value. This control uses no new reduction or fit. It tests the cancellation at the pointwise light-loop level, at the level of exact canonical weights, and against every numerical uncertainty that the archive quantifies.

**Result.** The cancellation is controlled numerically, but no exact zero is found.

- The l-integrated integrand is nonzero and of moderate size.
- The class partition is inflated by $3\times10^2$ to $9\times10^3$ already at the level of the k-integrand.
- No master-by-master identity cancels the classes.
- At $\epsilon^{-3}$ the residual involves only rational coefficient data and rational weight-zero master constants. No transport enters there.

The structural-zero hypotheses are therefore falsified as necessary explanations. Their quantitative alternative, an inflated basis, accounts for 2.5 to 4 of the 4.5 to 5 orders of cancellation. The residual is reproduced exactly, but it is still **not a verified physical value**. That needs an independent integration or reduction of the whole graph. [Control script](cluster/d0409_graph_control.py) · [Replay](examples/replay_d0409_graph_control.sh) · [Deterministic evidence](fixtures/two-loop-gg-d0409-graph-control.json)

Conventions are those of the class releases: unit couplings, $m_t^2=\mu^2=1$, $D=4-2\epsilon$, two raw $d^Dk/(i\pi^{D/2})$ measures and the stored binary64 numerator.

## 1. Conventions of the stored Cartesian numerator

The 2,749-monomial numerator in $(k^0..k^3,l^0..l^3,\mu_{11},\mu_{12},\mu_{22})$ was evaluated on the eight-line cut and compared with the archived three-ISP top-sector table. The cut uses real loop momenta: $k^2=l^2=k\cdot l=0$ and all eight native lines on shell, with $Z=(2l\cdot p_2,2l\cdot p_t,2l\cdot p_{\bar t})$ free. At three ISP points and $\epsilon=0,0.3$ the largest relative difference is $4.0\times10^{-13}$. This fixes contravariant components, the native routing $D_5=l^2$, $D_6=(l+p_1)^2$, $D_7=(k+l+p_1)^2$, and $\mu_{ij}=\tilde k_i\cdot\tilde k_j$ as a Euclidean sum, so $k^2=k_4^2-\mu_{11}$.

## 2. Pointwise light-loop integration: no integrand-level zero

For four-dimensional Euclidean $k$ ($X=k^2<0$, $Y=(k+p_1)^2<0$), the script integrates the light loop exactly:

$$G(k)=\int\frac{d^Dl}{i\pi^{D/2}}\frac{N(k,l,\mu_{22})}{l^2(l+p_1)^2(l+k+p_1)^2}.$$

It uses Feynman parameters and D-dimensional tensor averages, including $\mu_{22}\to-(D-4)\ell^2/D$, at 30 digits. The scalar triangle reproduces $\frac{1-2\epsilon}{\epsilon}\,\frac{B(X)-B(Y)}{X-Y}$. The same integral is evaluated per class from the 5,309-word numerator. D0410 uses its own independently fitted numerator in D0409 loops.

| $\epsilon$ | $k$ | $G(k)$ | faces | e9 bubble | e10 bubble | triangle | scaleless |
|---:|---|---:|---:|---:|---:|---:|---:|
| −0.3 | (−0.2816,−0.5425,0.8905,0.8029) | $-71.01+62.64i$ | 7763 | 6320 | 303 | 1981 | 262 |
| −0.3 | (−0.17,0.0828,0.8783,−0.2376) | $-93.55-45.42i$ | 3417 | 4902 | 316 | 1067 | 106 |
| −0.3 | (−0.0025,−0.9419,−0.5566,−0.1242) | $91.70+100.40i$ | 4287 | 5511 | 857 | 480 | 875 |
| −0.15 | first $k$ | $-115.62+98.63i$ | 8809 | 8184 | 349 | 1235 | 287 |
| −0.15 | second $k$ | $-190.95-77.67i$ | 4541 | 5739 | 400 | 648 | 158 |
| −0.15 | third $k$ | $167.64+198.77i$ | 4709 | 6274 | 1070 | 298 | 825 |

The class columns give $|G_{\rm class}/G|$.

- $G(k)$ is nonzero and of moderate size at every point.
- The class pieces sum to the Cartesian $G$ within $1.0\times10^{-11}$ relative.
- $8G_{\rm D0410}-G_{\rm D0409}$ vanishes per class and in total within $3.6\times10^{-11}$ relative.

The partition is therefore inflated by $3\times10^2$ to $9\times10^3$ at the k-integrand level, in both orientations and at both $\epsilon$. This points to the basis, not to the physics. Even the scaleless class is $10^2$ to $10^3$ times $G$ pointwise, although it integrates to zero. Its outer-loop scaleless words are nonzero at fixed $k$.

The origin is the word basis itself. Its coefficients reach $2.8\times10^5$ at numerator degree one in $(D_i,Z_j)$, $1.6\times10^5$ at degree two and $7\times10^2$ at degree five. The Cartesian maximum is 439. The four-momentum chart is well conditioned, with determinant $-1.85$ and $|A^{-1}|\le3.6$. So the growth comes from re-expanding a degree-six polynomial around the propagators' constant offsets ($s/m_t^2=8.32$, $s^3\approx580$), not from inverting the momentum chart.

**Falsified:** a zero of the l-integrated integrand on the $\mu_{11}=0$ slice. A Ward relation in the on-shell gluon $p_1$ cannot be tested with the stored fixed-helicity numerator. It would also have to make $\int G/(D_1D_2D_3XY)$ vanish while $G\neq0$, and nothing here requires it.

## 3. Exact canonical weights: no master-by-master cancellation

Each class's exact canonical weights are rebuilt as Fractions from the archived $\mathbb Q(\epsilon)$ fits and canonical maps:

- e12 face: the archived affine weights.
- e9 face: pinned plus difference T2 canonical.
- The two bubbles and the three triangle stages: canonical-only replays of the archived fits. Both bubble replays reproduce their archived physical tables exactly.

T2 rows 1,2,3,4,6,8,9,10,11,16,17 are identified with the proven common T1 masters 4,9,10,1,22,23,24,25,26,53,54. Every class value is reproduced, for example the e12 face $206921.94843+54162.24059i$ and the e9 face $-208253.21915+1809.45498i$. Summing the weights per master and contracting once with the archived masters gives the graph:

| $\epsilon$ | Total | Largest single-master contribution | $\sum$ abs. master contributions |
|---:|---:|---:|---:|
| −4 | $3.2\times10^{-14}+1.8\times10^{-14}i$ | $1.3\times10^{-11}$ | $8.6\times10^{-11}$ |
| −3 | $-0.0070346036-0.0020477641i$ | 198 | 1,075 |
| −2 | $0.4401931033+0.1420860228i$ | 1,328 | 10,041 |
| −1 | $-0.4573541622+1.9088192993i$ | 7,914 | 45,231 |
| 0 | $-3.2898718631+0.1550681726i$ | 15,935 | 96,113 |

Over 46 masters and 191 weight cells, the summed weight divided by the largest class weight has median $1.6\times10^{-2}$ and maximum $0.33$. The finite total is then a further cancellation of contributions up to $1.6\times10^4$, led by T1[24] $7430.8+14096.0i$, T2[13] $-1073.6-13767.0i$ and T2[5] $4119.2+7312.6i$.

Pairwise comparison of all 57 archived master vectors through weight four finds only the 11 proven identities. The family totals at finite order are T1 $1164.90-1338.57i$ and T2 $-1168.19+1338.73i$. The two face sum is $-1331.27+55971.70i$. No grouping of earlier faces or classes cancels on its own; only the complete sum does.

**Falsified:** a per-master or per-family identity, and the hypothesis that a grouping of the earlier faces explains the suppression.

## 4. Error budget of the residual

| Source | Size on the finite raw residual $-3.29+0.16i$ | How determined |
|---|---|---|
| Transport | $\le1.4\times10^{-18}$ bound, $s_4-s_0$ difference $\le10^{-22}$ | Archived. At $\epsilon^{-3}$ no transported value enters: the residual splits into $-0.00703460357888-0.00204776411361i$ from $\epsilon^{-3}$ weights times rational weight-zero constants, plus $-1.6\times10^{-13}-9.5\times10^{-14}i$ from noise-level $\epsilon^{-4}$ weights times weight one |
| Numerator rounding (double-double low words) | $\sim10^{-10}$ per class | Archived low-word lanes |
| Numerator fit (independent D0409/D0410 native fits) | $10^{-12}$–$4\times10^{-11}$ relative per class, pointwise and integrated | Section 2 and archived class pairs |
| Spin interpolation | Exactly affine in $D_s$: $\epsilon^2$ Cartesian coefficients $\le2\times10^{-11}$ against $\epsilon^0$ up to 439 and $\epsilon^1$ up to 95; face affine−pinned shift $8.9\times10^{-7}$ | Stored numerator; archived faces |
| Face quartic pole | $\sim10^{-11}$ | Archived |
| Phase | None | All classes carry the same native phase, and the cancellation happens before $-i/[(16\pi^2)^2m_t]$ and the Born projection |
| Spurious surface terms (basis inflation) | Classes $3\times10^2$–$9\times10^3$ times the integrand pointwise; integrated class/total $\approx10^{4.5}$–$10^{5}$ | Sections 2 and 3 |

Numerical error is excluded as the source of the residual by at least six orders of magnitude. The remaining possibilities are that the residual is the physical graph value, or that some class has a defect that no internal check sees. The second option would have to be a rational-coefficient error at the $\epsilon^{-3}$ level, of relative size $7\times10^{-6}$ of the summed master contributions.

## 5. Point dependence and what remains

Everything above uses one event. The measured inflation depends on the loop point: across the six $(k,\epsilon)$ points it spans more than an order of magnitude per class. The normalized five-point Gram determinant at this event, $\Delta_5/s^4=\det(2p_i\cdot p_j)/s^4=-4.46\times10^{-5}$, is numerically close to the total/class ratios. Rescaling the final state to 1, 2 and 5 TeV gives $-2.9\times10^{-3}$, $-4.7\times10^{-3}$ and $-5.3\times10^{-3}$. One event cannot test such a scaling, and the pointwise inflation is not a Gram effect (section 2). This is recorded as an observation only.

A second independent event was not attempted. Its cost is a native numerator, new T1/T2 transports and roots, about 2.0 CPU-hours of full-triangle plans and 3.3 CPU-hours of fits, plus the faces and both bubbles. The login node ran at load 560–650 on 384 cores. The decisive next control is an independent value of the whole graph: a second event, or a direct reduction of the complete numerator without the class partition.

## Replay and costs

```bash
cargo build --release --locked --offline -j2 --manifest-path reduction/Cargo.toml \
  --example d0409_full_triangle --example d0409_full_triangle_s215 --example d0409_full_triangle_bubble \
  --example d0409_t2_input --example d0409_s95_input --example d0409_e12_value --example d0409_deep_value \
  --example d0409_t2_value --example d0409_next_bubble --example d0409_e10_bubble
bash reduction/examples/replay_d0409_graph_control.sh "$(mktemp -d)"
```

The driver reuses steps 0–6 of the full-triangle release replay in verify mode, without its derivative and standard-library checks. It reruns both bubble classes up to their canonical rotations, checks those against their archives, runs the control and compares the result with the fixture. No plan or fit is rebuilt and Symbolica is not used. A fresh run passed in 403 s wall time at load about 560:

| Step | Seconds |
|---|---:|
| Full triangle, canonical outputs for 4 lanes × 4 stages × 2 families | 281 |
| e9 bubble canonical T2, per orientation | 3.4–3.5 |
| e10 bubble canonical T1, per orientation | 0.06 |
| Control report: cut check, 6 points × 2 orientations × 5 classes of 30-digit light-loop integrals (≈90 s), exact weight sums (≈3 s) | 106 |
