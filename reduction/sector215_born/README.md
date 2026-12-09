# Native mask 215 at the 500 GeV Born point

At the archived 500 GeV event, the bare native mask-215 contribution to the
Born interference is $+5.540530473621346\times10^{-4}$ GeV⁻² for
D0937+D0939 per light flavour and $-5.373532368453047\times10^{-2}$ GeV⁻²
for D0496. These are the raw finite parts from all 16 helicities, including
the feed from native mask 223. Native mask 215 maps to paper T1 sector 95
(S95) under exchange of the outgoing top and antitop. The numerical record
includes both T1 boundaries, every pole through the finite part, the spin-fit
variations, the contributions per master, and the restricted sums. [Born results](born.json)

## Born convention and weight classes

The observable is $2\,{\rm Re}\sum_h B_h^\dagger G M_h$ in GeV⁻², bare
and unaveraged, with one massive top, $g_s=|g_{Htt}|=1$ and $\mu=m_t$.
The colour vectors are $(-6,-6,1)$ for D0937+D0939 and $(0,0,1)$ for D0496.
Their Born projectors are $-24(\bar B_1+\bar B_2)$ and $4(\bar B_1+\bar B_2)$.
The raw measure is $d^D k/(i\pi^{D/2})$ per loop, $D=4-2\epsilon$, with phase
$-i/[(16\pi^2)^2 m_t]$. The `exp` columns give the finite part after multiplying
the entire Laurent series by $\exp(2\gamma_E\epsilon)$.

| s4, decimal $m_t=1733/10$ GeV | D0937+D0939 raw | D0937+D0939 exp | D0496 raw | D0496 exp |
|---|---:|---:|---:|---:|
| Native + from 223 | +5.540530473621346e−4 | +3.152048232475464e−4 | −5.373532368453047e−2 | −2.803583252435625e−2 |
| From 223 | +8.27567435627924e−4 | +5.07280309910422e−4 | −3.45476013890788e−2 | −1.70291258508799e−2 |
| Native direct | −2.73514388265789e−4 | −1.92075486662875e−4 | −1.91877222954517e−2 | −1.10067066734764e−2 |

Each flavour has **438 distinct 11-slot labels**. Of these, 16 have only native
weight, 387 only mask-223 weight and 35 carry both. The last 35 each enter
once with their two weights added. The class split keeps all 422 induced
weights and all 51 direct weights. Native direct is formed by subtracting exact
coefficients before contraction. Its fourth and third poles vanish. Its double
poles are $6.07\times10^{-20}$ and $2.90\times10^{-18}$ GeV⁻² respectively,
at the level of the numerator fits.

The 312 reached mask-223 pivots produce 1,434 six-line daughters, including
the 422 above. The original 42 outer columns and the 45 columns in the
upstream replay give the same 610 proper labels. At this event, 564 carry
nonzero physical weight and 46 vanish across all columns. Generic integer
weights at the same event activate all 46. [Same-chart controls](../sector215_upstream/fixtures/checks-zero-support.json)

Of the 81 upper rows, 62
carry weight. Native mask 247 has **297 active words** (75 native and 222
active upper-row tails). Its separate release reduces the parent and gives its
signed feed to T1[78,79], including the 115 labels shared with this selection.
Its native-245 daughter also has a signed projection onto T1[85,86]. The
mask-247 ledger tracks that daughter’s proper remainder and the other four
open daughter reductions. The three mask-255 masters
`(1,1,1,1,1,1,1,1,0,0,j)` with $j=-2,-1,0$ remain open.
[Native mask-247 feed](../sector247_feed/README.md)

## D0496 spin-fit variation

The central affine spin fit uses samples at $D_s=6,8$, denoted $L_{68}$.
The packed column has intercept $2c'$ and a slope converted separately from the
Cartesian $3c$ coefficients. At the native-word level none of its 10,318 complex
slopes equals exact $3c'$ or the binary64 product of rounded $c'$ by three.
Separate total and induced reductions of $c'$ supply $c'\epsilon^2$, with $c'$
exactly half the packed intercept. [Word-level measurements](../sector215_upstream/fixtures/weights-receipt.json)

At s4 and decimal $m_t$, the resulting
$P-L_{68}$ shifts are as follows, in GeV⁻².

| D0496 weight | Raw finite shift | Exp finite shift |
|---|---:|---:|
| Native + from 223 | −7.49611115201951e−12 | −2.94144037073450e−12 |
| From 223 | −7.73138487195987e−12 | −3.19355595576180e−12 |
| Native direct | +2.35273719940363e−13 | +2.52115585027303e−13 |

The quadratic term alone contributes +1.86601097394605e−13 raw and
+1.90563197425552e−13 exp to the first row. The replay also evaluates
$L_{67}-L_{68}=c'(1+\epsilon)/2$ and $L_{78}-L_{68}=-c'(1+\epsilon/2)$.
The independent estimate obtained by dividing the packed column by
$2+3\epsilon$ agrees with the two full finite shifts to $2\times10^{-29}$ GeV⁻².
A systematic bias common to the upstream binary64 numerator fits remains unmeasured.

## Restricted cumulatives

The base is the tracked `previous + 87 + 213 + 151` Born selection. The table
adds native mask 222 (T1 S126) and this mask 215 (T1 S95). Their selected
11-slot words are disjoint from the base. Each row uses one normalization mass
throughout. The fixed kinematic ratio $h=2343056035488559/4503599627370496$
comes from the archived binary64 event in both rows. Only the phase factor
$1/m_t$ changes. [S151 cumulative](../fixtures/two-loop-gg-sector151-cumulative.json),
[S126 contributions](../fixtures/two-loop-gg-sector126-allspin-born.json)

| s4, restricted base + 222 + 215 | D0937+D0939 raw | D0937+D0939 exp | D0496 raw | D0496 exp |
|---|---:|---:|---:|---:|
| Binary64 $m_t=3048725841497293/17592186044416$ | +0.0010379816463694744671 | +0.0027191965369576357953 | −0.088140817455718406641 | −0.069029844139002548448 |
| Decimal $m_t=1733/10$ | +0.0010379816463694745352 | +0.0027191965369576359737 | −0.088140817455718412423 | −0.069029844139002552977 |

Adding the published 94/158 increment to this restricted selection gives,
in the same column order, **+0.00145847217587**, **+0.000709544033468**,
**−0.213310240918** and **−0.106277158959** GeV⁻². This informational s4
sum uses the 12-significant-digit increment directly and rounds the resulting
sum once. Both mass conventions agree at that precision. [94/158 increment](../fixtures/two-loop-gg-sector94-158-summary.json)

## Reproduction and evidence

Run from the repository root with Python 3.10+ and mpmath. The numerical
receipt was generated with mpmath 1.4.1. The first command performs the
physical replay in about 2 seconds. The second includes the native and
prior-support checks in about 6 seconds total.

```sh
python -B -I reduction/sector215_born/replay.py > /tmp/mask215-physical.json
python -B -I reduction/sector215_born/replay.py --support > /tmp/mask215-born.json
cmp /tmp/mask215-born.json reduction/sector215_born/born.json
python -B -I reduction/sector215_born/test_replay.py -v
```

On itphlies, prefix `python` with `uv run --offline --with mpmath`.
The replay verifies the SHA-256 of each data input it reads, expands the 13
signed rational columns, and convolves T1 weights 0–4 at 80 decimal digits.
The ordinary numerator/denominator degrees reach (13,14). The 442 ordinary
real and imaginary components reproduce the independent elimination at
$p=1400000023$, $\epsilon=23/71$, outside the lifting and final check fields.
The ordinary and six-line physical contractions independently reproduce 520
real or imaginary components across both boundaries and orders −4 through 0.
[Input digests](inputs.json), [coefficient archive](coefficients.json.gz)

All 19 masters enter through the shared T1 transport. Direct numerical checks
outside T1 cover **12 of 19** rows through weight four, namely 5–8, 17, 20 and
39–44. Rows 18, 19, 21, 45, 46, 78 and 79 rely on transport in this release.
The s4/s0 difference measures boundary stability. The s4 finite raw transport
bounds from the individual master errors are $8.79\times10^{-27}$ and
$3.67\times10^{-25}$ GeV⁻². The numerator-fit uncertainty is separate.

The historical ten-column fixed-chart run took **2,743.4 s**, including
2,068.4 s for plan discovery. The additional three curvature-related columns
took **454.8 s** with the existing plan. Both timings apply to the archived
event. The planner and outer recurrence enforce the event identity.

The full numerator replay starts from the tracked 16-helicity packets for D0937, D0939 and D0496. It reconstructs all 13 coefficient columns, adapts them to this entry and reproduces the signed result. Its short example runs the same entry directly on the shipped upstream coefficients. The historical archive assembly remains available in `archive.py`. [Portable numerator-to-Born replay](../sector215_upstream/METHOD.md#replay)
