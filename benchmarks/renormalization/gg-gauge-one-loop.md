# Bare $gg$ gauge one-loop input $M^1_{\rm gauge}$ (HV) and the $n_h$ counterterm ledger

The two-loop UV map ([two-loop-uv.md](two-loop-uv.md)) needs the bare one-loop $gg$ amplitude for each flavour monomial. The light ($n_l$) and closed-top ($n_h$) parts are native. The gauge part ($n_l^0n_h^0$) had no source. This campaign forms it from tracked MadLoop packets at two events:

- the archived 500 GeV event ($m_t=173.3$ GeV);
- the authors' 1 TeV event ($m_t=\mu=175$ GeV).

It then feeds the gauge part into `TwoLoopUvScheme::addition`. Only one new file is added, `examples/gg_gauge_one_loop.rs`, plus its golden [gg-gauge-one-loop-golden.json](gg-gauge-one-loop-golden.json). No library source changes.

    cargo run --offline --release --example gg_gauge_one_loop                 # full JSON report
    cargo run --offline --release --example gg_gauge_one_loop -- --golden
    cargo run --offline --release --example gg_gauge_one_loop -- --check benchmarks/renormalization/gg-gauge-one-loop-golden.json

## Object and subtraction

$2\langle B|M^1_{\rm gauge}\rangle$ is the bare interference in HV. It is summed over colours, unaveraged, with unit $g_s$ and $Ht\bar t$, in GeV⁻². It includes $(16\pi^2)^{-1}$ and uses the release measure $S_\epsilon=(4\pi)^\epsilon e^{-\gamma_E\epsilon}$ with $(\mu^2)^\epsilon$. Per helicity and for the spin sum:

$$M^1_{\rm gauge}=M^1_{\rm full}(n_l=5,n_h=1)-5\,M^1_{\rm light}-M^1_{\rm heavy}.$$

| Piece | 500 GeV source | 1 TeV source |
| --- | --- | --- |
| full bare | `oracle/full_laurent.csv` (gg, signed complex, μ = 1 GeV) | colour-resolved packets `oracle/two_loop_gg/gg_one_loop_colour_bilinears.csv`, contracted with the metric (renormalized, μ = $m_t$) minus the release one-loop counterterm |
| light (one flavour) | native analytic $W\,2\langle B\vert J[T^a,T^b]\rangle$, checked against `oracle/gg_light.csv` | native analytic |
| heavy (all closed top) | `oracle/two_loop_gg/closed_higgs_colours.csv`, checked against native $M^1_h$ | same |

MadLoop strips $(4\pi)^\epsilon/\Gamma(1-\epsilon)$, so $V_0^{S_\epsilon}=V_0^{\rm MG}-\tfrac{\pi^2}{12}V_{-2}$, because $e^{\gamma_E\epsilon}/\Gamma(1-\epsilon)=1-\tfrac{\pi^2}{12}\epsilon^2+O(\epsilon^3)$. The light and heavy pieces have no $\epsilon^{-2}$, so only the full amplitude moves.

## Checks made before subtracting (all must pass; the run aborts otherwise)

| Check | Max deviation / B | Limit |
| --- | ---: | ---: |
| Born: MadLoop `born` vs native $\langle B_h\vert B_h\rangle$, 16 helicities + sum, both events (fixes helicity labels, Yukawa, $g_s$, colour sum) | 1.5×10⁻¹⁴ | 10⁻¹⁰ |
| Light: MadLoop one-flavour bare vs native analytic, real and signed imaginary, per helicity (fixes the $2\langle B\vert M\rangle$ conjugation and the $i0$ sign) | 1.2×10⁻¹⁴ | 10⁻¹⁰ |
| Heavy: MadLoop all-closed-top finite vs native $M^1_h$, spin sum, both events | 1.2×10⁻¹³ | 10⁻¹⁰ |
| UV identity: MadLoop ren − bare vs the release counterterm $\sum_f n_fZ^1_f\,2\langle B\vert B\rangle+\delta^1\,2\langle B\vert DB\rangle$, complex, per helicity, 500 GeV (1 GeV), 1 TeV ($m_t$ and 1 GeV) | 9.7×10⁻¹¹ | 10⁻⁹ (MadLoop `MLStabThres`) |
| Colour packets contracted with the metric $(16/3,-2/3,4;\,-2/3,16/3,4)$ vs tracked renormalized row | 7.5×10⁻¹² | 10⁻⁸ |
| Packet bare (packet − release counterterm) vs tracked `authors_madloop.csv` bare row | 8.7×10⁻¹² | 10⁻⁸ |
| Bare scale law $(\mu^2)^\epsilon$: $m_t\to1$ GeV vs the tracked 1 GeV bare row | 1.4×10⁻¹¹ | 10⁻¹⁰ |
| Gauge $\epsilon^{-2}=-2C_A\,2\langle B\vert B\rangle/(16\pi^2)$, every helicity | 1.9×10⁻¹³ | 10⁻¹⁰ |

**Negative controls.** Each must miss by more than 10⁻⁴ B.

| Control | Miss / B |
| --- | ---: |
| light with conjugated phase (largest helicity; the spin-summed imaginary part vanishes) | 1.1×10⁻³ |
| light without the loop factor | 0.149 |
| counterterm without $\delta^1DB$ | 0.582 |
| counterterm at the wrong scale (4μ²) | 0.230 |

## Result: spin-summed $2\langle B|M^1_{\rm gauge}\rangle/2\langle B|B\rangle$ (ε⁻² / ε⁻¹ / ε⁰)

| Event | μ | Value |
| --- | --- | --- |
| 500 GeV | $m_t$ | −0.037995 / 0.149898 − 0.110867i / 0.250127 + 0.095430i |
| 500 GeV | 1 GeV | −0.037995 / 0.541633 − 0.110867i / −3.314735 + 1.238477i |
| 1 TeV | $m_t$ | −0.037995 / 0.162207 − 0.063359i / 0.055989 + 0.232068i |
| 1 TeV | 1 GeV | −0.037995 / 0.554684 − 0.063359i / −3.646597 + 0.886544i |

Here $2\langle B|B\rangle$ is 5.490147×10⁻³ GeV⁻² at 500 GeV and 3.257337×10⁻⁴ GeV⁻² at 1 TeV. The per-helicity values are in the report. The gauge amplitude is known through $\epsilon^0$ only, because MadLoop stops there.

## Use in the two-loop operator

Inputs: HV $B$ and $DB$ (native), $M^1_{\rm gauge}$ (above), the native light $M^1_l$, and the native $M^1_h$ through $\epsilon^1$. $DM^1$ and $D^2B$ are not supplied. The one-loop coupling-and-field kind, in units of $2BB(16\pi^2)^{-2}$, is:

| Event, μ = $m_t$ | Monomial | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ |
| --- | --- | ---: | ---: | ---: | --- |
| 500 GeV | $1$ | 180 | −646.1296 + 525.2237i | −1269.9643 − 265.3461i | unknown |
| 500 GeV | $n_l$ | −8 | 31.5613 − 23.3433i | 54.9100 + 20.0930i | unknown |
| 500 GeV | $n_h$ | −4 | 15.7807 − 11.6716i | −13.2233 + 10.0696i | unknown |
| 1 TeV | $1$ | 180 | −704.4406 + 300.1595i | −370.9867 − 992.6784i | unknown |
| 1 TeV | $n_l$ | −8 | 34.1529 − 13.3404i | 16.3820 + 48.8623i | unknown |
| 1 TeV | $n_h$ | −4 | 17.0765 − 6.6702i | −86.2546 + 2.7427i | unknown |

The ε⁻³ values follow from the exact one-loop factors: $(2z_0+2\delta^1)$, $2z_l$ and $z_h$, times $-6$. The ε⁰ entries stay unknown, because they need $M^1_{\rm gauge}$ at $\epsilon^1$.

### $n_h$ ledger (sum of the kinds known at each order; not a total)

The kinds are summed order by order:

- $Z^2B$, with the wired closed-top gluon residue: complete through ε⁰.
- $\delta^2DB$: complete through ε⁰.
- $Z^1\delta^1DB$: exactly 0, because $Z^1_h=0$ in $gg$.
- $(z_a^1+Z^1)\otimes M^1$: known through ε⁻¹.

| Event, μ | ε⁻⁴ | ε⁻³ | ε⁻² | ε⁻¹ | ε⁰ (partial) |
| --- | --- | --- | --- | --- | --- |
| 500 GeV, $m_t$ | 0 | −4 | 11.2418 − 11.6716i | −8.7743 + 10.0696i | −14.9689 (Born-type kinds only) |
| 500 GeV, 1 GeV | 0 | −4 | 93.7222 − 11.6716i | −1090.9590 + 250.7399i | −1071.6336 (Born-type kinds only) |
| 1 TeV, $m_t$ | 0 | −4 | 14.5613 − 6.6702i | −83.4920 + 2.7427i | −9.1252 (Born-type kinds only) |
| 1 TeV, 1 GeV | 0 | −4 | 97.1978 − 6.6702i | −1237.9158 + 140.5436i | −602.9411 (Born-type kinds only) |

**Missing, and not set to zero:**

- **$\delta^1DM^1_h$.** $M^1_h$ is UV and IR finite at every mass, so $DM^1_h$ has no poles and this kind starts at ε⁻¹. Its entries at ε⁻⁴…ε⁻² are a structural zero, listed separately in the report. At ε⁻¹ and ε⁰ it is missing.
- **$z_h\otimes M^1_{\rm gauge}$ at ε⁰.** This needs $M^1_{\rm gauge}$ at ε¹.
- **The bare $M^2_{n_h}$.** No native or archived source exists for it.

The ε⁻³…ε⁻² rows therefore hold every counterterm kind. A pole cancellation still cannot be tested, because the bare two-loop $n_h$ amplitude is absent.

## Not done: the $gg$ closed-top internal mass derivative $DM^1_h$

The native $M^1_h$ (`src/two_loop/double_polarization/complete_gg.rs`) has three parts:

- the open-H vacuum-polarization/triangle weight times the light-quark current;
- the symmetric closed-H Compton weights times their currents;
- the commutator closed-H term.

A partial $D$ at fixed external spinors, momenta and Yukawa needs two pieces of new native code, and route B (internal-mass variation) needs both:

- $D$ of all three weights, including the box masters of the commutator part;
- $D$ of the open-line currents, the analogues of `internal_mass_insertion` for $J$ and for the Compton currents.

The native pipeline also needs the single restricted Symbolica thread. During this run another campaign held it under `flock /tmp/pp-tth-symbolica-$UID.lock`, and `full_oneloop` aborted with "Cannot start another restricted Symbolica thread". For the same reason, no native all-flavour cross-check of the gauge subtraction was run. The $q\bar q$ derivative ([mass-insertion-nh.md](mass-insertion-nh.md)) is a separate campaign and is not touched here.

## Costs

| Stage | Cost |
| --- | --- |
| Example build (incremental, release) | ≈ 15 s |
| Full run, both events, all checks | 20 ms (500 GeV: 4 ms, 1 TeV: 12 ms) |
| `--check` wall time including process start | 30–50 ms |
