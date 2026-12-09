# Common native-247 four-line projections T1[18,19] and T1[25,26] at the 500 GeV Born point

> **Released.** Both flavours and both grouped projections pass the independent mathematics and physics review.
> The producer's two full cold replays reproduce every exact function and both coefficient fixtures byte for byte,
> and pass the corrected final check below (exit 0). The measured spin and orientation diagnostics of these rows are
> part of the release. Scope: archived 500 GeV event, T1[18,19] and T1[25,26] of the native-247 row only.

This package gives the coefficients of the fixed native mask-247 row on two pairs of **four-line T1 masters**:
native 212 → T1 sector 86, rows 18 and 19; native 228 → T1 sector 150, rows 25 and 26. Each pair is computed as
**one grouped class**: the remainders of all contributing parents are grouped by label before every reduction
level. Each value is a *partial lower projection* of one row of the 247 reduction at one fixed event. None is a
physical parent total, and nothing here is an amplitude, gauge or full-channel statement. [Projections](projections.json) · [Exact coefficients](coefficients.json.gz) ·
[Spin and orientation fits](spin-coefficients.json.gz) · [Provenance](provenance.json)

| Native → T1 sector, rows | Contributing parents | n_l¹ raw | n_l¹ exp | n_l⁰ raw | n_l⁰ exp |
|---|---|---:|---:|---:|---:|
| 212 → 86, T1[18,19] | 245, 246, 215 | −1.210293326444e−4 | −2.458903099189e−4 | +2.799963023411e−4 | +1.063744494738e−3 |
| 228 → 150, T1[25,26] | 245, 246, 231 | +4.157477609511e−3 | +4.109783386146e−3 | +8.798805317971e−2 | +8.467316696198e−2 |

Units are GeV⁻². The table shows the finite raw Born interference of the total source (all weighted native-247
words) at boundary s4; the exp columns multiply the Laurent series by $e^{2\gamma_E\epsilon}$. n_l¹ is
D0937+D0939 per light flavour and n_l⁰ is D0496. Conventions are those of the
[five-line release](../sector247_common_five_line/README.md): the bare, unaveraged
$2\operatorname{Re}\sum_h B_h^\dagger G M_h$ with $g_s=|g_{Htt}|=1$, $m_t=\mu=173.3$ GeV, raw measure
$d^Dk/(i\pi^{D/2})$ per loop, $D=4-2\epsilon$, native phase $-i/[(16\pi^2)^2m_t]$, column 16 (Born route A).

| | ε⁻² | ε⁻¹ | ε⁰ |
|---|---:|---:|---:|
| 212, n_l¹ | −1.389849664e−5 | −1.001355644e−4 | −1.210293326e−4 |
| 212, n_l⁰ | +1.169082148e−3 | +4.091596228e−6 | +2.799963023e−4 |
| 228, n_l¹ | +9.193442545e−6 | −4.662064012e−5 | +4.157477610e−3 |
| 228, n_l⁰ | −1.226703702e−3 | −2.163372535e−3 | +8.798805318e−2 |

The ε⁻⁴ and ε⁻³ Born coefficients vanish. These are genuine partial poles; they cancel only together with the other
parents.

| Native | n_l¹ induced | n_l¹ direct | n_l⁰ induced | n_l⁰ direct |
|---:|---:|---:|---:|---:|
| 212 | −1.885583117e−4 | +6.752897906e−5 | −2.414184831e−3 | +2.694181134e−3 |
| 228 | +3.929621922e−3 | +2.278556877e−4 | +4.355452036e−2 | +4.443353282e−2 |

Induced means the eight-line upper-row tails; direct = total − induced is formed exactly on the coefficients. The
projection file also gives both boundaries (s4 from the [primary transport](../../benchmarks/two-loop-D0409-matched-masters.json),
s0 from the [independent boundary](../../benchmarks/two-loop-D0409-independent-sources.json)), every raw order, the
transport-only radii (propagated master errors, not uncertainties of the result) and the split of each grouped value
over its two T1 rows. The four rows are distinct T1 directions
and are disjoint from the sixteen five-line rows; their sum is +4.036448276867e−3 / +3.863893076227e−3 (n_l¹ raw /
exp) and +8.826804948205e−2 / +8.573691145672e−2 (n_l⁰). It remains a partial projection.

## Parents, chain and rotation

The replay certifies, from the masks alone, that the native-247 six-line daughters containing 212 are exactly
{245, 246, 215} and those containing 228 exactly {245, 246, 231}; 231, 183, 119 and 243 (resp. 215, 183, 119, 243)
do not contain the target. The fixed-chart chain has three levels: the six-line parents, the five-line mids as their
pairwise intersections (244 = 245∩246, 213 = 245∩215, 214 = 215∩246 for 212; 244, 229 = 245∩231 and 230 = 246∩231,
which has no masters, for 228), then the target. The record's parents and mids must equal this census.

| Native | Lines | T1 ρ | T1 sector | X row | Y row |
|---:|---|---|---:|---|---|
| 212 | D3 D5 D7 D8 | 2 3 5 7 | 86 | 18: ε³√G5 / z5 | 19: ε²√C1((1−2ε)(1/z2+1/z3) − ε/z5) |
| 228 | D3 D6 D7 D8 | 2 3 5 8 | 150 | 25: ε³√G2 / z5 | 26: same form as 19 |

The native line map is that of the [247 feed](../sector247_feed/README.md) (D1, D2, D3, D5, D6, D7, D8 → ρ1, ρ4, ρ5,
ρ7, ρ8, ρ2, ρ3; D4 irreducible). The two native masters (UNIT and I·D1) are rotated to the raw directions
X = D3̇ and Y = (1−2ε)(D7̇ + D8̇) − ε D3̇. The replay parses each literal basis.m row with an AST whitelist and checks
**exactly** that it equals ε^p · root · (the producer's direction, mapped word by word through the line map). This
fixes p = 3, 2 and the roots √G5, √C1, √G2. It also checks that X and Y are independent. The principal roots on the
crossed chart (√C1 = +1.3455 i) equal those of [the subsector-root file](../../benchmarks/two-loop-D0409-subsector-roots.json).

**Convention control (rows 18/19).** The released S95 exact raw weights of S86_5 and S86_2plus3, taken through the
same X/Y rotation and literal factors, reproduce the released S95 rows 18 and 19 at every order to 9.9e−41. A flipped
root sheet gives 2.0, and exchanging X and Y fails completely. Rows 25 and 26 contain ρ8 and have no published
coefficient control; the parametric anchor below covers them.

## Grouped class only; shares

The producer fitted only the grouped class (`CHAIN_SHARES=0`). No single-parent share is computed, shipped or
published. The [independent review](review.json) evaluated shares only in fresh fields: the grouped class agrees
16/16 under plan changes and under the 247 k-subloop ordering (k vs k-alt), while **0/48** share components agree
under the ordering. Shares are ordering-dependent ledgers.

**Directed overlap with the released 247 → 215 diagnostic.** Rows 18 and 19 lie below T1 95. The released 247 → 215
whole-word diagnostics ([feed](../sector247_feed/feed.json), `ordering_dependent_diagnostics`, `proper_17_rows` and
`whole_word_19_rows`) **contain** a 215-only, ordering-dependent share of rows 18/19. The direction is one way: the
grouped values here **supersede** that share. Neither is added to the other, to the 17-row part or to any full
target total, and the contained share cannot be separated numerically from that aggregate (no per-row split was
shipped). Rows 25/26 contain ρ8 and do not overlap that release or any earlier one. The same statement is in
`projections.json` (`overlap`).

**Coverage.** Thirty-six T1 rows lie below T1 223, the image of native 247. At the release parent (`provenance.json`,
`public_row_union`, read from its Git objects) **22** are public: the sixteen five-line rows, 78/79, 85/86 and
23/24 ([native 165](../sector247_common_native165/README.md)). This release adds the four directions 18, 19, 25 and
26, none of them public before, so **26 of the 36** are projected **for this parent only**, under the fixed mother
bases of the five-line release. Rows 5–10, 17 and 20–22, and all parents outside the 247 row, remain open. Rows of
private or concurrent packages count only once they are on the release parent.

## Anchors: three events for the masters, one event for the reduction

**Parametric anchor** ([anchor.py](anchor.py), method credited to the independent review). The masters of rows 18,
19, 25 and 26 are recomputed without IBP or transport: a massless bubble inserted into a two-mass triangle, with the
inner integral as a closed-form ₂F₁ and one Feynman-parameter quadrature, Taylor coefficients by a 32-point Cauchy
circle (|ε| = 0.03). Multiplied by the principal roots, they agree with the transported masters through weight 4 to

| Event | e951f88 bank | s4 | s0 |
|---|---:|---:|---:|
| archived (500 GeV) | 2.44e−22 | 2.44e−22 | 2.44e−22 |
| fresh (500.77 GeV) | 3.61e−22 | — | — |
| paper1 (1054.8 GeV) | 3.61e−22 | — | — |

(scaled as |Δ| / max(|value|, 1)). Root-sheet flips give 2.0 and swapping √G5 ↔ √G2 gives up to 1.48. The tracked
values equal the review's own anchor digit for digit. This is a **scalar-master validation at all three events**. The e951f88 master bank holds T1[18,19,25,26], weights
0–4, at the fresh (500.774 GeV) and paper1 (1054.8 GeV) charts as well; an earlier private statement that no T1
transport existed at another chart was wrong. The producer also rediscovered the target plans 212 and 228 at the fresh
chart (same masters, equations, pruned sizes and support, regular X/Y rotation). What is missing there is the
chart-specific signed reduction: a new numerator at the new momenta, new mask-247 weights, rows, plans and exact fits.
So **there is no second-event Born value**, no fresh-chart Born is computed, and the 500 GeV coefficients are never
reused at another event.

**Anchor Born at 500 GeV.** Contracting the grouped exact coefficients with the anchor masters instead of the
transported ones reproduces all eight finite values (both flavours, total and induced) to 4.4e−22 of the largest
order.

## Numerator diagnostics and uncertainties, kept separate

The producer refitted the chain on column 19 and on the c′ column (grouped class, total kind) and the replay recomputes
every number below from those exact functions ([spin-coefficients.json.gz](spin-coefficients.json.gz)): P − L68 is
formed exactly as packed (2c′ + 3c′ε) plus c′ε², and L67 − L68 = c′(1+ε)/2 and L78 − L68 = −c′(1+ε/2), before
contraction. Finite Born, GeV⁻², s4 masters:

| Native, flavour | Diagnostic | finite raw | finite exp | ÷ transport-only radius (raw) | ÷ column-16 value (raw) |
|---|---|---:|---:|---:|---:|
| 212, n_l⁰ | packed column 19 | +5.53879695687e−13 | +9.11577329895e−14 | 4.0e14 | 2.0e−9 |
| 212, n_l⁰ | c′ε² | +1.00714786072e−14 | +1.00714786072e−14 | 7.3e12 | 3.6e−11 |
| 212, n_l⁰ | **P − L68 (total)** | **+5.63951174294e−13** | **+1.01229211597e−13** | 4.1e14 | 2.0e−9 |
| 212, n_l⁰ | L67 − L68 / L78 − L68 | +1.938e−13 / −4.983e−13 | +7.52e−14 / −2.553e−13 | | |
| 212, n_l¹ | **D0939 − D0937 (column 19)** | **−1.94308497213e−15** | **−4.30357437707e−15** | 2.6e13 | 1.6e−11 |
| 228, n_l⁰ | packed column 19 | −6.89819061152e−12 | −7.51511743347e−12 | 9.1e14 | 7.8e−11 |
| 228, n_l⁰ | c′ε² | +1.3912941656e−13 | +1.3912941656e−13 | 1.8e13 | 1.6e−12 |
| 228, n_l⁰ | **P − L68 (total)** | **−6.75906119496e−12** | **−7.37598801691e−12** | 8.9e14 | 7.7e−11 |
| 228, n_l⁰ | L67 − L68 / L78 − L68 | −1.585e−12 / +2.893e−12 | −1.780e−12 / +3.362e−12 | | |
| 228, n_l¹ | **D0939 − D0937 (column 19)** | **−2.56011240458e−13** | **−3.13619536205e−13** | 8.0e14 | 6.2e−11 |

These are **measured diagnostics of single fit choices, not upper bounds**, and not bounds on the common numerator
bias. Column 19 orientation means route A of D0939 minus D0937 per light flavour. The packed column equals
(2 + 3ε)c′ up to 4e−29 / 2e−28 (n_l⁰ raw, 212 / 228): the binary64 quantization of the packed fit, below the radius.
Exp values multiply the Laurent series by e^{2γ_Eε}; all orders, s4 − s0 (≤ 5e−40) and the exp norms are in
`projections.json` (`spin_orientation_total_kind`).

| Component (grouped class, finite Born) | 212 | 228 | Nature |
|---|---:|---:|---|
| Transport-only radius of the column-16 total, n_l⁰ raw / exp | 1.381e−27 / 1.469e−27 | 7.587e−27 / 8.03e−27 | masters only, modelled |
| Transport-only radius of the column-16 total, n_l¹ raw / exp | 7.466e−29 / 7.93e−29 | 3.199e−28 / 3.384e−28 | masters only, modelled |
| Same radius, induced and direct classes | ≤ 5.5e−28 (n_l¹), ≤ 1.2e−26 (n_l⁰) over both | | masters only |
| Boundary difference s4 − s0 | ≤ 7.5e−32 (n_l¹), ≤ 4.4e−30 (n_l⁰) | | masters |
| Independent parametric masters (all three events) | ≤ 3.6e−22 scaled | | masters, cross-check |
| Reduction and projection | exact | exact | none |
| D0496 P − L68 and its components | table above | table above | measured, numerator |
| D0939 − D0937 (column 19) | table above | table above | measured, numerator |
| **Induced/direct split of the spin and orientation effects** | **not measured** | **not measured** | numerator |
| **Common degree-0/1 binary64 bias of the upstream numerator fits** | **not measured** | **not measured** | numerator |

A transport radius is **not** the uncertainty of these values and is never presented as a total error. The measured
numerator diagnostics exceed it by 13–15 orders of magnitude and are at most 2e−9 of the column-16 values. The two
measured variations do not bound the common bias.

## Evidence and costs

The producer is the research sub-agent of the native campaign (`gg-common-lower-YCXvWH4s`); the review is an
independent review sub-agent with its own family, IBP generator, modular eliminator, chain and anchor. Counts below
are checked against the receipts by the replay.

* **IBP identities (review).** Every pruned row of all **28 plans** of both chains and their alternate and k-alt
  variants is one of the review's own identities, with identical normalisation: **191,955 / 191,955 rows**.
* **Fresh fields (review).** **Five 62-bit primes** near 3·2⁶⁰, disjoint from all producer CRT, stability and
  fresh primes (the replay re-checks primality, size and disjointness from the listed producer primes). All
  fitted functions agree with the producer's exact Q(ε) fit at 10 points for 212 (960 cells) and 8 points for 228
  (512 cells), in four configurations: default, fully alternate plans, alternate target plans (master I·z, reversed
  order) and k-alt rows with k-alt plans. Twelve negatives are detected: doubled 215/231 source, dropped mid
  (completeness guard), MU by targets only, native 245 basis, Y without the ε term, Y with flipped sign.
* **Different elimination (review).** Own seed box and word order, giving the master pair (UNIT, D8̇): 1,437/1,437
  (212) and 1,739/1,739 (228) target words agree on the X/Y projection, with a regular rotation.
* **Producer checks.** Level-2 mids identical to the released five-line fixtures (80/80); exact fits with 198 CRT
  primes (12,276 bits), 2 stability and 4 fresh primes, degrees ≤ (12, 12). Spin fits: 72 (212) and 48 (228)
  functions, 194 CRT primes (12,028 bits), 4/4 fresh primes; the c′ rows' column 0 equals the main n_l⁰ column 19
  in 7,732/7,732 source cells.

### Producer clean cold replays and the corrected final check

The producer ran its unchanged `replay.sh` for both targets from a cold work directory (NPROC = 4): plans, the exact
three-level chain fit and the contraction. Every exact rational function is identical (**96/96** for 212, **64/64**
for 228), both coefficient fixtures are byte-identical (`aa31327b…`, `e5aa934c…`), every signed physical field is
identical (234/234 each) and the regenerated plans are equal. 228 exits 0.

**Historical failure, preserved.** For 212 `replay.sh` exited **1** in its final strict `same_json` of `out/top212.json`.
The frozen file was written by an earlier `contractL.py`: its `convention` text and `basis_rows` lack rows 25/26,
which the provenance-pinned `contractL.py` adds. No frozen file was edited and no fit was rerun. That exit stays on
record (`provenance.json`, `gates`; `projections.json`, `producer_clean_replay_final_check`).

**Corrected final stage** ([replay_check.py](replay_check.py)). It replaces that `same_json` and never reduces to a
boolean. It compares the exact set of every rational function, the fresh primes, the fit and plan receipts, the fixture
bytes and every signed physical field; it requires exactly the metadata keys {convention, basis_rows, columns}; every
`basis_rows` entry on either side must equal the canonical paper row of `anc/T1/basis.m`; the only extra rows allowed
are the explicitly authorized 25/26 for 212 (none for 228); and the 212 convention may differ only by the one
authorized insertion and must then equal the pinned `contractL.py` text. Any other difference fails. Run on the
retained full cold products it exits **0** for both targets ([replay-check.json](replay-check.json)). Mutations of
the real products (one numerator coefficient of one function, one fixture bit) and 16 (212) / 17 (228) mutations of
the evidence are all detected: a changed basis sign `(1 − 2ε) → (1 + 2ε)` (also when forged on both sides), a wrong
row under an authorized label, an unauthorized canonical row, a dropped row, a changed normalization `ε³ → ε²`, a
swapped root, a sign flip and a last-digit change in a numeric field, forged convention text, a forged metadata key,
and, outside the metadata, a changed or dropped function, fixture bytes, a fresh prime and a plan field. The release
replay reruns the comparison and all mutations on the tracked evidence ([replay-evidence.json.gz](replay-evidence.json.gz)).

**Low-worker fit loop.** The producer's `chainL.py` fails with NPROC ≤ 2 (its first reconstruction gets an empty
prime list). That fitter is not distributed here, and the released column-16 fits ran with 20 workers and replayed
with 4. The spin fits used the producer's private repaired loop (first reconstruction deferred until one fit prime
exists besides the two stability primes) at NPROC = 2. Its known-example test reconstructs exact ~1,400-bit functions
identically at 1, 2, 3, 4 and 20 workers, and the original fails at 1 and 2; a serial re-run at batch sizes 1, 2 and 4
gave the same result, with identical functions at all three sizes. The CRT prime count depends on the batch size
(198 at 20 workers, 194 at 4 or 2); the reconstructed functions do not. Every shipped spin function of the 212 fit
agrees with the producer's own fresh-prime engine values (144/144 cells, p = 4611686018427370037).

**Private products pinned.** The producer's final replay/spin milestone pins 60 files; 59 match. The 60th is its
rolling `summary.json`, a byte copy of the milestone itself, whose pinned digest is that of an earlier version. The
immutable [manifest](replay-spin-manifest.json) excludes that self pin by construction, rehashes every other pin and
the fit pickles, records the milestone's final digest `555f1c3d…` outside it, and its own digest lives in
`provenance.json`. The 108 frozen producer inputs are unchanged. Self-reported milestone times are kept apart from
observed file times (the milestone says 19:40Z; the file was last written at 19:30:52Z).

| Stage | Elapsed (incl. frozen) | Frozen by memory guard | Tree CPU | Tree peak memory |
|---|---:|---:|---:|---:|
| Producer cold replay 212 (`replay.sh`, NPROC 4) | 2 h 31 min 55 s | 3,031 s | 22,942 s | 11.1 GiB |
| Producer cold replay 228 | 1 h 13 min 33 s | 130 s | 15,435 s | 11.4 GiB |
| Producer spin fit 212 (NPROC 2) | 2 h 15 min 11 s | 891 s | 15,357 s | 3.7 GiB |
| Producer spin fit 228 | 1 h 44 min 55 s | 330 s | 12,481 s | 3.5 GiB |
| Producer original plan discovery 212 / 228 | 1,010 s / 438 s | — | — | — |
| Producer original exact chain fit 212 / 228 | 1,514 s / 1,587 s | — | 20 workers × ≈ 116 s per prime | — |
| Independent review, total | ≈ 1.5 CPU-h | — | — | 2.5 GB |
| This package: corrected final check on the full products | 4.8 s | — | 4.7 s | 0.37 GB (one process) |
| This package: parametric anchor, 3 events × 2 sectors | 130 s | — | — | — |
| This package: replay from exact coefficients (incl. spin, final check) | 2.5 s | — | 2.5 s | 40 MB |
| This package: 28 tests | 27 s | — | 27 s | 55 MB |
| This package: clean-archive verification, all stages | 29 s | — | 29 s | 55 MB ([receipt](clean-replay.json)) |

Local stages ran single-threaded on the release host (GNU time). The producer numbers come from its GNU time and cgroup monitor ([provenance.json](provenance.json),
`producer_observed_costs`) on a shared 384-core node with load 170–3,100. Elapsed includes the frozen periods; CPU and
peak memory are separate quantities and must not be added across jobs.

## Reproduce

From the repository root, use Python 3.11 or later with mpmath (on the release host,
`uv run --offline --no-project --with mpmath`).

```sh
src=reduction/sector247_common_four_line
python -B -I "$src/release.py"         # recompute and compare with projections.json
python -B -I "$src/replay_check.py" --evidence "$src/replay-evidence.json.gz"   # corrected final check + mutations
python -B -I "$src/test_release.py"    # 28 positive and corruption tests
python -B -I "$src/anchor.py" --output /tmp/anchor.json   # optional: recompute the anchor (~2 min)
```

The replay checks the SHA-256 of every repository input and fixture, then certifies parents, chain, sector map,
literal rows and roots, runs the S95 control and the anchor validation with their negative controls, contracts all
classes at both boundaries, checks the review receipts, compares 168 producer values (≤ 1e−14 of the largest order),
80 review values and the 8 anchor-Born values, recomputes the numerator diagnostics and their norms (24 values and
32 norms against the producer's), checks the 212 spin functions at the fresh prime, reruns the corrected final check
and verifies the manifest. The tests check that each of the following is rejected by the replay's own checks: a
changed coefficient digit, an extra parent, a dropped mid, a wrong T1 sector, swapped row definitions, a Y direction
without its ε term, a wrong radicand, a wrong root sheet, a conjugated master, a corrupted anchor value, a missing
transported weight, a flipped native phase, a failed review chain receipt, an overlapping review prime, a changed
pinned input, a changed spin function, a flipped c′, a wrong orientation column, changed 212 basis sign, row and
normalization, a changed numeric field, forged metadata, changes outside the metadata, a tampered full-product
receipt and a self-pinning summary.

The tracked fixtures were cut from the frozen campaign products by [build.py](build.py) and
[provenance.py](provenance.py), and the full-product final check by `replay_check.py --campaign`; these need the
untracked `checks/` tree. To verify a clean Git archive:

```sh
rev=HEAD
work=$(mktemp -d); mkdir "$work/source"
git archive "$rev" | tar -x -C "$work/source"
python -B -I "$work/source/reduction/sector247_common_four_line/verify_archive.py" \
  --revision "$(git rev-parse "$rev")" --output-dir "$work/results"
```
