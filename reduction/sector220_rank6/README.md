# Native mask 220 at rank six: the complete 580-word reduction at 500 GeV

This package completes the integration-by-parts (IBP) reduction of one five-line integral sector in the two-loop QCD
virtual corrections to $gg\to t\bar tH$. It contains an exact table: each of **580 Feynman integrals** is written
as a combination of **13 master integrals**, with coefficients that are exact rational functions of the dimensional
regulator $\epsilon$ ($D=4-2\epsilon$). 520 of these integrals were released on 9 December 2026 in
[the rank-five package](../sector220_rank5/README.md). The **60 new integrals** all have two squared propagators
("dots") and numerator rank six. They are reduced here for the first time.

## What the table is

The two-loop amplitude is projected onto the Born amplitude graph by graph. After the ordinary reduction chain of
the projected nonplanar graphs D0937 and D0939 (light-quark loop) and D0496 (no light flavour), many integrals land
in the five-propagator sector called **native mask 220**. Its active propagators are $D_3=(k-l)^2$,
$D_4=(k-l+p_2)^2$, $D_5=(k-p_1)^2$, $D_7=(l-p_1-p_2+\bar t)^2-1$ and $D_8=(l-t)^2-1$, with $m_t=1$. The outgoing-top
exchange maps this sector onto **sector 118 of the published T1 family**. The six other slots of the 11-slot family
are irreducible numerators. A "word" is one integral, written as its 11 exponents. The class reduced here contains every word of mask 220
with at most two dots and numerator rank at most six that the chain or the direct native weights produce: 580 words.

Every word is reduced onto the 13 literal T1 basis rows **1, 2, 3, 5, 6, 7, 8, 12, 13, 18, 19, 47 and 48**, the
rows used by the published master transports. The result is a 580 × 13 table of rational functions of $\epsilon$ with
integer coefficients of up to 839 decimal digits and numerator/denominator degree up to 9/10. It holds at one fixed
phase-space point, the archived 500 GeV event of this project; that point's kinematics are fixed rational numbers
inside the table. 7,447 distinct nonzero functions occur. [Exact table](table-580.json.gz) ·
[Family, chart and basis rows](inputs/manifest-580.json.gz)

**Status of mask 220.** With these 60 words, every word of mask 220 in this class has an exact reduction. The 60
were the last open labels of the five-sector chain-daughter ledger. By count that ledger goes from 3,213 to
**3,273 of 3,273** for this source chain. The rank-five part of the table is identical to the earlier release, word
by word and byte by byte after packing.

## What it changes, and what it does not

* Adding the 60 rank-six words shifts the published finite Born-projected values of the rank-five release by
  **2.8e−12 to 2.1e−11 relative**, across the light-flavour and zero-light-flavour columns and the raw and
  $e^{2\gamma_E\epsilon}$ measures. That is below the sensitivity to the numerator fits already quoted in the
  rank-five release: 5.0e−11 relative for the light orientation control and 2.0e−10 for the D0496 spin fit. **The
  published values therefore stand at their quoted precision.** [Comparison](results/finish.json)
* **The 60-word block alone has no resolved value.** Only an upper size is established. In every one of the 36
  signed columns, its finite-order contribution is at most 1.9e−11 of the 578 new words' value. The native weights
  that multiply the rank-six words are at the binary64 noise level of the upstream numerator fits: at most 2.2e−9,
  against a median of order 20 for rank ≤ 5. The leading $\epsilon^{-4}$ Born coefficient of the block has
  |Re/Im| of order one, although that coefficient is exactly imaginary in exact arithmetic. This release quotes no
  value or sign for the block and does not claim that it is zero. Exact vanishing of the rank-six weights is not
  established.
* The closure "578 words − published 518 − block" is about 1e−31 GeV⁻². It follows from exact additivity of the
  kernels over the rationals and the 30-digit storage. It checks the bookkeeping, not the physics.

## How it was made, and at what measured cost

The table was solved by the project's native Laporta solver with modular sampling and rational reconstruction
(campaign version **v8**). The source is [solver/sector220_table_v8.rs](solver/sector220_table_v8.rs) (SHA-256
`d0c2f340…`). The binary has SHA-256 `f09e7191831b5a9e7cb7b1076249c61fc39e52dafa2d4da372319b2710d32135`. This
release pins both digests and does not rebuild the solver. The seed box was dots ≤ 2, $r=s=7$, one extra $s$ and no
truncation. The row selection chose 366,052 of 5,041,872 candidate rows: rank 1,743,165 over 1,782,916 columns,
53,938,852 nonzero terms, 198,574 closure pivots.

| Measured quantity (one slice, two CPUs) | Value |
|---|---:|
| Primes / samples | **72** / **1,461** (2 primes and 48 samples from a local checkpoint of 9 December; 70 / 1,413 in the cluster job) |
| Job elapsed time | **15:50:47** (57,047 s); queue wait 34 s; 0 restarts |
| Row selection / modular sampling | 8,473 s / 47,540 s |
| Seconds per prime in the job | mean 682.5, range 464.7–803.1 (progress clock) |
| Held-out verification / same-session dump | 787 s / 339 s |
| Peak memory | **94.1 GiB** (process high-water mark; 94.3 GiB control group; 192 GiB reserved) |
| CPU time / efficiency | 16:41:47 / 0.53 of the two allocated CPUs |
| Allocation | free (no-cost, preemptable) CPU allocation of a university cluster |

These figures come from the solver's own metadata, its per-prime progress log, 949 memory samples and the scheduler
accounting. The finishing, projection and checks of this package run locally in minutes; see the measured times
under [Reproduction](#reproduction). [Run record](production.json) · [Solver metadata, including every prime](table-meta.json)

**The rank-six table cannot be refitted from this package alone.** The 72 finite-field images from which it was
reconstructed are about 1 MB each and stayed on the cluster. Only 2 of them exist on the producer's workstation, and
none is shipped. The package ships the cluster's **output manifest** instead: the SHA-256 of the table file, of the
two solver state files and of all 72 prime images. A reader who obtains these files can check them with
`sha256sum --check remote-outputs.sha256`. The verifier rebuilds the cluster's product file `table-d2r6-slice0.json`
byte for byte from the shipped table, its metadata and the same-session dump. It then requires that file's digest to
equal the manifest entry, which ties the shipped table to the files that were authenticated on the cluster.
[Output manifest](remote-outputs.sha256)

## How it was checked, and by whom

**By the solver.** The solver ran a held-out verification at two fresh primes with three regulator values each and
repeated pivot selection: 7,540 cells per prime. It also ran a same-session dump of the 580 rows at six field points.

**By the producer's checks, rerun for this release.** 33,264 Python-generated maximal-cut IBP identities (rank ≤ 5,
one-dot seeds) hold on the top-sector rows 47/48 at six points. The T1 connection is $\epsilon$-factorized at two primes
× three regulators. These checks reuse the same-session dump for words outside the table, and they test top-sector
components only. [Producer's check](results/independent-580.json)

**By the release steward (this package).** The steward made the following checks:

* The packed table, its metadata and the dump rebuild the solver's table file and the cluster product file byte
  for byte. The product file matches the remote output manifest.
* The 520 rank ≤ 5 rows equal the public rank-five table word by word and in order, and repack to identical bytes.
  This covers 6,707 nonzero cells.
* Over the rationals, the signed master kernels of the 580 words equal the public rank-five kernels plus the 60-word
  block. This holds in all 36 columns and for the three H11 graphs. The two corner integrals are unchanged.
* In every column, the $\epsilon^{-5}$ terms that individual words feed into T1[47] cancel exactly in the sum, both
  for the rank-six block alone and for the 578 new words.
* The Born interference was compared with the public 518-word values; the numbers are given above.
* **New negative controls.** Each must end in its own rejection message. Changing one rank-six T1[47] entry by a
  relative 1e−40 is rejected by the table-versus-session comparison. Making the same change consistently in table
  and dump is rejected by the IBP identities themselves. Changing one rank-six entry on the lower-sector row T1[1]
  is rejected by the independent cut check on exactly the cuts that carry row 1, and nowhere else. A dropped
  $\sqrt{C_1}$ logarithmic derivative is rejected by the canonical-form test. The producer's original control
  instead counted any crash as a detection and never touched a rank-six entry. These controls replace it.
* The reviewer's own solver was rerun on the top cut. It reproduced its stored reductions of all 580 words exactly, in 94.6 s on one core.

**By the independent review.** A separate reviewer, an AI agent on a different account with no access to the
producer's session, wrote **its own IBP generator and its own modular Laporta solver**. Its files are in
[review/](review/README.md), credited as the independent review. They share no code and no intermediate data with
the production solver, and they read only the family definition and the 13 literal basis rows. The review works on
generalized cuts. A maximal-cut census of all 31 subsectors finds masters only in the seven sectors that carry the
13 T1 rows. On seven cuts it then checked **all 580 words, including all 60 rank-six words, on all 13 master
columns**. On every cut the row images have full rank, and the rank-six words reach every master column. **No word
fails.** The opposite row-normalization convention fails all 580, which shows that the check discriminates. 33
random rank-six mutations of relative size 1e−40, at least one per row and including all eleven lower-sector rows,
are all caught. The top cut was repeated at a second prime. **Limits stated by the review:** one fixed event; one
regulator value per prime (two primes on the top cut, one on the lower cuts), so this is a modular point test, not
an identity over $\mathbb Q(\epsilon)$; nothing downstream of the table (weights, numerator fits, kernels, transports,
Born projection) was re-derived, only checked for arithmetic consistency; and the literal basis rows were taken as
given. [Review files and limits](review/README.md)

## What this does not cover

* Other parent paths that reach the same T1 masters, other graphs and other masks; any amplitude-level statement.
* A second kinematic point. The table, the weights and the transports belong to the one archived 500 GeV event; the
  fixed-mass paper1 chart was not extended to rank six.
* An error bound on the binary64 native numerators. Their noise is only estimated by proxies, so the block's upper
  size above is empirical, not proven.
* Exact vanishing, a value or a sign of the rank-six contribution.
* A refit of the rank-six table from prime images (see above), and a second, independent reconstruction: the table
  came from a single slice.

## Files

| File | Content |
|---|---|
| [table-580.json.gz](table-580.json.gz) | the exact 580 × 13 table, in the packed format of the rank-five release (common denominators listed once) |
| [table-meta.json](table-meta.json) | the solver's metadata for this table: selection, timings, held-out verification and one record per prime |
| [session-dump-580.json.gz](session-dump-580.json.gz) | the solver's same-session dump of all rows and identity words at six field points |
| [remote-outputs.sha256](remote-outputs.sha256) | the cluster's output manifest (table file, two solver state files, 72 prime images) |
| [production.json](production.json) | run record: solver pins, seed box, run statistics, costs, what changed relative to the producer's private finisher |
| [inputs/](inputs) | class manifest with family and basis, the solver's input manifest, the rank-three derivative dump used by the canonical-form test, the three-graph H11 weights |
| [results/](results) | signed projections of the 580 words and of the 60-word block (plus corners) in the 36-column and H11 layouts, their exact kernels, the producer's check report and the finisher record. The block files hold the block's series as computed from binary64 numerator fits; they are inputs to the checks above, not a resolved value |
| [finish.py](finish.py), [verify.py](verify.py) | finisher and package verifier |
| [solver/sector220_table_v8.rs](solver/sector220_table_v8.rs) | the v8 solver source, byte-identical to the one that built the pinned binary |
| [review/](review/README.md) | the independent review's generator, solver, cut reductions and checker |

The 36-column weights, the public rank-five table, kernels and Born values are read from
[../sector220_rank5](../sector220_rank5/README.md). The producers are in [../cluster](../cluster): `sector220_*.py` and
`replay_sector220.py`. Their only change is the scope text of `sector220_physical.py`, which had a stale literal
"542 five-line words" and now states each run's own word count. Regenerating the signed results with it changes
only that text and the wall times: the exact kernels are byte-identical to the producer's.

**Left out for privacy.** The batch script, the cluster receipts, the solver's raw log and memory samples, the
negative-control traceback, the workstation's hold and drain files and the steward's private scripts are not
shipped. They contain paths, host, node, account or job identifiers. The run statistics in `production.json` are a
cleaned extract of them. `table-meta.json` is the solver's own metadata, unchanged; its per-prime records include
the solver's process numbers. A stale 59-byte progress file from an earlier local attempt is not the run log and is
not shipped.

## Reproduction

From the repository root, with Python 3.11 or later and mpmath. All commands accept a fresh Git archive and write only
to the given scratch directory.

```sh
uv run --no-project --with mpmath python -B reduction/sector220_rank6/verify.py
uv run --no-project --with mpmath python -B reduction/sector220_rank6/verify.py --full "$(mktemp -d)"
uv run --no-project --with mpmath python -B reduction/sector220_rank6/finish.py "$(mktemp -d)" --stage all
```

The first command runs the default checks. The second also reruns the finisher and requires its results to equal the
shipped ones apart from wall times. The third is the finisher alone; its record has the form of
[results/finish.json](results/finish.json). The independent cut check can be rerun from the reviewer's stored
reductions without a solver. With `rustc` the reviewer's solver can also recompute a cut;
[review/README.md](review/README.md) has the commands.

Measured on 10 December 2026 on a shared, heavily loaded 384-core workstation, two worker processes at most:

| Finisher stage | Wall time |
|---|---:|
| unpack: rebuild and rank-five comparison | 3.8 s |
| physical: four producer projections in parallel (580 words alone 179 s; block 26 s; H11 49 s and 7 s) | 179 s |
| analyse: exact additivity, weight-five census, Born comparison | 3.5 s |
| independent: producer check 143 s, plus the three negative controls (4 s, 25 s, 139 s) | 312 s |
| review: cut check on stored reductions, plus the row-1 mutation | 22 s |

From a clean Git archive of the release commit, the default `verify.py` took 49 s and `verify.py --full` took 573 s wall (646 CPU-seconds). The largest process reached 0.57 GiB.
