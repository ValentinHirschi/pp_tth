# Independent review of the rank-six table: generalized-cut IBP check

This directory holds the files of **the independent review** of 10 December 2026. They were written by a separate
reviewer, an AI agent on a different account from the producer's. The reviewer had no part in the production and
wrote its own IBP generator and its own modular solver. This README is a cleaned extract of the reviewer's
directory. The reviewer's private record (account labels, process identifiers, workstation state) is not published.

## What it checks

* [gen.py](gen.py) reads only the family definition, i.e. the propagators and Gram matrix in the `source` entry of
  [../inputs/manifest-580.json.gz](../inputs/manifest-580.json.gz). It builds the 12 IBP operators
  $\partial_q\cdot v$ ($q\in\{k,l\}$, $v\in\{k,l,p_1,p_2,t,\bar t\}$) over $\mathbb Q$ and reduces them modulo a prime.
* [laporta.rs](laporta.rs) is a from-scratch modular Laporta solver, a single file with no dependencies. It works on
  generalized cuts. On the cut of sector $S$, integrals that lack a line of $S$ vanish, so the solver returns
  exact coefficients on every master of $S$ and of its supersectors.
* [run_cut.py](run_cut.py) drives one cut. Seeds have at most two dots and numerator rank at most six, in every sector
  between the cut and mask 220. The solver must reduce every target onto census masters only.
* [check.py](check.py) substitutes the production table. For every word $w$ and cut, it requires
  $R(w)-\sum_r c_{wr}(\epsilon)B_r = 0$ on every master. Here $R$ is the reviewer's own reduction and $B_r$ the
  root-free literal T1 row combination of the manifest. The opposite row-normalization convention must fail. On each
  cut, for each row present, one randomly chosen rank-six word has its stored function changed: the top numerator
  coefficient is multiplied by $1+10^{-40}$. The check must catch each change, and the unchanged rows must pass.
* [physics_check.py](physics_check.py) recomputes the Born numbers of the block and of the 578 new words from the
  stored complex series and compares them with the public 518-word values.

## Results

A maximal-cut census of all 31 subsectors of mask 220 ([census.json.gz](census.json.gz)) finds masters only in
sectors 88 (one master) and 84, 148, 152, 212, 216 and 220 (two each). That is 13 in total, matching the 13 T1 rows
sector by sector.

| Cut (native mask) | T1 rows on the cut | Masters / rank of row images | Words failing | Rank-six changes caught | Solver wall |
|---|---|---:|---:|---:|---:|
| 220 | 47, 48 | 2 / 2 | 0 of 580 | 2/2 | 99.8 s |
| 216 | 12, 13, 47, 48 | 4 / 4 | 0 of 580 | 4/4 | 459.0 s |
| 212 | 18, 19, 47, 48 | 4 / 4 | 0 of 580 | 4/4 | 578.2 s |
| 152 | 2, 3, 12, 13, 47, 48 | 6 / 6 | 0 of 580 | 6/6 | 1,029.4 s |
| 148 | 7, 8, 18, 19, 47, 48 | 6 / 6 | 0 of 580 | 6/6 | 1,057.0 s |
| 88 | 1, 12, 13, 47, 48 | 5 / 5 | 0 of 580 | 5/5 | 907.6 s |
| 84 | 5, 6, 18, 19, 47, 48 | 6 / 6 | 0 of 580 | 6/6 | 1,039.1 s |
| 220, second prime | 47, 48 | 2 / 2 | 0 of 580 | 2/2 | 84.2 s |

The first point is $p=2^{61}-1$ with a random $\epsilon$ ([params.json](params.json)); the second is a random 61-bit
prime with another random $\epsilon$. Together the cuts cover all 13 master columns. On every cut the 60 rank-six
words alone have nonzero components on every master of the cut, and the normalized-row convention fails all 580
words. The release steward reran the top cut with the reviewer's binary and obtained identical reductions for all
580 words in 94.6 s on one core. `finish.py --stage review` and `verify.py` rerun `check.py` on the stored reductions
in [cuts/](cuts). They add a further control: a changed rank-six entry on row 1 must fail on exactly the cuts that
carry row 1.

The review also compared the rank ≤ 5 part of the table with the public rank-five table over $\mathbb Q$: 520 words
in the same order, 6,707 nonzero and 53 zero cells, no difference. It recomputed the Born numbers quoted in the
package README. Its verdict was "release after listed corrections", with corrections to packaging, privacy and
wording only. No number was in question.

## Limits stated by the review

* Only the fixed 500 GeV event the table belongs to. There is one regulator value per prime: two primes on the top
  cut and one on the lower cuts. This is a modular point test of the rational functions, not an identity over
  $\mathbb Q(\epsilon)$. A wrong coefficient escapes only if it happens to agree at the test point; the probability
  is about degree/p, below 1e−15.
* Nothing downstream of the table was re-derived: native weights, numerator fits, signed kernels, T1 transports and
  boundaries, the Born projection and the H11 controls were checked only for arithmetic consistency.
* The literal basis rows of the manifest (roots and normalizations) were used as given and were not compared with the
  paper's ancillary files.
* The paper1 chart (rank three only) was not part of the review.

## Commands

From the repository root. The check on the stored reductions needs only Python:

```sh
python3 -B reduction/sector220_rank6/finish.py "$W" --stage unpack     # writes table-d2r6.json and manifest36-d2r6.json into $W
SECTOR220_MANIFEST="$W/manifest36-d2r6.json" python3 -B reduction/sector220_rank6/review/check.py \
    "$W/check.json" "$W/table-d2r6.json" reduction/sector220_rank6/review/cuts/*.json.gz
```

To recompute a cut, build the solver with `rustc` (one file, no Cargo, no dependencies) and run, for example, the
top cut:

```sh
rustc -O reduction/sector220_rank6/review/laporta.rs -o "$W/laporta"
SECTOR220_LAPORTA="$W/laporta" python3 -B reduction/sector220_rank6/review/run_cut.py "$W/cut220.json" \
    --cut 220 --box 220:2:6 --p 2305843009213693951 --eps 307373749673768048
```

For a lower cut C in 216, 212, 152, 148, 88 and 84, use `--cut C --box all:2:6`. Its wall times are in the table
above, and its peak memory was at most 0.17 GiB. `check.py` and `run_cut.py` differ from the reviewer's originals only
in file handling, namely the manifest location, the solver location and gzipped cut files. The original digests are
in their docstrings. `gen.py`, `laporta.rs`, `params.json` and `physics_check.py` are unchanged.
