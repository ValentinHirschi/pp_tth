# Gluon-channel graphs with an identically vanishing colour factor

Process: g(p1) g(p2) → t(pt) t̄(pt̄) H(pH), two-loop QCD corrections to the Born amplitude, in Feynman gauge
with ghosts. The graphs are the fixed-label two-loop graphs of the public file
`benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz` (commit 7212264; 5678 graphs, five active
light flavours).

Two inventory cells are covered:

| cell | content | graphs |
|---|---|---|
| gg n_l^0 (`gg-two_loop_born-0`) | no closed light-quark loop | 3313 |
| gg n_l^1 (`gg-two_loop_born-1`) | exactly one closed light-quark loop (d quark, representative of each flavour) | 443 |

**Result.** Exactly 56 of these 3756 graphs have an SU(N) colour tensor that vanishes identically, for every N.
That is 50 in the n_l^0 cell and 6 in the n_l^1 cell. Three elementary colour identities explain all 56, and
each graph is assigned to one of them:

| mechanism | where | graphs | inventory family |
|---|---|---|---|
| M1 | open top line | 24 | nonplanar-two-loop (n_l^0) |
| M2 | closed quark loop with four gluon attachments | 12 + 6 | coupled-top-loop-higgs-on-loop, coupled-top-loop-higgs-on-open-line (n_l^0) |
| M2 | (same, light-quark loop) | 6 | massless-light-triangle-or-box-with-gluon-self-coupling (n_l^1) |
| M3 | adjoint four-cycle of three-gluon/ghost vertices | 8 | two-loop-vertex-pure-gauge (n_l^0) |

Each graph's name, stable id, cell, inventory family, mechanism and description (lines, momenta, vertices,
colour words) is in `graphs.json`.

## What "zero" means, and what is not claimed

None of the 56 graphs has a four-gluon vertex. Each of them therefore equals a single colour tensor
C[a1, a2, t, t̄] times its kinematic (Lorentz × loop-integral) part, and this colour tensor vanishes as a
tensor, identically in N. So the graph is zero:

- for every N,
- for every phase-space point and every value of the masses,
- in every regularisation and renormalisation scheme,
- with or without the integral being finite,
- for every value of the covariant gauge parameter.

The colour factor of a graph does not depend on the gauge parameter. The statement is made for the
Feynman-gauge graph set in which these graphs are generated.

Four-gluon vertices matter only in the completeness sweep below. A graph with such a vertex is a sum of three
products, one per f f structure of the vertex, and it counts as a colour zero only if all three colour tensors
vanish. Of the 3756 graphs of the two cells, 547 have a four-gluon vertex. For 119 of them some, but not all,
of the structures vanish, and none of them is a colour zero.

Not claimed:

- **Other channels and orders.** Nothing about graphs outside the two cells above: other channels, other
  orders, counterterm graphs, other gauge classes with different vertices or graph sets (axial gauge,
  background field).
- **No integrand was evaluated.** No kinematic integrand was evaluated or simplified. The statement rests
  only on the colour algebra.
- **Other cancellations.** Nothing about cancellations between different graphs whose colour factors are
  non-zero.
- **Scaleless graphs.** The statement on scaleless graphs below is limited to what is stated there.

## Why the colour tensor is tested through three projections

C is built from invariant tensors (T^a, f^{abc}, δ), so it is an invariant tensor in
adjoint ⊗ adjoint ⊗ N ⊗ N̄. That space is spanned, for every N ≥ 2, by

    P1 = (T^a1 T^a2)_{t t̄},   P2 = (T^a2 T^a1)_{t t̄},   P3 = δ^{a1 a2} δ_{t t̄}.

For N ≥ 3 the space has dimension 3. At N = 2 it has dimension 2, and P1 + P2 = ½ P3. The scalar product is
positive definite on this space, so C = 0 if and only if ⟨P1|C⟩ = ⟨P2|C⟩ = ⟨P3|C⟩ = 0. Method B below
also computes the full tensor C itself at N = 2, 3, 4, so it does not rely on this argument.

## Conventions

    [T^a, T^b] = i f^{abc} T^c,   Tr(T^a T^b) = ½ δ^{ab},   f^{acd} f^{bcd} = C_A δ^{ab},  C_A = N,
    (F^a)_{bc} = −i f^{abc}   (adjoint generators: purely imaginary and antisymmetric).

The three-gluon vertex and the ghost–gluon vertex both carry the colour factor f^{abc}. Signs, factors of i
and the order of the legs are irrelevant for a vanishing statement.

## The three mechanisms (paper derivations)

### A general fundamental-representation identity

For any N × N matrix X:

    (I')  f^{abc} T^b X T^c = −(i/2) [ Tr(X T^a) 1 − Tr(X) T^a ].

Derivation. Write f^{abc} = −2i [Tr(T^a T^b T^c) − Tr(T^b T^a T^c)] and use the completeness relation
Σ_c Tr(Y T^c) T^c = ½ (Y − Tr(Y)/N), together with Σ_b T^b M T^b = ½ Tr(M) 1 − M/(2N).

- The first trace gives ½[½ Tr(X T^a) − X T^a/(2N)] − T^a X/(4N).
- The second gives ½[½ Tr(X) − X/(2N)] T^a − T^a X/(4N).

Their difference is ¼[Tr(X T^a) − Tr(X) T^a]. Multiply by −2i.

Special cases:

- X = 1 gives f^{abc} T^b T^c = (iN/2) T^a.
- X = T^x gives

      (I)   f^{abc} T^b T^x T^c = −(i/4) δ^{ax} 1.

### M1 — open top line

The top line reads, along the fermion arrow, … T^b T^x T^c …. The outer gluons b and c meet at one
three-gluon (or ghost) vertex f^{abc}. The middle gluon x and the third leg a of that vertex meet at a
second three-gluon or ghost vertex f^{axz}. By (I), the sub-product f^{abc} T^b T^x T^c is −(i/4) δ^{ax}
times the unit matrix. So the network contains δ^{ax} f^{axz} = 0, whatever the rest of the graph is.

All 24 M1 graphs are non-planar: the gluon x crosses the vertex that joins b and c.

### M2 — closed quark loop with exactly four attachments

A closed quark loop (top or light) carries exactly four adjoint indices, in the cyclic order b x c y. Two
attachments b and c that are separated by one attachment meet at a three-gluon vertex f^{abc}. By (I'),

    f^{abc} Tr(T^b T^x T^c T^y) = −(i/2) [ Tr(T^x T^a) Tr(T^y) − Tr(T^x) Tr(T^a T^y) ] = 0,

because Tr T^y = Tr T^x = 0. What a, x and y attach to does not matter.

The count of four matters:

- With three attachments (b x c), the result is −(i/4) δ^{ax} N.
- With five or more, it is −(i/4) δ^{ax} Tr(T^y T^z …).

Neither vanishes in general.

### M3 — adjoint four-cycle (pure gauge)

Four three-leg gauge vertices v1 v2 v3 v4 are joined in a cycle by four internal gluon or ghost lines. Each
vertex has one further leg, o1 … o4. The product of the four f's around the cycle is, up to a sign and a
power of i,

    Tr_adj(F^{o1} F^{o2} F^{o3} F^{o4}).

In the M3 graphs the legs o2 and o4 at opposite corners meet at a fifth three-leg vertex f^{z o2 o4}. The
network therefore contains f^{abc} Tr_adj(F^b F^x F^c F^y) with b = o2, x = o3, c = o4, y = o1. The
quark-line identity (I) cannot be used here: in the adjoint, f^{abc} F^b F^x F^c is not proportional to the
unit matrix. Instead, two steps.

**Step 1 (any representation t^a).**

    (III)  f^{abc} t^b t^x t^c = (i C_A/4) {t^a, t^x} + (i/2) f^{abc} f^{xce} {t^b, t^e}.

Derivation:

- Commute: t^x t^c = t^c t^x + i f^{xce} t^e. This gives

      f^{abc} t^b t^x t^c = f^{abc} t^b t^c t^x + i f^{abc} f^{xce} t^b t^e.

- f^{abc} t^b t^c = ½ f^{abc} [t^b, t^c] = (i/2) C_A t^a.
- t^b t^e = ½{t^b, t^e} + (i/2) f^{bem} t^m.
- The Jacobi identity gives f^{abc} f^{xce} f^{bem} = −(C_A/2) f^{axm}, and f^{axm} t^m = −i [t^a, t^x].

Collecting the terms:

    (i C_A/2) t^a t^x − (i C_A/4) [t^a, t^x] + (i/2) f f {t^b, t^e},

which is (III).

**Step 2 (the adjoint is a real representation).** The F^a are antisymmetric, so

    Tr(F^p F^q F^r) = Tr((F^p F^q F^r)^T) = −Tr(F^r F^q F^p) = −Tr(F^q F^p F^r),

that is, Tr_adj({F^p, F^q} F^r) = 0. The adjoint has no symmetric d-type invariant.

Multiplying (III) for t = F by F^y and tracing, both terms are traces of an anticommutator times a generator:

    f^{abc} Tr_adj(F^b F^x F^c F^y) = 0   for all a, x, y.

So the four-cycle vanishes as soon as one f contracts two of its opposite external legs, whatever the rest of
the graph is.

Consistency check: for t = T in the fundamental, {T^b, T^e} = δ^{be}/N + d^{bem} T^m and
f^{abc} f^{xce} d^{bem} = −(N/2) d^{axm}. Then (III) reduces to (I).

All three identities, the reality argument and the identity f f d = −(N/2) d are also checked numerically
with explicit generators, at N = 2, 3, 4, 5 and in both representations for (III).

## How the 56 are established

- **Method A** (`colour_exact.py`, standard library). The exact projections ⟨Pk|C⟩ for general N.
  - The graph is read along its fermion arrows. Every f is written as −2i[Tr(abc) − Tr(bac)], and every
    repeated adjoint index is removed with the SU(N) Fierz rules Tr(T^a X T^a Y) = ½ TrX TrY − Tr(XY)/(2N)
    and Tr(T^a X) Tr(T^a Y) = ½ Tr(XY) − TrX TrY/(2N).
  - The result is a Laurent polynomial in N with Gaussian-rational coefficients, in exact arithmetic.
  - For each of the 56 graphs (none has a four-gluon vertex, so each has one colour tensor), all three
    projections are the zero polynomial.
- **Method B** (`colour_generators.py`, numpy; shares no code with A). Explicit generalised Gell-Mann
  generators at N = 2, 3, 4, with f computed from them.
  - The graph is read vertex by vertex. The network is contracted pairwise, keeping a1, a2, t, t̄ open.
  - The full tensor C and its three projections are zero, to rounding, at N = 2, 3, 4 for all 56.
  - For all 66 graphs (the 56 and the 10 controls), every projection of every colour structure agrees value
    by value with method A evaluated at the same N.
  - Method B covers N = 2, 3, 4 only. The identities in the derivations are checked numerically at
    N = 2, 3, 4, 5. General N rests on method A and on the derivations.
- **Mechanism detector** (`mechanism.py`, standard library). It reads only the vertex adjacency and finds
  the patterns M1, M2, M3 above. It finds exactly the assigned mechanism on each of the 56, and none on the
  controls.
- **Completeness sweep** (`verify.py --sweep`). It reads the public native-five.json.gz (SHA-256 checked)
  and selects the two cells from the closed quark loops of each graph.
  - The cells come out at 3313 and 443 graphs, the same as the public cell lists.
  - Method A runs on all 3756 graphs, on every four-gluon structure. The graphs with vanishing colour are
    exactly the 56; none has vanishing Born projections P1, P2 alone.
  - 547 graphs have a four-gluon vertex (505 + 42). For 119 of them (101 + 18) some but not all structures
    vanish. None of them is a colour zero.
  - The mechanism detector fires on a graph if and only if its colour tensor vanishes.
  - The recorded output is `sweep-results.json`.

### Scaleless graphs (only what was checked)

In the same sweep, the Lee–Pomeransky polynomial U + F of every graph of the two cells is built at two
rational kinematic points. A graph is called scaleless when its Newton polytope has dimension lower than the
number of denominators, with an explicit check of the scaling vector (`scaleless_newton.py`). Results:

- 142 graphs in the n_l^0 cell and 30 in the n_l^1 cell are scaleless by this test.
- This agrees graph by graph with the generator's own `proven_scaleless_ids` in the same file.
- None of the 56 colour-zero graphs is scaleless.

Nothing further is claimed about scaleless graphs: not their completeness beyond this test, not the other
cells, and not their role in the amplitude.

### Independent confirmation

The independent review (below) did not use the producer's code. The reviewer's own result, with a second
exact method:

- **Exact, general N.** The reviewer's own reducer writes every structure constant as traces and applies
  the SU(N) Fierz identity on every gluon line (a birdtrack reduction). It ran on all 3756 graphs and on
  every four-gluon structure, and gives the same 56 graphs: the three projections are exactly the zero
  Laurent polynomial for these 56 and for no other graph. It agrees value by value with explicit generators
  at N = 2, 3, 4.
- **Spanning.** The three Born colour structures P1, P2, P3 span the colour space for every N ≥ 2, and they
  are linearly independent for N ≥ 3. The Gram matrix has rank 3 at N = 3, 4, 5 and rank 2 at N = 2, where
  P1 + P2 = P3/2. So the projection test is equivalent to the full tensor test for every N ≥ 2.
- **Explicit SU(3) sweep.** With full tensors on all 3756 graphs, the largest "zero" is 5.0e-17 of the
  graph's scale, and the smallest non-zero is 9.3e-3.
- **Mechanisms.** The reviewer's own detector assigns 24 M1, 24 M2 and 8 M3, and fires on no other graph.
- **Three lists.** The reviewer's blinded list, the producer's list and an earlier reviewer's list are
  identical, id for id.

## Controls

Each control is one test. It checks that the exact colour projection is non-zero (the value is printed),
that the explicit generators give a non-zero tensor at N = 2, 3, 4, that the mechanism detector finds
nothing, and that the graph has the stated feature. Nine controls are the producer's. The tenth, D0597, was
added at release (see below).

| control | for | kind | feature that is present, and why it does not give zero |
|---|---|---|---|
| D0705 | M1 | planar partner | b and c meeting at the three-gluon vertex are adjacent on the top line: f T^b T^c = (iN/2) T^a ≠ 0 |
| D0786 | M1 | same shape, other attachment | crossed sub-vertex on the top line, but x and a do not meet: −(i/4)δ^{ax} multiplies a non-vanishing tensor |
| D1231 | M1 | same, four-letter top line | as D0786 |
| D2902 | M2 | planar partner (top loop) | two adjacent loop attachments meet at the vertex |
| D2755 | M2 | same shape, other attachment | four loop attachments, no two meet at a three-gluon vertex |
| D1942 (n_l^1 cell name D0373) | M2 | planar partner of the six n_l^1 graphs | light-quark box with adjacent attachments meeting |
| D0028 | M3 | planar partner | four-cycle whose adjacent (not opposite) off-cycle legs meet at the fifth vertex |
| D0042 | M3 | same structure, other attachment | ghost four-cycle whose opposite off-cycle legs do not meet |
| D0063 | M3 | non-planar, no meeting | four-cycle whose opposite off-legs do not meet: non-planarity alone gives no zero |
| D0597 | four-gluon structures | partial zero | the only shipped graph with a four-gluon vertex: one of its three colour structures vanishes, the other two do not, so the graph is not a colour zero |

`controls.json` has their descriptions and the full reason texts. `results.json` has their exact
projections.

D0597 (gg n_l^0, two-loop-vertex-pure-gauge) is one of the reviewer's four-gluon controls (D0128, D0275,
D0277, D0597, D1643). None of the 56 graphs and none of the producer's nine controls has a four-gluon vertex,
so without it a "dropped four-gluon structure" corruption could not change anything that is shipped. With it,
the verifier runs two corruption tests:

- Dropping any one of D0597's three structures changes its recorded per-structure result (3 of 3 detected).
- A rule that called a graph zero as soon as ANY structure vanishes would put D0597 among the zeros
  (detected).

As the review notes, no graph of either cell changes from zero to non-zero, or the reverse, when one
four-gluon structure is dropped. The corruption therefore shows up in per-structure results, not in the
zero list.

## Bookkeeping

- **50 graphs are counted by this package.** They are in the gg n_l^0 cell. As of commit 440318c (the
  release base), all 50 had status `not_started` in the public inventory:
  - 24 nonplanar-two-loop (M1);
  - 12 coupled-top-loop-higgs-on-loop and 6 coupled-top-loop-higgs-on-open-line (M2);
  - 8 two-loop-vertex-pure-gauge (M3).
- **6 graphs are cross-referenced, not counted a second time.** They are the gg n_l^1 graphs with cell names
  D0374, D0377, D0380, D0383, D0387, D0390 (names D1943, D1946, D1949, D1952, D1956, D1959 in the
  five-flavour file).
  - They already belong to the released 72-graph massless package `benchmarks/gg-light-massless72`
    (commit e53bf43), as its six non-planar zero-colour graphs. As of commit 440318c, all six had status
    `complete` in the public inventory.
  - Their exact general-N proof (M2) is included here for completeness.

`selection.json` gives each graph's inventory family and its status as of commit
440318c38fd63daf732620331b32eb8a0b27a344 (field `inventory_status_as_of_commit`). Both are copied from the
public cell files `dashboard/remaining/gg-two_loop_born-{0,1}-items.jsonl` at that commit. Statuses change
as work is released, so these are a snapshot, not a current status. The verifier checks the recorded cells,
families, mechanisms and cross-reference names, but no status.

## Regenerating the route records

The 66 route records in `fixtures/routes.json.gz` are copied verbatim from the public native-five.json.gz
(commit 7212264), with the file's header and gunzipped SHA-256. The verifier checks the copied records
against the recorded hashes and, with `--sweep`, against the public file itself. The public file was regenerated with the
public generator example `examples/two_loop_family_inventory.rs`:

    two_loop_family_inventory gg 5 OUT.json full-labelled

The example calls `generate_full_gg(model, 5, FullGrouping::Labelled)`, with feynkit at revision cd79757a. It
reported 5678 retained graphs. The output was byte-identical to the public file: gunzipped SHA-256
274c5418…e4994.

The binary links Symbolica and runs only with a Symbolica licence. It was run from an existing build
(binary SHA-256 cb4d61e89b05299ed24247f56e8f5947d889644948e8a2add6106ad6faaab73e).

The generator sources are unchanged between commit 7212264 and the origin/main commit in `provenance.json`.

The regeneration was a one-off run, done once by the producer. It is not part of the verifier, and the
verifier does not need the generator. The independent review did not repeat it (it needs cargo and a
Symbolica licence).

## Running the verifier

    python3 -B verify.py              # everything checkable from this directory
    python3 -B verify.py --sweep ../gg-factorized-top-current/fixtures/native-five.json.gz
                                      # also the completeness and scaleless sweep (about two minutes)
    python3 -B verify.py -v           # list every check

- **Requirements.** Python 3.8 or later. Method A, the mechanism detector, the controls' exact values, the
  bookkeeping, the integrity checks, the sweep and the privacy scan need only the standard library.
- **Without numpy.** Method B and the numerical identity checks are reported as SKIPPED, not as passed.
- **Output.** Failed and skipped checks are listed first. The exit status is non-zero if any check fails.
- **The sweep file.** `--sweep` takes the public file `benchmarks/gg-factorized-top-current/fixtures/native-five.json.gz`
  (commit 7212264). It is in the repository next to this package; its SHA-256 is checked.
- **Privacy scan.** The verifier scans every file of the package, including the gzip contents, for absolute
  paths, e-mail addresses, user@host strings, home-directory shorthands, IP addresses and token-like strings.

## Files

| file | content |
|---|---|
| `fixtures/routes.json.gz` | 66 route records (56 + 10 controls), verbatim, with source file, commit, header and SHA-256 |
| `selection.json` | hand-checked input: the 56 with cell, family, status as of commit 440318c, mechanism, bookkeeping; the 10 controls with reasons |
| `graphs.json`, `controls.json` | built by `build.py`: per graph the route hash, mechanism detail and a readable description |
| `colour_exact.py` | method A (exact, general N, standard library) |
| `colour_generators.py` | method B (explicit generators, numpy) |
| `mechanism.py` | mechanism detector M1/M2/M3 |
| `scaleless_newton.py` | Newton-polytope scaleless test |
| `verify.py` | the verifier |
| `results.json` | recorded exact projections, method-B values, mechanisms and control features |
| `sweep-results.json` | recorded sweep result (cell sizes, colour-zero ids, scaleless counts) |
| `build.py`, `provenance.py` | rebuild graphs.json/controls.json; write provenance.json |
| `provenance.json` | source commits and hashes; SHA-256 of every package file |
| `review/independent-review.json` | the independent review record, byte-identical to the reviewer's file |
| `catalogue-entry.json` | source rows for the dashboard catalogue, for the dashboard steward |

The producer's empty `generator/` directory is not shipped, as the review recommended.

## Independent review

The package was reviewed by **Claude Opus 5.5, fresh context, separate account, single-model review acting as
release gate**. The record is [`review/independent-review.json`](review/independent-review.json). It is
byte-identical to the reviewer's file (SHA-256 `3b7acd85…5c386`); nothing needed redacting, so there is no
`REDACTION.json`. Paths in it are relative to two placeholders, `P` (the repository) and `W` (the campaign
directory). The verdict was **release after the listed fixes**. The review confirmed:

- **The 56 ids**, by its own blinded sweep, equal to the producer's list and an earlier reviewer's list.
- **General N**, with its own exact method (see "Independent confirmation" above).
- **The derivations** (I'), (I), the M2 trace, (III), adjoint reality and f f d = −(N/2) d, by hand and
  numerically at N = 2 … 5.
- **Completeness and the mechanism "iff"** over all 3756 graphs, with its own detector.
- **Bookkeeping.** The 65 producer records are JSON-equal to the public file. The 50 are 24 + 12 + 6 + 8, and
  were `not_started`. The 6 are in `gg-light-massless72` (e53bf43) as colour zeros. There are no duplicates.
- **The nine producer controls** are non-zero for their stated reasons.
- **Scaleless graphs**: 142 + 30, graph by graph, with its own Newton-polytope test.
- **Bare-copy run** of `verify.py`, and tamper copies that fail for their stated reasons.

The review's release conditions and how this package meets them:

| condition | how it is met |
|---|---|
| RC1: status of the six n_l^1 cross-references refreshed, or labelled as a snapshot; the "unchanged since 15dbcf9" sentence corrected | every status is labelled "as of commit 440318c" (`inventory_status_as_of_commit`); the six are `complete` there; the 15dbcf9 sentence is gone from `provenance.json`; `verify.py` checks no status |
| RC2: README, verifier text and handoff say that none of the 56 has a four-gluon vertex | "What zero means" and method A above say so; the verifier checks it (`none of the 56 graphs has a four-gluon vertex`) and checks the sweep counts 547 / 119 / none zero |
| RC3: files re-hashed after the edits, full verifier rerun | `build.py`, `verify.py --write` and `provenance.py` were rerun; `verify.py --sweep` passes from a clean archive of the release commit (release receipt) |

The review's finding on the "dropped four-gluon structure" corruption needed no action on the package. It is
addressed anyway by the control D0597 (see Controls).

Recommendations, not required:

- **Not shipping the empty `generator/` directory**: applied.
- **Comparing the selected cell ids with the inventory ids in the sweep**: not applied. The verifier compares
  the cell sizes and the 56 ids. The reviewer confirmed that the cell ids are equal.
- **An M2 control with a three-attachment loop** (for example D1256): not added. The review notes that the
  sweep contains 50 such loops with a separated meeting pair, and all are non-zero.

Disclosures that remain:

- Method B uses explicit generators at N = 2, 3, 4 only.
- The regeneration of the public fixture from the generator was a one-off and is not part of the verifier.
- The mechanism detector's "if and only if" is established on the 3756 real graphs only.
- The reviewer stopped one of its own runs by matching its command line rather than by a recorded PID. Only
  the reviewer's own processes were affected.

The review did not check: the regeneration (it needs cargo and Symbolica), the producer's code line by line
(replaced by independent code and comparison of outputs), the prose descriptions in `graphs.json` and
`controls.json`, planarity of the M1 graphs beyond the inventory family label, other light-flavour copies of
the n_l^1 graphs, anything outside the two cells, and any integrand or kinematics.
