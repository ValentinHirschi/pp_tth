# Twenty-four exact zeros of the q qbar two-loop amplitude for t tbar H (n_l^0)

This package lists 24 two-loop Feynman graphs of

    d(p1) dbar(p2) -> t(pt) tbar(ptbar) H(pH),   pH = p1 + p2 - pt - ptbar,

whose contribution to the **two-loop x Born interference** `2 Re <M_Born | M_graph>` (summed over colours and spins)
is exactly zero, and it shows why with two independent methods per mechanism. Everything can be rerun from this
directory alone:

    python3 -B verify.py        # Python >= 3.9; about 100 s on one core with numpy, 1 s without; exit 0 = pass

numpy is optional. With numpy, every check runs. Without it, the numerical check C1 (explicit generators) and the
numerical check of identity (*) are skipped with a message; every exact check (S1, S2, C2, C3, the controls and the
substitution test) still runs with the standard library alone, and `results.json` is compared with its C1 entries
left out.

**What is claimed, in one paragraph.** Twenty graphs have a vanishing Born-projected colour factor: six of them
with a vanishing colour tensor, and fourteen as non-zero colour singlets that do not interfere with the Born. The
four tadpoles are bare graphs that vanish in dimensional regularisation because they are scaleless. All 24 are
zero contributions to the Born times two-loop interference only. Nothing is claimed about counterterm graphs,
which are treated elsewhere.

The package was reviewed independently: see [Independent review](#independent-review).

The graphs are the pure-gauge ones (gluons and ghosts only, no closed quark loop, so neither n_l nor a closed top
loop) of two-loop QCD in Feynman gauge with Faddeev-Popov ghosts. Masses: the top quark is massive, the d quark,
gluons and ghosts are massless. Dimensional regularisation, d = 4 - 2 eps. There are two mechanisms:

| class | graphs | what vanishes | for which N |
|---|---|---|---|
| **scaleless** | 4: D043, D044, D115, D119 | the bare graph itself: its loop integral (any numerator) is scaleless and is zero in dimensional regularisation | any (colour is not involved; the colour factor is non-zero) |
| **colour** | 20: D129, D137, D172, D173, D187, D199, D242, D244, D252, D254, D262, D264, D275, D276, D281, D282, D292, D298, D306, D310 | the colour factor **projected on the octet Born colour tensor**. For 14 of them the graph itself is *not* zero: it has a non-zero colour-singlet component, which does not interfere with the Born | every N of SU(N) |

The list with stable ids, display names, all lines (field, mass, momentum), vertices and colour tensors is
[`graphs.json`](graphs.json); a summary of the checks is in [`results.json`](results.json) (`summary`).

## Conventions

* A graph is one *fixed-label directed* Feynman graph of the generator described under
  [Regenerating the graphs](#regenerating-the-graphs): external legs are labelled, a ghost loop and its reversed
  orientation are separate graphs. The **id** (32 hex digits) is the generator's stable graph id; the display
  name `Dnnn` is the position in one particular generation run (the 728-graph run named below) and is only a label.
* Momenta of a line are given from its `source` to its `target` vertex in the basis (k1, k2, p1, p2, pt, ptbar);
  k1, k2 are the loop momenta. Lines `e<n>` with n >= 5 are internal; the external legs are attached to the vertices
  listed in `external_legs`.
* `loop_denominators` (in `graphs.json` and `controls.json`) lists the distinct loop denominators. Each one is
  given twice:
  - `momentum_in_line_basis` uses the same basis and the same k1, k2 as the lines;
  - `momentum_in_family_basis` uses the loop momenta l1, l2 of the record's integral family.
  `family_loop_momenta` states the transformation, l1 and l2 written in the line basis (record field
  `transform.new_from_native`). `lines` names the lines that sit on each denominator. For D043, for example,
  l1 = k2 and l2 = -k1 + k2, and the family denominators l2, l1 - l2 and l1 are the lines e8 (k1 - k2), e7 (k1)
  and e9, e10 (k2, -k2). `build.py` asserts this correspondence for every record. (An earlier draft of this package
  wrote the family momenta under the names k1, k2. They were in a different basis from the lines in 22 of the 24
  descriptions.)
* Colour: `[T^a, T^b] = i f^{abc} T^c`, `Tr(T^a T^b) = delta^{ab}/2`. A quark-gluon vertex gives `(T^a)_{out,in}`
  (out = the line along which the fermion arrow leaves), a three-gluon or ghost vertex `f^{abc}` with its legs in
  increasing line number, the four-gluon vertex each of its three structures `f^{abx} f^{cdx}`, `f^{acx} f^{bdx}`,
  `f^{adx} f^{bcx}` separately (each multiplies its own Lorentz structure). The graph's colour tensor
  `C[dbar, d, t, tbar]` lies in the two-dimensional space of invariant tensors and is written
  `C = alpha B + beta S`, with the octet `B = sum_g (T^g)_{dbar,d} (T^g)_{t,tbar}` (the colour tensor of the Born,
  q qbar -> g* -> t tbar H) and the singlet `S = delta_{dbar,d} delta_{t,tbar}`. B and S are orthogonal, so the
  colour-summed interference with the Born is `alpha (N^2 - 1)/4` times the Lorentz part. **alpha is the
  Born-projected colour factor; beta does not enter the two-loop x Born interference.** The sign of each `f` is a
  convention; it cannot change whether alpha vanishes for the 20 colour graphs, which have no four-gluon vertex
  and hence a single product of `f`s.

## Class 1: four scaleless graphs

**Topology.** The s-channel gluon (momentum p1 + p2) enters a four-gluon vertex and leaves it towards the tree
top line (which carries the Higgs). The other two legs of the four-gluon vertex are joined into a gluon loop of
momentum k2 into which a one-loop self-energy is inserted: a ghost bubble (D043, D044) or a gluon bubble with two
three-gluon vertices (D115, D119). Within each pair the graphs differ only in which top-line leg carries the
Higgs. No external momentum and no mass enters either loop: the two-loop subgraph is a massless vacuum graph (a
self-energy-dressed gluon tadpole).

**Demonstration S1: Newton polytope** ([`scaleless_newton.py`](scaleless_newton.py)). From the loop momenta of
the graph's denominators it builds the Symanzik polynomials U and F with exact rational arithmetic at two
independent generic on-shell kinematic points, and the Newton polytope of the Lee-Pomeransky polynomial
G = U + F. A Feynman integral is scaleless if and only if this polytope is not of full dimension n (the number of
denominators) [Lee and Pomeransky, JHEP 11 (2013) 165]. **Only one direction is used here:** a polytope that is not
of full dimension implies a scaleless integral. The converse plays no role; for the controls, a scale is shown
directly (S2). For all four graphs n = 3 and the dimension is 2
(here F = 0 identically); the verifier also finds the scaling vector w = (1, 1, 1) and checks
G(lambda^w x) = lambda^2 G(x) exactly. *What it proves:* every scalar integral with these denominators, for any
integer powers, is zero in dimensional regularisation; tensor integrals with the same denominators reduce
(Tarasov) to scalar integrals of the same denominators in shifted dimensions, so the full graph vanishes.

**Demonstration S2: momentum space, loop by loop** ([`scaleless_loopwise.py`](scaleless_loopwise.py)). It does
not use Feynman parameters. (a) It reads the momenta of the graph's loop lines and checks that all are massless
and free of external momenta. Then for a numerator monomial of degree n in the loop momenta, k_i -> lambda k_i
maps the integral to lambda^(2d + n - 2 sum nu) times itself with 2d + n - 2 sum nu = n - 4 eps (four loop
lines) not zero for eps != 0, so it vanishes: this includes the complete Feynman-gauge numerator of the graph.
(b) It integrates the scalar integral explicitly: the self-energy loop (k1) is a one-loop massless bubble,
G(1,1) (-k2^2)^(-eps); what remains is int d^d k2 (k2^2)^(-2-eps), a massless tadpole, which is zero. *What it
proves:* the same statement by a different route, and it names the vanishing subintegral.

The colour factors of these four graphs are non-zero (C2 gives alpha = -N^2, -N^2, 0 for the three four-gluon
structures of D043/D044 and 0, N^2, N^2 for D115/D119); the zero is entirely in the loop integral. As usual for
scaleless integrals the zero is a cancellation of a UV and an IR pole; the UV counterterms of the renormalised
amplitude are not affected by this statement.

## Class 2: twenty Born-projected colour zeros

**The identity.** For every N,

    f^{abc} T^b T^x T^c = -(i/4) delta^{ax} 1                                         (*)

Derivation: write T^x T^c = T^c T^x + i f^{xce} T^e. The first term gives f^{abc} T^b T^c T^x = (iN/2) T^a T^x.
In the second, i f^{abc} f^{xce} T^b T^e, use T^b T^e = delta^{be}/(2N) + (d^{bem} + i f^{bem}) T^m / 2 and the
SU(N) identities f^{abc} f^{xcb} = -N delta^{ax}, f^{abc} f^{xce} d^{bem} = -(N/2) d^{axm},
f^{abc} f^{xce} f^{bem} = -(N/2) f^{axm}; it equals -(i/2) delta^{ax} - (iN/4) d^{axm} T^m + (N/4) f^{axm} T^m.
Expanding (iN/2) T^a T^x the same way gives (i/4) delta^{ax} + (iN/4) d^{axm} T^m - (N/4) f^{axm} T^m. The d and f
terms cancel and -(i/4) delta^{ax} remains.

Graphically: on a quark line, three consecutive gluons T^b T^x T^c whose two outer gluons b, c meet at one
three-gluon vertex (the crossed, non-planar vertex sub-graph) make that piece of the line a colour singlet in the
quark indices, tied to delta^{ax} between the middle gluon x and the third leg a of the three-gluon vertex. All 20
graphs contain this sub-graph, in four arrangements (`type` in `graphs.json`):

| type | graphs | arrangement | consequence |
|---|---|---|---|
| crossed-light-vertex-to-s-channel | D129, D137 | crossed vertex on the light line; x and a meet at a second three-gluon vertex that emits the s-channel gluon; tree top line | delta^{ax} f^{axg} = 0: **the whole colour tensor vanishes** (alpha = beta = 0) |
| crossed-top-vertex-to-s-channel | D172, D173, D187, D199 | the same on the top line (Higgs at different top-line positions) | **whole colour tensor vanishes** |
| crossed-light-vertex-to-top-line | D242, D244, D252, D254, D262, D264 | the light line consists of exactly the three gluons; x and a end on the top line | the light line is `-(i/4) delta^{ax} 1`: pure singlet. alpha = 0, beta = -(i/8)(N - 1/N) (= -(i/4) C_F): **the graph is not zero** |
| crossed-top-vertex-to-light-line | D275, D276, D281, D282, D292, D298, D306, D310 | mirror: three gluons on the top line, x and a end on the light line | top line is a singlet; alpha = 0, beta = +-(i/8)(N - 1/N), sign by graph (f-sign convention): **the graph is not zero** |

So it is the Born-projected colour factor that vanishes. For the 14 graphs of the last two types the graph itself
is non-zero: its colour-singlet part would contribute to an interference with a colour-singlet amplitude (for
example a part of the one-loop amplitude in a two-loop x one-loop product), just not to two-loop x Born. For the 6
graphs of the first two types the full colour tensor is zero as well, so these graphs vanish as a whole; this is a
by-product, the claim of the package is the projection.

**Demonstration C1: explicit generators** ([`colour_generators.py`](colour_generators.py)). The colour tensor of
each graph is built vertex by vertex from generalised Gell-Mann matrices (f is computed from them) and contracted
with numpy for N = 2, 3 and 4 (N = 5 works but is slow; C1 is the only demonstration that needs numpy: without
numpy it is skipped and the exact C2 stands alone). It reports alpha and beta and checks that C lies in the
span of B and S. *What it proves:* alpha = 0 to rounding (|alpha| < 1e-11) at N = 2, 3, 4 for every listed graph,
with an independent reading of the graph (per vertex).

**Demonstration C2: exact trace algebra for general N** ([`colour_traces.py`](colour_traces.py)). It reads the
graph differently (it walks each quark line along its fermion arrow), writes the Born projection as
`Tr(S_light T^g) Tr(S_top T^g) prod f`, replaces every `f` by `-2i [Tr(T^a T^b T^c) - Tr(T^b T^a T^c)]` and removes
every repeated adjoint index with `Tr(T^a X T^a Y) = Tr X Tr Y / 2 - Tr(XY)/(2N)` and
`Tr(T^a X) Tr(T^a Y) = Tr(XY)/2 - Tr X Tr Y/(2N)`, in exact rational arithmetic. *What it proves:* alpha(N) is the
zero Laurent polynomial in N, i.e. the Born projection vanishes **for every N**, not only N = 3. It also returns
beta(N). C1 and C2 agree at N = 2, 3, 4 for all 34 graphs (the 24 and the 10 controls) and every four-gluon
structure.

**C3: the identity as a structural check** ([`describe.py`](describe.py)). The verifier locates the crossed
sub-graph in each listed graph and requires one of the two consequences in the table. It is an explanation more
than a third proof (it relies on (*), which the verifier checks directly with explicit generators at N = 2, 3, 4), but it makes the
substitution test below sharper.

## Controls

The verifier must report **non-zero** for ten neighbouring graphs that do not vanish (`controls.json`). Each
must fail for its stated reason (`expected_failure`). Eight controls are the producer's:

* scaleless class: D376 and D377 (massless sunset on the s-channel gluon between two four-gluon vertices: same
  vertex type and same number of denominators as the tadpoles, but p1 + p2 flows through), D000 (ghost loop with
  a ghost bubble on the s-channel gluon). S1 finds full-dimensional polytopes; S2 finds lines with external
  momentum and integrates the scalar integrals to non-zero Gamma-function products (e.g. G(1,1) G(1,eps)
  (-s)^(1-2eps) for the sunset).
* colour class: the planar partners D127 (of D129), D184 (of D187), D247 (of D252), D290 (of D292) with the same
  vertex content and number of denominators, where the two adjacent gluons meet at the three-gluon vertex
  (alpha = -N^2/4, N^2/4, i/2, i/2); and D320, a non-planar graph of the same inventory family that contains the
  crossed sub-vertex inside a longer word of four top-line attachments, where (*) applies to the sub-word but
  does not make the line a singlet (alpha = -i/4).

Two more controls were chosen by the independent reviewer and are shipped here (their route records are verbatim
records of the same census):

* **D387** (scaleless class): the same tadpole topology, with a dressed gluon loop on the four-gluon vertex and no
  external momentum in the loops, but the bubble is a **top-quark** loop. The loop lines e6 and e7 are massive, so
  the integral has a scale. S1 finds a full-dimensional polytope (3 = n), and S2 stops at the massive lines.
* **D378** (colour class): a four-gluon graph whose Born-projected colour factor vanishes in **one** of its three
  four-gluon colour structures only (alpha = 0, -N^2/4, -N^2/4). A partial zero must not be counted as a colour
  zero. C1 and C2 agree structure by structure, and C3 does not apply.

**Substitution test.** The list check is rerun with each member replaced in turn by each control of its class:
4 x 4 + 20 x 6 = 136 corrupted lists, and every one must fail. A corrupted list fails exactly when the substituted
control fails its member check. **These 136 lists are the 10 control checks applied to every list slot, not 136
independent tests.** The test guards against list checks that pass vacuously, for example a check that does not
look at the member it is given.

## What is not claimed

* Not that these are the only exact zeros of the q qbar n_l^0 two-loop amplitude.
* Nothing about counterterm graphs (treated elsewhere), renormalisation or IR subtraction terms: only the bare
  two-loop graphs, and only their contribution to the Born times two-loop interference.
* For the colour class, not that the graph vanishes (14 do not); only its interference with the Born.
* Nothing about sums of other graphs, gauge-dependent subsets, or other channels (gg). The gauge group is SU(N).
* The vanishing does not depend on the kinematic point, the Higgs mass, the top mass or the polarisation
  reference; S1 uses rational kinematic points only to find the support of F, and checks two of them.

## Regenerating the graphs

The route records in [`fixtures/routes.json.gz`](fixtures/routes.json.gz) are copied verbatim from one run of the
pp_tth route generator. `extract_routes.py` checks a fresh run against them, field by field.

**Regenerating the records needs the generator binary, and the binary needs a Symbolica licence:** it links
Symbolica. Nothing else in this package needs Symbolica or any licensed component.

1. The public generator `src/two_loop/inventory.rs::generate_flavours` applies a closed-fermion-loop filter
   (`FermionLoopCountRange((1, 2))`) that removes every graph without a closed quark loop, these included, and `generate_qcd` is
   crate-private. [`generator/inventory-full-qqbar.patch`](generator/inventory-full-qqbar.patch) (10 added lines,
   applies to `origin/main` ee0e42e and to the release base 476cbe7) adds `generate_full_qqbar(model, n_light)`, which is
   `generate_qcd(Channel::Qqbar, 2, model, &[1, 2, 3, 4, 5][..n_light], GenerationOptions::default())`: the same
   process, coupling-order and external self-energy filters as `generate_flavours`, without the loop filter.
2. Copy [`generator/qqbar_full_inventory.rs`](generator/qqbar_full_inventory.rs) to `examples/`, then
   `cargo build --release --example qqbar_full_inventory` and run `qqbar_full_inventory 1 OUT.json` (one active
   light flavour). The binary links Symbolica and runs only with a Symbolica licence. It prints
   `728 generated`, with trace counts light0_top0_ghost0 400, light0_top0_ghost1 75,
   light0_top0_ghost2 2 (the 477 pure gauge/ghost graphs), light0_top1_* 156, light0_top2_ghost0 6 and the rest
   with closed light loops.
3. `python3 -B generator/extract_routes.py OUT.json` compares the 34 route records (24 graphs and 10 controls)
   with the fixture by id; exit status 0 means identical. The census file records its run time and is not
   byte-reproducible; the run used here had SHA-256 `736d5905...becab6` (see `provenance.json`).

The fixture comes from a run at a78e039.

- **Release base.** The package is released on origin/main `476cbe70fd4dad537707445d69b3e6acc0a1cd08`.
  `git diff -- src examples Cargo.toml Cargo.lock` is empty between a78e039, ee0e42e (where the producer prepared
  the package), 62cc74d (where it was reviewed) and 476cbe7. So the same call applies at the release base, and the
  patch applies cleanly there.
- **Regenerated by the independent review**, recorded in [`review/independent-review.json`](review/independent-review.json),
  `failed_or_unmet[0]`:
  - The reviewer ran the existing release build of the example once. That build came from a source tree identical
    in code to origin/main 62cc74d with the patch: `src`, `Cargo.toml` and `Cargo.lock` were identical, and the
    patched `inventory.rs` and the example differed in comment lines only.
  - The run printed `728 generated`, with the same trace counts.
  - `extract_routes.py` reported `compared 32 routes: identical`, and all 728 records were identical, in order, to
    the census.
  - This was not a fresh `cargo build` of the clean tree. That step remains undone.
- **The two reviewer controls** D387 and D378 were added to the fixture afterwards with `extract_routes.py --write`
  from the same census (its SHA-256 is quoted above). The 32 earlier records are unchanged.

## Files

| file | what |
|---|---|
| `verify.py` | reruns every check; `--write` rewrites `results.json` |
| `graphs.json`, `controls.json` | the list and the controls, written by `build.py` from `selection.json` and the fixture |
| `selection.json` | hand-written input: ids, classes, types, topology text |
| `fixtures/routes.json.gz` | the 34 route records (24 graphs, 10 controls), verbatim |
| `routes.py`, `describe.py` | reading and describing route records; C3 |
| `scaleless_newton.py`, `scaleless_loopwise.py` | S1, S2 |
| `colour_generators.py`, `colour_traces.py` | C1, C2 |
| `results.json` | output of `verify.py --write` (with numpy); `verify.py` requires an identical rerun |
| `provenance.py`, `provenance.json` | SHA-256 of every file and the sources |
| `generator/` | the generator patch, the example, `extract_routes.py` |
| `review/independent-review.json` | the independent review record, redacted for privacy only (`review/REDACTION.json`) |

## Independent review

The package was reviewed by **Claude Opus 5.5, fresh context, separate account, single-model review acting as
release gate**. The record is [`review/independent-review.json`](review/independent-review.json): the original
SHA-256 is `6d901fda…4b6e65`, and two private strings were replaced, as listed in
[`review/REDACTION.json`](review/REDACTION.json). The verdict was **release after the listed fixes**. The review
confirmed:

- **The 24 ids.** They equal the inventory's exact-zero rows, and none is counted elsewhere.
- **The four tadpoles**, with the reviewer's own Symanzik/Newton-polytope code and a routing argument. The
  reviewer's test also agrees with the generator's own `proven_scaleless` flag on all 728 census graphs.
- **The twenty colour zeros.** The reviewer derived identity (*) by hand and used two exact colour methods of their
  own: a general-N Fierz reduction, and an integer sl(N) basis at N = 2, 3, 4. Neither imports the producer's
  modules.
- **Completeness over all 728 census graphs.** The 639-graph n_l^0 cell contains exactly these 20 Born-projection
  zeros and these 4 scaleless graphs.
- **The controls.** Every one fails for its stated reason. The reviewer added the two controls D387 and D378
  (shipped here).
- **The regeneration** described above.
- **Bare-copy run.** `verify.py` passes from a bare copy of the package.

The review's release conditions and how this package meets them:

| condition | how it is met |
|---|---|
| RC1 | the loop denominators are given in the line basis and as l1, l2 of the family basis, with the transformation (see Conventions); `build.py`, `provenance.py` and `verify.py --write` were rerun |
| RC2 | the Symbolica licence is stated plainly; the review's regeneration replaces "not regenerated"; the release base is pinned |
| RC3 | dashboard wording, for the dashboard steward; the same wording is used in the paragraph at the top of this README |
| RC4 | `verify.py` passes from a bare copy of the released package, taken from a clean archive of the release commit (release receipt) |

The review's three recommendations are applied too:

1. The substitution test is described as the control checks applied to every slot.
2. numpy is optional.
3. Only one direction of the polytope criterion is used.

The review did not check: a fresh cargo build, other platforms or numpy versions, a line-by-line audit of the
producer's modules, or Lorentz-level cancellations between graphs (outside the claim).
