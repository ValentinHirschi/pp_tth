# Data of the two-loop amplitudes, version 1

There are two kinds of files.

1. **What never changes with the point**: equations between integrals, numerators, the list of the charts.
2. **Nodes**: all master integrals at one point of phase space. One file for one node. A node is added by adding a file.

A *chart* is a family of integrals with an exchange of the external momenta, together with all graphs that it serves. A *system* is a set of differential equations; several charts can share it. A *way* is a system and the exchange at which it is used. Most charts take their integrals from one way, some from up to several dozen.

## Place
`$PP_TTH_DATA_DIR`, else `$XDG_DATA_HOME/pp_tth`, else `~/.local/share/pp_tth`.

```
index/PART.json                            what a part brought: path, bytes, SHA-256, also of the unpacked bytes
index/PART.sha256                          SHA-256 of index/PART.json, as `sha256sum` writes it
charts/PART.json.zst                       charts of the part; the reader joins all files of this folder
systems/SYSTEM.system.zst                  equations of the differential equations of a system
coefficients/CHANNEL/CHART.system.zst      equations of the coefficients of a chart
numerators/CHANNEL/CHART/NAME.bin.zst      one numerator
reductions/CHANNEL.json, CHANNEL/NAME.rec.gz   recorded eliminations for the coefficients
loops/NAME/index.json, tables.gz           graphs that are products of one-loop integrals or hold a self-energy: NAME is factors-gg,
                                           factors-gg-light (closed light loop), factors-qq, factors-qq-top (closed top loop)
slots/DIGEST.slots.zst                     which integrals of different ways are the same; DIGEST: first 16 hex digits
nodes/NAME.node                            points of a release
nodes/grown/NAME.node                      points added on this machine; never touched by fetch, install or a new release
nodes/NAME.ways.json, nodes/grown/NAME.ways.json   what is known of the ways of the blocks (may be missing)
```
`CHANNEL` is `gg` or `qqbar`. Every `.zst` is one zstd frame, so that a chart is read without the others. `loops/` holds the files of the crate `factor_live`, unchanged. All numbers are little-endian.

Recorded eliminations follow from the equations. Those for the coefficients are in the data, because a record serves all exchanges of a family and is small; the list `reductions/CHANNEL.json` gives for each chart the file and the exchange from the chart to the recorded one (not that of its transport). The list also names charts of parts that may not be installed. Without them a program makes its own. Records of the differential equations are not in the data: a program makes one in some seconds when it first needs it.

## What a run compares
Every file that a run opens is compared with the index, size and SHA-256, when it is read (`compared::Data`); the bytes that were compared are the bytes that are used. The run refuses, and names the file, if one is changed, missing, exchanged with another or in no index, and it refuses a folder without `index/` or with a damaged one. Reason: some charts have no poles, so a changed sign in them leaves every test of the sum good. Not in this comparison are the stored points and the index of their integrals (`nodes/`, `slots/`), because they have digests of their own that are tested at every reading. Whoever puts another good node in place of a node is not refused, but the answer names the digest of every node it started from, and under `not_in_index` the nodes that no part has.

`NAME.ways.json` beside a node may be missing. If a part has it, it is compared like the others; if none has it, it is read as it is, and the answer names it under `not_in_index`.

The comparison finds damage and mix-ups, not intent: who writes the index anew as well gets past it. Then the part is not one that the program knows (`official: false` in the answer, `status` says so too).

`Data::own` (`"own_data": true` for `twoloop-live`) is for somebody who works with own files. Nothing is compared, and the answer says "data not compared with the index".

The digest of the whole data is the SHA-256 of the lines `INDEX-SHA256  PART` (two blanks, a line feed after each) of all installed parts in the order of their names. By hand: `cd index; for p in *.json; do echo "$(sha256sum < $p | cut -c1-64)  ${p%.json}"; done | LC_ALL=C sort -k2 | sha256sum`.

A folder from a program before this comparison has no `index/PART.sha256`; `pp_tth data fetch` or `install` adds it.

Price on one core, 2 January 2027: 0.05 s for the index; the 687 quark files (44 MB) at most 0.4 s and the 5,145 gluon files (560 MB) at most 2.6 s more than reading and unpacking them alone.

## charts/PART.json
```
{"format":"pp_tth-charts-1","mh2_over_mt2":"a/b","eps":{"e601":[8 fractions],…},"charts":[…]}
```
The data are made for one ratio `m_H^2/m_t^2`; a reader must refuse another one. The name of a set of eps is `e` and the denominator of its values. Each chart has

| key | meaning |
|---|---|
| `name`, `channel`, `placement` | placement: `identity`, `beams`, `tops`, `beams_and_tops` (exchange of the two beams, of top and antitop, of both) |
| `eps` | names of its one or two sets of eps |
| `masters` | masters of the coefficients, powers of the 11 lines |
| `ways` | list of `{"system","placement"}` |
| `integrals` | for each set of eps and each master `[way, integral]`: number in `ways`, number in the masters of the system. `null`: no numerator of the chart needs it |
| `other_numerators` | see below; mostly absent |
| `numerators` | names of the files |
| `lines` | `{"graph","kind","power_of_n","heavy_loops","light_loops","born_order","terms":[[numerator,"factor"],…]}`: the numbers that the chart gives, `born_order` only for gluons; `LineRule` of `twoloop_live`. `graph` is a name in the list of its channel and number of light loops: the same name can be another graph in another list |

**Other numerators.** In one family (8 charts) lines 9 to 11 of the system differ from those of the chart. The masters listed in `other_numerators` have a negative power, so in the chart and in the way they are different integrals with the same powers. Write the numerator of the way, a scalar product, in the eleven lines of the chart (both files have `lines`; the exchange of `placement` first); this expresses each such integral of the way by integrals of the chart, which the equations reduce. Then solve for the masters of the chart.

## NAME.system
One line of JSON:
```
{"format":"pp_tth-system-1","name":…,"mh2_over_mt2":…,"lines":[[1 if massive, [k1,k2,p1,p2,p3,p4]],… 11],"sectors":[…],"masters":[[11 powers],…],"rows":n}
```
then `n` rows of 12 bytes: the seed (11 signed bytes) and the number of the operator. `sectors` are the sectors that do not vanish, as bit patterns of the lines.

## NAME.bin
A line of JSON and binary tables, as `Numerator::from_bytes` of the library reads them.

## DIGEST.slots
Many ways hold the same integral. The index gives every integral of every way the number of its *slot*: two integrals have the same slot if they are the same function of the five invariants, each in the order of the event. It does not change with the point, so all nodes share one file.
```
{"format":"pp_tth-slots-1","mh2_over_mt2":"a/b","slots":n,"ways":[{"system","placement","masters","functions"},…]}
```
and a line feed, then for each way in this order `masters` numbers (u16) in the order of `SYSTEM.system`. `functions` as in a node. The digest is the BLAKE3 of the unpacked file. The ways stand in the order of the names of system and placement, and the slots are numbered in this order. New charts with new ways need a new index (`make-slots`, see the README of the repository), which gets a new name; the old one stays as long as a node names it. `install` never removes an index, because own nodes can name it.

## NAME.node
There are two versions. The library reads both, and nothing outside `node.rs` and `once.rs` of this crate knows which one a file has.

### Version 1: every way for itself
```
8 bytes   PPTTHND1
4 bytes   length of the head (u32)
          head, JSON
32 bytes  BLAKE3 of the head
          blocks, one zstd frame for each way and set of eps
```
Head: `format`, `name`, `invariants` (`s12, t13, t14, t23, t24` in units of `m_t^2`, **not exchanged**: a way sees them in the order of its placement), `mh2_over_mt2`, `energy_GeV`, `bits`, `eps` (the sets by name), `made_by`, `ways`. Each entry of `ways`:

| key | meaning |
|---|---|
| `system`, `placement`, `eps` | the key of the block |
| `masters`, `functions` | number of the integrals, and the first 16 hex digits of the BLAKE3 digest of their list (11 signed bytes each). A reader refuses a block that belongs to another list. The order is that of `SYSTEM.system` |
| `from`, `hops` | node from which the values were carried (`null`: from none), and number of transports since such a node |
| `digits` | stated digits of the worst integral, rounded down to 0.1 |
| `offset`, `bytes`, `blake3` | place of the packed block, counted from the end of the digest of the head, and its digest |

A block holds `masters x 8` complex numbers, then `masters x 8` relative errors (f32, rounded up). A real number has `bits/8 + 3` bytes: exponent (i16), sign (0 or 1), mantissa `m` of `bits` bits with the highest bit set; the value is `±m · 2^(exponent − bits)`. Zero has only zero bytes. An error of 0 means that the integral is exactly zero. The errors are estimates. `bits` is a multiple of 8 from 64 to 256.

### Version 2: every integral once
`PPTTHND2`, then head, digest and blocks as above, but one block for each set of eps. The head has the keys of version 1 up to `made_by`, then

| key | meaning |
|---|---|
| `index` | the whole BLAKE3 digest (64 hex digits) of the unpacked index. The file is looked for in `slots/` of the data folder; a node without it, or with another one under this name, is refused |
| `sources` | the ways that the writer was given: `system`, `placement`, `eps`, `from`, `hops` |
| `ways` | all ways that can be read: every one in the index whose integrals are all there, also if it was not among the sources. `from` and `hops` of the source that was carried most often, `digits` as above |
| `blocks` | `eps`, `slots` (their number), `offset`, `bytes`, `blake3` |

A block is a table by columns, with `n` slots and the numbers of version 1:

| bytes | content |
|---|---|
| `n x 2` | slot, rising |
| `n x 2` | number of the source whose copy was taken |
| `n x 2` | number of copies that were compared |
| `n x 8 x 2` numbers | real and imaginary part for the eight eps |
| `n x 8 x 4` | stated relative errors of the copy taken (f32) |
| `n x 4` | spread: largest relative distance between any two copies, also outvoted ones, over all eps (f32, rounded up) |

**Error.** A chart receives the larger of the stated error and the spread.

**Which copy.** A stated error can be far too small, so it does not decide alone. Systems of one family (the name up to the first `.` or `-`) start from the same calculation and have one vote. For a copy each other family votes the smallest distance to one of its own copies beyond the stated error of that one; the own family votes 0. The middle vote counts, or the stated error of the copy if it is larger. The smallest wins. With only two families the smaller stated error wins, and the spread covers the other value. Votes choose the value only, never the error.

**Free test of a point.** The writer prints the systems that differ from the copy taken by more than three times both stated errors, and names both systems and both integrals of the worst case; `make-node` also lists every such integral (`once::Report`; `Growth::comparison` for `library.keep`). Copies further apart than `1e-12` and a thousand times their errors are no longer the same integral: then the index or a value is wrong, and nothing is written.

**What is missing.** A node may lack any integrals. A way with a missing one is not in `ways`; to ask for it gives an error with the name of the first missing integral.

`Writer::finish` writes version 2 if an index in `slots/` has all ways it was given, else version 1. `make-node once NODE OUTPUT` converts a node.

### Both
A node may lack ways. A new file is written beside its place and then renamed, so a reader never sees half a node.

## Parts of a release
A part with a node of version 2 holds its index as well; two parts may hold the same file. An archive of `pp_tth-grid` holds nodes only: where the index is missing, its installation is refused and the index named.

A part is one tar file, uncompressed because its files are. It starts with `index/PART.json`:
```
{"format":"pp_tth-part-1","part":…,"files":[{"path","bytes","sha256","unpacked":[bytes,"sha256"]},…]}
```

| part | needed for | content |
|---|---|---|
| `qqbar`, `gg` | the channel | charts, systems, numerators |
| `qqbar-coefficients`, `gg-coefficients` | the channel | equations of the coefficients; apart, so that another form can replace them |
| `qqbar-reductions`, `gg-reductions` | the channel | recorded eliminations for the coefficients, in the form `ttHred05` of `replay.rs` of `twoloop_live`. Programs from before 2 January 2027, 06:52 UTC, read only the older form `ttHred03`; newer ones read both, but convert the older at every load |
| `qqbar-top` | quarks | charts with a closed top loop |
| `gg-factors` | gluons | tables of the graphs that are products of one-loop integrals or hold a self-energy |
| `qqbar-factors` | quarks | the same for quarks; `factors-qq-top` holds all products with a closed top loop, which are therefore no charts of `qqbar-top` |
| `gg-light` | gluons | eleven charts `light-NAME` with a closed light loop: families, masters and ways of the charts `NAME`, other numerators; the other graphs with a light loop are in `factors-gg-light` |
| `node-T2` | both | the first node, 500 GeV |
| `node-N600`, `node-M1`, `node-D05`, `node-Q874` | both | further nodes at 600, 500, 500 and 874 GeV. `T2`, `N600`, `M1` and `Q874` are each enough alone; `D05` lacks 23 of the 817 blocks. Each node part holds `NAME.ways.json` too; the words of a node need those of the nodes that it was carried from (`Q874` from `N600`, `N600` from `T2`) |

Further graphs for a family that is already there come as charts with a name of their own, with their numerators and a copy of the equations; nothing in the older part changes. Two parts may hold the same file with the same content, for example a system that both channels use. The library knows name, size and SHA-256 of every part (`src/release.json`); `version` there is the name of the release, which the answers give if all installed parts are of it.

## Commands
`pp_tth data fetch [--channel gg|qqbar]`, `status`, `verify [--deep]`, `install FILE`; see `pp_tth data --help`. A download that was cut goes on where it stopped. A part is unpacked beside its place, every file is checked against the index, and only then the files are renamed into place; the index comes last. `make-node` writes a node from the files of a transport program.

## `NAME.ways.json`

Beside a node, and may be missing. For every block the way on which it was carried: where it started (name, invariants and the digest of the values there), and for each straight piece a word. From best to worst:

- `own flow`: not carried.
- `clear`: no singular surface of the equations is crossed, and the way stays in the physical region.
- `regular by a second way`: surfaces are crossed, and another way gave the same values; the largest difference is in `crossed`.
- `converged`: surfaces are crossed or close to the way, or nobody looked for them, and the calculation converged. Strong evidence and no proof.
- `not tested`: nothing is known.
- `crossed`: surfaces are crossed that are no physical thresholds, and nothing says that the way converged, or the convergence says nothing because a surface only touches the way or several meet there.
- `stopped`: a physical threshold, no convergence, or another way gave other values.

Only the first three are good.

A call from two stored points whose results agree is good whatever the ways before them, if their values rest on two different own flows. Which own flow that is follows from the chain: the one at its end (`origin`, or a block that was not carried), and for a block with `own_flow` the one at its node besides.

**`convergence`** of a piece: `cells`, `samples` `N`, `own_error` `e` (the largest relative error that the transport itself added) and `pair` `d` (distance of the nearest known pair of singular points as a part of the piece, pairs beyond its ends too; missing if none is known or if a surface has no formula). Without it `converged` is read as `not tested`. The solution is one polynomial on the whole piece, and a singular point that it does not follow usually shows in `e`; but close singular points can hide between all points of the calculation, and where a surface only touches the line the other sheet solves the same equations. `pi e N^4` and `2 pi e / (7 d)` are what the singularities that were planted in tests can change without being seen. They are no bound: if one is large, the way needs more digits; if they are small, the way is still only `converged`. An error that a block hides can grow on the next way like its stated error.

The word that counts for a block is the worst one back to a block that was not carried. If `own_flow` is there, a flow at the node itself gave the same values for all integrals of the block, and the ways before no longer matter: the block counts as `regular by a second way`. `origin` names the point of an own flow that is no stored node (`from` is null then): the pieces go from there to this node, with a corner where the values were carried in between, and the chain ends there. Only the own way stands in the file. An entry belongs to a block only if `functions` and `values` are those of the head of the node. What is missing, unknown or does not fit is `not tested`. Blocks of a node of version 2 are `not tested` for now, because they mix integrals of several ways. The reader is `src/verdicts.rs`.
