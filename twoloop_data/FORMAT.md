# Data of the two-loop amplitudes, version 1

There are two kinds of files.

1. **What never changes with the point**: equations between integrals, numerators, the list of the charts.
2. **Nodes**: all master integrals at one point of phase space. One file for one node. A node is added by adding a file.

A *chart* is a family of integrals with an exchange of the external momenta, together with all graphs that it serves. A *system* is a set of differential equations; several charts can share it. A *way* is a system and the exchange at which it is used. Most charts take their integrals from one way, some from up to several dozen.

## Place
`$PP_TTH_DATA_DIR`, else `$XDG_DATA_HOME/pp_tth`, else `~/.local/share/pp_tth`.

```
index/PART.json                            what a part brought: path, bytes, SHA-256, also of the unpacked bytes
charts/PART.json.zst                       charts of the part; the reader joins all files of this folder
systems/SYSTEM.system.zst                  equations of the differential equations of a system
coefficients/CHANNEL/CHART.system.zst      equations of the coefficients of a chart
numerators/CHANNEL/CHART/NAME.bin.zst      one numerator
reductions/CHANNEL.json, CHANNEL/NAME.rec.gz   recorded eliminations for the coefficients
loops/NAME/index.json, tables.gz           graphs that are products of one-loop integrals or hold a self-energy: NAME is factors-gg,
                                           factors-gg-light (closed light loop), factors-qq, factors-qq-top (closed top loop)
nodes/NAME.node                            points of a release
nodes/grown/NAME.node                      points added on this machine; never touched by fetch, install or a new release
```
`CHANNEL` is `gg` or `qqbar`. Every `.zst` is one zstd frame, so that a chart is read without the others. `loops/` holds the files of the crate `factor_live`, unchanged. All numbers are little-endian.

Recorded eliminations follow from the equations. Those for the coefficients are in the data, because a record serves all exchanges of a family and is small; the list `reductions/CHANNEL.json` gives for each chart the file and the exchange from the chart to the recorded one (not that of its transport). The list also names charts of parts that may not be installed. Without them a program makes its own. Records of the differential equations are not in the data: a program makes one in some seconds when it first needs it.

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

## NAME.node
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

A node may lack ways. A new file is written beside its place and then renamed, so a reader never sees half a node.

## Parts of a release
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
| `node-N600`, `node-M1`, `node-D05` | both | further nodes at 600, 500 and 500 GeV. `T2`, `N600` and `M1` are each enough alone; `D05` lacks 23 of the 817 blocks |

Further graphs for a family that is already there come as charts with a name of their own, with their numerators and a copy of the equations; nothing in the older part changes. Two parts may hold the same file with the same content, for example a system that both channels use. The library knows name, size and SHA-256 of every part (`src/release.json`).

## Commands
`pp_tth data fetch [--channel gg|qqbar]`, `status`, `verify [--deep]`, `install FILE`; see `pp_tth data --help`. A download that was cut goes on where it stopped. A part is unpacked beside its place, every file is checked against the index, and only then the files are renamed into place; the index comes last. `make-node` writes a node from the files of a transport program.
