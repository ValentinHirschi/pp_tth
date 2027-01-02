# twoloop_grid: the grid of stored kinematic points

The two-loop integrals of `p p -> t tbar H` are carried to a new point by their differential
equations. They start at a **node**: a kinematic point at which the master integrals of all
charts are stored. This package chooses the node, decides which results of a run become nodes,
and packs and installs archives of nodes. It holds no integrals and runs no transport.

## A node
One file `NAME.node` (`PPTTHND1`): a head in JSON and one compressed block for each system,
placement and set of eps, each with its digest. A complete node has 817 blocks and 56 MB
(168 bits for a number). A node may lack systems; the next node that has them is taken then.

**One node stands at up to four points.** The charts need most systems at the event and at its
images under the exchange of the beams and of top and antitop, and all of these are stored.
`Grid::starts` tries every image.

## Which node is near
The transport needs `(digits + reserve) / rate + check` samples. The rate, in digits for each
sample, follows from the thresholds of the system alone. They are linear in the invariants, so
they are the walls of a polytope, and `Walls::rate` repeats the rule by which the transport plans
its first round. The forecast is a lower bound: poles of the equations near the line ask for
further rounds, 1.42 times the samples on average in 88 runs at 20 digits with 16 guard digits
(exact in 22, up to three times and more in single ones). It orders the nodes; for the time of a
run take the factor. `Walls::length` is the length of the way in Hilbert's metric of that
polytope; for moderate lengths `rate ~ log10(4 pi / length)`.
The plain distance of the invariants is a poor guide: 4.6 units towards higher energy can cost
less than 1.5 units at fixed energy.

`twoloop_live` uses this for the start `nearest` (`twoloop_live::grid`).

## Growth
`GrowthRule` keeps a result if its way needed at least 4 samples more than the shortest possible
one, if it is at most 3 transports away from a base node of the release, and if the worst integral
keeps 16 stated digits. `archive::add` writes a node beside its place, tests it, and then gives it
its name; a node is never replaced. `twoloop_live::Library::keep` makes nodes from a run.

## Command line
```sh
pp_tth-grid status nodes nodes/grown          # what is there, and what was left out and why
pp_tth-grid verify nodes/T2.node              # every digest
pp_tth-grid pack my-grid.tar "a scan" nodes/grown/*.node
pp_tth-grid install my-grid.tar nodes/grown
```
An archive is not trusted: names, sizes and all digests are tested before the first file gets its
place, and if one is wrong nothing is installed.
