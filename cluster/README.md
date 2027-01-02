# Many pieces of work on a cluster

For the two-loop calculation: transports that fill stored points, charts, whole calls of
`twoloop-live`, flows from an own start. Every piece is one program on one or a few cores
that ends with one file. Python 3.9 or later without further packages; the batch system in
the job scripts is Slurm.

| file | what it does |
|---|---|
| `pack.py` | makes the package: programs with their loader and libraries, all files they read, digests, work lists |
| `worker.py` | takes pieces of a list until nothing is left or the time is over |
| `events.py`, `calls.py` | random physical events; a list of whole calls from a table of events |
| `collect.py` | checks the digests, says what is missing and what it cost, makes the table of values of whole calls, builds a node, compares two calculations of a block, asks the library what the node lacks |
| `submit.py`, `jobs/` | fills in and submits a job script; counts the costs of the paid queue |
| `common.py` | layout of the package, work list, claims |

## The work list
`lists/NAME/list.jsonl` has one piece a line: `id`, `kind`, `system`, `placement`, `start`,
`event`, `eps`, `digits`; for the worker `program`, `cpu_s` (forecast), `mb`, `cores`, `rank`,
`needs` (pieces that must be finished first; their results are found as `from/ID.json`),
`reads` and the digest of its settings. Lines may be added while workers run.

## Workers
```
python3 -I -B code/worker.py . NAME --cores 192 --memory 700000 --hours 24
```
The free piece with the lowest `rank`, and among these the dearest, goes first, one core each
unless the piece says more, as many at once as the memory allows. A piece that needs more
memory than it said may end the youngest one, which comes again with more room.

- **Killed at any moment.** A result is written on the local disk, copied to a temporary folder
  on the shared one, brought to the disk, read back, and then the folder is renamed. So a piece
  is finished completely or not at all, and only the running pieces are lost.
- **Claims** are folders `claims/ID~0`, `~1`, ..: making a folder is atomic on a network disk,
  locks often are not. A claim is free again when its worker gave it back, wrote that it ended,
  was started again under the same job number, or showed no sign of life for 15 minutes on the
  clock of the reader. If two workers should ever do the same piece, the first rename counts.
- **Long pieces** use programs that keep their state (`keeps` in `programs.json`): a folder on
  the shared disk, in which they find what an earlier start left. Every start has a copy of its
  own, so a worker that was only taken for dead does not write into the files of the next one.
  Such a piece is started also if the job ends before it: what it did is not lost.
- **The end of the job**: no piece is started whose forecast does not fit, SIGUSR1 stops new
  ones, SIGTERM gives all back at once.
- **Copies on the local disk**: programs, libraries and folders with many small files (`folders`),
  compared with their digests. What a program prepares for itself (`shares`) serves all pieces of a worker.
- A piece that failed three times is left out and named; its last lines are in `claims/ID~N/failed`.

The worker asks the processor for AVX-512 IFMA, else for AVX2 with FMA, and takes the program
built for it. Both builds give the same bits.
A program that starts others names them in `uses` and learns the build from the word `{kernels}`.

`--licences N` is the largest number of pieces with a licence at the same time in a list, over all its
workers. A refused licence is no failure: the piece is free again, the worker goes on with as many as
were possible, and if none was, it tries again after 30 seconds, then ever more rarely, for at most
`--licence-wait` seconds.

Programs that need a licence are started by a wrapper that lies outside of the package, at the
path `licence_wrapper` in `programs.json`. Nothing of the licence is in the package or in a log.
Where the wrapper is missing, the pieces that need it wait and all others run.

## Jobs
Copy `private.example.json` to a private place and fill it in. Then
```
python3 -I -B code/submit.py --private FILE --way free . NAME --cores 16 --memory-gb 60 --hours 12 --jobs 4
```
writes the script; `--really` submits it. Ways: `free`, `killable` (the batch system puts a killed
job back), `paid`, `reserved` (one worker that stays on the node). A paid job is refused when all
paid jobs so far and this one would cost more than the limit in the private file, and does not
start if it is not in the book of costs. `--settle ID=CORE_HOURS` enters what was really billed.

## Whole calls
```
python3 -B code/events.py 100 --seed 1 --energies 500 1000 > events.tsv
python3 -B code/calls.py . NAME events.tsv
python3 -I -B code/collect.py . NAME --values values.tsv
```
`events.tsv` has a name and the five invariants as fractions on every line; any other list does as well.
The table has for every event and channel the value, its error, the parts by light flavours, the test of
the poles, the words about the paths and what is not met (see `FORMAT-ANSWER.md`). An answer with exit
status 4 is kept: read `not_met` before its number. Finished transports and charts are the state of a call.

## Collecting
```
python3 -I -B code/collect.py . NAME --table table.tsv
python3 -I -B code/collect.py . NAME --also OTHER --node F3 --out nodes --data DATA
```
A block that both a transport and an own flow have given is compared and taken from the own flow. The
library is asked which blocks it wants at all; if it accepts the event, also what it would still carry.
