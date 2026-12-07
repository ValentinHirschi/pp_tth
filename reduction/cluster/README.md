# Fixed-prime replay of the D0409 gluon sector

At the archived 500 GeV point, direct momentum differentiation of the eight physical propagators and three auxiliary scalar products gives a matrix with 624 rows, 2,113 integral columns and 6,502 nonzero coefficients. At $D=37/10$ over $\mathbb F_{1000000007}$ its rank is 623. Five nonzero targets from one physical colour and helicity reduce to 54, 54, 55, 219 and 219 terms, respectively, in the chosen column order. These are lower-sector integrals. Reaching numerical amplitude values requires reducing and evaluating them. [Physical numerator targets](../../benchmarks/two-loop-D0409-scalar-requests.json) · [Signed derivative rows](../fixtures/two-loop-gg-d0409-direct-rows.json)

The worker independently eliminates the matrix and checks the pivots, all five target maps and eleven redundant row combinations. A local run took 0.020 s for elimination and 0.034 s including input and validation, with peak RSS of 18.1 MiB. The JSON output includes the actual fixture digest, process CPU time and any Slurm allocation identifiers.

Two one-CPU UBELIX jobs ran on the gratis account at the same physical point. The native RustRed input includes 49 additional equations at fixed columns, which raise the rank to 672. The worker checked all five extended reduction maps, the original eleven identities and ten additional identities. Both jobs completed with exit code zero. The times below cover file input, elimination and validation on the worker. Family construction and row generation ran separately. [Slurm results, input hashes and coefficient hashes](../fixtures/two-loop-gg-d0409-ubelix.json) · [Native row generation and timings](../D0409.md)

| Input | Rows checked in the solve | Rank | Worker wall time | Worker peak RSS |
|---|---:|---:|---:|---:|
| Direct signed derivatives | 624 | 623 | 51.8 ms | 18.2 MiB |
| RustRed with the fixed-column extension | 673 | 672 | 47.8 ms | 18.0 MiB |

```sh
python3 -B reduction/cluster/replay_rows.py reduction/fixtures/two-loop-gg-d0409-direct-rows.json
python3 -B reduction/cluster/replay_rows.py reduction/fixtures/two-loop-gg-d0409-ibp-rows.json
```

For a UBELIX run, place the input file, `replay_rows.py` and `d0409.sbatch` together in the project’s mirrored run directory. From that directory on the login node, submit the input filename. The pilot requests one CPU, 2 GiB and ten minutes on the gratis account. Slurm writes its log and the JSON result to the same run directory. [UBELIX account and QoS guide](https://hpc-unibe-ch.github.io/runjobs/partitions/)

```sh
sbatch --parsable d0409.sbatch two-loop-gg-d0409-direct-rows.json
```
