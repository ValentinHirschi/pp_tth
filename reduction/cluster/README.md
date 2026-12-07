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

## Uncut reductions for the edge-12 six-line daughter

At the same 500 GeV event a third, one-CPU gratis worker checked 90 six-line targets in T1 sector 215 at $\epsilon=7/23$ modulo 1,000,000,021. It reconstructed 912 ordinary momentum IBPs and two definitions of canonical integrals. The 914 equations have rank 914. Each of the two signed physical components uses 880 raw identities and has nonzero coefficients on 1,730 proper-sector integrals. The worker spent 0.400 s reading the inputs, reconstructing the derivatives, eliminating and checking; Slurm recorded two elapsed seconds including full coefficient output. [Job and coefficient digests](../fixtures/two-loop-gg-d0409-e12-215-ubelix.json)

The independent Rust derivative implementation reproduced all 180 individual canonical coefficients, all 3,460 physical lower-sector coefficients and all 1,760 physical row multipliers at this third field point. The local and UBELIX Python workers produced identical uncompressed signed data (2,449,006 bytes). The coefficients multiply integrals whose physical Laurent expansions are needed for the graph.

```sh
python3 -B reduction/cluster/replay_d0409_sector215.py \
    reduction/fixtures/two-loop-gg-d0409-source.json \
    reduction/fixtures/two-loop-gg-d0409-e12-daughters-weighted.json.gz \
    reduction/fixtures/two-loop-gg-d0409-e12-215-plan.json \
    --prime 1000000021 --epsilon 7/23 --coefficients sector215-signed.json.gz
```

For Slurm, put the three inputs, the Python worker and `d0409_sector215.sbatch` together in the mirrored run directory. Generate `inputs_sha256` for those five files with `sha256sum`, then submit `sbatch --parsable d0409_sector215.sbatch 1000000021 7/23` from that directory.
