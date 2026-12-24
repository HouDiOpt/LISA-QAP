# Reproduce the numerical experiments

## Rebuild the paper tables

Run the commands from the repository root after [building LISA](../docs/INSTALL.md). The first three commands run independent groups. The last reads the two grid groups. Add `--additional` to a group command to run the additional instances listed below instead of the paper rows; their results go to `results/table1-additional` and `results/hypercube-additional`.

| Paper item | Command | Output |
|---|---|---|
| Table 1, 10 grids | `reproduce/run_table1.sh` | `results/table1/NAME/result.json` |
| Table 2, 10 grids | `reproduce/run_table2.sh` | `results/table2/NAME/result.json` |
| Table 2, Harper hypercubes, six sizes | `reproduce/run_hypercube.sh` | `results/hypercube/NAME/NAME.dat` and `result.json` |
| Tables 1 and 2, LaTeX | `python3 -B reproduce/make_tables.py` | `results/table1.tex`, `results/table2.tex` |

Use `--out DIRECTORY` consistently on all commands to change the output root. The runners require fresh instance directories. The renderer reads each saved result and writes standard LaTeX table environments for use with `\input`. It reports the actual cutoff $P$, lower bound, status and wall times. A dash means no proof. Published comparison columns and pilot times are unavailable in the driver JSON.

## Inputs

The QAPLIB instances of both tables are included in [data/qaplib](../data/README.md), and all commands read them from there by default. To use another copy, pass `--qapdata DIRECTORY` or set `QAPDATA`. Keep the original bytes, including line endings.

[tables.json](tables.json) lists the required file stems, thresholds and reference results. [wide.json](wide.json) selects fitted integer prices and list limits by input digest. A changed file can select the zero-weight fallback. [rank.json](rank.json) records pack checksums for the two ranked cases.

The Harper runner generates its inputs locally.

## Rerun one instance

```sh
python3 -B reproduce/run.py nug30 results/single/nug30 --cores 24
python3 -B reproduce/run.py sko81 results/single/sko81 --cores 24
python3 -B reproduce/run.py harper64 results/single/cube
```

The group scripts use 24 cores for grids and one for Harper. Select physical cores with `taskset` or pass `--cores K` for a smaller allocation. The single-instance driver defaults to one core. It compares status, lower bound and, for optimal rows, the objective with the reference. A group retains differing results, continues to the next row and exits nonzero on a mismatch. An error without a result stops the group.

## Run index and timing

Table 1 calls `solve` with $U=C+1$, where $C$ is the best known value. LISA first finds a permutation of cost $C$ and then proves that no permutation costs less, so each row ends with status `optimal` and objective $C$. The default wall limits in [run.py](run.py) are 1800 s for `solve` and 86400 s for `bound`. Pass `--time-limit` for runs on fewer cores.

Table 2 regenerates the lists and tests the final cutoff over 2048 shards. The original experiment used a pilot of up to 600 s before a 3600 s search budget. Replay skips price fitting and cutoff selection. Its wall limit includes list construction.

Reference wall times below are in seconds. For example, `sko42` (paper: 9.172 s on Intel Xeon w7-2595X, 24 cores). Table 1 gives the total wall time of one run with $U=C+1$, list construction included. Table 2 shows the final search and the budgeted run separately. A replay measures one run on the current machine.

| Table 1 | Wall (s) |
|---|---:|
| nug27 | 0.339 |
| nug28 | 0.582 |
| nug30 | 0.756 |
| tho30 | 0.605 |
| sko42 | 9.172 |
| tho40 | 7.689 |
| wil50 | 178.591 |
| sko49 | 27.916 |
| sko56 | 872.373 |
| sko64 | 1261.485 |

| Table 2 | Final search (s) | Budget wall (s) |
|---|---:|---:|
| sko72 | 1964.6 | 2629.1 |
| sko81 | 1981.9 | 2614.2 |
| sko90 | 2017.5 | 2820.5 |
| sko100a | 2190.8 | 2903.9 |
| sko100b | 2157.0 | 2158.2 |
| sko100c | 2105.5 | 2107.1 |
| sko100d | 1845.5 | 2470.3 |
| sko100e | 2915.4 | 3550.6 |
| sko100f | 2361.6 | 2363.1 |
| wil100 | 1850.9 | 2541.5 |

Harper uses one core on the same machine. Times include the driver.

| Instance | Wall (s) |
|---|---:|
| harper32 | 0.052 |
| harper64 | 0.059 |
| harper128 | 0.071 |
| harper256 | 0.143 |
| harper512 | 0.405 |
| harper1024 | 1.569 |

## Additional instances

The repository also replays ten smaller grids and the smallest Harper hypercube. They are not in the paper tables. The grids use 24 cores as in Table 1 and `harper16` uses one core.

| Instance | Wall (s) |
|---|---:|
| nug12 | 0.220 |
| nug15 | 0.228 |
| nug16b | 0.228 |
| nug20 | 0.269 |
| nug21 | 0.348 |
| nug22 | 0.214 |
| nug24 | 0.297 |
| nug25 | 0.298 |
| scr12 | 0.191 |
| scr20 | 0.257 |
| harper16 | 0.050 |
