# LISA user guide

[Overview](../README.md) · [Installation](INSTALL.md) · [Paper reproduction](../reproduce/README.md) · [Parameters](../PARAMETERS.md)

## Command line

```text
bin/lisa solve INSTANCE.dat --upper-bound U [--cores K] [--time-limit S] [--out DIR]
bin/lisa bound INSTANCE.dat --cutoff P --cores K --time-limit S [--out DIR]
```

On Windows, write `python lisa` in place of `bin/lisa`.

| Argument | Meaning | Default |
|---|---|---|
| `INSTANCE.dat` | QAPLIB input file | Required |
| `--upper-bound U` | Search for cost strictly below integer $U$. With $U$ = best known value + 1, LISA finds an optimal permutation and proves it optimal. | Required for `solve` |
| `--cutoff P` | Search through integer $P$, inclusive | Required for `bound` |
| `--cores K` | Positive integer up to the size of the current CPU affinity set | 1 for `solve`, required for `bound` |
| `--time-limit S` | Positive finite wall seconds including list preparation | No wall limit for `solve`, required for `bound` |
| `--out DIR` | Write `DIR/result.json`. An existing result is refused. | JSON on standard output |
| `-h`, `--help` | Show help for the program or subcommand and exit | Off |

LISA uses the first $K$ CPUs it may run on. On Linux, restrict them with `taskset`. Each grid search process has a separate 14,400 CPU-second limit. Temporary files go under `DIR` or in the system temporary directory.

The initial cutoff is $U-1$ or $P$. It must be at least $-2^{31}$ and below $10^8$ (below $2^{63}-1$ for cubes with more than 128 sites). Both commands continue to optimality if they find a qualifying layout.

## Input

LISA reads the QAPLIB format: $n$, then two $n\times n$ matrices in row order, as in the [example](../examples/grid8.dat). Separate integers by whitespace. Omit labels and comments. Either matrix may give distances. For grids, LISA checks the first matrix first and prefers the smallest matching row count. The other matrix gives symmetric nonnegative flows with zero diagonal.

| Route | Sites and distances | Entries |
|---|---|---|
| `grid` | $n=rc\le64$, $3\le r+c\le16$, sides up to 10, unit Manhattan | Integers 0 to 1000 |
| `grid` extended build, selected automatically | Same size and sum limits, sides up to 11 | Flows up to 3345 |
| `wide` | $65\le rc\le100$, sides up to 10, unit Manhattan | Integers 0 to 1000 |
| `cube` | $n=2^d$, $3\le d\le10$, Hamming distances in any site order | Harper flows $A_{ij}=\lvert i-j\rvert$ in facility order, up to 1023 |

For zero-based site $u$, the grid coordinates are $(\lfloor u/c\rfloor,u\bmod c)$. Distances must match exactly. At $n=8$ the Harper flow also matches a supported path grid, so automatic detection can choose `grid`. The [generator](../reproduce/harper.py) starts at 16.

## Reading the result

For the known cost 578 of `nug12`, these commands ask for a witness and a lower bound respectively.

```sh
bin/lisa solve data/qaplib/nug12.dat --upper-bound 579
bin/lisa bound data/qaplib/nug12.dat --cutoff 576 --cores 1 --time-limit 60
```

| `status` | Interpretation |
|---|---|
| `optimal` | The returned layout attains the certified lower bound. |
| `infeasible_below_ub` | No layout costs less than $U$. Supply a layout of cost $U$ separately to establish attainment. |
| `lower_bound` | All costs through $P$ were excluded. Grid costs are even, so the bound is $2(\lfloor P/2\rfloor+1)$. A cube can give a stronger bound. |
| `time_limit` | The run ended without a proof. The objective, permutation and lower bound are null. |

| JSON field | Meaning |
|---|---|
| `instance` | File name without `.dat` |
| `status` | One of the four outcomes above |
| `objective` | Cost of the returned layout, null without a layout |
| `lower_bound` | Certified lower bound, null after a time limit |
| `permutation` | Site of facility $1,2,\dots,n$, numbered from 1 row by row. It always refers to the facilities, whichever matrix holds the distances. Null without a layout. |
| `n`, `shape`, `route` | Number of sites, row and column counts (or $d$ twos for a cube), and the engine from the input table |
| `upper_bound`, `cutoff` | Strict bound $U$ (null for `bound`) and the first inclusive cutoff |
| `cores`, `version` | CPU count and driver version |
| `lists_time`, `search_time`, `total_time` | Wall seconds for list construction, search with its checks, and the whole run. Cubes have zero list time. |

The summary line on standard error gives the instance, status, objective and lower bound when present, and the total time. Exit code 0 covers help and all four result statuses, including timeout. Code 2 indicates a command-line error. Code 1 indicates an input, file, worker or verification error. See [the driver](../lisa/__main__.py) and [input checks](../lisa/core.py).
