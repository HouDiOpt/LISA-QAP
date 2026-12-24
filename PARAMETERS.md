# Parameters and implementation details

The list threshold $\tau_k$ in Section 3.2 is exclusive. For a grid with $r$ rows, $c$ columns and $n=rc$ sites, the two sets of side sizes are

```math
K_d=\{jn/d:1\le j\le\lfloor d/2\rfloor\},\qquad d\in\{r,c\}.
```

LISA builds one list for each distinct $k$ in their union. A set with integer price $p$ belongs to the list if $p<\tau_k$. The search generates more expensive sets as needed. Thus the list size controls storage and search order. It does not restrict the feasible layouts.

## Choosing the threshold

For $n\le64$, use rank selection when $r+c-2>12$ and $`K_r\cap K_c`$ is nonempty. Otherwise use 16 parts and the following capacity per part.

```math
B=\min\left(500000,\max\left(256,\left\lfloor\frac{n^7}{3200000}\right\rfloor\right)\right).
```

Each part starts with limit 99,999,999. When it holds $2B$ records, replace the limit by the price at one-based position $B+1$ and discard all prices at or above that limit. Take the minimum final limit across parts as $\tau_k$ and trim every part to it. A part can finish with more than $B$ records.

For rank selection let $h=6$ and $M=302500\max(r,c)$. Define

```math
q_k=\min\left\{\binom nk,
\begin{cases}
M & k\in K_r\cap K_c,\\
100000\left\lceil\frac{Mn}{100000h(n-k)}\right\rceil & \text{otherwise}.
\end{cases}\right\}.
```

Set $\tau_k$ to one plus the $q_k$-th smallest price. Include all ties at that price. The pilot merges integer counts by price. If the common exclusive limit hides the rank, the certified boundary supplies the price. The final pack must have fewer than $q_k$ entries strictly below that price and at least $q_k$ entries in total.

| Setting | Value or rule | Code location |
|---|---|---|
| Size and mode selection | $2h=12$ lines, shared sizes as above | `lisa/lists.py` · `plan`, `rank_plan`, `grid` |
| Ordinary partition | First $\min(n,12)$ decisions modulo 16, with forced decisions filled in | `src/lisa_lists.cpp` · `main`, `dfs`, `lisa/lists.py` · `normalize` |
| Ranked partition | 24 logical parts at every core count. Pilot capacity $`\max_k q_k`$, final capacity 1,800,000 per part. Pilot waves use 65,536 nodes per lane. | `lisa/lists.py` · `ranked_limits`, `grid`, `src/lisa_pilot.cpp` · `budget`, `advance` |
| Rank checks | Check headers, counts, rank boundary, padding and pack contents. Compare known pack digests for wil50 and sko64. | `lisa/lists.py` · `select`, `pilot_limits`, `packed`, `src/lisa_check.cpp`, `reproduce/rank.json` |
| Capacity guards | At most 5,000,000 per capacity and 18,000,000,000 bytes estimated at 32 bytes per slot for twice the capacity across parts and sizes in a batch | `lisa/lists.py` · `MAX_BYTES`, `ranked_limits`, `grid` |
| Wide lists | One part, cap 5,000,000 per size. Use stored prices and limits for matching inputs, otherwise zero weights and initial limit 99,999,999. Check stored counts, thresholds and minima. | `lisa/lists.py` · `wide`, `reproduce/wide.json`, `src/lisa_wide.cpp` · `Catalogue::run` |

## List construction

Let $m$ be the number of undecided facilities. A sparse flow has maximum weighted degree at most 4. For other flows the next facility maximizes the sum of $(2A_{ij}-5)^2$ over remaining facilities. Sparse inputs keep their original order.

| Setting | Value or rule | Code location |
|---|---|---|
| Table depth | Cap by $n$. Use 10 for sparse inputs. Otherwise use 11 for $n\le16$, 32 through 49, 35 through 56 and 37 thereafter. | `src/lisa_lists.cpp`, `src/lisa_pilot.cpp`, `src/lisa_wide.cpp` · `init` |
| Large subproblems | Above the table cap use the spectral bound. Sparse inputs first try the sum of negative reduced terms. | List, pilot and wide builders · `spectral`, `low`, `dfs` |
| Eigenvalue bound | For $P=I-J/m$ and remaining flow $W$, bisect between $-1$ and $1000m$ for an upper bound on the largest eigenvalue of $PWP$. The extended builder raises the initial upper endpoint to the largest row sum if necessary. | List, pilot and wide builders · `init`, `certified` |
| Integer certificate | Start from $1024m^2(tI-PWP)$. Require positive pivots. Form Schur products in 128 bits, reject quotient magnitude above $10^{12}$ and subtract $m$ from each remaining diagonal after each step. | List, pilot and wide builders · `certified` |
| Wide tangent bound | For nonsparse $n\ge40$, maximum degree below 1000 and entries at most 10, use table depth 30 and try certified tangents for $m\ge14$. | `src/lisa_wide.cpp` · `Dual::init`, `Catalogue::dfs` |
| Diagonal proposal | Center at the ceiling of mean flow. $S=Q=2^{26}$, $\mu=3$, initial diagonal $(\mu+54)S$, 24 passes. Initial pivot above $Q/32$, update pivots in $[Q/256,8Q]$, magnitude guards $16Q$ and $200S$, minimum change $-4S$. | `src/lisa_wide.cpp` · `Dual::fit` |
| Tangent certificate | Scale by 4. Try diagonal increments 0 and powers of two from 1 to 4096. Use the integer Schur check at scale $S$. Skip invalid tangents. | `src/lisa_wide.cpp` · `Tangent::build` |
| Tangent iterations | Four iterations, scale 128, padded width 112, step denominator 512, three shift updates with denominator at least $\lfloor m/4\rfloor$. Clamp changes to ±65,536 and shifts to ±2,000,000. Extrapolate by $2/3$ after the first step. | `src/lisa_wide.cpp` · `Tangent::prune`, `Dual::iters` |

The AVX-512BW selection path in `smallest` starts at radius 256, doubles up to 16,384 and pads with 32,767. The narrow path checks degree and potential limits of 255 and 16,383. The wide builder includes price shifts in this check and uses a separate depth-30 rule when tangents are active. See `init` and `least` in the three builders.

## Search and certificates

| Setting | Value or rule | Code location |
|---|---|---|
| Dimensions | 64 sites and 14 lines, or 100 sites and 18 lines. Price sentinel $10^8$. See [input ranges](docs/README.md#input). | `src/reader.hpp`, `src/lisa_wide.cpp`, `lisa/core.py` · `detect` |
| Complementation | Use the smaller side. For $2k=n$ exclude one fixed facility and emit both the set and its complement. | `src/lisa_lists.cpp`, `src/lisa_pilot.cpp`, `src/lisa_wide.cpp` · `paired` |
| Reflection and transposition | Before the first choice on an axis, use one representative per mirror pair. At the root of a square, use one axis. Count each distinct reflected line and transposed copy in the lower bound. | `src/lisa_search.cpp`, `src/lisa_wide.cpp` · `go`, `fresh`, `transpose`, `mult` |
| List order | Minimize 64 times the cursor plus $k$. Zero masks advance the bound only. Their score is −1 below 64 sites, 64 times the cursor at 64 sites and 64 times the cursor minus 128 on wide grids. | Grid and wide search · `go` |
| Bound markers | For 64 sites and wide grids sample zero-based positions 4096, 8192, then double. For 49–63 sites add 42, 52, 60, 68, 76 and 84 to the minimum. For 40 sites multiply these offsets by 20. | Grid and wide search · `levels` |
| Generation | Choose the pool with fewest combinations. Enable extra bounds at 1024 combinations. Tests use no facility added yet, a fresh group with at least 128 suffix combinations, or at least 4 picks with 5 spare candidates. | Grid and wide search · `prepare`, `gen`, `go` |
| Wide generation | At least 3 groups and 1024 combinations, one pick per group, at most 10 candidates each. Scale by twice the number of groups minus two. | `src/lisa_wide.cpp` · `singles`, `one` |
| Shards | $8K$ for $K$ grid workers, 2048 for wide grids. For zero-based root numbers below 16, 128, 1024 and thereafter, use all, up to 8, 3 and 2 shards respectively. Use one for a single line or wide roots from 1024. | `lisa/lists.py` · `grid`, `wide`, both search files · `take` |
| Search limits | Check CPU time every 65,536 ticks against 14,400 s per process. Cap non-wide address space at 7,900,000,000 bytes or a smaller system limit. | Grid and wide search · `tick`, `lisa/__main__.py` · `search`, `solve` |
| Optimality | Grid costs are even. Search with half the cutoff rounded down. Reprice each witness of cost $C$ and restart at $C-2$. Require complete final exhaustion and recheck receipts. | `lisa/__main__.py` · `search`, `lisa/core.py` · `reprice` |
| Harper | Recover 3 to 10 bit coordinates. Assign consecutive facilities to antipodes. Check all line minima and $3C=dn(n^2/2+1)$ with zero branches. | `src/lisa_cube.cpp` · `coordinates`, `solve`, `lisa/__main__.py` · `cube` |
