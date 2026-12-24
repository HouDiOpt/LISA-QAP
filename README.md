<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/lisa-logo-dark.png">
  <img src="docs/assets/lisa-logo-light.png" alt="LISA" width="320">
</picture>

# Quadratic Assignment Problems on Grids

[![Version 1.0.0](docs/assets/badge-version.svg)](lisa/__main__.py)
[![Documentation: User guide](docs/assets/badge-docs.svg)](docs/README.md)
[![Reproduction: Paper](docs/assets/badge-reproduction.svg)](reproduce/README.md)
[![Tests](https://github.com/HouDiOpt/LISA-QAP/actions/workflows/test.yml/badge.svg)](https://github.com/HouDiOpt/LISA-QAP/actions/workflows/test.yml)

[Features](#features) · [Install](#install) · [Documentation](docs/README.md) · [Reproduce](reproduce/README.md) · [Parameters](PARAMETERS.md) · [License](LICENSE) · [Citing](#citing)

LISA is an exact solver for quadratic assignment problems whose sites lie on a grid. For a flow matrix $A$ and a distance matrix $B$ it solves

```math
\min_{\pi\in\Pi_n}\ \sum_{i=1}^n\sum_{j=1}^n A_{ij}B_{\pi(i)\pi(j)},
```

where $\Pi_n$ is the set of permutations of $`\{1,\dots,n\}`$ and $\pi(i)$ is the site of facility $i$.

## Features

- **Reformulation over line sets.** For distances separable along the grid lines, LISA writes the problem over line sets, the sets of facilities on one side of each grid line, and searches these sets.
- **Certified results.** Each run returns an optimal permutation with a proof of optimality, or a certified lower bound.
- **Supported distances.** This version supports Manhattan distance on grids with up to 100 sites and Hamming distance on hypercubes with up to 1024 sites. Support for more separable distances is to be released.

## Install

LISA needs Python 3.10 or newer and GCC 11 or newer. It is tested on Linux, macOS and Windows (see the [installation guide](docs/INSTALL.md)).

```sh
git clone https://github.com/HouDiOpt/LISA-QAP.git
cd LISA-QAP
./build.sh && python3 tests/check.py
bin/lisa solve data/qaplib/nug30.dat --upper-bound 6125
```

The test prints `PASS`. The last command finds and proves the optimum 6124 of `nug30`. The QAPLIB instances of the paper are included in [data](data/README.md).

## Citing

Di Hou and Kim-Chuan Toh. *Solving Quadratic Assignment Problems on Grids via Reformulation over Line Sets*. Manuscript, 2026.
[Download BibTeX](CITATION.bib)

```bibtex
@misc{hou-toh-lisa,
  author = {Hou, Di and Toh, Kim-Chuan},
  title  = {Solving Quadratic Assignment Problems on Grids via
            Reformulation over Line Sets},
  year   = {2026},
  note   = {Manuscript}
}
```
