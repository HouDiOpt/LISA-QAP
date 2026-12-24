# Install LISA

LISA needs Python 3.10 or newer and GCC 11 or newer with OpenMP. Python uses the standard library only. No numerical library or external solver is needed.

| System | Compiler | Checked on |
|---|---|---|
| Linux x86-64 | GCC 11 or newer | Paper machine with GCC 11.4, GitHub Actions Ubuntu 26.04 with GCC 15.2 |
| macOS, Apple silicon or Intel | GCC from Homebrew | GitHub Actions macOS 26 (Apple silicon) and macOS 15 (Intel) with GCC 15.3 |
| Windows x64 | MinGW-w64 GCC | GitHub Actions Windows Server 2025 with GCC 15.2 |

The paper timings were measured on Linux x86-64 (Intel Xeon w7-2595X, GCC 11.4). On Linux, each worker is pinned to one core with `taskset`. Other systems leave the placement to the operating system. Builds for processors without AVX2 use portable code paths and run slower.

## Linux

```sh
git clone https://github.com/HouDiOpt/LISA-QAP.git
cd LISA-QAP
./build.sh
python3 tests/check.py
```

## macOS

Apple's `g++` is Clang, which lacks OpenMP. Install GCC with [Homebrew](https://brew.sh) and pass the compiler it installs, for example `g++-15`.

```sh
brew install gcc
git clone https://github.com/HouDiOpt/LISA-QAP.git
cd LISA-QAP
CXX=g++-15 ./build.sh
python3 tests/check.py
```

## Windows

Install [Git for Windows](https://git-scm.com/download/win), [Python](https://www.python.org/downloads/windows/) and a MinGW-w64 GCC, for example from [WinLibs](https://winlibs.com) or [MSYS2](https://www.msys2.org). Put the GCC `bin` folder on `PATH`. In Git Bash, run

```sh
git clone https://github.com/HouDiOpt/LISA-QAP.git
cd LISA-QAP
./build.sh
python tests/check.py
```

Run the solver as `python lisa` in place of `bin/lisa`.

## Build settings

| Setting | Default | Use |
|---|---|---|
| `CXX` | `g++` | Compiler, for example `CXX=g++-12 ./build.sh` |
| `ARCH` | `native` on x86-64, none elsewhere | Value of `-march`, for example `ARCH=x86-64 ./build.sh` for a portable build |

`build.sh` writes the executables and their checksums to `bin/`. The driver refuses an executable whose checksum changed, so rebuild after editing the sources. Keep the `lisa`, `bin` and `reproduce` folders together.

## Tests

`python3 tests/check.py` solves Harper hypercubes, three small grids checked by enumeration and seven bundled QAPLIB instances (`nug12`, `nug15`, `nug20`, `nug30`, `tho30`, `scr12`, `scr20`). Add `--cores 4` to use four workers.

Larger instances need several GB of memory and temporary disk space per worker. Use `--out` on a file system with room for the lists.
