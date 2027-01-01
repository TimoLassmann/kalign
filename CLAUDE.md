# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

Kalign is a fast multiple sequence alignment (MSA) program for biological sequences (protein, DNA, RNA) written in C. CMake is the primary build system; Zig is an alternative for cross-compilation. Supported platforms are Linux and macOS (no Windows).

## Build Commands

### CMake Build (Primary)
```bash
mkdir build
cd build
cmake ..
make
make test
make install
```

Build types: `Release` (default), `Debug`, `ASAN` (`cmake -DCMAKE_BUILD_TYPE=ASAN ..`).

### Zig Build (Alternative)
```bash
zig build
```

## Testing

Run `tests/check-local.sh` before every push. It runs the steps of `tests/ci.sh` on this machine (lint, Release ctest, ASAN ctest, pytest with Python 3.14), on macOS compiles for x86_64, and in a podman container (`tests/Containerfile.check`) runs ASAN ctest with leak detection, Release ctest and pytest with Python 3.11. It says "Safe to push" only if every step ran and passed and nothing is left to commit (`git status` is clean); otherwise the exit status is not 0. A skipped step is "NOT VERIFIED" (also with `--quick`). Logs are in `build-ci/logs/`.

`tests/ci.sh lint | release | asan | python <version>` is the one definition of the checks; GitHub calls the same script. Change a check there, not in a workflow. It builds under `build-ci/` (`KALIGN_CI_BUILD`). `python` builds the source package and a wheel with the tools from `uv.lock`, checks the top-level paths of the source package, installs that wheel and runs all of `tests/python/`; a skipped test in `test_ecosystem_real.py` is an error.

The two slowest tests have the ctest label `slow`; the ASAN step leaves them out (`ctest -LE slow`). `ctest -j` is safe: a test that writes files has its own directory. macOS has no leak detection.

```bash
cd build
ctest            # all tests
ctest -R <name>  # one test
```

### Test targets (`tests/CMakeLists.txt`)
Executables registered with `add_test`:
- `kaligncpp` (test name `C++Lib`) - C++ API compatibility
- `kalign_ensemble_test` - accurate mode on BB11001 and BB40023 (consensus wider than 4096 columns)
- `kalign_simd_test` (also run with `KALIGN_SIMD=scalar`) - run-time vector switch and aligned allocator
- `edist_order_test` (also run with `KALIGN_SIMD=scalar`) - plain and AVX2 Euclidean distance are bitwise equal
- `kalign_api_test` - library API
- `poar_key_test` - POAR key handling
- `threadpool_test` - thread pool
- `dssim` (test `DSSIM_takes_a_min`) - simulated protein and DNA inputs, shuffled and aligned with different thread counts, must give the same alignment
- `output_test` (test `kalign_output_test`) - what Kalign writes: residues, names, formats and `--add`, through the library and the command line. Its input cases are in `tests/data/input_rules.tsv`, which `tests/python/test_output.py` reads too: add a case there and it is checked for files, arrays, the command line and Python.

`kalign_consumer` builds a small project against the installed library and the source tree (`tests/consumer/`); it is registered in Release builds only.

Executables built but not registered as tests: `kalign_io_test`, `kalign_lib_test`, `kalign_cmp_test`, `largebench`.

Fuzz targets (`tests/fuzz`, see its README): `fuzz_read`, `fuzz_align`, `fuzz_arr`, `fuzz_add`. The targets abort when a sequence loses a residue or a written file reads back differently (`fuzz_check.h`). Every build runs their regression corpus (`tests/fuzz/corpus/<target>/`) through a plain `main()` as `kalign_fuzz_corpus_<target>`; `-DKALIGN_FUZZ=ON` (clang with libFuzzer) builds the libFuzzer binaries (fuzzing is run by hand, not in CI). Add every input that once crashed Kalign to the corpus.

Command-line tests run `kalign-bin` on the Balibase files in `tests/data/` (`kalign_itest_*`) or run CMake scripts: `preset_golden.cmake` (fast, accurate and the `default` alias on protein and DNA inputs must match golden SHA-256 values), `seq_type_cli.cmake`, `bad_input_cli.cmake`, `foreign_chars_test.cmake`, `deep_tree_test.cmake`. `kalign_threads_capped` checks the thread cap. `simd_compare.cmake` runs the golden cases with `KALIGN_SIMD=scalar` (`kalign_preset_golden_scalar`) and compares vector and plain output on generated inputs of 1,300 and 2,000 sequences (`kalign_simd_vs_scalar_*`, input from `gen_many_seqs.cmake`) and on DNA inputs with tied guide-tree distances (`kalign_sl_ties_*`, `tests/data/sl_ties/`, outputs pinned by SHA-256).

Python tests are in `tests/python/` and are not part of `ctest` (`tests/ci.sh python <version>`, or see below).

## Code Architecture

### Directory Structure
- `lib/` - Core library
  - `src/` - Library source (alignment, I/O, utilities)
  - `include/kalign/` - Public API headers
- `src/` - Command-line program
- `python-kalign/` - Python package (pybind11 bindings)
- `presets/` - Fitting code and results for the mode presets
- `perf/` - DP kernel harness and generators
- `tests/` - Test suite and data

### Two modes
Kalign 4 has two modes, selected with `--mode` (CLI) or `mode=` (Python):
- `fast` (default; alias `default`): a single alignment run.
- `accurate` (alias `recall`): a 5-member ensemble combined by a consensus, with per-column confidence. At most 5,000 sequences.

There are four fitted settings: protein and DNA/RNA, each for fast and accurate. They are in `lib/src/mode_presets.h`, which is generated from `presets/` by `presets/release/emit_c_presets.py`. Do not edit it by hand.

Options that change one alignment (gap penalties, `--vsm-*`) apply to fast only; ensemble options (`--fill-in`, `--fill-anchor-frac`) apply to accurate only. The `--vsm-*` and `--fill-*` options are development options: in the help text, not in the READMEs. An option that would have no effect is an error. The library entry points are `kalign_align_full` (every run passed explicitly) and `kalign_align_mode` (runs a named mode like the command line).

### Alignment Engine (`lib/src/aln_*.c`)
- `aln_seqseq.c`, `aln_seqprofile.c`, `aln_profileprofile.c` - scalar DP for sequence-sequence, sequence-profile and profile-profile
- `aln_wave.c` - wavefront SIMD DP (NEON or AVX2, via `wave_simd.h`), bit-identical to the scalar kernels. Generated by `perf/dp/tools/gen_aln_wave.py` from the kernels in `perf/dp/kernels/`; edit those and regenerate, not the C file.
- `aln_controller.c`, `aln_run.c` - alignment orchestration
- `aln_gapmodel.c` - gap model; `aln_vsm.c` - variable scoring matrix
- `bpm.c` - bit-parallel matching (Myers' algorithm)

### Ensemble and Consensus
- `ensemble.c` - runs the ensemble members
- `consensus_msa.c`, `consensus_fill.c`, `poar.c` - consensus alignment and confidence

### I/O (`lib/src/msa_*.c`)
- `msa_io.c` - reading and writing FASTA, MSF, Clustal, also for the Python package (no second parser there)
- `msa_alloc.c` - memory management for sequence data
- `msa_op.c` - sequence operations; `msa_add_char` is the one rule for sequence characters (all readers and in-memory input)

### Guide Tree and Distances
- `sequence_distance.c`, `euclidean_dist.c`, `guide_dist.c` - distances
- `bisectingKmeans.c`, `sl_tree.c` - guide tree construction

### Utilities
- `tldevel.c`, `tlmisc.c` - development utilities
- `alphabet.c` - sequence alphabets (protein, DNA, RNA)
- `task.c` and `threadpool/` - threading: a work-stealing pthread pool. `-n 1` runs serially; the library caps the thread count at the number of cores.

### Performance Notes
- One binary runs on every x86-64 CPU. All code is compiled for the original x86-64 instruction set (no `-mavx2`, `-mpopcnt`, `-msse4`; never add such flags). The AVX2 kernels are separate functions marked `KALIGN_TARGET_AVX2`, inside `#if KALIGN_AVX2`, and are called only when `kalign_simd_on()` is true (CPU has AVX2, checked once; on Arm the NEON kernels use the same switch). The plain C kernels are always compiled and give byte-identical results. `lib/src/kalign_simd.h` is the one place for this; aligned memory comes only from `kalign_aligned_malloc` / `kalign_aligned_free`.
- `KALIGN_SIMD=scalar` in the environment selects the plain kernels (testing). `-DENABLE_AVX2=OFF` leaves the AVX2 kernels out (`-DKALIGN_NO_AVX2`). Use AVX2 only, no FMA, so rounding is identical in both paths; on x86-64 the library is compiled with `-ffp-contract=off` so that a build with `-march=x86-64-v3` or `-march=native` cannot fuse either. The ASAN build type defines `KALIGN_DEBUG_ALIGNED`: aligned blocks get a header, so freeing one with `free`/`MFREE` (or the reverse) is reported.
- CI runs the x86-64 binary under `qemu-x86_64 -cpu Nehalem`, `-cpu qemu64` (no AVX2), `-cpu Haswell` and `-cpu max` (`.github/workflows/ci.yml`).
- Thread defaults: the command line uses (cores - 1), at most 16; the Python package defaults to 1 thread.
- Alignments must stay byte-identical unless a change is meant to alter results. Check this after touching DP, tree or consensus code.

## Python Module

The Python package is configured at the repository root (`pyproject.toml`, scikit-build-core and pybind11). It requires Python 3.11 or later; CI tests 3.11 to 3.14.

### Commands
```bash
uv pip install -e .                       # development install
uv run python -m build                    # build sdist and wheel
uv run pytest tests/python/ -v            # tests
uv run python -m cibuildwheel --output-dir wheelhouse
uv run python -c "import kalign; print(kalign.__version__); print(kalign.align(['ATCG','ATCGG']))"
```

Re-run the install after changing C or C++ code. To debug the extension with CMake, configure with `-DBUILD_PYTHON_MODULE=ON`.

### Package Structure
- `python-kalign/__init__.py` - high-level API (`align`, `align_from_file`, ...)
- `python-kalign/_core.cpp` - pybind11 bindings
- `python-kalign/cli.py` - `kalign-py` command
- `README-python.md` - Python documentation
- `tests/python/` - test suite

The low-level `_core` functions with per-run arrays are a development interface used to fit the settings. They are not part of the supported API.

### GitHub Actions
- `.github/workflows/ci.yml` runs on every pull request, every push to `main`, by hand, and from `wheels.yml`. It has no path filters. Jobs: Linux Release, Linux ASAN, macOS Release, x86-64 CPU models (qemu; the only job whose commands are in the workflow, not in `tests/ci.sh`), Python 3.11 Linux, Python 3.14 Linux, Python 3.14 macOS, Lint, and `CI passed`. `CI passed` fails unless every other job succeeded; it is the one check to require on `main`, so keep its name and add new jobs to its `needs`.
- `.github/workflows/wheels.yml` runs for `v*` tags, by hand and weekly, not for pull requests or `main`. It runs `ci.yml`, builds wheels for Linux (x86_64) and macOS (x86_64 and arm64) with cibuildwheel, tests Python 3.11-3.14, and publishes to PyPI on tags (TestPyPI by hand). Both uploads need `ci.yml` to pass.
- `.github/workflows/codeql-analysis.yml` scans the C code.
- zig is not built or tested in CI.
