[![CMake](https://github.com/TimoLassmann/kalign/actions/workflows/cmake.yml/badge.svg)](https://github.com/TimoLassmann/kalign/actions/workflows/cmake.yml)
[![Python](https://github.com/TimoLassmann/kalign/actions/workflows/python.yml/badge.svg)](https://github.com/TimoLassmann/kalign/actions/workflows/python.yml)
[![Build Python Wheels](https://github.com/TimoLassmann/kalign/actions/workflows/wheels.yml/badge.svg)](https://github.com/TimoLassmann/kalign/actions/workflows/wheels.yml)
![CodeQL](https://github.com/TimoLassmann/kalign/workflows/CodeQL/badge.svg)

# Kalign

Kalign is a fast multiple sequence alignment program for biological
sequences. It aligns protein, DNA, and RNA sequences using a progressive
alignment approach with multi-threading support.

## Installation

### From source

Prerequisites: C compiler (GCC or Clang), CMake 3.18+.

```bash
mkdir build && cd build
cmake ..
make
make test
make install
```

Kalign runs on Linux and macOS. It parallelises with a built-in thread pool (pthreads); with `-n 1` it runs serially.

On x86-64, one binary runs on every CPU. It is built for the original x86-64 instruction set and, when the CPU has AVX2, switches to the AVX2 kernels at run time. The alignments are the same with and without AVX2. `cmake -DENABLE_AVX2=OFF ..` leaves the AVX2 kernels out; it is not needed for old CPUs, and the former options `ENABLE_SSE` and `ENABLE_AVX` no longer exist. Packagers should build with the defaults and without `-mavx2`. On 64-bit Arm the NEON kernels are used. For testing, the environment variable `KALIGN_SIMD=scalar` selects the plain kernels on any CPU.

### Zig build (alternative)

Tested with zig 0.17.

```bash
zig build
```

### Python

```bash
pip install kalign-python
```

See [README-python.md](README-python.md) for the full Python documentation.

## Usage

```
kalign -i <input> -o <output>
```

Kalign 4 has two modes, each with a protein and a DNA/RNA setting; the
sequence type is detected from the input, or set with `--type protein`,
`--type dna` or `--type rna` (DNA and RNA use the same setting):

| Mode | Flag | Description |
|------|------|-------------|
| fast | `--mode fast` | Single run, fastest. This is the default (`--mode default` is an alias). |
| accurate | `--mode accurate` | 5-member ensemble with per-column confidence, slower. At most 5,000 sequences (`--mode recall` is an alias). |

The four settings were fitted on reference alignments inside grouped nested
cross-validation: fast by multi-objective search (NSGA-III); accurate by an
NSGA-III ensemble search followed by a small grid over guide-tree noise and
consensus support. Each shipped setting is the final fit on all training data,
then scored on held-out data that the fit did not use. The fit code, the
records and the settings are in [presets/](presets/).

### Examples

```bash
# Align sequences (default mode)
kalign -i sequences.fa -o aligned.fa

# Fast mode
kalign --mode fast -i sequences.fa -o aligned.fa

# Accurate mode (ensemble)
kalign --mode accurate -i sequences.fa -o aligned.fa

# Read from stdin
cat input.fa | kalign -i - -o aligned.fa

# Combine multiple input files
kalign seqsA.fa seqsB.fa -o combined.fa
```

### Options

The gap penalties change a single alignment and only work with `--mode fast`;
using one with `--mode accurate` is an error.

General:

```
--mode         Mode: fast (default), accurate; "default" = fast, "recall" = accurate.
--type         Sequence type: protein, dna, rna (overrides detection). [auto]
--format, -f   Output format: fasta (fa, afa), msf, clu (clustal, aln). [fasta]
-n             Number of threads (integer >= 1). [cores - 1, at most 16]
-q             Quiet: suppress messages.
--version      Print the version.
```

Fast mode only:

```
--gpo          Gap open penalty (overrides the fitted setting).
--gpe          Gap extension penalty (overrides the fitted setting).
--tgpe         Terminal gap extension penalty (overrides the fitted setting).
```

Confidence (used by `--mode accurate`; in fast mode they have no effect and
Kalign warns):

```
--confidence-threshold F  Mask columns below this confidence (0-1). [off]
--confidence-style   Masking style: lowercase or remove. [lowercase]
--confidence-output  Write per-column confidence to a file. [off]
```

Adding sequences to an existing alignment (cannot be combined with `--mode`,
the gap penalties or the other alignment options):

```
--add FILE       New sequences to add.
--existing FILE  Existing alignment the new sequences are added to.
```

The new sequences are aligned one after the other to the profile of the
alignment, with the settings of the fast mode. No residue is dropped: where a
new sequence has residues that fit no column, a new column is opened and the
other rows get a gap there. The existing rows are not re-aligned: residues that
shared a column still do.

### Input

FASTA, MSF and Clustal files are recognised by their content. Letters are
residues; white space is ignored; `-`, `.`, `_` and `~` are gaps. Digits, `*`
and other punctuation are removed with a warning that lists them. A sequence
without residues, a control character or a non-ASCII character in a sequence is
an error. The same rule holds for the command line, the C library and Python.

The command line uses (cores - 1) threads by default, at most 16. The Python
package and `kalign-py` default to 1 thread; ask for more with
`kalign.align(..., n_threads=8)`, `kalign.set_num_threads(8)` or `kalign-py -n 8`.

### Output formats

```bash
kalign -i input.fa -f msf -o output.msf
kalign -i input.fa -f clu -o output.clu
```

FASTA output keeps the whole header line. In MSF and Clustal files white space
ends a name, so only the first word is written; names that are then empty or
equal are changed (`seq5`, `name_2`), with a warning.

## C library

Link Kalign into your C/C++ project:

```cmake
find_package(kalign)
target_link_libraries(<target> kalign::kalign)
```

Or include directly:

```cmake
# the second argument (a build directory) is required if <path> is outside your project
add_subdirectory(<path>/kalign kalign EXCLUDE_FROM_ALL)
target_link_libraries(<target> kalign::kalign)
```

`kalign()` aligns an array of sequences with the fitted fast setting for the
detected (or given) type, as the command line and Python do. A negative
gap penalty keeps the fitted value.

```c
#include <kalign/kalign.h>

char *seq[] = {"ATCGATCGAT", "ATCGTCGAT", "ATCGATCGGAT"};
int len[] = {10, 9, 11};
char **aligned = NULL;
int aln_len = 0;
/* 1 thread, type detected, fitted gap penalties */
kalign(seq, len, 3, 1, KALIGN_TYPE_UNDEFINED, -1.0f, -1.0f, -1.0f, &aligned, &aln_len);
/* aligned[0..2] are aln_len characters each; free each, then aligned */
```

To run a mode on a sequence file, as the command line does:

```c
struct msa *msa = NULL;
kalign_read_input("in.fa", &msa, 1);
kalign_align_mode(msa, "accurate", KALIGN_TYPE_UNDEFINED, 4);
kalign_write_msa(msa, "out.fa", "fasta");
kalign_free_msa(msa);
```

## Benchmarks

The Kalign 4 settings and their benchmark against FAMSA 2, MAFFT, MUSCLE 5 and
Clustal Omega (protein and DNA/RNA reference alignments, simulations, alignment
size up to 50,000 sequences, and trees, positive selection and homology search
built on the alignments) are described in a preprint in preparation. The
benchmarks of earlier versions are in the ChangeLog.

## Citation

Lassmann, Timo. "Kalign 3: multiple sequence alignment of large data sets."
Bioinformatics (2019). [DOI](https://doi.org/10.1093/bioinformatics/btz795)

## License

Apache License, Version 2.0. See [COPYING](COPYING).
