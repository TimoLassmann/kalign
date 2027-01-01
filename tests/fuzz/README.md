# Fuzz targets

Malformed input must give an error message, never a crash. These targets feed
arbitrary bytes to the code that reads and aligns input. They also abort when a
sequence loses a residue or a written alignment reads back differently
(`fuzz_check.h`).

| Target | What it runs |
|---|---|
| `fuzz_read` | `kalign_read_input` (FASTA, MSF, Clustal, format detection), twice into one msa, and `kalign_read_sequences` |
| `fuzz_align` | read a file and align it with `kalign_align_mode`, then write FASTA, MSF and Clustal. First byte: bit 0 picks fast or accurate, bits 1-2 the sequence type (auto, protein, DNA, RNA) |
| `fuzz_arr` | the in-memory path of the Python package: `kalign_arr_to_msa`, `kalign_align_mode`, `kalign_msa_to_arr`. First byte as above; the rest is split into sequences at newlines |
| `fuzz_add` | `--existing` / `--add`: the input is split at the first 0x01 byte (or in the middle) into an existing alignment and the sequences to add |

`fuzz_align`, `fuzz_arr` and `fuzz_add` skip inputs with more than 24
sequences or sequences longer than 300 residues (`fuzz_common.h`), so one case
stays fast.

## Regression corpus

`corpus/<target>/` holds inputs that once crashed Kalign, the reproducers from
the December 2026 input review and small seeds. Every build runs them through
the targets with a plain `main()` (`fuzz_replay_main.c`) as the ctest tests
`kalign_fuzz_corpus_<target>`; in the ASAN build type a memory error fails
them. When the fuzzer finds a crash, fix it and add the input to the corpus.

## Running the fuzzer

Needs clang with libFuzzer: on Linux the distribution's `clang` (and
`libclang-rt-<version>-dev`), on macOS the Homebrew `llvm` (Apple's clang has
no libFuzzer).

```bash
mkdir build-fuzz && cd build-fuzz
cmake -DKALIGN_FUZZ=ON -DCMAKE_BUILD_TYPE=Debug \
      -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ ..   # macOS: /opt/homebrew/opt/llvm/bin/clang
make fuzz_read fuzz_align fuzz_arr fuzz_add

mkdir -p work && cp ../tests/fuzz/corpus/read/* work/
./tests/fuzz/fuzz_read work -max_total_time=600 -max_len=4096 -rss_limit_mb=2048 -close_fd_mask=3
```

`-close_fd_mask=3` hides Kalign's warnings (and the sanitizer report); replay a
crashing input with the target (no options) to see the report. Add
`-fork=N -ignore_crashes=1` to keep going after a crash. Fuzzing is run by
hand; neither the default build nor CI runs it (they only replay the corpus).
