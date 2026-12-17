"""
Kalign - Fast multiple sequence alignment

This package provides Python bindings for the Kalign multiple sequence alignment program.
Kalign is a fast and accurate multiple sequence alignment tool for biological sequences.
"""

import numbers
import os
import threading
import warnings
from importlib import import_module
from typing import Any, List, Literal, Optional, Union


class AlignedSequences:
    """Result of aligning sequences from a file, preserving sequence names.

    Supports unpacking as ``names, sequences = result`` for backward
    compatibility, while also exposing optional confidence attributes.
    """

    __slots__ = ("names", "sequences", "column_confidence", "residue_confidence")

    def __init__(
        self,
        names: List[str],
        sequences: List[str],
        column_confidence: Optional[List[float]] = None,
        residue_confidence: Optional[List[List[float]]] = None,
    ):
        self.names = names
        self.sequences = sequences
        self.column_confidence = column_confidence
        self.residue_confidence = residue_confidence

    # Backward-compatible 2-tuple unpacking: names, sequences = result
    def __iter__(self):
        return iter((self.names, self.sequences))

    def __len__(self):
        return 2

    def __getitem__(self, index):
        return (self.names, self.sequences)[index]

    def __repr__(self):
        return (
            f"AlignedSequences(names={self.names!r}, sequences={self.sequences!r}, "
            f"column_confidence={'[...]' if self.column_confidence else None}, "
            f"residue_confidence={'[...]' if self.residue_confidence else None})"
        )


from importlib.metadata import version

from . import _core, io, utils

__version__ = version("kalign-python")
__author__ = "Timo Lassmann"
__email__ = "timolassmann@icloud.com"

# Re-export constants for convenience
# Sequence types (seq_type): the same four as the C command line's --type
DNA = _core.DNA
RNA = _core.RNA
PROTEIN = _core.PROTEIN
AUTO = _core.AUTO

# Development interface: the REFINE_* constants belong to the low-level
# kalign._core functions that were used to fit the Kalign 4 settings. They are
# not part of the supported API and may change.
REFINE_NONE = _core.REFINE_NONE
REFINE_ALL = _core.REFINE_ALL
REFINE_CONFIDENT = _core.REFINE_CONFIDENT
REFINE_INLINE = _core.REFINE_INLINE

# Mode constants
MODE_FAST = "fast"
MODE_DEFAULT = "default"  # alias of MODE_FAST (Kalign 4)
MODE_RECALL = "recall"  # alias of MODE_ACCURATE (Kalign 4)
MODE_ACCURATE = "accurate"

# Valid preset modes (resolved by C library)
_PRESET_MODES = {"fast", "default", "recall", "accurate"}

# Global thread control
_thread_local = threading.local()
_default_threads = 1

# Sequence types accepted by every entry point (same as the C --type)
_SEQ_TYPES = ("auto", "protein", "dna", "rna")
_SEQ_TYPE_CONSTANTS = {AUTO: "auto", PROTEIN: "protein", DNA: "dna", RNA: "rna"}


def _resolve_seq_type(seq_type):
    """Normalise seq_type to "auto", "protein", "dna" or "rna".

    Accepts those names (any case) or the constants kalign.AUTO,
    kalign.PROTEIN, kalign.DNA, kalign.RNA. Anything but "auto" overrides
    the detected sequence type; "dna" and "rna" both select the nucleotide
    presets.
    """
    if isinstance(seq_type, bool):
        raise ValueError(
            f"Invalid seq_type: {seq_type!r}. Must be one of: {list(_SEQ_TYPES)}"
        )
    if isinstance(seq_type, int):
        if seq_type not in _SEQ_TYPE_CONSTANTS:
            raise ValueError(
                f"Invalid seq_type: {seq_type!r}. Must be one of: {list(_SEQ_TYPES)} "
                "(or kalign.AUTO, kalign.PROTEIN, kalign.DNA, kalign.RNA)"
            )
        return _SEQ_TYPE_CONSTANTS[seq_type]
    if not isinstance(seq_type, str) or seq_type.lower() not in _SEQ_TYPES:
        raise ValueError(
            f"Invalid seq_type: {seq_type!r}. Must be one of: {list(_SEQ_TYPES)}"
        )
    return seq_type.lower()


def _resolve_mode_name(mode):
    """Normalize mode name to one of the C-library presets."""
    if mode is None:
        return "default"
    lower = mode.lower()
    if lower not in _PRESET_MODES:
        raise ValueError(
            f"Invalid mode: {mode!r}. Must be one of: 'fast', 'default', 'recall', 'accurate'"
        )
    return lower


_FAST_ONLY_OPTIONS = ("gap_open", "gap_extend", "terminal_gap_extend")
_ACCURATE_ONLY_OPTIONS = ("fill_in", "fill_anchor_frac", "fill_support")
_ACCURATE_MODES = ("accurate", "recall")


def _check_gap_penalties(gap_open, gap_extend, terminal_gap_extend):
    """Require each given gap penalty to be a number >= 0."""
    for name, value in (
        ("gap_open", gap_open),
        ("gap_extend", gap_extend),
        ("terminal_gap_extend", terminal_gap_extend),
    ):
        if value is None:
            continue
        if isinstance(value, bool) or not isinstance(value, numbers.Real):
            raise ValueError(f"{name} must be a number")
        value = float(value)
        if not value >= 0 or value == float("inf"):
            raise ValueError(f"{name} must be a finite number >= 0 (penalty value)")


def _resolve_mode_for_options(
    mode,
    gap_open,
    gap_extend,
    terminal_gap_extend,
    fill_in,
    fill_anchor_frac,
    fill_support,
):
    """Resolve the mode name and enforce the option rule.

    Gap penalties change a single alignment, so they are only allowed with
    "fast". The fill options only apply to the "accurate" ensemble.
    """
    _check_gap_penalties(gap_open, gap_extend, terminal_gap_extend)
    effective_mode = _resolve_mode_name(mode)
    accurate = effective_mode in _ACCURATE_MODES
    given = {
        "gap_open": gap_open,
        "gap_extend": gap_extend,
        "terminal_gap_extend": terminal_gap_extend,
        "fill_in": fill_in,
        "fill_anchor_frac": fill_anchor_frac,
        "fill_support": fill_support,
    }
    if accurate:
        for name in _FAST_ONLY_OPTIONS:
            if given[name] is not None:
                raise ValueError(
                    f"{name} cannot be used with mode='accurate': the accurate "
                    "ensemble uses its fitted settings. Use mode='fast' to set "
                    "alignment parameters."
                )
    else:
        for name in _ACCURATE_ONLY_OPTIONS:
            if given[name] is not None:
                raise ValueError(
                    f"{name} cannot be used with mode='fast': it only applies to "
                    "the accurate ensemble. Use mode='accurate'."
                )
    return effective_mode


def _resolve_threads(n_threads):
    """Return a validated thread count; None gives the current default."""
    if n_threads is None:
        return get_num_threads()
    if isinstance(n_threads, bool) or not isinstance(n_threads, numbers.Integral):
        raise ValueError("n_threads must be an integer")
    n_threads = int(n_threads)
    if n_threads < 1:
        raise ValueError("n_threads must be at least 1")
    return n_threads


def _conf_to_pp(conf: float) -> str:
    """Convert a confidence value [0..1] to HMMER-style PP character."""
    if conf >= 0.95:
        return "*"
    return str(int(conf * 10))


def _confidence_to_pp_string(seq: str, confidences: list) -> str:
    """Convert per-residue confidence array to PP string."""
    pp = []
    for ch, conf in zip(seq, confidences):
        if ch == "-" or ch == ".":
            pp.append(".")
        else:
            pp.append(_conf_to_pp(conf))
    return "".join(pp)


_FILL_MODES = {"off": 0, "realign": 1, "project": 2, "attach": 3}


def _parse_fill(fill_in, fill_anchor_frac, fill_support):
    """Return (fill_in, fill_anchor_frac, fill_support) for _core; negative/0 keeps the preset."""
    if fill_in is None:
        f = -1
    elif isinstance(fill_in, bool):
        f = 1 if fill_in else 0
    elif isinstance(fill_in, str):
        key = fill_in.lower()
        if key not in _FILL_MODES:
            raise ValueError(
                f"fill_in must be one of {sorted(_FILL_MODES)}, got {fill_in!r}"
            )
        f = _FILL_MODES[key]
    elif isinstance(fill_in, int) and fill_in in _FILL_MODES.values():
        f = fill_in
    else:
        raise ValueError(f"Invalid fill_in: {fill_in!r}")
    if fill_anchor_frac is None:
        a = -1.0
    else:
        a = float(fill_anchor_frac)
        if not 0.0 <= a <= 1.0:
            raise ValueError("fill_anchor_frac must be in [0, 1]")
    if fill_support is None:
        n = 0
    elif (
        isinstance(fill_support, int)
        and not isinstance(fill_support, bool)
        and fill_support >= 1
    ):
        n = fill_support
    else:
        raise ValueError("fill_support must be an integer >= 1")
    return f, a, n


def _infer_skbio_type(sequences, skbio_seq):
    """Infer the appropriate skbio sequence class from raw sequence content."""
    chars = set()
    for seq in sequences:
        chars.update(seq.upper().replace("-", "").replace(".", ""))
    dna_chars = set("ACGTNRYSWKMBDHV")
    rna_chars = set("ACGUNRYSWKMBDHV")
    if "U" in chars and "T" not in chars and chars <= rna_chars:
        return skbio_seq.RNA
    if chars <= dna_chars:
        return skbio_seq.DNA
    return skbio_seq.Protein


def _validate_sequences(sequences):
    """Validate input sequences, raising on empty/invalid input."""
    if not sequences:
        raise ValueError("No sequences were found in the input")

    if len(sequences) == 1:
        raise ValueError(
            "Only 1 sequence was found in the input - at least 2 sequences are required for alignment"
        )

    if not all(isinstance(seq, str) for seq in sequences):
        raise ValueError("All sequences must be strings")

    empty_sequences = []
    for i, seq in enumerate(sequences):
        if not seq or not seq.strip():
            empty_sequences.append(i)

    if empty_sequences:
        if len(empty_sequences) == 1:
            raise ValueError(
                f"Sequence at index {empty_sequences[0]} is empty or contains only whitespace"
            )
        else:
            raise ValueError(
                f"Sequences at indices {empty_sequences} are empty or contain only whitespace"
            )

    for i, seq in enumerate(sequences):
        cleaned_seq = "".join(seq.split())
        if len(cleaned_seq) == 0:
            raise ValueError(
                f"Sequence at index {i} contains only whitespace characters"
            )
        if not any(char.isalpha() for char in cleaned_seq):
            raise ValueError(
                f"Sequence at index {i} contains no residues (only gaps or other non-letter characters)"
            )
        if any(ord(char) < 32 for char in cleaned_seq if char not in "\t\n\r"):
            raise ValueError(
                f"Sequence at index {i} contains invalid control characters"
            )
        invalid_chars = set(char for char in cleaned_seq if char.isdigit())
        if invalid_chars:
            raise ValueError(
                f"Sequence at index {i} contains invalid characters: {sorted(invalid_chars)}. "
                f"Sequences should only contain valid biological sequence characters."
            )

    very_short_sequences = [
        i for i, seq in enumerate(sequences) if len(seq.strip()) < 3
    ]
    if very_short_sequences and len(very_short_sequences) > len(sequences) * 0.5:
        warnings.warn(
            "Many sequences are very short (< 3 characters). This may affect alignment quality.",
            UserWarning,
            stacklevel=3,
        )


def align(
    sequences: List[str],
    seq_type: Union[str, int] = "auto",
    gap_open: Optional[float] = None,
    gap_extend: Optional[float] = None,
    terminal_gap_extend: Optional[float] = None,
    n_threads: Optional[int] = None,
    mode: Optional[str] = None,
    fmt: Literal["plain", "biopython", "skbio"] = "plain",
    ids: Optional[List[str]] = None,
    fill_in: Optional[Union[str, int, bool]] = None,
    fill_anchor_frac: Optional[float] = None,
    fill_support: Optional[int] = None,
) -> Union[List[str], Any]:
    """
    Multiple sequence alignment via Kalign.

    Parameters
    ----------
    sequences : list of str
        List of sequences to align.
    seq_type : str or int, optional
        Sequence type: "auto", "protein", "dna" or "rna" (default: "auto",
        detected from the input). Any other value overrides detection and
        selects the protein or nucleotide presets ("dna" and "rna" both use
        the nucleotide presets); a UserWarning is issued if it differs from
        the detected type.
    gap_open : float, optional
        Gap opening penalty (>= 0). Fast mode only: ValueError with
        mode="accurate", which uses its fitted settings. None keeps the
        fitted value.
    gap_extend : float, optional
        Gap extension penalty (>= 0). Fast mode only.
    terminal_gap_extend : float, optional
        Terminal gap extension penalty (>= 0). Fast mode only.
    n_threads : int, optional
        Number of threads. The default is 1 (see set_num_threads()), unlike
        the kalign command line, which uses all but one core (at most 16).
        Pass n_threads= to use more; the library caps the number at the
        number of cores and warns.
    mode : str, optional
        Preset mode: "fast" or "accurate" (default: "fast"; "default" is
        an alias of "fast", "recall" of "accurate"). "accurate" is a 5-member
        ensemble with per-column confidence (at most 5,000 sequences);
        "fast" is a single run.
    fmt : {'plain', 'biopython', 'skbio'}, default 'plain'
        Return format.
    ids : list of str, optional
        Sequence IDs (for Biopython/scikit-bio formats).
    fill_in : {'off', 'realign', 'project', 'attach'} or int, optional
        mode="accurate" only (ValueError with mode="fast"): what to do with residues the POAR consensus
        leaves in columns of their own. 'realign' realigns each segment
        between anchor columns afresh; 'project' places segment residues
        as in the POAR-best run; 'attach' lets such a residue join an
        existing column on a pair with >= fill_support votes. None keeps
        the preset (off).
    fill_anchor_frac : float, optional
        'realign'/'project' anchors are consensus columns with at least
        max(2, ceil(fill_anchor_frac * n_seq)) residues. None keeps the
        preset (0.0). mode="accurate" only.
    fill_support : int, optional
        'attach' vote threshold (1..n_runs). None keeps the preset (1).
        mode="accurate" only.

    Returns
    -------
    list of str | Bio.Align.MultipleSeqAlignment | skbio.TabularMSA
    """
    _validate_sequences(sequences)

    seq_type_name = _resolve_seq_type(seq_type)

    effective_mode = _resolve_mode_for_options(
        mode,
        gap_open,
        gap_extend,
        terminal_gap_extend,
        fill_in,
        fill_anchor_frac,
        fill_support,
    )
    n_threads = _resolve_threads(n_threads)

    confidence_data = None
    result = _core.align_mode(
        sequences,
        effective_mode,
        seq_type_name,
        float(gap_open) if gap_open is not None else -1.0,
        float(gap_extend) if gap_extend is not None else -1.0,
        float(terminal_gap_extend) if terminal_gap_extend is not None else -1.0,
        n_threads,
        *_parse_fill(fill_in, fill_anchor_frac, fill_support),
    )
    if isinstance(result, tuple):
        aligned_seqs = result[0]
        confidence_data = result[1]
    else:
        aligned_seqs = result

    return _format_result(
        aligned_seqs, sequences, seq_type_name, confidence_data, fmt, ids
    )


def _format_result(aligned_seqs, sequences, seq_type_name, confidence_data, fmt, ids):
    """Format alignment result based on requested format."""
    if ids is not None and len(ids) != len(aligned_seqs):
        raise ValueError(
            f"Number of IDs ({len(ids)}) must match number of sequences ({len(aligned_seqs)})"
        )

    if fmt == "plain":
        return aligned_seqs

    if ids is None:
        ids = [f"seq{i}" for i in range(len(aligned_seqs))]

    if fmt == "biopython":
        try:
            MultipleSeqAlignment = import_module("Bio.Align").MultipleSeqAlignment
            SeqRecord = import_module("Bio.SeqRecord").SeqRecord
            Seq = import_module("Bio.Seq").Seq
        except ModuleNotFoundError as e:
            raise ImportError(
                "Biopython not installed. Run: pip install kalign-python[biopython]"
            ) from e

        records = []
        for idx, (s, i) in enumerate(zip(aligned_seqs, ids)):
            rec = SeqRecord(Seq(s), id=i)
            if confidence_data is not None:
                res_conf = confidence_data["residue_confidence"]
                if idx < len(res_conf) and len(res_conf[idx]) == len(s):
                    pp_str = _confidence_to_pp_string(s, res_conf[idx])
                    rec.letter_annotations["posterior_probability"] = pp_str
            records.append(rec)
        return MultipleSeqAlignment(records)

    if fmt == "skbio":
        try:
            skbio_mod = import_module("skbio")
            skbio_seq = import_module("skbio.sequence")
            TabularMSA = skbio_mod.TabularMSA
        except ModuleNotFoundError as e:
            raise ImportError(
                "scikit-bio not installed. Run: pip install kalign-python[skbio]"
            ) from e

        skbio_type_map = {
            "dna": skbio_seq.DNA,
            "rna": skbio_seq.RNA,
            "protein": skbio_seq.Protein,
        }
        if seq_type_name in skbio_type_map:
            SeqClass = skbio_type_map[seq_type_name]
        else:
            SeqClass = _infer_skbio_type(sequences, skbio_seq)

        return TabularMSA(
            [SeqClass(s, metadata={"id": i}) for s, i in zip(aligned_seqs, ids)]
        )

    raise ValueError(f"Unknown fmt='{fmt}' (expected 'plain', 'biopython', 'skbio')")


def set_num_threads(n: int) -> None:
    """Set the default number of threads for alignment operations.

    The built-in default is 1 thread. The kalign command line instead uses
    all but one core (at most 16); call set_num_threads() or pass n_threads=
    to align() and the other functions to use more here. The new default
    applies to the calling thread and to every thread that has not set its
    own. The library caps the count at the number of cores and warns.
    """
    global _default_threads
    if n < 1:
        raise ValueError("Number of threads must be at least 1")
    _thread_local.num_threads = n
    _default_threads = n


def get_num_threads() -> int:
    """Get the default number of threads for the calling thread (1 unless changed)."""
    return getattr(_thread_local, "num_threads", _default_threads)


def align_from_file(
    input_file: str,
    seq_type: Union[str, int] = "auto",
    gap_open: Optional[float] = None,
    gap_extend: Optional[float] = None,
    terminal_gap_extend: Optional[float] = None,
    n_threads: Optional[int] = None,
    mode: Optional[str] = None,
    fill_in: Optional[Union[str, int, bool]] = None,
    fill_anchor_frac: Optional[float] = None,
    fill_support: Optional[int] = None,
) -> AlignedSequences:
    """
    Align sequences from a file using Kalign.

    Parameters
    ----------
    input_file : str
        Path to input file (FASTA, MSF, Clustal).
    seq_type : str or int, optional
        Sequence type: "auto", "protein", "dna" or "rna" (default: "auto",
        detected from the input). Any other value overrides detection and
        selects the protein or nucleotide presets ("dna" and "rna" both use
        the nucleotide presets); a UserWarning is issued if it differs from
        the detected type.
    gap_open, gap_extend, terminal_gap_extend : float, optional
        Gap penalties (>= 0). Fast mode only: ValueError with
        mode="accurate". None keeps the fitted value.
    n_threads : int, optional
        Number of threads. The default is 1 (see set_num_threads()), unlike
        the kalign command line, which uses all but one core (at most 16).
        Pass n_threads= to use more; the library caps the number at the
        number of cores and warns.
    mode : str, optional
        Preset mode: "fast" or "accurate" (default: "fast"; "default" is
        an alias of "fast", "recall" of "accurate"). "accurate" is a 5-member
        ensemble with per-column confidence (at most 5,000 sequences);
        "fast" is a single run.
    fill_in : {'off', 'realign', 'project', 'attach'} or int, optional
        mode="accurate" only (ValueError with mode="fast"): what to do with residues the POAR consensus
        leaves in columns of their own. 'realign' realigns each segment
        between anchor columns afresh; 'project' places segment residues
        as in the POAR-best run; 'attach' lets such a residue join an
        existing column on a pair with >= fill_support votes. None keeps
        the preset (off).
    fill_anchor_frac : float, optional
        'realign'/'project' anchors are consensus columns with at least
        max(2, ceil(fill_anchor_frac * n_seq)) residues. None keeps the
        preset (0.0). mode="accurate" only.
    fill_support : int, optional
        'attach' vote threshold (1..n_runs). None keeps the preset (1).
        mode="accurate" only.

    Returns
    -------
    AlignedSequences
    """
    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file not found: {input_file}")

    seq_type_name = _resolve_seq_type(seq_type)

    effective_mode = _resolve_mode_for_options(
        mode,
        gap_open,
        gap_extend,
        terminal_gap_extend,
        fill_in,
        fill_anchor_frac,
        fill_support,
    )
    n_threads = _resolve_threads(n_threads)

    result = _core.align_from_file_mode(
        input_file,
        effective_mode,
        seq_type_name,
        float(gap_open) if gap_open is not None else -1.0,
        float(gap_extend) if gap_extend is not None else -1.0,
        float(terminal_gap_extend) if terminal_gap_extend is not None else -1.0,
        n_threads,
        *_parse_fill(fill_in, fill_anchor_frac, fill_support),
    )
    if len(result) == 3:
        names, sequences, conf = result
        col_conf = list(conf["column_confidence"])
        res_conf = [list(row) for row in conf["residue_confidence"]]
        return AlignedSequences(
            names=names,
            sequences=sequences,
            column_confidence=col_conf,
            residue_confidence=res_conf,
        )
    else:
        names, sequences = result
        return AlignedSequences(names=names, sequences=sequences)


def write_alignment(
    sequences: List[str],
    output_file: str,
    format: str = "fasta",
    ids: Optional[List[str]] = None,
    column_confidence: Optional[List[float]] = None,
    residue_confidence: Optional[List[List[float]]] = None,
) -> None:
    """
    Write aligned sequences to a file.

    Parameters
    ----------
    sequences : list of str
        List of aligned sequences
    output_file : str
        Path to output file
    format : str, optional
        Output format, matched case-insensitively: "fasta" ("fa"), "clustal"
        ("aln"), "stockholm" ("sto"), "phylip" ("phy") (default: "fasta").
        The names "msf" and "clu" are not accepted here; use
        align_file_to_file() for those.
    ids : list of str, optional
        Sequence IDs. If None, generates seq0, seq1, etc.
    column_confidence : list of float, optional
        Per-column confidence, written by the "stockholm" format only.
    residue_confidence : list of list of float, optional
        Per-residue confidence, written by the "stockholm" format only.
    """
    if not sequences:
        raise ValueError("Empty sequence list provided")

    format_lower = format.lower()
    format_map = {
        "fasta": "fasta",
        "fa": "fasta",
        "clustal": "clustal",
        "aln": "clustal",
        "stockholm": "stockholm",
        "sto": "stockholm",
        "phylip": "phylip",
        "phy": "phylip",
    }
    if format_lower not in format_map:
        raise ValueError(
            f"Invalid format: {format}. Must be one of: fasta, clustal, stockholm, phylip"
        )
    mapped_format = format_map[format_lower]

    from . import io as _io

    if mapped_format == "fasta":
        _io.write_fasta(sequences, output_file, ids=ids)
    elif mapped_format == "clustal":
        _io.write_clustal(sequences, output_file, ids=ids)
    elif mapped_format == "stockholm":
        _io.write_stockholm(
            sequences,
            output_file,
            ids=ids,
            column_confidence=column_confidence,
            residue_confidence=residue_confidence,
        )
    elif mapped_format == "phylip":
        _io.write_phylip(sequences, output_file, ids=ids)


def generate_test_sequences(
    n_seq: int, n_obs: int, dna: bool, length: int, seed: int = 42
) -> List[str]:
    """Generate test sequences using DSSim HMM-based simulator."""
    if n_seq < 1:
        raise ValueError("n_seq must be at least 1")
    if n_obs < 1:
        raise ValueError("n_obs must be at least 1")
    if length < 1:
        raise ValueError("length must be at least 1")

    sequences = _core.generate_test_sequences(n_seq, n_obs, dna, length, seed)
    return sequences


def compare(reference_file: str, test_file: str) -> float:
    """
    Compare two multiple sequence alignments and return SP score.

    Parameters
    ----------
    reference_file : str
        Path to reference alignment file
    test_file : str
        Path to test alignment file

    Returns
    -------
    float
        SP score (0-100)
    """
    if not os.path.exists(reference_file):
        raise FileNotFoundError(f"Reference file not found: {reference_file}")
    if not os.path.exists(test_file):
        raise FileNotFoundError(f"Test file not found: {test_file}")
    return _core.compare(reference_file, test_file)


def compare_detailed(
    reference_file: str,
    test_file: str,
    max_gap_frac: float = 0.2,
    column_mask: Optional[List[int]] = None,
) -> dict:
    """
    Compare two MSAs returning detailed POAR scores (recall, precision, F1, TC).

    Parameters
    ----------
    reference_file : str
        Path to reference alignment file
    test_file : str
        Path to test alignment file
    max_gap_frac : float, optional
        Max gap fraction for scored columns (default: 0.2).
    column_mask : list of int, optional
        Explicit binary mask for column scoring.

    Returns
    -------
    dict
        Keys: recall, precision, f1, tc, ref_pairs, test_pairs, common_pairs
    """
    if not os.path.exists(reference_file):
        raise FileNotFoundError(f"Reference file not found: {reference_file}")
    if not os.path.exists(test_file):
        raise FileNotFoundError(f"Test file not found: {test_file}")

    if column_mask is not None:
        return _core.compare_detailed_with_mask(reference_file, test_file, column_mask)
    return _core.compare_detailed(reference_file, test_file, max_gap_frac)


def align_file_to_file(
    input_file: str,
    output_file: str,
    format: str = "fasta",
    seq_type: Union[str, int] = "auto",
    gap_open: Optional[float] = None,
    gap_extend: Optional[float] = None,
    terminal_gap_extend: Optional[float] = None,
    n_threads: Optional[int] = None,
    mode: Optional[str] = None,
    fill_in: Optional[Union[str, int, bool]] = None,
    fill_anchor_frac: Optional[float] = None,
    fill_support: Optional[int] = None,
) -> None:
    """
    Align sequences from input file and write result to output file.

    Parameters
    ----------
    input_file : str
        Path to input file
    output_file : str
        Path to output alignment file
    format : str, optional
        Output format, matched case-insensitively: "fasta" ("fa", "afa"),
        "msf", "clu" ("clustal") (default: "fasta"). Any other name raises
        an error from the C library.
    seq_type : str or int, optional
        Sequence type: "auto", "protein", "dna" or "rna" (default: "auto",
        detected from the input). Any other value overrides detection and
        selects the protein or nucleotide presets ("dna" and "rna" both use
        the nucleotide presets); a UserWarning is issued if it differs from
        the detected type.
    gap_open, gap_extend, terminal_gap_extend : float, optional
        Gap penalties (>= 0). Fast mode only: ValueError with
        mode="accurate". None keeps the fitted value.
    n_threads : int, optional
        Number of threads. The default is 1 (see set_num_threads()), unlike
        the kalign command line, which uses all but one core (at most 16).
        Pass n_threads= to use more; the library caps the number at the
        number of cores and warns.
    mode : str, optional
        Preset mode: "fast" or "accurate" (default: "fast"; "default" is
        an alias of "fast", "recall" of "accurate"). "accurate" is a 5-member
        ensemble with per-column confidence (at most 5,000 sequences);
        "fast" is a single run.
    fill_in : {'off', 'realign', 'project', 'attach'} or int, optional
        mode="accurate" only (ValueError with mode="fast"): what to do with residues the POAR consensus
        leaves in columns of their own. 'realign' realigns each segment
        between anchor columns afresh; 'project' places segment residues
        as in the POAR-best run; 'attach' lets such a residue join an
        existing column on a pair with >= fill_support votes. None keeps
        the preset (off).
    fill_anchor_frac : float, optional
        'realign'/'project' anchors are consensus columns with at least
        max(2, ceil(fill_anchor_frac * n_seq)) residues. None keeps the
        preset (0.0). mode="accurate" only.
    fill_support : int, optional
        'attach' vote threshold (1..n_runs). None keeps the preset (1).
        mode="accurate" only.
    """
    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file not found: {input_file}")

    seq_type_name = _resolve_seq_type(seq_type)

    effective_mode = _resolve_mode_for_options(
        mode,
        gap_open,
        gap_extend,
        terminal_gap_extend,
        fill_in,
        fill_anchor_frac,
        fill_support,
    )
    n_threads = _resolve_threads(n_threads)

    _core.align_file_to_file_mode(
        input_file,
        output_file,
        effective_mode,
        format,
        n_threads,
        seq_type_name,
        float(gap_open) if gap_open is not None else -1.0,
        float(gap_extend) if gap_extend is not None else -1.0,
        float(terminal_gap_extend) if terminal_gap_extend is not None else -1.0,
        *_parse_fill(fill_in, fill_anchor_frac, fill_support),
    )


# Convenience aliases
kalign = align


# ---------------------------------------------------------------------------
# Confidence masking utilities
# ---------------------------------------------------------------------------


def mask_alignment(
    result: AlignedSequences,
    threshold: float = 0.5,
    style: str = "lowercase",
) -> AlignedSequences:
    """Mask low-confidence columns in an alignment result.

    Parameters
    ----------
    result : AlignedSequences
        Alignment result with confidence scores (from mode='accurate').
    threshold : float
        Columns with confidence below this value are masked.
    style : str
        "lowercase" — uncertain residues become lowercase (default).
        "remove" — uncertain residues replaced with '-'.
        Any other value raises ValueError.

    Returns
    -------
    AlignedSequences
        New result with masked sequences. Confidence arrays unchanged.
    """
    if style not in ("lowercase", "remove"):
        raise ValueError(f"style must be 'lowercase' or 'remove', got {style!r}")
    if result.column_confidence is None:
        warnings.warn(
            "No confidence scores available (requires mode='accurate'). "
            "Returning unmasked alignment."
        )
        return result

    conf = result.column_confidence
    masked_seqs = []
    for seq in result.sequences:
        chars = list(seq)
        for col in range(len(chars)):
            if col < len(conf) and conf[col] < threshold and chars[col] != "-":
                if style == "remove":
                    chars[col] = "-"
                else:
                    chars[col] = chars[col].lower()
        masked_seqs.append("".join(chars))

    return AlignedSequences(
        names=result.names,
        sequences=masked_seqs,
        column_confidence=result.column_confidence,
        residue_confidence=result.residue_confidence,
    )


def filter_alignment(
    result: AlignedSequences,
    threshold: float = 0.5,
) -> AlignedSequences:
    """Remove low-confidence columns from an alignment result.

    Parameters
    ----------
    result : AlignedSequences
        Alignment result with confidence scores (from mode='accurate').
    threshold : float
        Columns with confidence below this value are removed entirely.

    Returns
    -------
    AlignedSequences
        New result with only high-confidence columns. Shorter sequences.
    """
    if result.column_confidence is None:
        warnings.warn(
            "No confidence scores available (requires mode='accurate'). "
            "Returning unfiltered alignment."
        )
        return result

    conf = result.column_confidence
    keep = [col for col in range(len(conf)) if conf[col] >= threshold]

    filtered_seqs = []
    for seq in result.sequences:
        filtered_seqs.append("".join(seq[col] for col in keep))

    filtered_conf = [conf[col] for col in keep]
    filtered_res_conf = None
    if result.residue_confidence is not None:
        filtered_res_conf = [
            [row[col] for col in keep] for row in result.residue_confidence
        ]

    return AlignedSequences(
        names=result.names,
        sequences=filtered_seqs,
        column_confidence=filtered_conf,
        residue_confidence=filtered_res_conf,
    )


def add_to_alignment(
    existing: str,
    new_sequences: str,
    output: str,
    format: str = "fasta",
    n_threads: Optional[int] = None,
    seq_type: Union[str, int] = "auto",
) -> None:
    """Add new sequences to an existing alignment.

    Each new sequence is aligned against the consensus profile of the
    existing alignment. The existing sequences are NOT re-aligned — their
    gaps are preserved exactly.

    Parameters
    ----------
    existing : str
        Path to existing alignment file (FASTA/MSF/Clustal).
    new_sequences : str
        Path to file with new unaligned sequences.
    output : str
        Path to output file (existing + new sequences, all aligned).
    format : str, optional
        Output format, matched case-insensitively: "fasta" ("fa", "afa"),
        "msf", "clu" ("clustal") (default: "fasta"). Any other name raises
        an error from the C library.
    n_threads : int, optional
        Number of threads (default 1, see set_num_threads()).
    seq_type : str or int, optional
        Sequence type: "auto", "protein", "dna" or "rna" (default: "auto",
        detected from the input). Any other value overrides detection and
        selects the protein or nucleotide presets ("dna" and "rna" both use
        the nucleotide presets); a UserWarning is issued if it differs from
        the detected type.
    """
    if not os.path.exists(existing):
        raise FileNotFoundError(f"Existing alignment not found: {existing}")
    if not os.path.exists(new_sequences):
        raise FileNotFoundError(f"New sequences file not found: {new_sequences}")

    n_threads = _resolve_threads(n_threads)

    seq_type_name = _resolve_seq_type(seq_type)

    _core.add_to_alignment_file(
        existing, new_sequences, output, format, n_threads, seq_type_name
    )


def write_confidence(path: str, result: AlignedSequences) -> None:
    """Write per-column confidence scores to a text file.

    Parameters
    ----------
    path : str
        Output file path.
    result : AlignedSequences
        Alignment result with confidence scores.
    """
    if result.column_confidence is None:
        raise ValueError("No confidence scores available (requires mode='accurate')")
    with open(path, "w") as f:
        for val in result.column_confidence:
            f.write(f"{val:.4f}\n")


__all__ = [
    "align",
    "align_from_file",
    "align_file_to_file",
    "compare",
    "compare_detailed",
    "write_alignment",
    "generate_test_sequences",
    "set_num_threads",
    "get_num_threads",
    "kalign",
    "AlignedSequences",
    "mask_alignment",
    "filter_alignment",
    "write_confidence",
    "add_to_alignment",
    "DNA",
    "RNA",
    "PROTEIN",
    "AUTO",
    # Development interface (see the comment at the REFINE_* definitions)
    "REFINE_NONE",
    "REFINE_ALL",
    "REFINE_CONFIDENT",
    "REFINE_INLINE",
    "MODE_FAST",
    "MODE_DEFAULT",
    "MODE_RECALL",
    "MODE_ACCURATE",
    "__version__",
    "__author__",
    "__email__",
    "io",
    "utils",
]
