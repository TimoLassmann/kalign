"""
I/O helper functions for reading and writing sequence alignments.

Files are read by the C library, by the same code as the kalign command line,
and FASTA, MSF and Clustal are written by it. No other package is needed.
"""

import os
import tempfile
from pathlib import Path
from typing import List, Optional, TextIO, Tuple, Union

from . import _core

# Names accepted for output (case-insensitive)
_OUTPUT_FORMATS = {
    "fasta": "fasta",
    "fa": "fasta",
    "afa": "fasta",
    "msf": "msf",
    "clu": "clustal",
    "clustal": "clustal",
    "aln": "clustal",
    "stockholm": "stockholm",
    "sto": "stockholm",
    "phylip": "phylip",
    "phy": "phylip",
}
# Those written by the C library
_LIBRARY_FORMATS = ("fasta", "msf", "clustal")

# Line length of the C library's FASTA output
_FASTA_LINE_LENGTH = 60


def _check_alignment(alignment, ids):
    """Return the row names after checking that alignment and ids fit together."""
    if not alignment:
        raise ValueError("Empty alignment provided")
    if ids is None:
        ids = [f"seq{i}" for i in range(len(alignment))]
    elif len(ids) != len(alignment):
        raise ValueError(
            f"Number of IDs ({len(ids)}) must match alignment length ({len(alignment)})"
        )
    if len({len(seq) for seq in alignment}) != 1:
        raise ValueError("The rows of an alignment must have the same length")
    for seq_id in ids:
        if "\n" in seq_id or "\r" in seq_id:
            raise ValueError(f"Sequence ID contains a line break: {seq_id!r}")
    return list(ids)


def _write_text(path, text):
    if hasattr(path, "write"):
        path.write(text)
    else:
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)


def _render_with_library(alignment, ids, fmt):
    """The C library's output as a string."""
    with tempfile.TemporaryDirectory(prefix="kalign-") as tmp:
        # MSF output names the file; "stdout" is what the command line writes
        tmp_path = os.path.join(tmp, "stdout")
        _core.write_aligned(alignment, ids, tmp_path, fmt)
        return Path(tmp_path).read_bytes().decode("utf-8", errors="replace")


def _write_with_library(alignment, path, ids, fmt):
    ids = _check_alignment(alignment, ids)
    if hasattr(path, "write"):
        path.write(_render_with_library(alignment, ids, fmt))
    else:
        _core.write_aligned(alignment, ids, os.fspath(path), fmt)


def read_fasta(path: Union[str, Path]) -> List[str]:
    """
    Read a sequence file and return the sequences as a list of strings.

    Parameters
    ----------
    path : str or Path
        Path to a FASTA file (MSF and Clustal files are recognised too)

    Returns
    -------
    list of str
        List of sequences (without headers). Gaps are kept, as "-".

    Raises
    ------
    FileNotFoundError
        If file doesn't exist
    ValueError
        If the file cannot be read as FASTA, MSF or Clustal

    Examples
    --------
    >>> sequences = kalign.io.read_fasta("sequences.fasta")
    >>> aligned = kalign.align(sequences)
    """
    return read_sequences(path)[0]


def read_sequences(
    path: Union[str, Path], format: str = "auto"
) -> Tuple[List[str], List[str]]:
    """
    Read sequences from file and return sequences with their IDs.

    Parameters
    ----------
    path : str or Path
        Path to a FASTA, MSF or Clustal file
    format : str, optional
        "auto" (default), "fasta", "msf" or "clustal". The format is always
        recognised from the content of the file.

    Returns
    -------
    sequences : list of str
        List of sequences. Gaps are kept, as "-".
    ids : list of str
        List of sequence IDs (first word of each header)

    Raises
    ------
    FileNotFoundError
        If file doesn't exist
    ValueError
        If format is unsupported or the file cannot be read

    Examples
    --------
    >>> sequences, ids = kalign.io.read_sequences("data.fasta")
    >>> aligned = kalign.align(sequences, fmt="biopython", ids=ids)
    """
    if (
        format.lower() != "auto"
        and _OUTPUT_FORMATS.get(format.lower()) not in _LIBRARY_FORMATS
    ):
        raise ValueError(
            f"Unsupported format: {format}. Kalign reads FASTA, MSF and Clustal; "
            "convert other files first."
        )
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")

    names, sequences = _core.read_sequences(str(path))
    ids = [(name.split(None, 1) or [""])[0] for name in names]
    return sequences, ids


def write_fasta(
    alignment: List[str],
    path: Union[str, Path, TextIO],
    ids: Optional[List[str]] = None,
    line_length: int = _FASTA_LINE_LENGTH,
) -> None:
    """
    Write aligned sequences to FASTA format.

    Parameters
    ----------
    alignment : list of str
        List of aligned sequences
    path : str, Path, or file-like object
        Output path or file handle
    ids : list of str, optional
        Sequence IDs. If None, generates seq0, seq1, etc.
    line_length : int, optional
        Maximum line length for sequence lines (default: 60, as the command
        line writes)

    Examples
    --------
    >>> aligned = kalign.align(sequences)
    >>> kalign.io.write_fasta(aligned, "output.fasta", ids=["seq1", "seq2"])
    """
    if line_length < 1:
        raise ValueError("line_length must be at least 1")
    if line_length == _FASTA_LINE_LENGTH:
        _write_with_library(alignment, path, ids, "fasta")
        return
    ids = _check_alignment(alignment, ids)
    out = []
    for seq_id, seq in zip(ids, alignment):
        out.append(f">{seq_id}\n")
        for i in range(0, len(seq), line_length):
            out.append(seq[i : i + line_length] + "\n")
    _write_text(path, "".join(out))


def write_clustal(
    alignment: List[str],
    path: Union[str, Path, TextIO],
    ids: Optional[List[str]] = None,
) -> None:
    """
    Write aligned sequences to Clustal format.

    White space ends a name in this format: the first word of each ID is
    written, and names that are then empty or equal are changed (UserWarning).

    Parameters
    ----------
    alignment : list of str
        List of aligned sequences
    path : str, Path, or file-like object
        Output path or file handle
    ids : list of str, optional
        Sequence IDs. If None, generates seq0, seq1, etc.

    Examples
    --------
    >>> aligned = kalign.align(sequences)
    >>> kalign.io.write_clustal(aligned, "output.aln")
    """
    _write_with_library(alignment, path, ids, "clustal")


def _conf_to_pp_char(conf: float) -> str:
    """Convert a confidence value [0..1] to HMMER-style PP character."""
    if conf >= 0.95:
        return "*"
    return str(int(conf * 10))


def write_stockholm(
    alignment: List[str],
    path: Union[str, Path, TextIO],
    ids: Optional[List[str]] = None,
    column_confidence: Optional[List[float]] = None,
    residue_confidence: Optional[List[List[float]]] = None,
) -> None:
    """
    Write aligned sequences to Stockholm format.

    When confidence data is provided (from ensemble alignment), emits
    ``#=GR <name> PP`` lines (per-residue) and ``#=GC PP_cons`` line
    (per-column) using HMMER-style PP encoding.

    IDs are shortened to their first word, as for Clustal output.

    Parameters
    ----------
    alignment : list of str
        List of aligned sequences
    path : str, Path, or file-like object
        Output path or file handle
    ids : list of str, optional
        Sequence IDs. If None, generates seq0, seq1, etc.
    column_confidence : list of float, optional
        Per-column confidence values [0..1]. Emitted as ``#=GC PP_cons``.
    residue_confidence : list of list of float, optional
        Per-residue confidence values [0..1]. Emitted as ``#=GR <name> PP``.

    Examples
    --------
    >>> aligned = kalign.align(sequences)
    >>> kalign.io.write_stockholm(aligned, "output.sto")
    """
    ids = _core.column_names(_check_alignment(alignment, ids))

    # Find max ID length for padding
    max_id = max(len(i) for i in ids)
    pp_label_len = max(max_id, len("PP_cons"))
    out = ["# STOCKHOLM 1.0\n"]

    for idx, (seq_id, seq) in enumerate(zip(ids, alignment)):
        out.append(f"{seq_id:<{max_id}}   {seq}\n")
        # Per-residue confidence
        if residue_confidence is not None and idx < len(residue_confidence):
            pp = "".join(
                "." if ch in "-." else _conf_to_pp_char(conf)
                for ch, conf in zip(seq, residue_confidence[idx])
            )
            out.append(f"#=GR {seq_id:<{max_id}} PP {pp}\n")

    # Per-column confidence
    if column_confidence is not None:
        pp_cons = "".join(_conf_to_pp_char(c) for c in column_confidence)
        out.append(f"#=GC {'PP_cons':<{pp_label_len}}   {pp_cons}\n")

    out.append("//\n")
    _write_text(path, "".join(out))


_PHYLIP_NAME_LENGTH = 10


def write_phylip(
    alignment: List[str],
    path: Union[str, Path, TextIO],
    ids: Optional[List[str]] = None,
    interleaved: bool = False,
) -> None:
    """
    Write aligned sequences to (strict) PHYLIP format.

    Names have at most 10 characters in this format; longer IDs are cut.
    ValueError if two names are then the same.

    Parameters
    ----------
    alignment : list of str
        List of aligned sequences
    path : str, Path, or file-like object
        Output path or file handle
    ids : list of str, optional
        Sequence IDs. If None, generates seq0, seq1, etc.
    interleaved : bool, optional
        Whether to use interleaved format (default: False, sequential)

    Examples
    --------
    >>> aligned = kalign.align(sequences)
    >>> kalign.io.write_phylip(aligned, "output.phy")
    """
    names = []
    # characters with a meaning in tree files are not allowed in names
    clean = str.maketrans({c: None for c in "[](),"} | {":": "|", ";": "|"})
    for seq_id in _check_alignment(alignment, ids):
        name = seq_id.strip().translate(clean)[:_PHYLIP_NAME_LENGTH]
        if name in names:
            raise ValueError(
                f"PHYLIP names have {_PHYLIP_NAME_LENGTH} characters: {name!r} "
                f"(from {seq_id!r}) is not unique. Pass shorter ids."
            )
        names.append(name)

    n_col = len(alignment[0])
    out = [f" {len(alignment)} {n_col}\n"]
    width = 50 if interleaved else max(n_col, 1)
    for start in range(0, n_col, width):
        if start:
            out.append("\n")
        for name, seq in zip(names, alignment):
            out.append((name if start == 0 else "").ljust(_PHYLIP_NAME_LENGTH))
            block = seq[start : start + width]
            if interleaved:
                block = " ".join(block[i : i + 10] for i in range(0, len(block), 10))
            out.append(block + "\n")
    _write_text(path, "".join(out))
