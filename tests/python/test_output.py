"""What the Python package returns and writes, not only that it runs.

The first test shares its cases (tests/data/input_rules.tsv) with
tests/output_test.c, which runs them through the C library and the command
line: the same input gives the same residues, warning or error everywhere.
"""

import subprocess
import sys
import warnings
from pathlib import Path

import pytest

import kalign

DATA = Path(__file__).resolve().parents[1] / "data"


def _rules():
    for line in (DATA / "input_rules.tsv").read_text().splitlines():
        if line and not line.startswith("#"):
            name, sequences, expected, message = line.split("\t")
            raw = sequences.encode("latin-1").decode("unicode_escape")
            yield pytest.param(
                raw.encode("latin-1").decode("utf-8").split(","),
                expected.split(","),
                "" if message == "-" else message,
                id=name,
            )


def _residues(rows):
    return [row.replace("-", "") for row in rows]


@pytest.mark.parametrize("sequences, expected, message", list(_rules()))
def test_input_rules(sequences, expected, message, tmp_path):
    path = tmp_path / "in.fa"
    text = "".join(f">s{i}\n{s}\n" for i, s in enumerate(sequences))
    path.write_bytes(text.encode("utf-8"))
    out = tmp_path / "out.fa"

    calls = {
        "list": lambda: kalign.align(sequences),
        "file": lambda: kalign.align_from_file(str(path)).sequences,
    }
    for how, call in calls.items():
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            if expected == ["ERROR"]:
                with pytest.raises((ValueError, RuntimeError)) as exc:
                    call()
                text = str(exc.value)
                # the exception of Python's own argument checks
                assert how != "list" or exc.type is ValueError
            else:
                assert _residues(call()) == expected, how
                text = "\n".join(str(w.message) for w in caught)
        assert message in text, how
        assert message or "Removed" not in text, how

    p = subprocess.run(
        [sys.executable, "-m", "kalign.cli", "-i", str(path), "-o", str(out)],
        capture_output=True,
        text=True,
    )
    assert (p.returncode != 0) == (expected == ["ERROR"]), p.stderr
    assert message in p.stderr
    if p.returncode == 0:
        assert _residues(kalign.io.read_fasta(out)) == expected


NAMES = ["a CLUSTAL W kinase", "a second", "b\ttab", "a_2"]
ROWS = ["--MKTAYIAKQR", "GSMKTAYI-KQR", "--MKTAYIAK--", "--mktayiakqr"]


@pytest.mark.parametrize("fmt", ["fasta", "msf", "clustal", "stockholm", "phylip"])
def test_written_alignment(fmt, tmp_path, monkeypatch):
    """Every format is written without Biopython and holds the same rows."""
    monkeypatch.setitem(sys.modules, "Bio", None)
    path = tmp_path / "out"
    if fmt in ("fasta", "phylip"):
        kalign.write_alignment(ROWS, str(path), format=fmt, ids=NAMES)
    else:
        with pytest.warns(UserWarning, match="1 duplicates"):
            kalign.write_alignment(ROWS, str(path), format=fmt, ids=NAMES)

    if fmt == "stockholm":
        lines = path.read_text().splitlines()
        assert lines[0] == "# STOCKHOLM 1.0" and lines[-1] == "//"
        assert [line.split() for line in lines[1:-1]] == [
            [n, r] for n, r in zip(["a", "a_3", "b", "a_2"], ROWS)
        ]
    elif fmt == "phylip":
        lines = path.read_text().splitlines()
        assert lines[0].split() == ["4", "12"]
        assert [line[10:] for line in lines[1:]] == ROWS
        assert [line[:10] for line in lines[1:]] == [n[:10].ljust(10) for n in NAMES]
    else:
        rows, ids = kalign.io.read_sequences(path)
        assert rows == ROWS
        assert ids == (
            ["a", "a", "b", "a_2"] if fmt == "fasta" else ["a", "a_3", "b", "a_2"]
        )


def test_write_to_handle_equals_file(tmp_path):
    for fmt in ("fasta", "clustal", "stockholm", "phylip"):
        path = tmp_path / fmt
        kalign.write_alignment(ROWS, str(path), format=fmt, ids=["a", "b", "c", "d"])
        with open(tmp_path / "handle", "w") as handle:
            kalign.write_alignment(ROWS, handle, format=fmt, ids=["a", "b", "c", "d"])
        assert (tmp_path / "handle").read_text() == path.read_text()


def test_bad_rows_and_names_raise(tmp_path):
    path = str(tmp_path / "out")
    for fmt in ("fasta", "msf", "clustal", "stockholm", "phylip"):
        with pytest.raises(ValueError, match="same length"):
            kalign.write_alignment(["ACG", "AC"], path, format=fmt)
        with pytest.raises(ValueError, match="line break"):
            kalign.write_alignment(["ACG", "AC-"], path, format=fmt, ids=["a", "b\nc"])
    with pytest.raises(ValueError, match="not unique"):
        kalign.write_alignment(
            ["ACG", "AC-"], path, format="phylip", ids=["sequence_10", "sequence_11"]
        )


def test_add_opens_columns_and_keeps_residues(tmp_path):
    existing = ["MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAK-RQISFVKSHFSRQ"]
    added = ["GSHMKTAYIAWWWWWWKQRQISFVKSHFSRQLEHH", "MKTAYIAWWWWWWKQRQISFVKSHF"]
    kalign.write_alignment(existing, str(tmp_path / "e.fa"))
    (tmp_path / "n.fa").write_text(f">x\n{added[0]}\n>y\n{added[1]}\n")
    kalign.add_to_alignment(
        str(tmp_path / "e.fa"), str(tmp_path / "n.fa"), str(tmp_path / "o.fa")
    )
    assert kalign.io.read_fasta(tmp_path / "o.fa") == [
        "---MKTAYIA------KQRQISFVKSHFSRQ----",
        "---MKTAYIA------K-RQISFVKSHFSRQ----",
        "GSHMKTAYIAWWWWWWKQRQISFVKSHFSRQLEHH",
        "---MKTAYIAWWWWWWKQRQISFVKSHF-------",
    ]


def test_same_alignment_from_list_and_file():
    """Also when sequences of equal length have names in another order."""
    path = str(DATA / "BB40023.tfa")
    assert (
        kalign.align(kalign.io.read_fasta(path))
        == kalign.align_from_file(path).sequences
    )


def test_compare_says_why_it_failed(tmp_path):
    (tmp_path / "r.fa").write_text(">a\nMKTAYIAKQR\n>b\nMKTA--AKQR\n")
    (tmp_path / "t.fa").write_text(">a\nMKTAYIAKQR\n>b\nMKTAAKQR\n")
    for compare in (kalign.compare, kalign.compare_detailed):
        with pytest.raises(RuntimeError, match="test alignment is not aligned"):
            compare(str(tmp_path / "r.fa"), str(tmp_path / "t.fa"))


def test_warnings_as_errors():
    """A warning turned into an error must not leak or crash."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(3):
            with pytest.raises(UserWarning, match="Removed 1 character"):
                kalign.align(["MKTAYIAKQR*", "MKTAYIKQR"])


def test_gap_penalties_match_command_line(tmp_path):
    """Each gap penalty reaches the alignment: it changes the result, in the
    same way as the option of the command line."""
    sequences = ["STSHSEPT", "TYQSANCT", "LSTSHVLAYCT"]
    path = tmp_path / "in.fa"
    path.write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(sequences)))
    out = tmp_path / "out.fa"
    default = kalign.align(sequences)
    for option, flag, value in [
        ("gap_open", "--gpo", 2.0),
        ("gap_extend", "--gpe", 5.0),
        ("terminal_gap_extend", "--tgpe", 5.0),
    ]:
        rows = kalign.align(sequences, **{option: value})
        assert rows != default, option
        command = [sys.executable, "-m", "kalign.cli", "-i", str(path)]
        subprocess.run(command + ["-o", str(out), flag, str(value)], check=True)
        assert kalign.io.read_fasta(out) == rows, option


def test_threads_do_not_change_the_alignment():
    sequences = ["ATCGATCGATCG", "ATCGTCGATCG", "ATCGATCATCG", "ATCGATCGAGATCG"]
    one = kalign.align(sequences, seq_type="dna", n_threads=1)
    assert kalign.align(sequences, seq_type="dna", n_threads=2) == one


def test_generate_test_sequences():
    sequences = kalign.generate_test_sequences(
        n_seq=5, n_obs=3, dna=True, length=30, seed=42
    )
    assert len(sequences) == 5
    assert all(s and set(s) <= set("ACGT") for s in sequences)
