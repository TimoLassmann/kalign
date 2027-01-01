"""
Malformed input must raise a Python exception that says why, never crash the
interpreter. Each case runs in a subprocess so that a crash fails the test
instead of killing the test run.
"""

import subprocess
import sys
import textwrap

import pytest


def run_case(code):
    """Run `code` in a fresh interpreter; return (exit status, last output line)."""
    prog = textwrap.dedent(
        """
        import warnings
        warnings.simplefilter("ignore")
        import kalign
        try:
            result = CODE
            print("RETURNED", len(result))
        except Exception as e:
            print("RAISED", type(e).__name__, str(e))
        """
    ).replace("CODE", code)
    p = subprocess.run(
        [sys.executable, "-c", prog], capture_output=True, text=True, timeout=120
    )
    lines = p.stdout.strip().splitlines()
    return p.returncode, (lines[-1] if lines else "")


@pytest.fixture
def bad_files(tmp_path):
    files = {
        "empty": "",
        "header_only": ">a\n",
        "one": ">a\nACGTACGT\n",
        "no_header": "ACGTACGT\nACGTTCGT\n",
        "binary": None,
        "empty_seq": ">a\n\n>b\nACGTACGT\n>c\nACGTTCGT\n",
    }
    paths = {}
    for name, text in files.items():
        p = tmp_path / f"{name}.fa"
        if text is None:
            p.write_bytes(bytes(range(256)) * 8)
        else:
            p.write_text(text)
        paths[name] = str(p)
    return paths


@pytest.mark.parametrize(
    "name, message",
    [
        ("empty", "no sequences found"),
        ("header_only", "Only 1 sequence was found"),
        ("one", "Only 1 sequence was found"),
        ("no_header", "not FASTA, MSF or Clustal format"),
        ("binary", "not FASTA, MSF or Clustal format"),
    ],
)
@pytest.mark.parametrize("mode", ["fast", "accurate"])
def test_bad_file_raises_with_reason(bad_files, name, message, mode):
    rc, out = run_case(f"kalign.align_from_file({bad_files[name]!r}, mode={mode!r})")
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED RuntimeError"), out
    assert message in out, out


@pytest.mark.parametrize("mode", ["fast", "accurate"])
def test_empty_sequence_in_file_raises(bad_files, mode):
    rc, out = run_case(
        f"kalign.align_from_file({bad_files['empty_seq']!r}, mode={mode!r}).sequences"
    )
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED") and "Sequence 1 (a) contains no residues" in out


def test_file_to_file_bad_input_raises(bad_files, tmp_path):
    out_path = str(tmp_path / "out.fa")
    rc, out = run_case(f"kalign.align_file_to_file({bad_files['one']!r}, {out_path!r})")
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED RuntimeError") and "Only 1 sequence" in out, out


def test_unwritable_output_raises(tmp_path):
    good = tmp_path / "ok.fa"
    good.write_text(">a\nACGTACGT\n>b\nACGTTCGT\n")
    bad_out = str(tmp_path / "no" / "such" / "dir" / "out.fa")
    rc, out = run_case(f"kalign.align_file_to_file({str(good)!r}, {bad_out!r})")
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED") and "Could not open output file" in out, out


@pytest.mark.parametrize("mode", ["fast", "accurate"])
def test_non_ascii_sequence_raises(mode):
    rc, out = run_case(
        f"kalign.align(['ACGT\\u00c4CGT', 'ACGTACGT', 'ACGTTT'], mode={mode!r})"
    )
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED ValueError") and "non-ASCII" in out, out


# Input that once crashed Kalign (segmentation fault or memory corruption);
# the fuzz corpus in tests/fuzz/corpus covers the same cases in C.
OK_FASTA = ">a\nACGTACGT\n>b\nACGTTCGT\n"


@pytest.fixture
def odd_files(tmp_path):
    files = {
        "ok": OK_FASTA.encode(),
        "semi_lead": b";comment\n;~key: value\n" + OK_FASTA.encode(),
        "semi_bare": b";\n" + OK_FASTA.encode(),
        "semi_inside": b">a\n;comment\nACGT\n;more\nACGT\n>b\n;x\nACGTTCGT\n;end\n",
        "dash_lead": b"--\n" + OK_FASTA.encode(),
        "bom": b"\xef\xbb\xbf" + OK_FASTA.encode(),
        "non_ascii": b">a\nACGT\xc3\xa9ACGT\n>b\nACGTTCGT\n",
        "clustal_header_only": b"CLUSTAL W\n\n",
        "msf_extra_rows": (
            b" MSF: 8  Type: N  Check: 0 ..\n\n"
            b" Name: a Len: 8 Check: 0 Weight: 1.0\n"
            b" Name: b Len: 8 Check: 0 Weight: 1.0\n\n//\n\n"
            b"a ACGTACGT\nb ACGTTCGT\nc ACGTACGT\n"
        ),
        "existing_gapless": OK_FASTA.encode(),
        "add_header_only": b">c\n",
        "add_ok": b">c\nACGTACG\n",
    }
    paths = {}
    for name, data in files.items():
        p = tmp_path / f"{name}.fa"
        p.write_bytes(data)
        paths[name] = str(p)
    paths["out"] = str(tmp_path / "out.fa")
    return paths


@pytest.mark.parametrize("name", ["semi_lead", "semi_bare", "semi_inside", "bom"])
@pytest.mark.parametrize("mode", ["fast", "accurate"])
def test_skipped_leading_lines_give_same_alignment(odd_files, name, mode):
    code = (
        f"[kalign.align_from_file({odd_files[name]!r}, mode={mode!r}).sequences, "
        f"kalign.align_from_file({odd_files['ok']!r}, mode={mode!r}).sequences]"
    )
    rc, out = run_case(f"(lambda r: r if r[0] == r[1] else [])({code})")
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out == "RETURNED 2", out


@pytest.mark.parametrize(
    "name, message",
    [
        ("dash_lead", "before encountering its name"),
        ("non_ascii", "non-ASCII byte 0xc3"),
        ("clustal_header_only", "no sequences found"),
        ("msf_extra_rows", "more sequence rows than the 2 names"),
    ],
)
@pytest.mark.parametrize("mode", ["fast", "accurate"])
def test_malformed_file_raises(odd_files, name, message, mode):
    rc, out = run_case(f"kalign.align_from_file({odd_files[name]!r}, mode={mode!r})")
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED RuntimeError"), out
    assert message in out, out


@pytest.mark.parametrize(
    "seqs", [["---", "---", "---"], ["----", "ACGT"], ["ACGT", "...", "ACGA"]]
)
@pytest.mark.parametrize("mode", ["fast", "accurate"])
def test_sequence_without_residues_raises(seqs, mode):
    rc, out = run_case(f"kalign.align({seqs!r}, mode={mode!r})")
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert out.startswith("RAISED ValueError") and "no residues" in out, out


@pytest.mark.parametrize(
    "existing, add, expect",
    [
        ("existing_gapless", "add_ok", "RETURNED"),
        ("ok", "add_header_only", "contains no residues"),
    ],
)
def test_add_to_alignment_edge_cases(odd_files, existing, add, expect):
    rc, out = run_case(
        f"kalign.add_to_alignment({odd_files[existing]!r}, {odd_files[add]!r}, "
        f"{odd_files['out']!r}) or open({odd_files['out']!r}).read().split('>')[1:]"
    )
    assert rc == 0, f"interpreter crashed (status {rc})"
    assert expect in out, out
