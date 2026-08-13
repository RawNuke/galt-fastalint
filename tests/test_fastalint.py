# Author: RawNuke
# Copyright (c) 2026 RawNuke. All rights reserved.

import json
import subprocess
import sys
from pathlib import Path

import pytest

WORKSPACE = Path(__file__).resolve().parents[1]

VALID_DNA = ">seq1\nACGTACGT\n"
INVALID_RESIDUE = ">seq1\nACGTZQ\n"
PROTEIN_SEQ = ">p\nMEEPQSDPSV\n"
RNA_SEQ = ">r\nACGU\n"
RNA_WITH_T = ">r\nACGT\n"
AUTO_PROTEIN = ">p\nMEEPQS\n"
AUTO_RNA = ">r\nACGUACGU\n"
AUTO_DNA = ">d\nACGTACGT\n"
NO_HEADER = "ACGT\n"
EMPTY_HEADER = ">\nACGT\n"
EMPTY_SEQUENCE = ">seq1\n>seq2\n"
DUPLICATE_ID = ">seq1\nACGT\n>seq1\nACGT\n"
BLANK_IN_RECORD = ">seq1\nACGT\n\nACGT\n"
LOWER_GAP = ">seq1\nacgt-ACGT\n"
OK_LINE = "OK: the FASTA file is valid"


def run_fastalint(args, stdin_text=None):
    return subprocess.run(
        [sys.executable, "-m", "fastalint"] + args,
        capture_output=True,
        text=True,
        input=stdin_text,
        cwd=str(WORKSPACE),
        timeout=60,
    )


@pytest.fixture
def fasta_file(tmp_path):
    def _write(text, name="input.fa"):
        path = tmp_path / name
        path.write_text(text)
        return path

    return _write


def test_valid_dna(fasta_file):
    path = fasta_file(VALID_DNA)
    result = run_fastalint([str(path)])
    assert result.returncode == 0
    assert OK_LINE in result.stdout
    assert "error" not in result.stdout


def test_invalid_residue(fasta_file):
    path = fasta_file(INVALID_RESIDUE)
    result = run_fastalint([str(path)])
    assert result.returncode == 1
    assert "line 2: error: invalid-residue:" in result.stdout
    assert "Z" in result.stdout
    assert "Q" in result.stdout
    assert OK_LINE not in result.stdout


def test_protein_alphabet(fasta_file):
    path = fasta_file(PROTEIN_SEQ)
    result = run_fastalint(["--alphabet", "protein", str(path)])
    assert result.returncode == 0
    assert OK_LINE in result.stdout


def test_rna_alphabet(fasta_file):
    path = fasta_file(RNA_SEQ)
    result = run_fastalint(["--alphabet", "rna", str(path)])
    assert result.returncode == 0
    assert OK_LINE in result.stdout

    path_t = fasta_file(RNA_WITH_T, name="with_t.fa")
    result_t = run_fastalint(["--alphabet", "rna", str(path_t)])
    assert result_t.returncode == 1
    assert "invalid-residue" in result_t.stdout
    assert "T" in result_t.stdout


def test_auto_detection(fasta_file):
    for text, name in [
        (AUTO_PROTEIN, "protein.fa"),
        (AUTO_RNA, "rna.fa"),
        (AUTO_DNA, "dna.fa"),
    ]:
        path = fasta_file(text, name)
        result = run_fastalint(["--alphabet", "auto", str(path)])
        assert result.returncode == 0, name
        assert OK_LINE in result.stdout, name


def test_no_header(fasta_file):
    path = fasta_file(NO_HEADER)
    result = run_fastalint([str(path)])
    assert result.returncode == 1
    assert "line 1: error: no-header:" in result.stdout
    assert OK_LINE not in result.stdout


def test_empty_header(fasta_file):
    path = fasta_file(EMPTY_HEADER)
    result = run_fastalint([str(path)])
    assert result.returncode == 0
    assert "line 1: warning: empty-header:" in result.stdout
    assert OK_LINE in result.stdout


def test_empty_sequence(fasta_file):
    path = fasta_file(EMPTY_SEQUENCE)
    result = run_fastalint([str(path)])
    assert result.returncode == 1
    assert "line 1: error: empty-sequence:" in result.stdout
    assert OK_LINE not in result.stdout


def test_duplicate_id(fasta_file):
    path = fasta_file(DUPLICATE_ID)
    result = run_fastalint([str(path)])
    assert result.returncode == 0
    assert "line 3: warning: duplicate-id:" in result.stdout
    assert OK_LINE in result.stdout


def test_blank_line_in_record(fasta_file):
    path = fasta_file(BLANK_IN_RECORD)
    result = run_fastalint([str(path)])
    assert result.returncode == 0
    assert "line 3: warning: blank-line-in-record:" in result.stdout
    assert OK_LINE in result.stdout


def test_lowercase_and_gap(fasta_file):
    path = fasta_file(LOWER_GAP)
    result = run_fastalint([str(path)])
    assert result.returncode == 0
    assert OK_LINE in result.stdout


def test_strict_mode(fasta_file):
    path = fasta_file(BLANK_IN_RECORD)
    result_plain = run_fastalint([str(path)])
    assert result_plain.returncode == 0
    assert OK_LINE in result_plain.stdout

    result_strict = run_fastalint(["--strict", str(path)])
    assert result_strict.returncode == 1
    assert OK_LINE not in result_strict.stdout


def test_json_shape_and_stdin():
    result = run_fastalint(["--format", "json"], stdin_text=VALID_DNA)
    assert result.returncode == 0
    payload = json.loads(result.stdout)
    assert set(payload.keys()) == {"summary", "issues"}
    summary = payload["summary"]
    assert set(summary.keys()) == {
        "record_count",
        "residue_count",
        "alphabet",
        "error_count",
        "warning_count",
    }
    assert summary == {
        "record_count": 1,
        "residue_count": 8,
        "alphabet": "dna",
        "error_count": 0,
        "warning_count": 0,
    }
    assert payload["issues"] == []

    messy = ">seq1\nACGT\n\nACGTZ\n"
    result_messy = run_fastalint(["--format", "json"], stdin_text=messy)
    assert result_messy.returncode == 1
    issues = json.loads(result_messy.stdout)["issues"]
    issue_keys = {"line", "severity", "code", "message"}
    assert all(set(issue.keys()) == issue_keys for issue in issues)
    lines_and_codes = [(issue["line"], issue["code"]) for issue in issues]
    assert lines_and_codes == sorted(lines_and_codes)
    assert issues[0]["code"] == "blank-line-in-record"
    assert issues[0]["line"] == 3
    assert issues[1]["code"] == "invalid-residue"
    assert issues[1]["line"] == 4


def test_help_lists_rules_and_exit_codes():
    result = run_fastalint(["--help"])
    assert result.returncode == 0
    for code in [
        "no-header",
        "empty-header",
        "empty-sequence",
        "invalid-residue",
        "duplicate-id",
        "blank-line-in-record",
    ]:
        assert code in result.stdout
    assert "Exit codes" in result.stdout
    assert "0" in result.stdout
    assert "1" in result.stdout
    assert "2" in result.stdout


def test_missing_file_exits_2(tmp_path):
    missing = tmp_path / "missing.fa"
    result = run_fastalint([str(missing)])
    assert result.returncode == 2
    assert result.stderr.strip() != ""
