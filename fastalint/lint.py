# Author: RawNuke
# Copyright (c) 2026 RawNuke. All rights reserved.

"""The lint logic for fastalint. It parses FASTA text and reports issues."""

DNA_RESIDUES = set("ACGT" + "RYSWKMBDHVN")
RNA_RESIDUES = set("ACGU" + "RYSWKMBDHVN")
PROTEIN_RESIDUES = set("ACDEFGHIKLMNPQRSTVWYBZXJ" + "*")
GAP = "-"

ALPHABETS = {
    "dna": DNA_RESIDUES,
    "rna": RNA_RESIDUES,
    "protein": PROTEIN_RESIDUES,
}

PROTEIN_TRIGGERS = set("EFILPQXZJO")


def detect_alphabet(letters):
    """Pick an alphabet from sequence letters. The rule matches the brief."""
    upper = letters.upper()
    if any(letter in PROTEIN_TRIGGERS for letter in upper):
        return "protein"
    if "U" in upper and "T" not in upper:
        return "rna"
    return "dna"


def _empty_sequence_message(record_id):
    if record_id is None:
        return "header has no sequence"
    return "record '{0}' has no sequence".format(record_id)


def lint_fasta(lines, alphabet):
    """Lint FASTA text. Return (issues, summary).

    lines: the text split into lines, without line endings.
    alphabet: 'dna', 'rna', 'protein', or 'auto'.
    issues: a list of dicts with line, severity, code, and message.
    summary: a dict with record_count, residue_count, alphabet,
    error_count, and warning_count.
    """
    issues = []
    records = []
    seen_ids = {}
    first_header_seen = False
    current = None
    pending_blank_lines = []

    for line_no, text in enumerate(lines, 1):
        if text.startswith(">"):
            first_header_seen = True
            pending_blank_lines = []
            if current is not None and current["residue_count"] == 0:
                issues.append(
                    {
                        "line": current["header_line"],
                        "severity": "error",
                        "code": "empty-sequence",
                        "message": _empty_sequence_message(current["id"]),
                    }
                )
            tokens = text[1:].split()
            record_id = tokens[0] if tokens else None
            if record_id is None:
                issues.append(
                    {
                        "line": line_no,
                        "severity": "warning",
                        "code": "empty-header",
                        "message": "header has no id after '>'",
                    }
                )
            elif record_id in seen_ids:
                issues.append(
                    {
                        "line": line_no,
                        "severity": "warning",
                        "code": "duplicate-id",
                        "message": "duplicate id: '{0}'".format(record_id),
                    }
                )
            else:
                seen_ids[record_id] = line_no
            current = {
                "header_line": line_no,
                "id": record_id,
                "sequence_lines": [],
                "residue_count": 0,
                "letters": "",
            }
            records.append(current)
        elif text.strip() == "":
            if current is not None:
                pending_blank_lines.append(line_no)
        else:
            if not first_header_seen:
                issues.append(
                    {
                        "line": line_no,
                        "severity": "error",
                        "code": "no-header",
                        "message": "data before the first '>' header",
                    }
                )
                continue
            for blank_line_no in pending_blank_lines:
                if current["sequence_lines"]:
                    issues.append(
                        {
                            "line": blank_line_no,
                            "severity": "warning",
                            "code": "blank-line-in-record",
                            "message": "blank line between sequence lines",
                        }
                    )
            pending_blank_lines = []
            current["sequence_lines"].append((line_no, text))
            non_gap = [letter for letter in text if letter != GAP]
            current["residue_count"] += len(non_gap)
            current["letters"] += "".join(non_gap)

    if current is not None and current["residue_count"] == 0:
        issues.append(
            {
                "line": current["header_line"],
                "severity": "error",
                "code": "empty-sequence",
                "message": _empty_sequence_message(current["id"]),
            }
        )

    residue_count = 0
    for record in records:
        residue_count += record["residue_count"]
        if alphabet == "auto":
            record_alphabet = detect_alphabet(record["letters"])
        else:
            record_alphabet = alphabet
        allowed = ALPHABETS[record_alphabet] | {GAP}
        for line_no, text in record["sequence_lines"]:
            bad_letters = sorted(
                {
                    letter.upper()
                    for letter in text
                    if letter.upper() not in allowed
                }
            )
            if bad_letters:
                issues.append(
                    {
                        "line": line_no,
                        "severity": "error",
                        "code": "invalid-residue",
                        "message": (
                            "invalid residues: " + ", ".join(bad_letters)
                        ),
                    }
                )

    error_count = sum(
        1 for issue in issues if issue["severity"] == "error"
    )
    warning_count = sum(
        1 for issue in issues if issue["severity"] == "warning"
    )
    summary = {
        "record_count": len(records),
        "residue_count": residue_count,
        "alphabet": alphabet,
        "error_count": error_count,
        "warning_count": warning_count,
    }
    return issues, summary
