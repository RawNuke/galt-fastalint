# Author: RawNuke
# Copyright (c) 2026 RawNuke. All rights reserved.

"""The fastalint command line interface. It uses only the standard library."""

import argparse
import json
import sys

from .lint import ALPHABETS, lint_fasta

RULE_CODES = """Rule codes:
  no-header (error): data appears before the first '>' header.
  empty-header (warning): a header has no id after '>'.
  empty-sequence (error): a header has no sequence under it.
  invalid-residue (error): a sequence line has a letter outside the chosen set.
  duplicate-id (warning): two records share the same id.
  blank-line-in-record (warning): a blank line sits between sequence lines."""

EXIT_CODES = """Exit codes:
  0: no errors. Warnings are allowed unless --strict is set.
  1: at least one error. With --strict, at least one warning also gives 1.
  2: usage or input error, such as a file that cannot be read."""


def build_parser():
    parser = argparse.ArgumentParser(
        prog="fastalint",
        usage="python3 -m fastalint [OPTIONS] [FILE]",
        description=(
            "Lint a FASTA file. Report bad residues, empty sequences, "
            "and header problems line by line."
        ),
        epilog=RULE_CODES + "\n\n" + EXIT_CODES,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--alphabet",
        choices=sorted(ALPHABETS) + ["auto"],
        default="dna",
        help=(
            "the residue set to check against: dna, rna, protein, or auto. "
            "Default: dna. 'auto' picks a set per record from its letters."
        ),
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="treat warnings as errors, so any warning gives exit code 1.",
    )
    parser.add_argument(
        "--format",
        choices=["text", "json"],
        default="text",
        help="output format: text or json. Default: text.",
    )
    parser.add_argument(
        "file",
        nargs="?",
        default="-",
        help=(
            "the FASTA file to lint. If omitted or '-', read from standard "
            "input."
        ),
    )
    return parser


def _read_input(path):
    if path == "-":
        return sys.stdin.read()
    with open(path, "r", encoding="utf-8") as handle:
        return handle.read()


def _print_text(issues, summary, strict):
    for issue in issues:
        print(
            "line {line}: {severity}: {code}: {message}".format(**issue)
        )
    if summary["error_count"] == 0 and not (
        strict and summary["warning_count"] > 0
    ):
        print("OK: the FASTA file is valid")


def _print_json(issues, summary):
    payload = {"summary": summary, "issues": issues}
    print(json.dumps(payload, indent=2, sort_keys=False))


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        data = _read_input(args.file)
    except OSError as exc:
        print(
            "fastalint: cannot read '{0}': {1}".format(args.file, exc),
            file=sys.stderr,
        )
        return 2
    issues, summary = lint_fasta(data.splitlines(), args.alphabet)
    issues.sort(key=lambda issue: (issue["line"], issue["code"]))
    if args.format == "json":
        _print_json(issues, summary)
    else:
        _print_text(issues, summary, args.strict)
    if summary["error_count"] > 0 or (
        args.strict and summary["warning_count"] > 0
    ):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
