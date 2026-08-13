# fastalint

<!--
Author: RawNuke
Copyright (c) 2026 RawNuke. All rights reserved.
-->

fastalint is a zero-dependency FASTA linter. It reads a FASTA file and
reports exactly which line and which character is wrong. It uses only the
Python standard library. It needs no third-party packages.

## What it does

- It finds invalid residue letters in sequence lines.
- It finds headers with no sequence under them.
- It finds data before the first header.
- It finds headers with no id, duplicate ids, and blank lines in records.
- It prints one issue per line, sorted by line number.
- It exits with a code that a CI pipeline can check.

## Install

No install step is required to run it from the source folder. Run it as a
module:

```
python3 -m fastalint [OPTIONS] [FILE]
```

## Usage

```
python3 -m fastalint example.fa
cat example.fa | python3 -m fastalint
python3 -m fastalint --alphabet auto example.fa
python3 -m fastalint --strict example.fa
python3 -m fastalint --format json example.fa
```

Options:

- `--alphabet {dna,rna,protein,auto}`. Choose the residue set. The default
  is `dna`. The value `auto` picks a set per record from its letters.
- `--strict`. Treat warnings as errors. Any warning then gives exit code 1.
- `--format {text,json}`. Choose the output format. The default is `text`.
- `-h`, `--help`. Print usage, the rule codes, and the exit codes.

If FILE is omitted or is `-`, the tool reads from standard input.

## Residue sets

A gap `-` is allowed in every set. Checks are case-insensitive.

- DNA: A C G T R Y S W K M B D H V N
- RNA: A C G U R Y S W K M B D H V N
- protein: A C D E F G H I K L M N P Q R S T V W Y B Z X J plus `*` (stop)

## The auto rule

The value `auto` picks a set per record. The rule is:

1. If any letter is E F I L P Q X Z J O, use protein.
2. Else, if the sequence has U and no T, use rna.
3. Else, use dna.

## Rule codes

| Code | Severity | Meaning |
| --- | --- | --- |
| `no-header` | error | Data appears before the first `>` header. |
| `empty-header` | warning | A header has no id after `>`. |
| `empty-sequence` | error | A header has no sequence under it. |
| `invalid-residue` | error | A sequence line has a letter outside the chosen set. |
| `duplicate-id` | warning | Two records share the same id. |
| `blank-line-in-record` | warning | A blank line sits between sequence lines. |

## Exit codes

- `0`: no errors. Warnings are allowed unless `--strict` is set.
- `1`: at least one error. With `--strict`, at least one warning also gives 1.
- `2`: usage or input error, such as a file that cannot be read.

## Real example

The file `example.fa`:

```
>alpha kinase domain
MEEPQSDPSV
>beta
ACGTZ
```

The command:

```
python3 -m fastalint example.fa
```

The output:

```
line 2: error: invalid-residue: invalid residues: E, P, Q
line 4: error: invalid-residue: invalid residues: Z
```

Exit code 1.

The JSON format prints one object. The object holds a `summary` with
`record_count`, `residue_count`, `alphabet`, `error_count`, and
`warning_count`. The object holds an `issues` list sorted by line then code.
Each issue has `line`, `severity`, `code`, and `message`. For `--alphabet
auto`, the summary `alphabet` is `auto`.

## Limits

- The tool checks structure and residue letters only. It does not translate,
  align, or reverse-complement sequences.
- The tool reads plain FASTA text. It does not read gzip or FASTQ files.
- Residue counting counts characters other than gaps. It does not compute
  GC content.
- The tool only reports. It never edits or rewrites the file.
- The tool needs no network access. It writes nothing except stdout and
  stderr.

## Development

Run the test suite:

```
python3 -m pytest
```

The suite turns every acceptance test in the brief into a real test.
