"""Build 4: the command-line program (CLI).

This ties the three tools together so they can be used from the
terminal, without writing any Python.

Usage:
    python -m protein_research report proteins.fasta
    python -m protein_research translate dna.fasta
    python -m protein_research proteins.fasta      (same as "report")
    python -m protein_research serve [--port 8000]

Commands:
    report      read a protein FASTA file and print, for each record:
                name, length, molecular weight, and the amino-acid
                composition (only the amino acids that are present)
    translate   read a DNA FASTA file and print the protein that
                each DNA record translates into
    serve       start the HTTP JSON API server (see server.py)
"""

import argparse
import sys

from .composition import composition_counts, composition_percentages, molecular_weight
from .sequence import read_fasta
from .translate import translate

COMMANDS = ("report", "translate", "serve")


def _print_report(record):
    """Print the short report for one protein record."""
    sequence = record.sequence
    print(">%s %s" % (record.name, record.description))
    print("  Length: %d amino acids" % len(sequence))
    try:
        weight = molecular_weight(sequence)
    except ValueError as error:
        print("  Error: %s" % error)
        return
    print("  Molecular weight: %.2f Da" % weight)
    counts = composition_counts(sequence)
    percentages = composition_percentages(sequence)
    present = [
        (amino_acid, counts[amino_acid])
        for amino_acid in sorted(counts)
        if counts[amino_acid] > 0
    ]
    summary = ", ".join(
        "%s: %d (%.1f%%)" % (amino_acid, count, percentages[amino_acid])
        for amino_acid, count in present
    )
    print("  Composition: %s" % summary)


def _print_translation(record):
    """Print the translation of one DNA record."""
    print(">%s %s" % (record.name, record.description))
    try:
        protein = translate(record.sequence)
    except ValueError as error:
        print("  Error: %s" % error)
        return
    print("  DNA length: %d bases" % len(record.sequence))
    print("  Protein: %s" % protein)


def main(argv=None):
    """Run the command-line program. Returns an exit code."""
    if argv is None:
        argv = sys.argv[1:]
    argv = list(argv)

    # Allow "python -m protein_research file.fasta" as a short way
    # of asking for a report on that file.
    if argv and argv[0] not in COMMANDS and argv[0] not in ("-h", "--help"):
        argv.insert(0, "report")

    parser = argparse.ArgumentParser(
        prog="protein_research",
        description="Small tools for protein sequences (FASTA, "
                    "translation, composition, molecular weight).",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    report_parser = subparsers.add_parser(
        "report", help="print a report for a protein FASTA file"
    )
    report_parser.add_argument("fasta_file", help="path to the FASTA file")

    translate_parser = subparsers.add_parser(
        "translate", help="translate a DNA FASTA file into protein"
    )
    translate_parser.add_argument("fasta_file", help="path to the FASTA file")

    serve_parser = subparsers.add_parser(
        "serve", help="start the HTTP JSON API server"
    )
    serve_parser.add_argument("--port", type=int, default=8000,
                              help="port to listen on (default: 8000)")

    args = parser.parse_args(argv)

    if args.command == "serve":
        # Imported here so the other commands do not pay for it.
        from .server import run

        run(args.port)
        return 0

    try:
        records = read_fasta(args.fasta_file)
    except (OSError, ValueError) as error:
        print("Error: %s" % error, file=sys.stderr)
        return 1

    for record in records:
        if args.command == "report":
            _print_report(record)
        else:
            _print_translation(record)
    return 0


if __name__ == "__main__":
    sys.exit(main())
