"""Build 1: sequence basics and FASTA files.

FASTA is the most common file format for biological sequences.
A FASTA file looks like this:

    >insulin human
    MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKT
    RRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN

Each record starts with a header line that begins with ">".
The first word after ">" is the record's name, the rest of the line
is a description. The sequence follows on one or more lines until
the next header (or the end of the file).

This module can:
  - read a FASTA file into a list of records (read_fasta)
  - check that a sequence only uses allowed letters (validate_sequence)
  - report the length of a sequence (just len(record.sequence))
  - count bases and letters, and the GC content of DNA (gc_content)
"""

# The 20 standard amino acids, written with their one-letter codes.
PROTEIN_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"

# The 4 standard DNA bases.
DNA_ALPHABET = "ACGT"


class FastaRecord:
    """One record from a FASTA file: a name, a description, a sequence."""

    def __init__(self, name, description, sequence):
        self.name = name
        self.description = description
        self.sequence = sequence

    def __repr__(self):
        return "FastaRecord(name=%r, length=%d)" % (self.name, len(self.sequence))

    def __len__(self):
        return len(self.sequence)


def read_fasta(path):
    """Read a FASTA file and return a list of FastaRecord objects.

    The sequence letters are converted to upper case, and blank lines
    are ignored. Raises ValueError with a clear message if the file
    is empty or if sequence letters appear before the first header.
    """
    records = []
    name = None
    description = ""
    sequence_parts = []

    def save_record():
        # Store the record we have been collecting, if there is one.
        if name is not None:
            records.append(FastaRecord(name, description, "".join(sequence_parts)))

    with open(path, "r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue  # skip blank lines
            if line.startswith(">"):
                save_record()
                header = line[1:].strip()
                if not header:
                    raise ValueError(
                        "Line %d: FASTA header is empty (nothing after '>')."
                        % line_number
                    )
                parts = header.split(None, 1)
                name = parts[0]
                description = parts[1] if len(parts) > 1 else ""
                sequence_parts = []
            else:
                if name is None:
                    raise ValueError(
                        "Line %d: sequence letters found before the first "
                        "'>' header line." % line_number
                    )
                sequence_parts.append(line.upper())
    save_record()

    if not records:
        raise ValueError("No FASTA records found in file: %s" % path)
    return records


def validate_sequence(sequence, alphabet=PROTEIN_ALPHABET, kind="protein"):
    """Check that a sequence only uses letters from the given alphabet.

    Returns the sequence in upper case if it is valid.
    Raises ValueError naming the bad letters and where they are,
    so the problem is easy to find and fix.
    """
    sequence = sequence.upper()
    bad = {}
    for position, letter in enumerate(sequence, start=1):
        if letter not in alphabet:
            bad.setdefault(letter, []).append(position)
    if bad:
        details = ", ".join(
            "'%s' at position(s) %s" % (letter, ", ".join(map(str, positions)))
            for letter, positions in sorted(bad.items())
        )
        raise ValueError(
            "Invalid %s sequence: found %s. Allowed letters are: %s"
            % (kind, details, ", ".join(alphabet))
        )
    if not sequence:
        raise ValueError("Invalid %s sequence: the sequence is empty." % kind)
    return sequence


def gc_content(dna_sequence):
    """Return the GC content of a DNA sequence as a percentage (0-100).

    GC content is the share of G and C bases in the sequence.
    """
    dna_sequence = validate_sequence(dna_sequence, DNA_ALPHABET, kind="DNA")
    gc_count = dna_sequence.count("G") + dna_sequence.count("C")
    return 100.0 * gc_count / len(dna_sequence)
