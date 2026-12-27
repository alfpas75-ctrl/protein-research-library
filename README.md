A Python library and CLI/API toolkit for protein sequence, structure, and research workflows.

## The first four builds

The library is one small package, `protein_research`, made of three
tools plus a command-line program that ties them together. The code
is written to be read: plain Python, short functions, and a comment
wherever something is not obvious.

### Build 1 — Sequence basics and FASTA (`protein_research/sequence.py`)

FASTA is the standard file format for biological sequences: a header
line starting with `>`, then the sequence on the lines below it.

- `read_fasta(path)` reads a FASTA file (single or multi-record) and
  returns a list of records, each with a `name`, a `description`,
  and a `sequence`.
- `validate_sequence(sequence)` checks that a protein sequence only
  uses the 20 standard amino-acid letters (or, with the DNA alphabet,
  only A, C, G, T). Bad letters are reported with their positions.
- `gc_content(dna)` gives the GC content of a DNA sequence, in percent.

### Build 2 — DNA to protein translation (`protein_research/translate.py`)

- `translate(dna)` translates DNA into protein using the standard
  genetic code. Stop codons become `*`; with `to_stop=True` the
  result ends just before the first stop codon.
- The DNA length must divide exactly by 3. If it does not, a clear
  error is raised instead of silently guessing — a leftover partial
  codon usually means the sequence was cut or copied wrongly.

### Build 3 — Composition and molecular weight (`protein_research/composition.py`)

- `composition_counts(sequence)` counts how many times each of the
  20 amino acids appears; `composition_percentages(sequence)` gives
  each one's share of the whole, in percent.
- `molecular_weight(sequence)` returns the weight in daltons (Da).
  Convention: average isotopic masses; the table stores residue
  masses (each amino acid minus one water, because every peptide
  bond releases one water molecule), so the weight is the sum of
  the residue masses plus one water molecule.

### Build 4 — The command-line program (`protein_research/cli.py`)

Run it from the folder that contains the `protein_research` package:

```bash
# Report on a protein FASTA file: name, length, molecular weight,
# and the amino-acid composition of each record.
python -m protein_research report examples/example_protein.fasta

# Giving just a file name does the same thing.
python -m protein_research examples/example_protein.fasta

# Translate a DNA FASTA file into protein.
python -m protein_research translate examples/example_dna.fasta
```

The same functions can be used from Python:

```python
from protein_research import read_fasta, translate, molecular_weight

records = read_fasta("examples/example_protein.fasta")
print(molecular_weight(records[0].sequence))
print(translate("ATGTTTGCTTGGTAA"))   # -> MFAW*
```

## Running the tests

The tests use only Python's built-in `unittest`, so they run with
plain Python (they can also be collected by `pytest` if it is
installed). From this folder:

```bash
python3 -m unittest discover -s tests -v
```

The expected values in the tests are worked out by hand inside the
test files themselves — for example, the molecular weight of a tiny
peptide is added up from residue masses written out in the test, and
the translation test builds its DNA from a few codons written out in
the test — so the tests check the library against independent
numbers, not against itself.
