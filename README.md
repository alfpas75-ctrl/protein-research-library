A Python library and CLI/API toolkit for protein sequence, structure, and research workflows.

## The builds

The library is one small package, `protein_research`, made of five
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

### Build 5 — Structure: reading PDB files (`protein_research/structure.py`)

A PDB file says where a protein's atoms are in space. This tool
reads the `ATOM` lines of a PDB file (it ignores `HETATM` lines —
water and other non-protein records — and says so in its docstring).

- `read_pdb(path)` returns a structure: a list of atoms, each with
  a name, residue name, chain, residue number, and x/y/z
  coordinates.
- `chains(structure)`, `count_atoms(structure)`,
  `count_residues(structure)`, and `count_chains(structure)`
  describe its shape in numbers.
- `sequence_from_structure(structure, "A")` gives the one-letter
  sequence of one chain, using the three-letter → one-letter table
  for the 20 standard amino acids.
- `distance(atom1, atom2)`, `centroid(structure)`, and
  `radius_of_gyration(structure)` are the basic geometry: how far
  apart two atoms are, where the centre is, and how spread out
  the structure is.

A tiny hand-written example, with coordinates chosen so the
measurements can be checked by hand, is in
`examples/example_structure.pdb` (6 atoms, 2 chains; the distance
between its first two atoms is exactly 5.0 angstroms — a 3-4-5
triangle).

### Build 6 — The API (`protein_research/api.py` and `protein_research/server.py`)

The API is the same library, offered two ways for programs
(rather than people) to use.

**From Python** — functions that return plain dictionaries
(JSON-ready). Bad input raises the library's own `ValueError`
with the library's own message:

```python
from protein_research import report, translate_dna, composition_of

report("ACDE")            # {'length': 4, 'molecular_weight': ...,
                          #  'composition_percentages': {...}}
translate_dna("ATGTTT")   # {'protein': 'MF'}
composition_of("AAG")     # {'composition_counts': {...},
                          #  'composition_percentages': {...}}
```

**Over HTTP** — a small JSON server built only on Python's
standard library (`http.server`), so nothing extra is installed:

```bash
python -m protein_research serve              # port 8000
python -m protein_research serve --port 8123  # or choose a port
```

| Request | Body | Answer |
| --- | --- | --- |
| `GET /health` | — | `{"status": "ok"}` |
| `POST /translate` | `{"dna": "ATGTTT"}` | `{"protein": "MF"}` |
| `POST /weight` | `{"sequence": "ACDE"}` | `{"molecular_weight": ...}` |
| `POST /report` | `{"sequence": "ACDE"}` | the `report(...)` dictionary |

`/translate` also accepts `"to_stop": true`. Wrong input (bad
JSON, a missing field, an invalid sequence) gets HTTP 400 with a
JSON `{"error": "..."}` message; an unknown path gets HTTP 404.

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
numbers, not against itself. The same holds for the newer builds:
the structure tests count the example PDB file's atoms, residues,
and chains by hand and compute its centre and radius of gyration
from coordinates written out in the test, and the API tests start
the real HTTP server on a free port and make real requests to it.
