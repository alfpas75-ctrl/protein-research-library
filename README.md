A Python library and CLI/API toolkit for protein sequence, structure, and research workflows.

## The builds

The library is one small package, `protein_research`, made of seven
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

### Build 7 — Protein quality: a DIAAS calculator (`protein_research/quality.py`)

DIAAS (Digestible Indispensable Amino Acid Score) is the FAO's
current method for scoring how good a protein is (FAO, 2013,
*Dietary protein quality evaluation in human nutrition*, FAO Food
and Nutrition Paper 92). For each indispensable amino acid, the
calculator compares how many milligrams a person actually absorbs
from 1 gram of the food's protein with how many milligrams the
FAO reference pattern says 1 gram of protein should supply. The
lowest ratio is the score — the amino acid in shortest supply
(the limiting amino acid) caps how much of the protein the body
can use. The score is **not** cut off at 100: a value above 100
is real and means the protein has surplus to complement other
foods.

The calculator takes two inputs, both real data, never guesses:

- an **amino-acid profile** — milligrams of each of the 11 needed
  amino acids per gram of protein (`load_profiles(path)` reads
  the CSV format built from the USDA FoodData Central SR Legacy
  dataset);
- **digestibility coefficients** — how much of each amino acid is
  actually absorbed, either one fraction for all of them or one
  per amino acid (`load_digestibility_sets(path)` reads sets that
  carry their kind and source, so a calculated score can always
  say what its inputs were).

If an amino acid or a coefficient is missing, the calculator
raises an error naming the missing input. A score only exists
when every input exists — so every score this tool produces is
labelled by its provenance, and foods without the inputs get
"cannot calculate", never an invented number.

```python
from protein_research import diaas

result = diaas(profile, digestibility)
result["score"]        # the DIAAS, uncapped
result["limiting_aa"]  # the amino-acid group that sets the score
result["ratios"]       # every group's ratio, for checking
```

Two amino-acid groups are scored as pairs, because the body can
convert within the pair: SAA (methionine + cystine) and AAA
(phenylalanine + tyrosine), each part multiplied by its own
digestibility before the pair is added. Three FAO reference
patterns are included (infant 0–6 months, child 6 months–3
years, over 3 years); the child pattern is the default because
nearly all published DIAAS values were calculated with it.

**How it was checked.** Fed a published study's own amino-acid
profiles and digestibility coefficients (Mathai et al., 2017),
the calculator reproduces that study's published DIAAS values to
within 0.4 on all 8 checks. Applied to FoodData Central profiles
of 1,724 plant foods, it calculated scores for 225 of them; the
other 1,499 lack a complete profile (988) or a digestibility
coefficient (511) and are reported as "cannot calculate", with
the missing input named.

### Build 8 — Protein properties (`protein_research/properties.py`, plus one addition to `composition.py`)

The standard physical properties a protein tool reports for a
sequence. Each one follows its published method, and each data
table in the code names its source.

- `isoelectric_point(sequence)` — the pH where the protein's net
  charge is zero, found by bisection on the net charge. Uses the
  **EMBOSS pKa set** (N-terminus 8.6, C-terminus 3.6, D 3.9,
  E 4.1, H 6.5, C 8.5, Y 10.1, K 10.8, R 12.5, from the iep
  program's Epk.dat). Published pKa sets differ, so the set is
  named wherever the number is used.
- `extinction_coefficient(sequence)` — how strongly the protein
  absorbs at 280 nm, in M⁻¹cm⁻¹, by the Gill & von Hippel method
  with the constants fitted by Pace et al. (1995) that ExPASy
  ProtParam uses: Trp 5500, Tyr 1490, cystine 125. Returns both
  `"reduced"` (cysteines free) and `"oxidised"` (every cysteine
  paired into a disulfide), because a sequence alone cannot say
  which state the protein is in.
- `gravy(sequence)` — the GRAVY score: the mean of the
  Kyte & Doolittle (1982) hydropathy values over the sequence.
  Positive = water-avoiding on average, negative = water-loving.
- `instability_index(sequence)` — the Guruprasad et al. (1990)
  instability index: the DIWV weights of all neighbouring pairs,
  summed and scaled by length, `(10 / L) × Σ DIWV`. Below 40
  predicts a stable protein, 40 and above an unstable one. The
  full 400-value DIWV table is included as data, taken from the
  Biopython project's tabulation of the published values and
  cross-checked against a second copy and independently
  published spot values; as a further check, the function
  reproduces Biopython's documented example value (41.98) for
  its example sequence.
- `monoisotopic_molecular_weight(sequence)` (in
  `composition.py`) — the same weighing as Build 3, but with
  monoisotopic masses (most abundant isotope only, e.g. the
  Unimod table): residue masses plus one water of 18.010565 Da.
  Always a little lighter than the average-mass weight, and the
  number a high-resolution mass spectrometer reports.

```python
from protein_research import (
    isoelectric_point, extinction_coefficient, gravy,
    instability_index, monoisotopic_molecular_weight,
)

isoelectric_point("A")            # about 6.1 (EMBOSS pKa set)
extinction_coefficient("WY")      # {'reduced': 6990, 'oxidised': 6990}
gravy("AG")                       # 0.7
monoisotopic_molecular_weight("A")  # 89.047675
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
numbers, not against itself. The same holds for the newer builds:
the structure tests count the example PDB file's atoms, residues,
and chains by hand and compute its centre and radius of gyration
from coordinates written out in the test, and the API tests start
the real HTTP server on a free port and make real requests to it.
The quality tests likewise compute their expected DIAAS values by
hand from small profiles written out in the test file, and the
property tests work their pI, extinction, GRAVY, instability and
monoisotopic expectations out by hand from the published data
written into the test file — plus one external check: the
instability index of Biopython's documented example sequence
must come out at its published 41.98.
