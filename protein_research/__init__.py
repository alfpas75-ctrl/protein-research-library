"""protein_research - a small toolkit for protein research.

A Python library and CLI/API toolkit for protein sequence, structure,
and research workflows.

The package has seven small tools, plus a command-line program that
ties them together:

    sequence.py     read FASTA files and check sequences
    translate.py    turn DNA into protein
    composition.py  amino-acid composition and molecular weight
    structure.py    read PDB structure files and measure them
    api.py          the programmatic API (plain dictionaries)
    server.py       the HTTP JSON API server (standard library only)
    quality.py      DIAAS protein-quality scores, calculated
    properties.py   pI, extinction coefficient, GRAVY, stability
    cli.py          the command-line program (python -m protein_research)

Example:
    >>> from protein_research import read_fasta, translate, molecular_weight
"""

from .sequence import (
    DNA_ALPHABET,
    PROTEIN_ALPHABET,
    FastaRecord,
    gc_content,
    read_fasta,
    validate_sequence,
)
from .translate import CODON_TABLE, translate
from .composition import (
    composition_counts,
    composition_percentages,
    molecular_weight,
    monoisotopic_molecular_weight,
)
from .structure import (
    THREE_TO_ONE,
    Atom,
    Structure,
    centroid,
    chains,
    count_atoms,
    count_chains,
    count_residues,
    distance,
    radius_of_gyration,
    read_pdb,
    sequence_from_structure,
)
from .api import composition_of, report, translate_dna
from .quality import (
    DEFAULT_PATTERN,
    PROFILE_AMINO_ACIDS,
    REFERENCE_PATTERNS,
    SCORED_GROUPS,
    diaas,
    digestible_groups,
    group_profile,
    load_digestibility_sets,
    load_profiles,
)
from .properties import (
    DIWV,
    HYDROPATHY,
    extinction_coefficient,
    gravy,
    instability_index,
    isoelectric_point,
)

__version__ = "0.4.0"

__all__ = [
    "DNA_ALPHABET",
    "PROTEIN_ALPHABET",
    "FastaRecord",
    "gc_content",
    "read_fasta",
    "validate_sequence",
    "CODON_TABLE",
    "translate",
    "composition_counts",
    "composition_percentages",
    "molecular_weight",
    "monoisotopic_molecular_weight",
    "THREE_TO_ONE",
    "Atom",
    "Structure",
    "centroid",
    "chains",
    "count_atoms",
    "count_chains",
    "count_residues",
    "distance",
    "radius_of_gyration",
    "read_pdb",
    "sequence_from_structure",
    "composition_of",
    "report",
    "translate_dna",
    "DEFAULT_PATTERN",
    "PROFILE_AMINO_ACIDS",
    "REFERENCE_PATTERNS",
    "SCORED_GROUPS",
    "diaas",
    "digestible_groups",
    "group_profile",
    "load_digestibility_sets",
    "load_profiles",
    "DIWV",
    "HYDROPATHY",
    "extinction_coefficient",
    "gravy",
    "instability_index",
    "isoelectric_point",
]
