"""Build 3: amino-acid composition and molecular weight.

Composition answers a simple question: what is this protein made of?
How many of each amino acid does it contain, and what share is each
one of the whole?

Molecular weight answers: how heavy is one molecule of this protein?

Convention used for the molecular weight (stated here so the number
can be checked by hand):
  - We use AVERAGE isotopic masses (the masses averaged over the
    natural isotopes of each element), in daltons (Da).
  - RESIDUE_MASSES below are the masses of the amino acids AFTER
    losing one water molecule. That loss happens because amino acids
    are joined into a chain by peptide bonds, and each bond releases
    one water molecule.
  - A chain of n amino acids has n - 1 peptide bonds, so:
        molecular weight = sum of residue masses + one water
    (sum of residues already removed n waters; adding one back
    leaves exactly the n - 1 waters that were really lost).
"""

from .sequence import PROTEIN_ALPHABET, validate_sequence

# Average mass of a water molecule, in daltons.
WATER_MASS = 18.01528

# Average residue masses (amino acid mass minus water), in daltons.
RESIDUE_MASSES = {
    "A": 71.0788,
    "R": 156.1875,
    "N": 114.1038,
    "D": 115.0886,
    "C": 103.1388,
    "E": 129.1155,
    "Q": 128.1307,
    "G": 57.0519,
    "H": 137.1411,
    "I": 113.1594,
    "L": 113.1594,
    "K": 128.1741,
    "M": 131.1926,
    "F": 147.1766,
    "P": 97.1167,
    "S": 87.0782,
    "T": 101.1051,
    "W": 186.2132,
    "Y": 163.1760,
    "V": 99.1326,
}


def composition_counts(protein_sequence):
    """Count how many times each amino acid appears in the sequence.

    Returns a dictionary with all 20 standard amino acids as keys,
    in alphabetical order, so results are easy to compare.
    """
    protein_sequence = validate_sequence(protein_sequence)
    counts = {amino_acid: 0 for amino_acid in PROTEIN_ALPHABET}
    for letter in protein_sequence:
        counts[letter] += 1
    return counts


def composition_percentages(protein_sequence):
    """Return each amino acid's share of the sequence, in percent."""
    counts = composition_counts(protein_sequence)
    total = sum(counts.values())
    return {
        amino_acid: 100.0 * count / total
        for amino_acid, count in counts.items()
    }


def molecular_weight(protein_sequence):
    """Return the molecular weight of a protein sequence, in daltons.

    Uses the convention stated at the top of this file:
    sum of average residue masses, plus one water molecule.
    """
    protein_sequence = validate_sequence(protein_sequence)
    total = WATER_MASS
    for letter in protein_sequence:
        total += RESIDUE_MASSES[letter]
    return total
