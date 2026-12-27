"""Build 2: translate DNA into protein.

A protein is built by reading DNA three letters at a time.
Each group of three letters is called a codon, and each codon
stands for one amino acid (or a stop signal). The matching of
codons to amino acids is called the genetic code. This module
uses the standard genetic code, the one used by most organisms.

Behaviour, stated plainly:
  - Input is upper-cased first, so lower case DNA works too.
  - The DNA must only contain A, C, G and T (checked with
    validate_sequence from sequence.py).
  - The DNA length must divide exactly by 3. If it does not,
    a ValueError is raised - a partial codon at the end usually
    means the sequence was cut or copied wrongly, and guessing
    would hide the mistake.
  - A stop codon becomes "*" in the result.
  - With to_stop=True, translation stops at the first stop codon
    and the "*" (and everything after it) is left out.
"""

from .sequence import DNA_ALPHABET, validate_sequence

# The standard genetic code, written as: amino acid -> its codons.
# "*" means a stop codon. "M" (ATG) is also the usual start codon.
_CODONS_BY_AMINO_ACID = {
    "F": ["TTT", "TTC"],
    "L": ["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"],
    "I": ["ATT", "ATC", "ATA"],
    "M": ["ATG"],
    "V": ["GTT", "GTC", "GTA", "GTG"],
    "S": ["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"],
    "P": ["CCT", "CCC", "CCA", "CCG"],
    "T": ["ACT", "ACC", "ACA", "ACG"],
    "A": ["GCT", "GCC", "GCA", "GCG"],
    "Y": ["TAT", "TAC"],
    "*": ["TAA", "TAG", "TGA"],
    "H": ["CAT", "CAC"],
    "Q": ["CAA", "CAG"],
    "N": ["AAT", "AAC"],
    "K": ["AAA", "AAG"],
    "D": ["GAT", "GAC"],
    "E": ["GAA", "GAG"],
    "C": ["TGT", "TGC"],
    "W": ["TGG"],
    "R": ["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"],
    "G": ["GGT", "GGC", "GGA", "GGG"],
}

# Turn the table around, so we can look up: codon -> amino acid.
CODON_TABLE = {}
for _amino_acid, _codons in _CODONS_BY_AMINO_ACID.items():
    for _codon in _codons:
        CODON_TABLE[_codon] = _amino_acid


def translate(dna_sequence, to_stop=False):
    """Translate a DNA sequence into a protein sequence.

    Stop codons are written as "*". If to_stop is True, the result
    ends just before the first stop codon.
    """
    dna_sequence = validate_sequence(dna_sequence, DNA_ALPHABET, kind="DNA")

    if len(dna_sequence) % 3 != 0:
        raise ValueError(
            "DNA length is %d, which does not divide by 3. "
            "Translation reads codons of 3 letters, so the last %d "
            "letter(s) would be left over."
            % (len(dna_sequence), len(dna_sequence) % 3)
        )

    protein = []
    for start in range(0, len(dna_sequence), 3):
        codon = dna_sequence[start:start + 3]
        amino_acid = CODON_TABLE.get(codon)
        if amino_acid is None:
            # Cannot happen after validation (every A/C/G/T codon is
            # in the table), but fail clearly rather than silently.
            raise ValueError(
                "Unknown codon %r at position %d." % (codon, start + 1)
            )
        if amino_acid == "*" and to_stop:
            break
        protein.append(amino_acid)
    return "".join(protein)
