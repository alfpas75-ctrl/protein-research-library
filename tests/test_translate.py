"""Tests for Build 2: DNA -> protein translation.

Run from the protein-builds folder with either:
    python3 -m unittest discover -s tests -v
    pytest

The expected proteins below are NOT taken from the library's codon
table. The DNA in each test is built by hand from this small codon
list, written here from the standard genetic code:

    ATG = M (also the start codon)    TTT = F    GCT = A
    TGG = W                           GAA = E    TAA = stop
"""

import unittest

from protein_research.translate import CODON_TABLE, translate

# Hand-written codons used to build the test DNA, see docstring above.
M_CODON = "ATG"
F_CODON = "TTT"
A_CODON = "GCT"
W_CODON = "TGG"
E_CODON = "GAA"
STOP_CODON = "TAA"


class TestTranslate(unittest.TestCase):
    def test_known_dna_gives_known_protein(self):
        # Built by hand: M F A W stop  ->  "MFAW*"
        dna = M_CODON + F_CODON + A_CODON + W_CODON + STOP_CODON
        self.assertEqual(dna, "ATGTTTGCTTGGTAA")  # the DNA, spelled out
        self.assertEqual(translate(dna), "MFAW*")

    def test_to_stop_leaves_the_stop_and_rest_out(self):
        dna = M_CODON + E_CODON + STOP_CODON + F_CODON
        self.assertEqual(translate(dna), "ME*F")
        self.assertEqual(translate(dna, to_stop=True), "ME")

    def test_lowercase_dna_works(self):
        self.assertEqual(translate("atgttt"), "MF")

    def test_length_not_dividing_by_3_is_an_error(self):
        # 4 letters: one full codon plus a leftover letter.
        with self.assertRaises(ValueError):
            translate("ATGG")

    def test_invalid_letter_is_an_error(self):
        # "X" is not a DNA base.
        with self.assertRaises(ValueError):
            translate("ATGXTG")

    def test_table_has_all_64_codons(self):
        self.assertEqual(len(CODON_TABLE), 64)


if __name__ == "__main__":
    unittest.main()
