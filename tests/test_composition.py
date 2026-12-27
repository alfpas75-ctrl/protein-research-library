"""Tests for Build 3: composition and molecular weight.

Run from the protein-builds folder with either:
    python3 -m unittest discover -s tests -v
    pytest

The expected molecular weights are computed BY HAND in this file,
from residue masses written out here (average isotopic masses,
in daltons), using the stated convention:

    weight = sum of residue masses + one water (18.01528)

    alanine residue  A = 71.0788
    glycine residue  G = 57.0519
    serine residue   S = 87.0782
"""

import unittest

from protein_research.composition import (
    composition_counts,
    composition_percentages,
    molecular_weight,
)

WATER = 18.01528
A_MASS = 71.0788
G_MASS = 57.0519
S_MASS = 87.0782


class TestComposition(unittest.TestCase):
    def test_counts_counted_by_hand(self):
        counts = composition_counts("AAG")
        self.assertEqual(counts["A"], 2)
        self.assertEqual(counts["G"], 1)
        self.assertEqual(counts["W"], 0)  # absent letters count as 0
        self.assertEqual(sum(counts.values()), 3)

    def test_percentages_counted_by_hand(self):
        percentages = composition_percentages("AAG")
        self.assertAlmostEqual(percentages["A"], 200.0 / 3, places=6)
        self.assertAlmostEqual(percentages["G"], 100.0 / 3, places=6)
        self.assertAlmostEqual(sum(percentages.values()), 100.0, places=6)


class TestMolecularWeight(unittest.TestCase):
    def test_single_alanine(self):
        # One amino acid, no peptide bonds: residue + one water
        # = the mass of a free alanine molecule (about 89.09 Da).
        expected = A_MASS + WATER
        self.assertAlmostEqual(molecular_weight("A"), expected, places=4)

    def test_small_peptide_ag(self):
        # A-G: two residues + one water (one peptide bond formed).
        expected = A_MASS + G_MASS + WATER
        self.assertAlmostEqual(molecular_weight("AG"), expected, places=4)

    def test_small_peptide_ags(self):
        expected = A_MASS + G_MASS + S_MASS + WATER
        self.assertAlmostEqual(molecular_weight("AGS"), expected, places=4)

    def test_invalid_sequence_is_an_error(self):
        with self.assertRaises(ValueError):
            molecular_weight("AXG")


if __name__ == "__main__":
    unittest.main()
