"""Tests for Build 8: protein properties (properties.py).

Run from the protein-builds folder with either:
    python3 -m unittest discover -s tests -v
    pytest

Every expected value is worked out BY HAND in this file, from
the published data written out here - the tests check the
library against independent numbers, not against itself.
"""

import unittest

from protein_research.properties import (
    extinction_coefficient,
    gravy,
    instability_index,
    isoelectric_point,
)

# --- pKa data written out by hand (the EMBOSS set) --------------
PKA_N_TERM = 8.6
PKA_C_TERM = 3.6
PKA_ASP = 3.9
PKA_LYS = 10.8

# --- Extinction constants written out by hand -------------------
EPS_TRP = 5500
EPS_TYR = 1490
EPS_CYSTINE = 125

# --- Kyte & Doolittle hydropathy values written out by hand -----
KD_A = 1.8
KD_G = -0.4
KD_I = 4.5
KD_R = -4.5

# --- DIWV weights written out by hand (Guruprasad et al.) -------
DIWV_AA = 1.0     # the pair A-A
DIWV_AC = 44.94   # the pair A-C


class TestIsoelectricPoint(unittest.TestCase):
    """For a single amino acid with no ionisable side chain, the
    net charge is zero exactly halfway between the two terminal
    pKa values: at that pH the N-terminus has lost its proton to
    exactly the same share as the C-terminus has lost its own, so
    the + and - cancel. Hand result for alanine:
        (8.6 + 3.6) / 2 = 6.1
    The same halfway argument gives aspartate (its side chain is
    the second acid): (3.6 + 3.9) / 2 = 3.75, and lysine (its side
    chain is the second base): (8.6 + 10.8) / 2 = 9.7.
    """

    def test_single_alanine(self):
        expected = (PKA_N_TERM + PKA_C_TERM) / 2  # 6.1
        self.assertAlmostEqual(
            isoelectric_point("A"), expected, delta=0.01)

    def test_aspartate(self):
        expected = (PKA_C_TERM + PKA_ASP) / 2  # 3.75
        self.assertAlmostEqual(
            isoelectric_point("D"), expected, delta=0.01)

    def test_lysine(self):
        expected = (PKA_N_TERM + PKA_LYS) / 2  # 9.7
        self.assertAlmostEqual(
            isoelectric_point("K"), expected, delta=0.01)

    def test_acidic_and_basic_sequences_straddle_neutral(self):
        # A run of aspartates must come out acidic, a run of
        # lysines basic - the direction is a hand judgement.
        self.assertLess(isoelectric_point("DDDD"), 7.0)
        self.assertGreater(isoelectric_point("KKKK"), 7.0)

    def test_invalid_sequence_is_an_error(self):
        with self.assertRaises(ValueError):
            isoelectric_point("AX")


class TestExtinctionCoefficient(unittest.TestCase):
    def test_one_trp_one_tyr_reduced(self):
        # The task's hand example: 5500 + 1490 = 6990.
        result = extinction_coefficient("WY")
        self.assertEqual(result["reduced"], EPS_TRP + EPS_TYR)

    def test_no_cysteine_oxidised_equals_reduced(self):
        result = extinction_coefficient("WY")
        self.assertEqual(result["oxidised"], result["reduced"])

    def test_two_cysteines_add_one_cystine_when_oxidised(self):
        # "WYCC": one possible disulfide pair -> +125 oxidised,
        # and the reduced value never counts cysteines.
        result = extinction_coefficient("WYCC")
        self.assertEqual(result["reduced"], EPS_TRP + EPS_TYR)
        self.assertEqual(
            result["oxidised"], EPS_TRP + EPS_TYR + EPS_CYSTINE)

    def test_odd_cysteine_is_left_unpaired(self):
        # "WYCCC": three cysteines make only one pair.
        result = extinction_coefficient("WYCCC")
        self.assertEqual(
            result["oxidised"], EPS_TRP + EPS_TYR + EPS_CYSTINE)

    def test_no_absorbing_letters(self):
        result = extinction_coefficient("AAG")
        self.assertEqual(result["reduced"], 0)
        self.assertEqual(result["oxidised"], 0)

    def test_invalid_sequence_is_an_error(self):
        with self.assertRaises(ValueError):
            extinction_coefficient("WX")


class TestGravy(unittest.TestCase):
    def test_ag_by_hand(self):
        # (1.8 + -0.4) / 2 = 0.7
        expected = (KD_A + KD_G) / 2
        self.assertAlmostEqual(gravy("AG"), expected, places=6)

    def test_single_isoleucine(self):
        self.assertAlmostEqual(gravy("I"), KD_I, places=6)

    def test_ar_by_hand(self):
        # (1.8 + -4.5) / 2 = -1.35
        expected = (KD_A + KD_R) / 2
        self.assertAlmostEqual(gravy("AR"), expected, places=6)

    def test_invalid_sequence_is_an_error(self):
        with self.assertRaises(ValueError):
            gravy("AZ")


class TestInstabilityIndex(unittest.TestCase):
    def test_aa_by_hand(self):
        # One pair, weight 1.0, scaled: (10 / 2) * 1.0 = 5.0
        expected = (10.0 / 2) * DIWV_AA
        self.assertAlmostEqual(
            instability_index("AA"), expected, places=6)

    def test_ac_by_hand(self):
        # One pair, weight 44.94, scaled: (10 / 2) * 44.94 = 224.7
        expected = (10.0 / 2) * DIWV_AC
        self.assertAlmostEqual(
            instability_index("AC"), expected, places=6)

    def test_aaa_by_hand(self):
        # Two pairs, both weight 1.0: (10 / 3) * (1.0 + 1.0)
        expected = (10.0 / 3) * (DIWV_AA + DIWV_AA)
        self.assertAlmostEqual(
            instability_index("AAA"), expected, places=6)

    def test_biopython_documented_example(self):
        # External check, not a hand sum: this is the example
        # sequence from Biopython's ProtParam documentation,
        # whose published instability index for it is 41.98.
        # Matching it exercises most of the DIWV table at once.
        sequence = (
            "MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGT"
            "RDRSDQHIQLQLSAESVGEVYIKSTETGQYLAMDTSGLLYGSQTPSEECLF"
            "LERLEENHYNTYTSKKHAEKNWFVGLKKNGSCKRGPRTHYGQKAILFLPLPV"
        )
        self.assertAlmostEqual(
            instability_index(sequence), 41.98, delta=0.05)

    def test_single_letter_has_no_pairs(self):
        self.assertEqual(instability_index("A"), 0.0)

    def test_invalid_sequence_is_an_error(self):
        with self.assertRaises(ValueError):
            instability_index("AX")


if __name__ == "__main__":
    unittest.main()
