"""Tests for Build 7: the DIAAS calculator (quality.py).

Every expected number in this file was worked out by hand from
the FAO (2013) child pattern (6 months - 3 years):
    His 20, Ile 32, Leu 66, Lys 57, SAA 27, AAA 52,
    Thr 31, Trp 8.5, Val 43     (mg per g protein)
The hand arithmetic is written next to each test, so the test
itself can be checked without trusting the code.
"""

import unittest

from protein_research.quality import (
    diaas,
    digestible_groups,
    group_profile,
)

# A profile that matches the child pattern exactly.
# The pairs are split: SAA 27 = Met 20 + Cys 7;
# AAA 52 = Phe 30 + Tyr 22.
PATTERN_PROFILE = {
    "His": 20.0, "Ile": 32.0, "Leu": 66.0, "Lys": 57.0,
    "Met": 20.0, "Cys": 7.0, "Phe": 30.0, "Tyr": 22.0,
    "Thr": 31.0, "Trp": 8.5, "Val": 43.0,
}


class TestHandComputedScores(unittest.TestCase):

    def test_pattern_profile_scores_exactly_100(self):
        # Every group: amount / pattern * 100 = 100 exactly.
        result = diaas(PATTERN_PROFILE, 1.0)
        self.assertAlmostEqual(result["score"], 100.0, places=9)

    def test_half_digestible_lysine_scores_50(self):
        # Lysine absorbed = 57 * 0.5 = 28.5 mg.
        # Ratio = 100 * 28.5 / 57 = 50. All other ratios stay 100,
        # so lysine is limiting and the score is 50.
        digestibility = {aa: 1.0 for aa in PATTERN_PROFILE}
        digestibility["Lys"] = 0.5
        result = diaas(PATTERN_PROFILE, digestibility)
        self.assertAlmostEqual(result["score"], 50.0, places=9)
        self.assertEqual(result["limiting_aa"], "Lys")

    def test_single_coefficient_applies_to_all(self):
        # One coefficient 0.8 for everything:
        # every ratio = 100 * 0.8 = 80, so the score is 80.
        result = diaas(PATTERN_PROFILE, 0.8)
        self.assertAlmostEqual(result["score"], 80.0, places=9)

    def test_score_is_not_truncated_at_100(self):
        # Double the pattern in every amino acid, digestibility 1:
        # every ratio = 200. DIAAS is NOT cut off at 100
        # (that was the old PDCAAS rule), so the score is 200.
        doubled = {aa: 2 * v for aa, v in PATTERN_PROFILE.items()}
        result = diaas(doubled, 1.0)
        self.assertAlmostEqual(result["score"], 200.0, places=9)

    def test_pair_uses_each_parts_own_digestibility(self):
        # Met absorbed = 20 * 0.5 = 10; Cys absorbed = 7 * 1 = 7.
        # SAA absorbed = 17. Ratio = 100 * 17 / 27 = 62.9629...
        # Every other group stays at 100, so SAA limits at 62.963.
        digestibility = {aa: 1.0 for aa in PATTERN_PROFILE}
        digestibility["Met"] = 0.5
        result = diaas(PATTERN_PROFILE, digestibility)
        self.assertAlmostEqual(result["score"], 62.963, places=3)
        self.assertEqual(result["limiting_aa"], "SAA")

    def test_adult_pattern_changes_the_score(self):
        # Same profile against the over-3-years pattern
        # (His 16, Ile 30, Leu 61, Lys 48, SAA 23, AAA 41,
        #  Thr 25, Trp 6.6, Val 40):
        #   Ile ratio = 100 * 32 / 30 = 106.667 is the lowest
        #   (Leu 108.2, Val 107.5, all others higher),
        # so the score is 106.667 and isoleucine limits.
        result = diaas(PATTERN_PROFILE, 1.0,
                       pattern_name="over_3_years")
        self.assertAlmostEqual(result["score"], 106.667, places=3)
        self.assertEqual(result["limiting_aa"], "Ile")


class TestGroupsAndMissingInputs(unittest.TestCase):

    def test_pairs_are_added(self):
        groups = group_profile(PATTERN_PROFILE)
        self.assertEqual(groups["SAA"], 27.0)   # 20 + 7
        self.assertEqual(groups["AAA"], 52.0)   # 30 + 22

    def test_digestible_groups_hand_check(self):
        # With coefficient 0.5 everywhere, each absorbed amount
        # halves: SAA = (20 + 7) * 0.5 = 13.5.
        absorbed = digestible_groups(PATTERN_PROFILE, 0.5)
        self.assertAlmostEqual(absorbed["SAA"], 13.5, places=9)
        self.assertAlmostEqual(absorbed["Lys"], 28.5, places=9)

    def test_missing_amino_acid_is_named(self):
        broken = dict(PATTERN_PROFILE)
        del broken["Trp"]
        with self.assertRaises(ValueError) as caught:
            diaas(broken, 1.0)
        self.assertIn("Trp", str(caught.exception))

    def test_missing_coefficient_is_named(self):
        digestibility = {aa: 1.0 for aa in PATTERN_PROFILE}
        del digestibility["Val"]
        with self.assertRaises(ValueError) as caught:
            diaas(PATTERN_PROFILE, digestibility)
        self.assertIn("Val", str(caught.exception))

    def test_unknown_pattern_is_rejected(self):
        with self.assertRaises(ValueError):
            diaas(PATTERN_PROFILE, 1.0, pattern_name="toddlers")


if __name__ == "__main__":
    unittest.main()
