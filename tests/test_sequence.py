"""Tests for Build 1: sequence basics and FASTA reading.

Run from the protein-builds folder with either:
    python3 -m unittest discover -s tests -v
    pytest
"""

import os
import tempfile
import unittest

from protein_research.sequence import gc_content, read_fasta, validate_sequence

# A FASTA fixture written by hand for these tests.
# Record 1 has its sequence split over two lines on purpose:
# the reader must join them into "ACDEFG" + "HIK" = "ACDEFGHIK".
FIXTURE = """>first a small test protein
ACDEFG
HIK
>second
GGGG
"""


def write_temp_fasta(text):
    """Write text to a temporary file and return its path."""
    handle = tempfile.NamedTemporaryFile(
        mode="w", suffix=".fasta", delete=False, encoding="utf-8"
    )
    with handle:
        handle.write(text)
    return handle.name


class TestReadFasta(unittest.TestCase):
    def setUp(self):
        self.path = write_temp_fasta(FIXTURE)

    def tearDown(self):
        os.unlink(self.path)

    def test_reads_both_records(self):
        records = read_fasta(self.path)
        self.assertEqual(len(records), 2)

    def test_name_and_description(self):
        records = read_fasta(self.path)
        self.assertEqual(records[0].name, "first")
        self.assertEqual(records[0].description, "a small test protein")
        self.assertEqual(records[1].name, "second")
        self.assertEqual(records[1].description, "")

    def test_multiline_sequence_is_joined(self):
        records = read_fasta(self.path)
        self.assertEqual(records[0].sequence, "ACDEFGHIK")
        self.assertEqual(len(records[0]), 9)
        self.assertEqual(records[1].sequence, "GGGG")

    def test_empty_file_is_an_error(self):
        path = write_temp_fasta("")
        try:
            with self.assertRaises(ValueError):
                read_fasta(path)
        finally:
            os.unlink(path)

    def test_sequence_before_header_is_an_error(self):
        path = write_temp_fasta("ACDE\n")
        try:
            with self.assertRaises(ValueError):
                read_fasta(path)
        finally:
            os.unlink(path)


class TestValidateSequence(unittest.TestCase):
    def test_valid_protein_passes_and_is_uppercased(self):
        self.assertEqual(validate_sequence("acdefg"), "ACDEFG")

    def test_bad_letter_is_named_in_the_error(self):
        # "X" is not one of the 20 standard amino acids used here.
        with self.assertRaises(ValueError) as caught:
            validate_sequence("ACDXFG")
        self.assertIn("'X'", str(caught.exception))
        self.assertIn("4", str(caught.exception))  # position of the X

    def test_dna_rejects_protein_only_letters(self):
        with self.assertRaises(ValueError):
            validate_sequence("ACGE", alphabet="ACGT", kind="DNA")


class TestGcContent(unittest.TestCase):
    def test_hand_checked_values(self):
        # Counted by hand: GC content = (G + C) / length * 100.
        self.assertEqual(gc_content("ACGT"), 50.0)    # 2 of 4
        self.assertEqual(gc_content("GGCC"), 100.0)   # 4 of 4
        self.assertEqual(gc_content("ATAT"), 0.0)     # 0 of 4
        self.assertEqual(gc_content("GGAT"), 50.0)    # 2 of 4


if __name__ == "__main__":
    unittest.main()
