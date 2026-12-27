"""Tests for Build 5: reading PDB structure files.

Run from the protein-builds folder with either:
    python3 -m unittest discover -s tests -v
    pytest

The expected values below are counted and worked out BY HAND from
the fixture file examples/example_structure.pdb, whose contents
are written here so the numbers can be checked without opening it:

    ATOM  1  N   ALA A 1      (0, 0, 0)
    ATOM  2  CA  ALA A 1      (3, 4, 0)
    ATOM  3  N   GLY A 2      (3, 4, 5)
    ATOM  4  CA  GLY A 2      (6, 4, 5)
    ATOM  5  CA  SER A 3      (6, 8, 5)
    ATOM  6  CA  ALA B 1      (6, 8, 11)
    HETATM   O   HOH B 2      (10, 10, 10)   <- water; ignored

Counted by hand from that text:
    atoms    = 6        (the HETATM water is NOT an atom here)
    residues = 4        (ALA A1, GLY A2, SER A3, ALA B1)
    chains   = 2        (A and B)
    sequence of chain A = AGS, of chain B = A
    distance atom 1 -> atom 2: (0,0,0) to (3,4,0) is a 3-4-5
    triangle, so the distance is exactly 5.0.
"""

import math
import os
import unittest

from protein_research.structure import (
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

FIXTURE = os.path.join(
    os.path.dirname(__file__), "..", "examples", "example_structure.pdb"
)

# The fixture's coordinates, written out again here so the centre
# and the radius of gyration can be worked out from THESE numbers,
# not from the library's own parsing.
COORDINATES = [
    (0.0, 0.0, 0.0),
    (3.0, 4.0, 0.0),
    (3.0, 4.0, 5.0),
    (6.0, 4.0, 5.0),
    (6.0, 8.0, 5.0),
    (6.0, 8.0, 11.0),
]


class TestStructure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.structure = read_pdb(FIXTURE)

    def test_counts_counted_by_hand(self):
        self.assertEqual(count_atoms(self.structure), 6)
        self.assertEqual(count_residues(self.structure), 4)
        self.assertEqual(count_chains(self.structure), 2)
        self.assertEqual(chains(self.structure), ["A", "B"])

    def test_first_atom_fields(self):
        atom = self.structure.atoms[0]
        self.assertEqual(atom.name, "N")
        self.assertEqual(atom.residue_name, "ALA")
        self.assertEqual(atom.chain, "A")
        self.assertEqual(atom.residue_id, 1)
        self.assertEqual((atom.x, atom.y, atom.z), (0.0, 0.0, 0.0))

    def test_sequence_read_off_the_fixture_by_hand(self):
        # Chain A residues in order: ALA, GLY, SER -> A, G, S.
        self.assertEqual(sequence_from_structure(self.structure, "A"), "AGS")
        # Chain B has a single ALA residue.
        self.assertEqual(sequence_from_structure(self.structure, "B"), "A")

    def test_unknown_chain_is_an_error(self):
        with self.assertRaises(ValueError):
            sequence_from_structure(self.structure, "Z")

    def test_distance_is_the_3_4_5_triangle(self):
        first = self.structure.atoms[0]   # (0, 0, 0)
        second = self.structure.atoms[1]  # (3, 4, 0)
        self.assertEqual(distance(first, second), 5.0)

    def test_centroid_computed_by_hand(self):
        # Average each column of COORDINATES by hand arithmetic.
        expected = tuple(
            sum(point[axis] for point in COORDINATES) / len(COORDINATES)
            for axis in range(3)
        )
        result = centroid(self.structure)
        for got, want in zip(result, expected):
            self.assertAlmostEqual(got, want, places=9)

    def test_radius_of_gyration_computed_by_hand(self):
        centre = tuple(
            sum(point[axis] for point in COORDINATES) / len(COORDINATES)
            for axis in range(3)
        )
        squared = [
            (point[0] - centre[0]) ** 2
            + (point[1] - centre[1]) ** 2
            + (point[2] - centre[2]) ** 2
            for point in COORDINATES
        ]
        expected = math.sqrt(sum(squared) / len(squared))
        self.assertAlmostEqual(
            radius_of_gyration(self.structure), expected, places=9
        )


if __name__ == "__main__":
    unittest.main()
