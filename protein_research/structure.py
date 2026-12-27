"""Build 5: protein structure - reading PDB files.

Sequence files (Build 1) say which amino acids a protein has, and in
which order. A structure file says where the atoms are in space.
The most common structure format is PDB, used by the Protein Data
Bank. Each atom gets one line that starts with "ATOM", and the
information sits in fixed columns on that line:

    columns  1- 6   the word "ATOM"
    columns 13-16   atom name            (for example "CA")
    columns 18-20   residue name, 3 letters (for example "ALA")
    column  22      chain identifier     (for example "A")
    columns 23-26   residue number
    columns 31-38   x coordinate, in angstroms
    columns 39-46   y coordinate
    columns 47-54   z coordinate

HETATM lines: PDB files also contain lines starting with "HETATM",
for water molecules and other things that are not part of the
protein chain. This module IGNORES HETATM lines - it only reads
ATOM lines. That choice is simple and stated here on purpose:
the counts and the sequence below describe the protein atoms only.

This module can:
  - read a PDB file into a Structure (read_pdb)
  - list the chains, and count atoms, residues and chains
  - give the one-letter sequence of one chain
    (sequence_from_structure)
  - measure the distance between two atoms (distance)
  - find the centre of a structure (centroid) and how spread out
    it is (radius_of_gyration)
"""

import math

# The 20 standard amino acids: three-letter name -> one-letter code.
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLU": "E",
    "GLN": "Q",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


class Atom:
    """One atom from a PDB file.

    Attributes:
        name         atom name, for example "CA" (the alpha carbon)
        residue_name three-letter residue name, for example "ALA"
        chain        chain identifier, one letter, for example "A"
        residue_id   residue number within the chain
        x, y, z      coordinates, in angstroms
    """

    def __init__(self, name, residue_name, chain, residue_id, x, y, z):
        self.name = name
        self.residue_name = residue_name
        self.chain = chain
        self.residue_id = residue_id
        self.x = x
        self.y = y
        self.z = z

    def __repr__(self):
        return "Atom(%s, %s %s%d, at %.1f, %.1f, %.1f)" % (
            self.name,
            self.residue_name,
            self.chain,
            self.residue_id,
            self.x,
            self.y,
            self.z,
        )


class Structure:
    """A whole structure: just a list of atoms, in file order."""

    def __init__(self, atoms):
        self.atoms = list(atoms)

    def __repr__(self):
        return "Structure(%d atoms)" % len(self.atoms)

    def __len__(self):
        return len(self.atoms)


def read_pdb(path):
    """Read a PDB file and return a Structure.

    Only lines starting with "ATOM" are read; every other line
    (including "HETATM") is ignored, as stated at the top of this
    file. Raises ValueError with a clear message if a line looks
    like an ATOM line but cannot be understood, or if the file
    contains no ATOM lines at all.
    """
    atoms = []
    with open(path, "r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.startswith("ATOM"):
                continue
            # The values sit in fixed columns; the numbers below are
            # the column positions from the top of this file, turned
            # into Python slices (Python counts from 0, not from 1).
            try:
                atom = Atom(
                    name=line[12:16].strip(),
                    residue_name=line[17:20].strip(),
                    chain=line[21].strip(),
                    residue_id=int(line[22:26]),
                    x=float(line[30:38]),
                    y=float(line[38:46]),
                    z=float(line[46:54]),
                )
            except ValueError:
                raise ValueError(
                    "Line %d: this ATOM line could not be read. "
                    "PDB files keep each value in fixed columns; "
                    "this line does not fit that layout." % line_number
                )
            atoms.append(atom)
    if not atoms:
        raise ValueError(
            "No ATOM lines found in file: %s "
            "(HETATM lines are ignored by this reader.)" % path
        )
    return Structure(atoms)


def chains(structure):
    """Return the chain identifiers of a structure, in order.

    The order is the order in which the chains first appear in
    the file, for example ["A", "B"].
    """
    result = []
    for atom in structure.atoms:
        if atom.chain not in result:
            result.append(atom.chain)
    return result


def count_atoms(structure):
    """Return how many atoms the structure has."""
    return len(structure.atoms)


def _residues(structure, chain=None):
    """List the residues of a structure, in file order.

    A residue is identified by its chain, its number, and its
    name; it appears once in the result even though it usually
    has several atoms. With chain given, only that chain's
    residues are listed. Each result item is a tuple:
    (chain, residue_id, residue_name).
    """
    result = []
    seen = set()
    for atom in structure.atoms:
        if chain is not None and atom.chain != chain:
            continue
        key = (atom.chain, atom.residue_id, atom.residue_name)
        if key not in seen:
            seen.add(key)
            result.append(key)
    return result


def count_residues(structure):
    """Return how many residues (amino acids) the structure has."""
    return len(_residues(structure))


def count_chains(structure):
    """Return how many chains the structure has."""
    return len(chains(structure))


def sequence_from_structure(structure, chain):
    """Return the one-letter sequence of one chain of a structure.

    The residues are taken in file order, and each residue's
    three-letter name is turned into its one-letter code with
    THREE_TO_ONE. Raises ValueError if the chain is not in the
    structure, or if a residue name is not one of the 20 standard
    amino acids.
    """
    if chain not in chains(structure):
        raise ValueError(
            "Chain %r is not in this structure. Chains present: %s"
            % (chain, ", ".join(chains(structure)))
        )
    letters = []
    for _chain, _residue_id, residue_name in _residues(structure, chain):
        letter = THREE_TO_ONE.get(residue_name)
        if letter is None:
            raise ValueError(
                "Residue name %r is not one of the 20 standard "
                "amino acids, so it has no one-letter code."
                % residue_name
            )
        letters.append(letter)
    return "".join(letters)


def distance(atom1, atom2):
    """Return the distance between two atoms, in angstroms.

    This is the straight-line (Euclidean) distance:
    the square root of (dx^2 + dy^2 + dz^2).
    """
    dx = atom1.x - atom2.x
    dy = atom1.y - atom2.y
    dz = atom1.z - atom2.z
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def centroid(structure):
    """Return the centre of a structure as an (x, y, z) tuple.

    The centre used here is the plain average of all the atom
    coordinates (every atom counts the same, whatever its mass).
    """
    if not structure.atoms:
        raise ValueError("This structure has no atoms, so it has no centre.")
    count = len(structure.atoms)
    x = sum(atom.x for atom in structure.atoms) / count
    y = sum(atom.y for atom in structure.atoms) / count
    z = sum(atom.z for atom in structure.atoms) / count
    return (x, y, z)


def radius_of_gyration(structure):
    """Return the radius of gyration of a structure, in angstroms.

    The radius of gyration says how spread out the atoms are
    around the centre: it is the square root of the average of
    the squared distances from each atom to the centre.
    """
    if not structure.atoms:
        raise ValueError(
            "This structure has no atoms, so it has no radius of gyration."
        )
    centre_x, centre_y, centre_z = centroid(structure)
    squared_distances = []
    for atom in structure.atoms:
        dx = atom.x - centre_x
        dy = atom.y - centre_y
        dz = atom.z - centre_z
        squared_distances.append(dx * dx + dy * dy + dz * dz)
    average = sum(squared_distances) / len(squared_distances)
    return math.sqrt(average)
