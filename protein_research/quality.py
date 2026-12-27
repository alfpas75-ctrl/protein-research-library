"""Build 7: protein quality - a DIAAS calculator.

DIAAS (Digestible Indispensable Amino Acid Score) is the FAO's
current method for scoring how good a protein is, published in:
    FAO (2013), "Dietary protein quality evaluation in human
    nutrition", FAO Food and Nutrition Paper 92.

The idea, in plain words:
  - A protein is made of amino acids. Nine of them are
    "indispensable" (IAA): the body cannot make them, so they must
    come from food.
  - For each indispensable amino acid, ask: how many milligrams of
    it does a person actually ABSORB from 1 gram of this food's
    protein, compared with how many milligrams the FAO reference
    pattern says 1 gram of protein should supply?
  - That comparison is a ratio. The LOWEST ratio is the score,
    because the amino acid in shortest supply (the "limiting"
    amino acid) caps how much of the protein the body can use -
    like a barrel that only holds as much water as its shortest
    stave allows.

The formula, per amino acid group:
    ratio = 100 * (IAA in food, mg per g protein)
                  * (digestibility of that IAA, a fraction 0-1)
                  / (IAA in reference pattern, mg per g protein)
    DIAAS = the smallest ratio. It is NOT cut off at 100:
    a score above 100 is real and means the protein has surplus
    to complement other foods. (The older PDCAAS score was
    truncated at 100; DIAAS is not.)

Two groups are scored as pairs, because the body can convert
within the pair:
  - SAA (sulfur amino acids)     = methionine + cystine
  - AAA (aromatic amino acids)   = phenylalanine + tyrosine
For a pair, the digestible amounts are added AFTER each part is
multiplied by its own digestibility.

What this module does NOT do: it never guesses an input. If an
amino acid is missing from the profile, or a digestibility
coefficient is missing, it raises an error naming the missing
input. A score only exists when every input exists.
"""

import csv

# The 11 individual amino acids a profile must carry.
PROFILE_AMINO_ACIDS = [
    "His", "Ile", "Leu", "Lys", "Met", "Cys",
    "Phe", "Tyr", "Thr", "Trp", "Val",
]

# The 9 groups that are scored (SAA and AAA are pairs).
SCORED_GROUPS = [
    "His", "Ile", "Leu", "Lys", "SAA", "AAA", "Thr", "Trp", "Val",
]

# FAO (2013) reference scoring patterns: milligrams of each scored
# group per gram of reference protein, for the three age groups
# the FAO publishes. Source: FAO Food and Nutrition Paper 92,
# Table 5 (patterns as tabulated in the FAO report; cross-checked
# against the DIAAS reference-pattern table reproduced from
# FAO (2013) in the scientific literature, 2026-12-27).
REFERENCE_PATTERNS = {
    "infant_0_6_months": {
        "His": 21, "Ile": 55, "Leu": 96, "Lys": 69, "SAA": 33,
        "AAA": 94, "Thr": 44, "Trp": 17, "Val": 55,
    },
    "child_6_months_3_years": {
        "His": 20, "Ile": 32, "Leu": 66, "Lys": 57, "SAA": 27,
        "AAA": 52, "Thr": 31, "Trp": 8.5, "Val": 43,
    },
    "over_3_years": {
        "His": 16, "Ile": 30, "Leu": 61, "Lys": 48, "SAA": 23,
        "AAA": 41, "Thr": 25, "Trp": 6.6, "Val": 40,
    },
}

# The pattern used by default: the child 6 months - 3 years
# pattern, because nearly all published DIAAS values were
# calculated with it, so calculated scores stay comparable
# with published ones.
DEFAULT_PATTERN = "child_6_months_3_years"


def group_profile(profile):
    """Combine a profile's 11 amino acids into the 9 scored groups.

    profile: dict of amino acid -> mg per gram of protein.
    Raises ValueError naming the first missing amino acid.
    """
    for amino_acid in PROFILE_AMINO_ACIDS:
        if amino_acid not in profile:
            raise ValueError(
                "profile is missing amino acid: " + amino_acid)
    groups = {}
    for name in ("His", "Ile", "Leu", "Lys", "Thr", "Trp", "Val"):
        groups[name] = profile[name]
    groups["SAA"] = profile["Met"] + profile["Cys"]
    groups["AAA"] = profile["Phe"] + profile["Tyr"]
    return groups


def _coefficient_for(digestibility, amino_acid):
    """Return the digestibility fraction for one amino acid.

    digestibility is either a single number (applied to every
    amino acid) or a dict of amino acid -> fraction.
    Raises ValueError naming a missing coefficient.
    """
    if isinstance(digestibility, (int, float)):
        return float(digestibility)
    if amino_acid not in digestibility:
        raise ValueError(
            "digestibility is missing coefficient for: " + amino_acid)
    return float(digestibility[amino_acid])


def digestible_groups(profile, digestibility):
    """Digestible amount of each scored group, mg per g protein.

    Each amino acid's amount is multiplied by its own
    digestibility first; pair groups (SAA, AAA) are then added.
    """
    for amino_acid in PROFILE_AMINO_ACIDS:
        if amino_acid not in profile:
            raise ValueError(
                "profile is missing amino acid: " + amino_acid)
    absorbed = {
        amino_acid: profile[amino_acid]
        * _coefficient_for(digestibility, amino_acid)
        for amino_acid in PROFILE_AMINO_ACIDS
    }
    groups = {}
    for name in ("His", "Ile", "Leu", "Lys", "Thr", "Trp", "Val"):
        groups[name] = absorbed[name]
    groups["SAA"] = absorbed["Met"] + absorbed["Cys"]
    groups["AAA"] = absorbed["Phe"] + absorbed["Tyr"]
    return groups


def diaas(profile, digestibility, pattern_name=DEFAULT_PATTERN):
    """Calculate the DIAAS of one protein. Returns a dict with:
        score        - the DIAAS (NOT truncated at 100)
        limiting_aa  - the scored group with the lowest ratio
        ratios       - every group's ratio, so the result can
                       be checked group by group
        pattern      - the reference pattern used

    profile: dict of amino acid -> mg per gram of protein
             (the 11 keys in PROFILE_AMINO_ACIDS).
    digestibility: a single fraction (0-1) applied to all amino
             acids, or a dict of amino acid -> fraction.
    """
    if pattern_name not in REFERENCE_PATTERNS:
        raise ValueError("unknown reference pattern: " + pattern_name)
    pattern = REFERENCE_PATTERNS[pattern_name]
    absorbed = digestible_groups(profile, digestibility)
    ratios = {
        group: 100.0 * absorbed[group] / pattern[group]
        for group in SCORED_GROUPS
    }
    limiting = min(SCORED_GROUPS, key=lambda group: ratios[group])
    return {
        "score": ratios[limiting],
        "limiting_aa": limiting,
        "ratios": ratios,
        "pattern": pattern_name,
    }


def load_profiles(path):
    """Load amino-acid profiles from a CSV file.

    Expected columns (the format written from the USDA FoodData
    Central SR Legacy dataset):
        fdc_id, description, protein_g_per_100g, and one column
        per amino acid named e.g. His_mg_per_g_protein.
    Returns a list of dicts: {"fdc_id", "description",
    "protein_g", "profile"}.
    """
    foods = []
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            profile = {}
            for amino_acid in PROFILE_AMINO_ACIDS:
                column = amino_acid + "_mg_per_g_protein"
                if row.get(column) in (None, ""):
                    profile = None
                    break
                profile[amino_acid] = float(row[column])
            if profile is None:
                continue
            foods.append({
                "fdc_id": row["fdc_id"],
                "description": row["description"],
                "protein_g": float(row["protein_g_per_100g"]),
                "profile": profile,
            })
    return foods


def load_digestibility_sets(path):
    """Load digestibility coefficient sets from a CSV file.

    One row per set. Either the row carries one coefficient per
    amino acid (columns his, ile, ... in lower case), or a single
    single_coeff applied to all amino acids. Every row also
    carries coeff_kind and source, so any score calculated from
    it can say exactly what its digestibility input was.
    Returns {set_name: {"digestibility": dict-or-float,
                        "coeff_kind": str, "source": str}}.
    """
    sets = {}
    with open(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("single_coeff") not in (None, ""):
                digestibility = float(row["single_coeff"])
            else:
                digestibility = {}
                for amino_acid in PROFILE_AMINO_ACIDS:
                    value = row[amino_acid.lower()]
                    if value in (None, ""):
                        raise ValueError(
                            "digestibility set " + row["set_name"]
                            + " is missing coefficient for: "
                            + amino_acid)
                    digestibility[amino_acid] = float(value)
            sets[row["set_name"]] = {
                "digestibility": digestibility,
                "coeff_kind": row["coeff_kind"],
                "source": row["source"],
            }
    return sets
