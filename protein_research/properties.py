"""Build 8: protein properties calculated from the sequence.

Builds 1-7 read sequences, translate them, weigh them, read their
structures, serve them over an API, and score their quality. This
build calculates the standard physical properties that protein
tools report for a sequence. Every number here comes from a
published method, and every data table is copied from its
published source - the source is named next to each table.

The four properties:

  - isoelectric_point(sequence)
        The pH at which the protein's net electric charge is
        zero. Found by bisection on the net charge, using the
        EMBOSS pKa set (see PKA_* below).

  - extinction_coefficient(sequence)
        How strongly the protein absorbs light at 280 nm, in
        M^-1 cm^-1, from its tryptophan, tyrosine and cystine
        counts (the Gill & von Hippel method, with the constants
        fitted by Pace et al. and used by ExPASy ProtParam).
        Reported twice: "reduced" (all cysteines free) and
        "oxidised" (every cysteine paired into a disulfide).

  - gravy(sequence)
        The GRAVY score (grand average of hydropathicity): the
        mean of the Kyte & Doolittle hydropathy values of all
        amino acids in the sequence. Positive means the protein
        is, on average, water-avoiding; negative means
        water-loving.

  - instability_index(sequence)
        The Guruprasad instability index: a weighted sum over
        the sequence's dipeptides (neighbouring amino-acid
        pairs), scaled by length. Below 40 predicts a stable
        protein; 40 and above predicts an unstable one.

Like the rest of the library, nothing here guesses: a sequence
with letters outside the 20 standard amino acids raises the
usual ValueError from validate_sequence.
"""

from .sequence import validate_sequence

# ----------------------------------------------------------------
# Isoelectric point: the EMBOSS pKa set.
#
# pKa values for the ionisable groups, as used by the iep program
# of EMBOSS (the European Molecular Biology Open Software Suite;
# Rice, Longden & Bleasby, 2000), from its Epk.dat data file:
# N-terminus 8.6, C-terminus 3.6, and side chains D 3.9, E 4.1,
# H 6.5, C 8.5, Y 10.1, K 10.8, R 12.5. One pKa per kind of group;
# published sets differ (Bjellqvist, Lehninger, ...), which is why
# different calculators give slightly different pI values - the
# set used must be named, and here it is EMBOSS.
# ----------------------------------------------------------------

PKA_N_TERMINUS = 8.6
PKA_C_TERMINUS = 3.6

# Side chains that carry a +1 charge while protonated (below
# their pKa) and no charge above it.
PKA_POSITIVE_SIDE_CHAINS = {
    "H": 6.5,   # histidine
    "K": 10.8,  # lysine
    "R": 12.5,  # arginine
}

# Side chains that carry no charge while protonated and a -1
# charge once deprotonated (above their pKa).
PKA_NEGATIVE_SIDE_CHAINS = {
    "D": 3.9,   # aspartic acid
    "E": 4.1,   # glutamic acid
    "C": 8.5,   # cysteine
    "Y": 10.1,  # tyrosine
}


def _fraction_protonated(ph, pka):
    """Share of a group still holding its proton at this pH.

    Henderson-Hasselbalch: at pH = pKa exactly half hold it.
    """
    return 1.0 / (1.0 + 10.0 ** (ph - pka))


def _net_charge(sequence, ph):
    """Net electric charge of the sequence at the given pH.

    Positive groups contribute +1 times their protonated share;
    negative groups contribute -1 times their deprotonated share
    (which is 1 minus the protonated share). The two termini are
    counted once each.
    """
    charge = _fraction_protonated(ph, PKA_N_TERMINUS)
    charge -= 1.0 - _fraction_protonated(ph, PKA_C_TERMINUS)
    for letter in sequence:
        if letter in PKA_POSITIVE_SIDE_CHAINS:
            charge += _fraction_protonated(
                ph, PKA_POSITIVE_SIDE_CHAINS[letter])
        elif letter in PKA_NEGATIVE_SIDE_CHAINS:
            charge -= 1.0 - _fraction_protonated(
                ph, PKA_NEGATIVE_SIDE_CHAINS[letter])
    return charge


def isoelectric_point(sequence):
    """Return the isoelectric point (pI) of a protein sequence.

    The pI is the pH where the net charge is zero. As pH rises
    the net charge falls steadily from positive to negative, so
    the zero crossing is found by bisection: start with the whole
    range pH 0-14 and halve it until it is narrower than 0.01.
    Uses the EMBOSS pKa set named above.
    """
    sequence = validate_sequence(sequence)
    low, high = 0.0, 14.0
    while high - low > 0.01:
        middle = (low + high) / 2.0
        if _net_charge(sequence, middle) > 0:
            low = middle
        else:
            high = middle
    return (low + high) / 2.0


# ----------------------------------------------------------------
# Extinction coefficient at 280 nm.
#
# Method: Gill & von Hippel (1989), "Calculation of protein
# extinction coefficients from amino acid sequence data",
# Analytical Biochemistry 182:319-326 - the coefficient is a sum
# over the three absorbing groups. The constants are the values
# fitted by Pace et al. (1995), "How to measure and predict the
# molar absorption coefficient of a protein", Protein Science
# 4:2411-2423, and are the ones ExPASy ProtParam uses:
# tryptophan 5500, tyrosine 1490, cystine (one disulfide bond)
# 125, all in M^-1 cm^-1.
# ----------------------------------------------------------------

EXTINCTION_TRP = 5500
EXTINCTION_TYR = 1490
EXTINCTION_CYSTINE = 125


def extinction_coefficient(sequence):
    """Return the molar extinction coefficient at 280 nm.

    Returns a dictionary with two values, because a sequence
    alone cannot say whether its cysteines are paired:
        "reduced"  - all cysteines free: only Trp and Tyr count.
        "oxidised" - every cysteine paired: each pair of
                     cysteines adds one cystine contribution
                     (an odd cysteine is left over, unpaired).
    Units: M^-1 cm^-1.
    """
    sequence = validate_sequence(sequence)
    reduced = (EXTINCTION_TRP * sequence.count("W")
               + EXTINCTION_TYR * sequence.count("Y"))
    cystine_pairs = sequence.count("C") // 2
    oxidised = reduced + EXTINCTION_CYSTINE * cystine_pairs
    return {"reduced": reduced, "oxidised": oxidised}


# ----------------------------------------------------------------
# GRAVY: Kyte & Doolittle hydropathy values.
#
# From Kyte & Doolittle (1982), "A simple method for displaying
# the hydropathic character of a protein", Journal of Molecular
# Biology 157:105-132, Table 2 - the same table ExPASy ProtScale
# publishes. Positive = water-avoiding, negative = water-loving.
# ----------------------------------------------------------------

HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "E": -3.5, "Q": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def gravy(sequence):
    """Return the GRAVY score of a protein sequence.

    GRAVY (grand average of hydropathicity) is the mean of the
    Kyte & Doolittle hydropathy values of all amino acids in the
    sequence: add them up, divide by the length.
    """
    sequence = validate_sequence(sequence)
    total = sum(HYDROPATHY[letter] for letter in sequence)
    return total / len(sequence)


# ----------------------------------------------------------------
# Instability index: the DIWV table of Guruprasad et al.
#
# Guruprasad, Reddy & Pandit (1990), "Correlation between
# stability of a protein and its dipeptide composition: a novel
# approach for predicting in vivo stability of a protein from
# its primary sequence", Protein Engineering 4:155-161.
#
# Each of the 400 ordered dipeptides has a weight (DIWV,
# dipeptide instability weight value): DIWV[first][second].
# The table below is that published table, taken from the
# Biopython project's ProtParamData module, which tabulates
# Guruprasad et al.'s values (the same table ExPASy ProtParam
# uses). Spot values were cross-checked against a second copy
# of the Biopython file and against independently published
# values (RR 58.28, MH 58.28, RW 58.28, SP 44.94) on 2026-12-27.
# ----------------------------------------------------------------

DIWV = {
    "A": {"A": 1.0, "C": 44.94, "D": -7.49, "E": 1.0, "F": 1.0, "G": 1.0, "H": -7.49, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 1.0, "R": 1.0, "S": 1.0, "T": 1.0, "V": 1.0, "W": 1.0, "Y": 1.0},
    "C": {"A": 1.0, "C": 1.0, "D": 20.26, "E": 1.0, "F": 1.0, "G": 1.0, "H": 33.6, "I": 1.0, "K": 1.0, "L": 20.26, "M": 33.6, "N": 1.0, "P": 20.26, "Q": -6.54, "R": 1.0, "S": 1.0, "T": 33.6, "V": -6.54, "W": 24.68, "Y": 1.0},
    "D": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": -6.54, "G": 1.0, "H": 1.0, "I": 1.0, "K": -7.49, "L": 1.0, "M": 1.0, "N": 1.0, "P": 1.0, "Q": 1.0, "R": -6.54, "S": 20.26, "T": -14.03, "V": 1.0, "W": 1.0, "Y": 1.0},
    "E": {"A": 1.0, "C": 44.94, "D": 20.26, "E": 33.6, "F": 1.0, "G": 1.0, "H": -6.54, "I": 20.26, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 20.26, "R": 1.0, "S": 20.26, "T": 1.0, "V": 1.0, "W": -14.03, "Y": 1.0},
    "F": {"A": 1.0, "C": 1.0, "D": 13.34, "E": 1.0, "F": 1.0, "G": 1.0, "H": 1.0, "I": 1.0, "K": -14.03, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 1.0, "R": 1.0, "S": 1.0, "T": 1.0, "V": 1.0, "W": 1.0, "Y": 33.601},
    "G": {"A": -7.49, "C": 1.0, "D": 1.0, "E": -6.54, "F": 1.0, "G": 13.34, "H": 1.0, "I": -7.49, "K": -7.49, "L": 1.0, "M": 1.0, "N": -7.49, "P": 1.0, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -7.49, "V": 1.0, "W": 13.34, "Y": -7.49},
    "H": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": -9.37, "G": -9.37, "H": 1.0, "I": 44.94, "K": 24.68, "L": 1.0, "M": 1.0, "N": 24.68, "P": -1.88, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -6.54, "V": 1.0, "W": -1.88, "Y": 44.94},
    "I": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 44.94, "F": 1.0, "G": 1.0, "H": 13.34, "I": 1.0, "K": -7.49, "L": 20.26, "M": 1.0, "N": 1.0, "P": -1.88, "Q": 1.0, "R": 1.0, "S": 1.0, "T": 1.0, "V": -7.49, "W": 1.0, "Y": 1.0},
    "K": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": -7.49, "H": 1.0, "I": -7.49, "K": 1.0, "L": -7.49, "M": 33.6, "N": 1.0, "P": -6.54, "Q": 24.64, "R": 33.6, "S": 1.0, "T": 1.0, "V": -7.49, "W": 1.0, "Y": 1.0},
    "L": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": 1.0, "H": 1.0, "I": 1.0, "K": -7.49, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 33.6, "R": 20.26, "S": 1.0, "T": 1.0, "V": 1.0, "W": 24.68, "Y": 1.0},
    "M": {"A": 13.34, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": 1.0, "H": 58.28, "I": 1.0, "K": 1.0, "L": 1.0, "M": -1.88, "N": 1.0, "P": 44.94, "Q": -6.54, "R": -6.54, "S": 44.94, "T": -1.88, "V": 1.0, "W": 1.0, "Y": 24.68},
    "N": {"A": 1.0, "C": -1.88, "D": 1.0, "E": 1.0, "F": -14.03, "G": -14.03, "H": 1.0, "I": 44.94, "K": 24.68, "L": 1.0, "M": 1.0, "N": 1.0, "P": -1.88, "Q": -6.54, "R": 1.0, "S": 1.0, "T": -7.49, "V": 1.0, "W": -9.37, "Y": 1.0},
    "P": {"A": 20.26, "C": -6.54, "D": -6.54, "E": 18.38, "F": 20.26, "G": 1.0, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": -6.54, "N": 1.0, "P": 20.26, "Q": 20.26, "R": -6.54, "S": 20.26, "T": 1.0, "V": 20.26, "W": -1.88, "Y": 1.0},
    "Q": {"A": 1.0, "C": -6.54, "D": 20.26, "E": 20.26, "F": -6.54, "G": 1.0, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 20.26, "R": 1.0, "S": 44.94, "T": 1.0, "V": -6.54, "W": 1.0, "Y": -6.54},
    "R": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": -7.49, "H": 20.26, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 13.34, "P": 20.26, "Q": 20.26, "R": 58.28, "S": 44.94, "T": 1.0, "V": 1.0, "W": 58.28, "Y": -6.54},
    "S": {"A": 1.0, "C": 33.6, "D": 1.0, "E": 20.26, "F": 1.0, "G": 1.0, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": 1.0, "P": 44.94, "Q": 20.26, "R": 20.26, "S": 20.26, "T": 1.0, "V": 1.0, "W": 1.0, "Y": 1.0},
    "T": {"A": 1.0, "C": 1.0, "D": 1.0, "E": 20.26, "F": 13.34, "G": -7.49, "H": 1.0, "I": 1.0, "K": 1.0, "L": 1.0, "M": 1.0, "N": -14.03, "P": 1.0, "Q": -6.54, "R": 1.0, "S": 1.0, "T": 1.0, "V": 1.0, "W": -14.03, "Y": 1.0},
    "V": {"A": 1.0, "C": 1.0, "D": -14.03, "E": 1.0, "F": 1.0, "G": -7.49, "H": 1.0, "I": 1.0, "K": -1.88, "L": 1.0, "M": 1.0, "N": 1.0, "P": 20.26, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -7.49, "V": 1.0, "W": 1.0, "Y": -6.54},
    "W": {"A": -14.03, "C": 1.0, "D": 1.0, "E": 1.0, "F": 1.0, "G": -9.37, "H": 24.68, "I": 1.0, "K": 1.0, "L": 13.34, "M": 24.68, "N": 13.34, "P": 1.0, "Q": 1.0, "R": 1.0, "S": 1.0, "T": -14.03, "V": -7.49, "W": 1.0, "Y": 1.0},
    "Y": {"A": 24.68, "C": 1.0, "D": 24.68, "E": -6.54, "F": 1.0, "G": -7.49, "H": 13.34, "I": 1.0, "K": 1.0, "L": 1.0, "M": 44.94, "N": 1.0, "P": 13.34, "Q": 1.0, "R": -15.91, "S": 1.0, "T": -7.49, "V": 1.0, "W": -9.37, "Y": 13.34},
}


def instability_index(sequence):
    """Return the Guruprasad instability index of a sequence.

    The index sums the DIWV weights of all neighbouring pairs
    in the sequence and scales by the length:

        index = (10 / length) * sum of DIWV[pair] over all pairs

    Below 40 predicts a stable protein, 40 and above an unstable
    one (Guruprasad et al., 1990). A one-letter sequence has no
    pairs, so its index is 0.0 by the same formula.
    """
    sequence = validate_sequence(sequence)
    total = 0.0
    for first, second in zip(sequence, sequence[1:]):
        total += DIWV[first][second]
    return (10.0 / len(sequence)) * total
